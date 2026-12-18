import bisect
from collections import Counter,defaultdict
from itertools import accumulate
import gzip
import math
import re
import subprocess
import tempfile
from statistics import median
from common import *

CIGAR=re.compile(rb'(\d+)([MIDNSHP=X])')
META_FIELDS=['sample_id','habitat','temperature','temperature_band']
HOST_FIELDS=['V_depth','H_depth','n_families_detected','N_host','is_provirus','VHR','status','unit']
PAIR_FIELDS=META_FIELDS+['votu_id','host_order','host_taxon','mcp_orf_id','mcp_paralog_count']+HOST_FIELDS
ORDER_FIELDS=META_FIELDS+['n_votu','host_order','host_taxon','mcp_orf_id','mcp_paralog_count','n_reference_provirus']+HOST_FIELDS
HOST_AGGREGATION='scheme_A_orf_median_mag_copy_mean_taxon_sum_family_median_v1'

def aligned_blocks(pos,cigar):
    for size,op in CIGAR.findall(cigar):
        n=int(size)
        if op in (b'M',b'=',b'X'):
            yield pos,pos+n
            pos+=n
        elif op in (b'D',b'N'):
            pos+=n

def ratio(v,h):
    if not h:return ('NA','host_undetected' if v else 'both_undetected')
    return (v/h,'detected' if v else 'virus_undetected')

def marker_catalog():
    catalog = {}
    with (REF/'uscg.bed').open() as f:
        for i, (chrom, a, b, orf, family, gid, order, retained) in enumerate(csv.reader(f, delimiter='\t')):
            catalog[f'U{i}']=(chrom,int(a),int(b),family,gid,retained=='1')
    with (REF/'mcp.bed').open() as f:
        for i, (chrom, a, b, orf, votu, order, prov) in enumerate(csv.reader(f, delimiter='\t')):
            catalog[f'V{i}']=(chrom,int(a),int(b),votu,None,True)
    return catalog

def build_region_beds(catalog):
    # Input host reference IDs reflect the original FASTA contig order.
    from build_index import records
    with VIRAL.open('rb') as f:
        vi={('V_'+name):i for i,(name,seq) in enumerate(records(f))}
    def order(row):
        chrom,a,b,key=row
        if chrom.startswith('H'):
            genome,scaffold=map(int,chrom[1:].split('_'))
            return genome,scaffold,a,b,key
        return 1<<60,vi[chrom],a,b,key
    for label,prefix in [('uscg','U'),('mcp','V')]:
        regions=sorted(((v[0],v[1],v[2],key) for key,v in catalog.items() if key.startswith(prefix)),key=order)
        path=REF/(label+'.mosdepth.bed');tmp=path.with_suffix('.tmp')
        with tmp.open('w') as f:
            csv.writer(f,delimiter='\t',lineterminator='\n').writerows(regions)
        tmp.replace(path)

def host_read_counts(bam,catalog,genome_taxa,log):
    ranges=defaultdict(list)
    for chrom,a,b,fam,gid,used in catalog.values():
        if gid is not None:
            ranges[chrom.encode()].append((a,b,genome_taxa[gid]))
    lookup={}
    for chrom,items in ranges.items():
        items.sort(key=lambda row:(row[0],row[1]))
        lookup[chrom]=([r[0] for r in items],list(accumulate((r[1] for r in items),max)),items)
    cmd=[SAMTOOLS,'view','-M','-L',REF/'uscg.mosdepth.bed','-F',str(FLAG_MASK),bam]
    print(now(),json.dumps(list(map(str,cmd))),file=log,flush=True)
    counts=Counter()
    with subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=log) as proc:
        try:
            for line in proc.stdout:
                _,flag,chrom,pos,_,cigar,_=line.split(b'\t',6)
                starts,maxends,items=lookup[chrom]
                hit=set()
                for lo,hi in aligned_blocks(int(pos)-1,cigar):
                    for j in range(bisect.bisect_right(maxends,lo),bisect.bisect_left(starts,hi)):
                        a,b,taxa=items[j]
                        if a<hi and b>lo:hit.update(taxa)
                counts.update(hit)
            if proc.wait()!=0:raise RuntimeError('Failed to count host-marker reads')
        finally:
            proc.stdout.close()
            if proc.poll() is None:proc.terminate()
    return counts

def load_marker_depths(dest,catalog):
    """Read unchanged, sealed ORF medians; reject stale or incomplete intervals."""
    depth={}
    for label,kind in [('uscg','U'),('mcp','V')]:
        with gzip.open(dest/(label+'.regions.bed.gz'),'rt') as f:
            for chrom,a,b,key,value in csv.reader(f,delimiter='\t'):
                if key not in catalog or not key.startswith(kind) or key in depth or catalog[key][:3]!=(chrom,int(a),int(b)):
                    raise ValueError('Unexpected saved mosdepth interval: '+key)
                value=float(value)
                if value<0 or not math.isfinite(value):raise ValueError('Invalid saved depth: '+key)
                depth[key]=value
    if set(depth)!=set(catalog):raise ValueError('Incomplete saved marker depths')
    return depth

def aggregate_marker_depths(depth,catalog,genome_taxa):
    """Scheme A: mean copies within each MAG, sum MAGs within a taxon."""
    mag_total=Counter();mag_copies=Counter();families=Counter();virus={}
    for key,(chrom,a,b,family,gid,keep) in catalog.items():
        value=depth[key]
        if gid is None:
            if family in virus:raise ValueError('Multiple selected MCPs for '+family)
            virus[family]=value
        elif keep:
            mag_total[gid,family]+=value
            # Reference copy counts include zero-depth ORFs and do not depend
            # on which copies happened to recruit reads in this sample.
            mag_copies[gid,family]+=1
    for (gid,family),copies in mag_copies.items():
        value=mag_total[gid,family]/copies
        for taxon in genome_taxa[gid]:families[taxon,family]+=value
    return families,virus

def saved_host_counts(dest,links):
    counts=Counter();seen=set()
    for level,fields in [('pair',PAIR_FIELDS),('order',ORDER_FIELDS)]:
        records=list(rows(dest/('vhr_'+level+'.tsv')))
        if len(records)!=(len(links) if level=='pair' else len(TARGET)):
            raise ValueError('Unexpected source row count: '+str(dest))
        for r in records:
            key=(r['host_order'].removeprefix('o__'),r['host_taxon'])
            value=int(r['N_host'])
            if value<0 or (key in seen and counts[key]!=value):raise ValueError('Inconsistent source N_host')
            counts[key]=value;seen.add(key)
    return counts

def measure_markers(dest, genome_taxa):
    bam=dest/'mapped.bam'
    catalog=marker_catalog()
    depth={}
    with (dest/'depth.log').open('a') as log:
        counts=host_read_counts(bam,catalog,genome_taxa,log)
        for label,kind in [('uscg','U'),('mcp','V')]:
            with tempfile.TemporaryDirectory(prefix=label+'-',dir=dest) as folder:
                prefix=Path(folder)/label
                cmd=[MOSDEPTH,'--by',REF/(label+'.mosdepth.bed'),'--use-median','-F',str(FLAG_MASK),
                     '-Q','0','--no-per-base','-t',str(THREADS),prefix,bam]
                print(now(),json.dumps(list(map(str,cmd))),file=log,flush=True)
                subprocess.run(cmd,stdout=log,stderr=log,check=True)
                bed=prefix.with_suffix('.regions.bed.gz')
                with gzip.open(bed,'rt') as f:
                    for chrom,a,b,key,value in csv.reader(f,delimiter='\t'):
                        if key in depth or catalog[key][:3]!=(chrom,int(a),int(b)):
                            raise ValueError('Unexpected mosdepth interval: '+key)
                        depth[key]=float(value)
                absent=[key for key in catalog if key.startswith(kind) and key not in depth]
                if absent:raise ValueError(f'Missing {len(absent)} {label} intervals, including {absent[:3]}')
                bed.replace(dest/(label+'.regions.bed.gz'))
                ix=Path(str(bed)+'.csi')
                if ix.exists():ix.replace(dest/(label+'.regions.bed.gz.csi'))
    families,virus=aggregate_marker_depths(depth,catalog,genome_taxa)
    return counts,families,virus

def quantify(sample,dest,*,reuse_depths_from=None):
    links=list(rows(REF/'pairs.tsv'))
    wanted={(r['host_order'],r['host_taxon']) for r in links}
    for o in TARGET:wanted.add((o,'o__'+o))
    genome_taxa={}
    for g in rows(REF/'genomes.tsv'):
        o=g['host_order'];tokens=set(t.strip() for t in g['taxonomy'].split(';'))|{'o__'+o}
        genome_taxa[g['genome_id']]=tuple((o,t) for t in tokens if (o,t) in wanted)
    if reuse_depths_from is None:
        counts,families,virus=measure_markers(dest,genome_taxa)
    else:
        source=Path(reuse_depths_from)
        seal=read(source/'complete.json')
        if seal['sample']!=sample['sample_id'] or seal['index_md5']!=read(REF/'index_manifest.json')['index_md5']:
            raise ValueError('Saved depth sample/index provenance mismatch')
        if seal['uscg_bed_md5']!=md5(REF/'uscg.bed') or seal['mcp_bed_md5']!=md5(REF/'mcp.bed'):
            raise ValueError('Saved depth marker provenance mismatch')
        catalog=marker_catalog()
        families,virus=aggregate_marker_depths(load_marker_depths(source,catalog),catalog,genome_taxa)
        counts=saved_host_counts(source,links)
    detected=defaultdict(list)
    for (taxon,fam),value in families.items():
        if value>0:detected[taxon].append(value)
    def host(key):
        arr=detected[key];return median(arr) if arr else 0,len(arr),counts[key]
    meta=[sample[k] for k in META_FIELDS];pairs=[];order_rows=[]
    order_viruses=defaultdict(dict)
    for r in links:
        v=r['votu_id'];o=r['host_order'];key=(o,r['host_taxon'])
        h,k,n_host=host(key)
        if not r['mcp_orf_id']:
            d=value='NA';status='mcp_unresolved'
        else:
            d=virus[v];value,status=ratio(d,h);order_viruses[o][v]=(d,r['is_provirus'],int(r['mcp_paralog_count']))
        pairs.append(meta+[v,'o__'+o,r['host_taxon'],r['mcp_orf_id'] or 'NA',r['mcp_paralog_count'],d,h,k,n_host,r['is_provirus'],value,status,'per host genome copy'])
    for o in sorted(TARGET):
        vs=order_viruses[o];d=sum(z[0] for z in vs.values());h,k,n_host=host((o,'o__'+o));value,status=ratio(d,h)
        nprov=sum(z[1]=='TRUE' for z in vs.values())
        order_rows.append(meta+[len(vs),'o__'+o,'o__'+o,'NA',sum(z[2] for z in vs.values()),nprov,d,h,k,n_host,'NA',value,status,'per host genome copy'])
    table(dest/'vhr_pair.tsv',PAIR_FIELDS,pairs);table(dest/'vhr_order.tsv',ORDER_FIELDS,order_rows)
    result=dict(sample=sample['sample_id'],rank=sample['rank'],mapper='minimap2',unit='per host genome copy',index_md5=read(REF/'index_manifest.json')['index_md5'],uscg_bed_md5=md5(REF/'uscg.bed'),mcp_bed_md5=md5(REF/'mcp.bed'),order_rows=len(order_rows),pair_rows=len(pairs),finished=now(),host_aggregation=HOST_AGGREGATION,depth_statistic='ORF per-base median',spec_sha256=hashlib.sha256((ECO/'VHR_pipeline_spec.md').read_bytes()).hexdigest(),reused_interval_depths=reuse_depths_from is not None)
    if reuse_depths_from is not None:result['previous_quantification_finished']=seal['finished']
    save(dest/'complete.json',result)

def publish(queue):
    pairs=[];orders=[]
    for sample in queue:
        p=OUT/'samples'/sample['sample_id']
        if (p/'complete.json').exists():
            pairs.extend(rows(p/'vhr_pair.tsv'));orders.extend(rows(p/'vhr_order.tsv'))
    if not orders:return
    table(OUT/'vhr_pair.tsv',PAIR_FIELDS,([r[k] for k in PAIR_FIELDS] for r in pairs))
    table(OUT/'vhr_order.tsv',ORDER_FIELDS,([r[k] for k in ORDER_FIELDS] for r in orders))
    cells=Counter((r['host_order'],r['status']) for r in orders)
    table(OUT/'vhr_contingency.tsv',['host_order','status','n_samples'],(('o__'+o,s,cells['o__'+o,s]) for o in sorted(TARGET) for s in ('detected','virus_undetected','host_undetected','both_undetected')))
    os.environ.setdefault('MPLCONFIGDIR',str(OUT/'workflow/.matplotlib'))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from math import log10
    fig,ax=plt.subplots(figsize=(8,4.8),layout='constrained')
    colors=['#25677b','#a4572c','#42794c']
    scale=lambda n:20+24*log10(1+n)
    for i,(o,color) in enumerate(zip(sorted(TARGET),colors)):
        rr=[r for r in orders if r['host_order']=='o__'+o]
        pos=[r for r in rr if r['VHR']!='NA' and float(r['VHR'])>0]
        ax.scatter([i]*len(pos),[float(r['VHR']) for r in pos],s=[scale(int(r['N_host'])) for r in pos],alpha=.6,color=color)
    ax.axhline(1,linestyle='--',color='#565656',linewidth=1);ax.set_yscale('log');ax.set_xticks(range(3),sorted(TARGET))
    ax.set_ylabel('VHR (per host genome copy)')
    zeros=sum(r['VHR']!='NA' and float(r['VHR'])==0 for r in orders);nas=sum(r['VHR']=='NA' for r in orders)
    ax.set_xlabel(f'Order-level estimates  ·  {zeros} zero and {nas} undefined values in table')
    ax.legend(handles=[Line2D([],[],marker='o',color='none',markerfacecolor='#777777',markeredgewidth=0,markersize=scale(k)**.5,label=str(k)) for k in (1,100,10000)],title='USCG reads (N_host)',loc='upper left',bbox_to_anchor=(1,1))
    tmp=OUT/'vhr_order.partial.png';fig.savefig(tmp,dpi=180);plt.close(fig);tmp.replace(OUT/'vhr_order.png')
