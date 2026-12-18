#!/usr/bin/env python3
"""Merge A4/A7 spacers, exclude N from NR, and dereplicate with blastn.

Only equal-length, end-to-end, gapless 100% matches on either strand merge.
Original spacer records and sequences remain in merged_spacers.fasta.
"""
import collections
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
from datetime import datetime, timezone, timedelta

DATA = Path(__file__).resolve().parents[1]
OUT = DATA/'merged_spacers_dedup'
BLAST = Path('/Users/kaiyangzheng/anaconda3/envs/blast/bin')
RAW = DATA/'merged_spacers.fasta'
NR = DATA/'merged_spacers_nr.fasta'
CSV = DATA/'merged_spacers_cluster_info.csv'
COMP = str.maketrans('ACGTN', 'TGCAN')

def now():
    return datetime.now(timezone.utc).isoformat()

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def save(path,value):
    path=Path(path);tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(value,indent=2,ensure_ascii=False)+'\n');tmp.replace(path)

def read_table(path):
    with Path(path).open() as f:return list(csv.DictReader(f,delimiter='\t'))

def table(path,fields,rows,delimiter='\t'):
    with Path(path).open('w',newline='') as f:
        w=csv.DictWriter(f,fields,delimiter=delimiter);w.writeheader();w.writerows(rows)

def fasta(path):
    name,parts=None,[]
    with Path(path).open() as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:yield name,''.join(parts).upper()
                name,parts=line[1:].split()[0],[]
            else:parts.append(line.strip())
        if name is not None:yield name,''.join(parts).upper()

def rc(seq):return seq.translate(COMP)[::-1]

def command(argv,log):
    save(log.with_suffix('.command.json'),{'argv':[str(x) for x in argv],'started_utc':now(),'cwd':str(DATA)})
    env=dict(os.environ);env['PATH']=str(BLAST)+':'+env['PATH']
    env['CONDA_PREFIX']=str(BLAST.parent);env['CONDA_DEFAULT_ENV']='blast'
    with log.open('w') as f:
        subprocess.run([str(x) for x in argv],cwd=DATA,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)

def prepare():
    hosts={r['genome_id']:r for r in read_table(DATA/'host_genomes.tsv')}
    source_map=read_table(DATA/'source_mapping.tsv')
    inputs=[('A4',DATA/'host_genomes_ccfinder/spacers_evidence4.fna',DATA/'host_genomes_ccfinder/spacers_evidence4.tsv'),
            ('A7',DATA/'extreme_external_mgx_crispr/spacers_nitrososphaeria.fna',DATA/'extreme_external_mgx_crispr/spacers_nitrososphaeria.tsv')]
    records=[];seen=set();input_info=[];aliases={}
    for route,fa,tsv in inputs:
        metadata=read_table(tsv);lookup={r['spacer_id']:r for r in metadata}
        assert len(lookup)==len(metadata)
        consumed=set()
        for name,seq in fasta(fa):
            assert name not in seen and name in lookup and seq and not set(seq)-set('ACGTN')
            seen.add(name);consumed.add(name);r=lookup[name]
            assert seq==r['sequence'].upper()
            if route=='A4':
                source_id=r['genome_id'];taxonomy_genome=source_id
                if source_id not in hosts:
                    matches={x['genome_id'] for x in source_map if x['source']=='IMG_genome' and x['source_id']==source_id.removeprefix('IMG_') and x['status']=='included'}
                    assert len(matches)==1,(source_id,matches)
                    taxonomy_genome=next(iter(matches));aliases[source_id]=taxonomy_genome
                h=hosts[taxonomy_genome];taxonomy=h['taxonomy'];version=h['taxonomy_version']
                taxonomy_source='host_genomes.tsv'+(' via source_mapping.tsv exact IMG alias' if source_id!=taxonomy_genome else '')
            else:
                source_id=r['contig_id'];taxonomy=r['taxonomy'];version='GTDB r232'
                taxonomy_genome='';taxonomy_source='A7 CAT/GTDB r232 contig classification'
            assert taxonomy.startswith('d__') and ',' not in source_id and ',' not in taxonomy
            records.append({'safe_id':f'SP{len(records)+1:07d}','original_spacer_id':name,'sequence':seq,
                'source_route':route,'genome_contig_id':source_id,'source_genome_id':r['genome_id'],
                'source_contig_id':r['contig_id'],'source_array_id':r['array_id'],
                'source_start':r['start'],'source_end':r['end'],'taxonomy':taxonomy,
                'taxonomy_version':version,'taxonomy_source':taxonomy_source,'taxonomy_genome_id':taxonomy_genome,
                'contains_N':str('N' in seq).lower()})
        assert consumed==set(lookup)
        input_info.append({'route':route,'fasta':str(fa),'fasta_sha256':sha(fa),
            'metadata':str(tsv),'metadata_sha256':sha(tsv),'spacers':len(consumed)})
    assert len(records)==61009
    with RAW.open('w') as f:
        for r in records:f.write(f">{r['original_spacer_id']}\n{r['sequence']}\n")
    with (OUT/'blast_input.fasta').open('w') as f:
        for r in records:
            if r['contains_N']=='false':f.write(f">{r['safe_id']}\n{r['sequence']}\n")
    table(OUT/'input_provenance.tsv',list(records[0]),records)
    table(OUT/'excluded_N_spacers.tsv',list(records[0]),[r for r in records if r['contains_N']=='true'])
    save(OUT/'input_manifest.json',{'inputs':input_info,'total_records':len(records),
        'contains_N_records':sum(r['contains_N']=='true' for r in records),'IMG_taxonomy_aliases':aliases,
        'host_manifest_sha256':sha(DATA/'host_genomes.tsv'),'source_mapping_sha256':sha(DATA/'source_mapping.tsv'),
        'blast_input_sha256':sha(OUT/'blast_input.fasta'),'created_utc':now()})
    print(f"Prepared {len(records)} original records; {sum(r['contains_N']=='false' for r in records)} N-free records for BLAST",flush=True)
    return records

def run_blast(records):
    query=OUT/'blast_input.fasta';db=OUT/'blast_db/spacers';db.parent.mkdir(exist_ok=True)
    version=subprocess.run([str(BLAST/'blastn'),'-version'],text=True,capture_output=True,check=True).stdout.strip()
    save(OUT/'blast_version.json',{'version':version,'blastn_sha256':sha(BLAST/'blastn'),'makeblastdb_sha256':sha(BLAST/'makeblastdb')})
    n=sum(r['contains_N']=='false' for r in records)
    signature={'query_sha256':sha(query),'blastn_version':version,'nseqs':n,'strand':'both','task':'blastn-short',
        'word_size':7,'dust':'no','soft_masking':False,'ungapped':True,'perc_identity':100,'qcov_hsp_perc':100,
        'evalue':1000000,'max_target_seqs':n+1,'threads':10}
    marker=OUT/'blast_complete.json';hits=OUT/'all_vs_all.blast.tsv'
    if marker.exists():
        done=json.loads(marker.read_text());assert done['signature']==signature and done['hits_sha256']==sha(hits)
        return hits
    command([BLAST/'makeblastdb','-in',query,'-dbtype','nucl','-parse_seqids','-out',db],OUT/'makeblastdb.log')
    fields='6 qseqid sseqid qlen slen length nident mismatch gaps qstart qend sstart send sstrand evalue bitscore'
    command([BLAST/'blastn','-task','blastn-short','-query',query,'-db',db,'-strand','both','-word_size','7',
        '-dust','no','-soft_masking','false','-ungapped','-perc_identity','100','-qcov_hsp_perc','100',
        '-evalue','1000000','-max_target_seqs',str(n+1),'-num_threads','10','-outfmt',fields,'-out',hits],OUT/'blastn.log')
    save(marker,{'signature':signature,'hits_sha256':sha(hits),'completed_utc':now()})
    return hits

def cluster(records,hits):
    eligible={r['safe_id']:r for r in records if r['contains_N']=='false'}
    parent={k:k for k in eligible}
    def find(k):
        while parent[k]!=k:
            parent[k]=parent[parent[k]];k=parent[k]
        return k
    def union(a,b):
        a,b=find(a),find(b)
        if a!=b:parent[max(a,b)]=min(a,b)
    accepted=contained=reverse=rows=0;self_hits=set()
    with hits.open() as f, (OUT/'accepted_full_length_pairs.tsv').open('w') as out:
        out.write('query_id\tsubject_id\tstrand\n')
        for line in f:
            c=line.rstrip('\n').split('\t');assert len(c)==15
            q,s=c[:2];ql,sl,al,ni,mm,gaps,qs,qe,ss,se=map(int,c[2:12]);rows+=1
            assert q in eligible and s in eligible
            if not (ql==sl==al==ni and mm==gaps==0 and (qs,qe)==(1,ql) and sorted((ss,se))==[1,sl]):
                contained+=1;continue
            qseq,sseq=eligible[q]['sequence'],eligible[s]['sequence']
            assert qseq==(sseq if c[12]=='plus' else rc(sseq))
            union(q,s);accepted+=1;reverse+=c[12]=='minus'
            if q==s:self_hits.add(q)
            out.write(f'{q}\t{s}\t{c[12]}\n')
    assert self_hits==set(eligible),f'Missing full self-hits: {set(eligible)-self_hits}'
    groups=collections.defaultdict(list)
    for sid in eligible:groups[find(sid)].append(sid)
    # An independent complete-string comparison checks BLAST did not miss or
    # incorrectly join a cluster; it does not construct the published clusters.
    exact=collections.defaultdict(set)
    for sid,r in eligible.items():exact[min(r['sequence'],rc(r['sequence']))].add(sid)
    assert {frozenset(v) for v in groups.values()}=={frozenset(v) for v in exact.values()}
    mappings=[];members=[];sizes=[];routes=collections.Counter();multi_taxonomy=0
    with NR.open('w') as f:
        for i,ids in enumerate(sorted(groups.values(),key=lambda v:min(v)),1):
            ids.sort();rep=eligible[ids[0]];rid=f'NR_SPACER_{i:06d}';sequence=rep['sequence']
            f.write(f'>{rid}\n{sequence}\n')
            source_ids=sorted({eligible[k]['genome_contig_id'] for k in ids})
            taxonomies=sorted({eligible[k]['taxonomy'] for k in ids})
            mappings.append({'nr_spacer_id':rid,'genome_contig_ids':','.join(source_ids),'gtdb_taxonomies':','.join(taxonomies)})
            multi_taxonomy+=len(taxonomies)>1;sizes.append(len(ids))
            route_set={eligible[k]['source_route'] for k in ids};routes['+'.join(sorted(route_set))]+=1
            for sid in ids:
                r=eligible[sid]
                assert r['sequence'] in (sequence,rc(sequence))
                members.append({'nr_spacer_id':rid,'representative_original_spacer_id':rep['original_spacer_id'],
                    'orientation_to_representative':'+' if r['sequence']==sequence else '-',**r})
    table(CSV,['nr_spacer_id','genome_contig_ids','gtdb_taxonomies'],mappings,',')
    table(OUT/'cluster_members.tsv',list(members[0]),members)
    assert len(members)==len(eligible)
    summary={'completed_utc':now(),'A4_input_spacers':56658,'A7_input_spacers':4351,'merged_raw_spacers':len(records),
        'excluded_N_records':len(records)-len(eligible),'N_free_spacers_before_NR':len(eligible),
        'NR_spacers':len(groups),'redundant_N_free_records_removed':len(eligible)-len(groups),
        'singleton_clusters':sum(x==1 for x in sizes),'largest_cluster_records':max(sizes),
        'clusters_by_source_routes':dict(routes),'clusters_with_multiple_taxonomies':multi_taxonomy,
        'BLAST_output_HSPs':rows,'accepted_full_length_HSPs':accepted,'accepted_reverse_strand_HSPs':reverse,
        'rejected_partial_or_containment_HSPs':contained,'reverse_complements_merged':True,
        'NR_N_free':True,'length_and_complexity_filtering':'not_run','A5_host_contig_verification':'not_run',
        'host_taxonomy':'host_genomes.tsv original release; exact IMG alias via source_mapping.tsv',
        'MGX_taxonomy':'CAT GTDB r232 contig lineage'}
    save(OUT/'summary.json',summary)
    return summary,mappings,members

def verify(records,summary,mappings,members):
    raw=list(fasta(RAW));nr=dict(fasta(NR))
    assert raw==[(r['original_spacer_id'],r['sequence']) for r in records]
    assert len(nr)==summary['NR_spacers'] and all(set(s)<=set('ACGT') for s in nr.values())
    assert len({min(s,rc(s)) for s in nr.values()})==len(nr)
    with CSV.open() as f:
        reader=csv.DictReader(f);assert reader.fieldnames==['nr_spacer_id','genome_contig_ids','gtdb_taxonomies'];csv_rows=list(reader)
    assert csv_rows==mappings and {r['nr_spacer_id'] for r in csv_rows}==set(nr)
    grouped=collections.defaultdict(list)
    for r in members:grouped[r['nr_spacer_id']].append(r)
    for r in csv_rows:
        rows=grouped[r['nr_spacer_id']]
        assert r['genome_contig_ids'].split(',')==sorted({x['genome_contig_id'] for x in rows})
        assert r['gtdb_taxonomies'].split(',')==sorted({x['taxonomy'] for x in rows})
    assert len(members)+summary['excluded_N_records']==len(records)
    for p in (RAW,NR,CSV):assert p.is_file() and p.stat().st_size
    outputs=[{'file':str(p.relative_to(DATA)),'bytes':p.stat().st_size,'sha256':sha(p)} for p in (RAW,NR,CSV,OUT/'cluster_members.tsv',OUT/'excluded_N_spacers.tsv')]
    table(OUT/'output_manifest.tsv',['file','bytes','sha256'],outputs)
    save(OUT/'validation.json',{'passed':True,'verified_utc':now(),'input_FASTA_TSV_ID_sequence_consistency':True,
        'BLAST_clusters_equal_independent_exact_both_strand_partition':True,'all_N_free_records_have_full_BLAST_self_hit':True,
        'NR_contains_no_N':True,'raw_includes_all_N_records':True,'all_N_free_records_have_exactly_one_cluster':True,
        'CSV_source_and_taxonomy_sets_verified':True,'core_output_files':outputs[:3]})
    return outputs

def update_record(s):
    day=datetime.now(timezone(timedelta(hours=8))).strftime('%Y-%m-%d')
    path=DATA/'process_record.md';text=path.read_text()
    old='| B1 spacer 长度/复杂度过滤与去冗余 | **未执行** |'
    new=f"| B1 spacer 合并、去冗余与过滤 | 合并 {s['merged_raw_spacers']:,} 条；排除 {s['excluded_N_records']} 条含 N 记录后，全长 100% identity 去冗余得到 {s['NR_spacers']:,} 条；长度/复杂度过滤未执行（第 15 节） |"
    if old in text:text=text.replace(old,new,1)
    else:
        import re
        text=re.sub(r'^\| B1 spacer 合并、去冗余与过滤 \|.*$',new,text,count=1,flags=re.M)
    block=f'''<!-- B1:merged_spacers_NR -->
## 15. 用户指定的 spacer 合并与 BLAST 100% identity 去冗余（{day}）

按用户要求合并 A4 的 `host_genomes_ccfinder/spacers_evidence4.fna`（56,658 条）与 A7 的 `extreme_external_mgx_crispr/spacers_nitrososphaeria.fna`（4,351 条），得到 **{s['merged_raw_spacers']:,} 条原始 spacer 记录**。原始合并文件保留全部来源 ID、序列和顺序，包括 12 条含 N 的记录。按照用户后续指示，**含 N 的记录从 NR FASTA 及其映射 CSV 中排除**，不在原始合并文件中删除。

**去冗余方法**：使用 `blast` conda 环境的 BLAST+ 2.17.0（`makeblastdb` + `blastn`）对全部 {s['N_free_spacers_before_NR']:,} 条不含 N 的 spacer 做 all-vs-all。参数 `-task blastn-short -word_size 7 -strand both -dust no -soft_masking false -ungapped -perc_identity 100 -qcov_hsp_perc 100 -evalue 1000000 -max_target_seqs {s['N_free_spacers_before_NR']+1} -num_threads 10`；subject 上限大于完整数据库条数，避免默认 500 条截断。E-value 仅作为宽松输出上限，本次判定为序列完全相同，不用于显著性检验。

逐 HSP 额外要求 query 长度=subject 长度=alignment 长度=identical bases，mismatch=0、gaps=0，query 与 subject 坐标均覆盖完整序列。**正向完全相同及反向互补完全相同归入同一簇；不同长度的包含关系不合并。** 聚类由过阈 BLAST 边建立；另以完整字符串/反向互补的精确分区独立核对，分区完全一致。每簇选合并输入中最先出现的 spacer 为代表，保留该代表原始方向，赋予稳定的 `NR_SPACER_000001` 等 ID。

| 指标 | 数量 |
| --- | ---: |
| 原始合并记录 | {s['merged_raw_spacers']:,} |
| 仅从 NR 排除的含 N 记录 | {s['excluded_N_records']:,} |
| 不含 N、进入 BLAST 的记录 | {s['N_free_spacers_before_NR']:,} |
| **最终 NR spacer** | **{s['NR_spacers']:,}** |
| 去除的不含 N 重复来源记录 | {s['redundant_N_free_records_removed']:,} |
| 同时涉及 A4 与 A7 的 NR 簇 | {s['clusters_by_source_routes'].get('A4+A7',0):,} |
| 包含多个不同 taxonomy 的 NR 簇 | {s['clusters_with_multiple_taxonomies']:,} |

**三个主要产物**：

- `merged_spacers.fasta`：全部 {s['merged_raw_spacers']:,} 条原始 spacer，含 N 记录保留。
- `merged_spacers_nr.fasta`：{s['NR_spacers']:,} 条 NR spacer，不含 N。
- `merged_spacers_cluster_info.csv`：每个 NR spacer 一行，三列 `nr_spacer_id,genome_contig_ids,gtdb_taxonomies`；多个不同来源 ID / taxonomy 各自在相应单元格内用逗号连接，并使用 CSV 标准引号转义。第二列对 A4 采用 Genome ID，对 A7 采用带 BioSample 前缀的 Contig ID；第三列去除完全重复的分类字符串，保留不同分类，不改写为 LCA。

**分类来源与范围**：A4 从 `host_genomes.tsv` 获取原有 GTDB taxonomy，保留原发行版；A7 沿用 CAT/GTDB r232 的逐 contig taxonomy。A4 的 164 条 `IMG_2728369311` spacer 保留原始 Genome ID，其分类通过 `source_mapping.tsv` 中已验证的确切别名 `GCA_002011075.1` 关联。输入使用用户指定的完整 A4 文件，包含历史别名和原有小 array 升级记录，未额外筛除。未重新分类 A4，也未补做 A5 宿主 contig 检验；本次不施加 20–50 nt 长度或低复杂度过滤，因此不是已完成全部 B1 门槛的最终 curated 集合。前文 A4/A7 章节的“未去重”描述对应其原始文件，仍然成立。

逐输入 spacer → NR ID → 来源基因组/contig/array/坐标/分类/GTDB 版本/方向的完整溯源表为 `merged_spacers_dedup/cluster_members.tsv`；含 N 排除清单为 `merged_spacers_dedup/excluded_N_spacers.tsv`。原始 BLAST HSP、过阈全长配对、完整命令、版本、输入校验、汇总、验证和输出 SHA256 均保存在 `merged_spacers_dedup/`。已验证原始 FASTA 与两个输入逐条一致、所有不含 N 记录恰好进入一个簇、全部具有完整 BLAST 自命中、NR 无 N 且按双链精确比较无重复、CSV 的来源及分类集合与逐成员表一致。
<!-- /B1:merged_spacers_NR -->'''
    import re
    pattern=r'<!-- B1:merged_spacers_NR -->.*?<!-- /B1:merged_spacers_NR -->'
    if re.search(pattern,text,re.S):text=re.sub(pattern,lambda m:block,text,flags=re.S)
    else:text=text.rstrip()+'\n\n'+block+'\n'
    text=re.sub(r'^记录更新：.*$',f'记录更新：{day}（UTC+8）',text,count=1,flags=re.M)
    path.write_text(text)
    counts=[r for r in read_table(DATA/'pipeline_counts.tsv') if not r['stage'].startswith('B1_merged_')]
    for key in ('merged_raw_spacers','excluded_N_records','N_free_spacers_before_NR','NR_spacers','redundant_N_free_records_removed'):
        counts.append({'stage':'B1_merged_'+key,'count':s[key]})
    table(DATA/'pipeline_counts.tsv',['stage','count'],counts)

def main():
    OUT.mkdir(exist_ok=True)
    records=prepare();hits=run_blast(records)
    summary,mappings,members=cluster(records,hits)
    verify(records,summary,mappings,members)
    shutil.copyfile(__file__,OUT/Path(__file__).name)
    update_record(summary)
    print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':main()
