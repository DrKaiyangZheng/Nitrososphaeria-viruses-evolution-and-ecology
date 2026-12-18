#!/usr/bin/env python3
"""Neri et al. (2026) sequence-only spacer filtering; no bioinformatics reruns.

Original FASTAs and identifiers are preserved. Output FASTAs are byte-for-byte
subsets of complete original records, including headers, wrapping and order.
"""
from pathlib import Path
from collections import Counter
import csv,json,hashlib,math

B=Path(__file__).resolve().parents[1]
W=B/'spacer_complexity_filter_20261109'
REFERENCE='https://doi.org/10.1093/bioinformatics/btag394'
NOTEBOOK='https://github.com/UriNeri/spacer_matching_bench/blob/fa5ff6355649d00e215f32c4afd3f333174988dc/notebooks/spacer_inspection.ipynb'

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def records(path):
    lines=[]
    for line in Path(path).read_bytes().splitlines(keepends=True):
        if line.startswith(b'>'):
            if lines:yield make_record(lines)
            lines=[line]
        else:
            if not lines:
                if line.strip():raise ValueError('Sequence before FASTA header')
            else:lines.append(line)
    if lines:yield make_record(lines)

def make_record(lines):
    header=lines[0][1:].strip().decode()
    seq=b''.join(b''.join(x.split()) for x in lines[1:]).decode().upper()
    if not seq:raise ValueError('Empty sequence: '+header)
    return header.split()[0],seq,b''.join(lines)

def metrics(s):
    n=len(s);c=Counter(s)
    if set(s)-set('ACGTN'):
        raise ValueError('Unexpected ambiguous symbols: '+str(set(s)-set('ACGTN')))
    entropy=-sum((v/n)*math.log2(v/n) for v in c.values())
    kmers=Counter(s[i:i+6] for i in range(max(0,n-5)))
    nonunique=sum(v>1 for v in kmers.values())
    reasons=[]
    if c['N']>0:reasons.append('N_present')
    if entropy<=1:reasons.append('Shannon_entropy_le_1')
    if max(c[x] for x in 'ACGT')*100>=95*n:reasons.append('single_base_fraction_ge_0.95')
    if nonunique>=4:reasons.append('repeated_6mer_types_ge_4')
    return dict(length=n,shannon_entropy_bits=entropy,N_fraction=c['N']/n,
                maximum_single_base_fraction=max(c[x] for x in 'ACGT')/n,
                GC_fraction=(c['G']+c['C'])/n,repeated_6mer_types=nonunique,
                exclude=bool(reasons),reasons=reasons)

def save_json(path,value):
    Path(path).write_text(json.dumps(value,ensure_ascii=False,indent=2)+'\n')

def main():
    W.mkdir(exist_ok=True)
    all_stats={};summaries={};inputs={}
    for name,out_name,key in [('merged_spacers.fasta','merged_spacers_filtered.fasta','raw'),
                             ('merged_spacers_nr.fasta','merged_spacers_filtered_nr.fasta','nr')]:
        src=B/name;before=sha(src);rows=list(records(src));ids=[x[0] for x in rows]
        assert len(ids)==len(set(ids)),name
        stats=[dict(id=sid,**metrics(seq)) for sid,seq,_ in rows]
        accepted={x['id'] for x in stats if not x['exclude']}
        final=b''.join(raw for sid,seq,raw in rows if sid in accepted)
        out=B/out_name
        if out.exists():assert out.read_bytes()==final,'Unexpected existing output: '+str(out)
        else:
            temp=out.with_name(out.name+'.neri.tmp');temp.write_bytes(final);temp.replace(out)
        reread=list(records(out))
        assert [sid for sid,_,_ in reread]==[sid for sid,_,_ in rows if sid in accepted]
        assert all(not metrics(seq)['exclude'] for _,seq,_ in reread)
        assert sha(src)==before,'Input changed'
        summary=dict(input=name,output=out_name,input_records=len(rows),
                     retained=len(accepted),excluded=len(rows)-len(accepted),
                     input_sha256=before,output_sha256=sha(out),
                     exclusion_reason_counts=dict(Counter(reason for s in stats for reason in s['reasons'])),
                     output_bases=sum(len(seq) for _,seq,_ in reread),
                     notebook_GC_ge095_additional=sum(not s['exclude'] and s['GC_fraction']>=.95 for s in stats))
        all_stats[key]=stats;summaries[key]=summary;inputs[key]=rows
        (W/f'retained_{key}_spacer_ids.txt').write_text(''.join(s['id']+'\n' for s in stats if not s['exclude']))
        (W/f'excluded_{key}_spacer_ids.txt').write_text(''.join(s['id']+'\n' for s in stats if s['exclude']))
    # Link original spacer IDs and historical NR IDs without re-running deduplication.
    qmap_source=W/'source_query_id_to_original_NR.tsv'
    if not qmap_source.exists():
        qmap_source.write_bytes((B/'spacers_vs_mgx_C2/query_id_to_original_NR.tsv').read_bytes())
    qmap=list(csv.DictReader(qmap_source.open(),delimiter='\t'))
    nr_to_query={r['original_nr_spacer_id']:r['query_id'] for r in qmap}
    good_raw={s['id'] for s in all_stats['raw'] if not s['exclude']}
    good_nr={s['id'] for s in all_stats['nr'] if not s['exclude']}
    member_path=B/'merged_spacers_dedup/cluster_members.tsv'
    with member_path.open() as f:
        reader=csv.DictReader(f,delimiter='\t');fields=reader.fieldnames;members=list(reader)
    retained_members=[r for r in members if nr_to_query[r['nr_spacer_id']] in good_nr]
    assert {r['original_spacer_id'] for r in retained_members}==good_raw
    assert all(r['original_spacer_id'] in good_raw for r in retained_members)
    filtered_dedup=B/'merged_spacers_filtered_dedup';filtered_dedup.mkdir(exist_ok=True)
    with (filtered_dedup/'cluster_members.tsv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(retained_members)
    save_json(W/'spacer_metrics.json',all_stats)
    save_json(W/'filter_summary.json',dict(reference=REFERENCE,notebook=NOTEBOOK,
        rules={'N':'any N','entropy_bits':'<=1','single_base_fraction':'>=0.95',
               'repeated_6mer_types':'>=4 distinct 6-mers occurring >1 time; overlapping windows'},
        combination='exclude if ANY rule is met',length_filter='not_applied',
        notebook_GC_rule='recorded as auxiliary only; adds zero exclusions in both inputs',
        inputs_unchanged=True,records_preserve_headers_ids_order_wrapping=True,
        summaries=summaries,retained_source_members=len(retained_members),
        all_original_to_NR_members_consistent=True))
    print(json.dumps(summaries,ensure_ascii=False,indent=2))

if __name__=='__main__':main()
