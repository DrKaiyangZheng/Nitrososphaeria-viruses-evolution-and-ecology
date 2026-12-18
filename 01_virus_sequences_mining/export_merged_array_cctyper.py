#!/usr/bin/env python3
"""Export every original CCF array, with Cas proximity and direct repeat typing."""
import ast,csv,json,re,hashlib
from pathlib import Path
from collections import defaultdict,Counter
B=Path(__file__).resolve().parents[1];W=B/'merged_spacers_array_cctyper_work'
def read(path):
 if not path.exists():return []
 with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for chunk in iter(lambda:f.read(1048576),b''):h.update(chunk)
 return h.hexdigest()
def distance(a,b,c,d):return max(0,c-b,a-d)
def labels(pred):
 if not pred or pred in ['Unknown','NA','Unclassified','False']:return 'Unclassified','Unclassified'
 m=re.match(r'^(VI|IV|V|III|II|I)(?:-|$)',pred)
 return ('CAS-'+m[1], 'CAS-'+pred) if m else (pred.split('(')[0],pred)
def export():
 arrays=json.loads((W/'arrays.json').read_text());raw=W/'raw'
 assert (W/'repeat_predictions.tsv').is_file()
 repeat={}
 for l in (W/'repeat_predictions.tsv').read_text().splitlines():
  t=l.split('\t')
  if len(t)==3 and re.fullmatch('[ACGT]+',t[0]):repeat[t[0]]=(t[1],float(t[2]))
 assert set(repeat)>={a['dr_consensus'] for a in arrays}  # historical predictions may include filtered-out arrays
 ops=defaultdict(list)
 for name,status in [('cas_operons.tab','certain'),('cas_operons_putative.tab','putative')]:
  for r in read(raw/name):
   if r['Prediction']=='False':continue
   r['status']=status;ops[r['Contig']].append(r)
 native=defaultdict(list)
 for r in read(raw/'crisprs_all.tab'):native[r['Contig']].append(r)
 links={}
 for file in ['CRISPR_Cas.tab','CRISPR_Cas_putative.tab']:
  for r in read(raw/file):
   for c in ast.literal_eval(r['CRISPRs']):links[(r['Operon'],c)]=r['Prediction']
 fields=['Genome_ID','Type','Subtype','Start_site','End_site','Cas_protein',
  'Array_ID','Array_Start','Array_End','Source_route','Source_genome_ID','Contig_ID',
  'DR_consensus','Merged_spacer_count','Typing_basis','Typing_status','Repeat_predicted_subtype',
  'Repeat_probability','Repeat_passes_0.75','Operon_ID','Operon_status','Array_operon_distance_bp',
  'Cas_prediction','Best_score','Complete_Interference','Complete_Adaptation',
  'Cas_repeat_agreement','Nearby_certain_operon_count','CCTyper_matching_array_IDs','Native_locus_prediction']
 rows=[]
 for a in arrays:
  lo,hi=int(a['start']),int(a['end']);cid=a['safe_id']
  rp,prob=repeat[a['dr_consensus']]
  matches=[r for r in native[cid] if int(r['Start'])<=hi and int(r['End'])>=lo]
  certain=[];putative=[]
  for op in ops[cid]:
   d=distance(lo,hi,int(op['Start']),int(op['End']))
   if d<=10000:(certain if op['status']=='certain' else putative).append((d,op))
  candidates=sorted(certain or putative,key=lambda x:(x[0],x[1]['Operon'])) or [(None,None)]
  for d,op in candidates:
   confident=op is not None and op['status']=='certain'
   cp=op['Prediction'] if op else ''
   if confident:
    pred=cp;basis='cas_operon_within_10kb';status='cas_supported'
   elif prob>=.75:
    pred=rp;basis='repeat_classifier';status='repeat_only'
   else:
    pred='Unclassified';basis='insufficient_evidence';status='unclassified'
   typ,sub=labels(pred)
   if confident and typ not in ['CAS-I','CAS-II','CAS-III','CAS-IV','CAS-V','CAS-VI']:
    status='hybrid_cas_prediction' if cp.startswith('Hybrid') else 'ambiguous_cas_prediction'
   gid=a['genome_id']+'|'+a['contig_id'] if a['route']=='A4' else a['contig_id']
   genes=ast.literal_eval(op['Genes']) if op else []
   genes=list(dict.fromkeys(genes))
   nativelabels=sorted({links[(op['Operon'],r['CRISPR'])] for r in matches if op and (op['Operon'],r['CRISPR']) in links})
   rows.append(dict(zip(fields,[gid,typ,sub,op['Start'] if op else '',op['End'] if op else '',
    '/'.join(genes),a['array_id'],lo,hi,a['route'],a['genome_id'] if a['route']=='A4' else '',
    a['contig_id'],a['dr_consensus'],a['merged_spacer_count'],basis,status,rp,prob,prob>=.75,
    op['Operon'] if op else '',op['status'] if op else '',d if op else '',cp,
    op['Best_score'] if op else '',op['Complete_Interference'] if op else '',op['Complete_Adaptation'] if op else '',
    ('agree' if cp==rp else 'disagree') if op and prob>=.75 else 'not_evaluated',len(certain),
    ';'.join(r['CRISPR'] for r in matches),';'.join(nativelabels)])))
 assert {r['Array_ID'] for r in rows}=={a['array_id'] for a in arrays}
 # Intermediate dataset; final CSV can be recreated identically from this export.
 out=W/'result_intermediate.csv'
 with out.open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields,lineterminator='\n');w.writeheader();w.writerows(rows)
 arrays_by_status=defaultdict(set)
 for r in rows:arrays_by_status[r['Typing_status']].add(r['Array_ID'])
 summary=dict(arrays=len(arrays),rows=len(rows),arrays_by_status={k:len(v) for k,v in arrays_by_status.items()},
  row_subtypes=dict(Counter(r['Subtype'] for r in rows)),nearby_certain_operons=len({r['Operon_ID'] for r in rows if r['Operon_status']=='certain'}),
  source_contigs=len({a['safe_id'] for a in arrays}),intermediate_sha256=sha(out),source_fasta_sha256=sha(B/'merged_spacers_filtered.fasta'))
 (W/'summary.json').write_text(json.dumps(summary,indent=2))
 print(json.dumps(summary,indent=2))
if __name__=='__main__':export()
