#!/usr/bin/env python3
"""Apply the study's reviewed MCP definition, plus user-confirmed exceptions.

New capsid-looking labels and all new PDB functions require explicit review.
Absent MCP annotation is a failed inclusion criterion, not proof of non-viral DNA.
"""
import csv
import hashlib
import json
import re
from collections import Counter,defaultdict
from pathlib import Path

W=Path(__file__).resolve().parent.parent
B=W.parents[1]
OLD=W/'provenance/reused_annotation_snapshot/final'
R=W/'mcp_review'
KEY=['database','target_id','annotation','description','category']
ANCHORS={'major_capsid','major_capsid_domain','inner_capsid_core_shell_precursor'}
CANDIDATE=re.compile(r'capsid|\bcoat\b|\bMCP\b|major.*head|head.*major|nucleocap|\b(?:gp23|gp36|gpT|VP1|VP2)\b',re.I)


def rows(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))


def write(path,header,values):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=header,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(values)


def main():
    R.mkdir(exist_ok=True)
    proteins=rows(W/'published_all_protein_annotations.tsv')
    assert len(proteins)==11506
    baseline=rows(OLD/'capsid_filter_review/function_label_decisions.tsv')
    known={tuple(r[k] for k in KEY):r for r in baseline}
    known_by_target=defaultdict(list)
    for r in baseline:known_by_target[(r['database'],r['target_id'])].append(r)
    old_protein={r['query_id']:r for r in rows(OLD/'capsid_filter_review/protein_decisions.tsv')}
    mapping={r['query_id']:r for r in json.loads((W/'published_annotation_mapping.json').read_text())}
    manual=json.loads((R/'manual_function_decisions.json').read_text())
    protein_manual=json.loads((R/'manual_protein_decisions.json').read_text())
    grouped=defaultdict(list)
    for r in proteins:grouped[tuple(r[k] for k in KEY)].append(r)
    decisions={};labels=[];pending=[]
    for key,group in grouped.items():
        row=group[0]
        label_id='LIT_'+hashlib.sha256(json.dumps(key).encode()).hexdigest()[:12]
        identifier=row['database']+':'+row['target_id']
        d=None;basis=''
        if identifier in manual:
            d=manual[identifier];basis='explicit_literature_run_function_review'
        elif key in known:
            d=known[key];basis='exact_existing_reviewed_function_label'
        elif (row['database'],row['target_id']) in known_by_target:
            alternatives=known_by_target[(row['database'],row['target_id'])]
            signatures={(x['decision'],x['role'],x['fold_group']) for x in alternatives}
            if len(signatures)==1:
                d=alternatives[0];basis='same_database_target_existing_review'
        if d is None and not row['database']:
            d={'decision':'exclude','role':'no_MCP_evidence','fold_group':'unresolved',
               'rationale':'Completed hierarchical annotation is unknown; no known MCP evidence.'}
            basis='completed_unknown_annotation'
        if d is None:
            flagged=row['database']=='PDB70' or bool(CANDIDATE.search(row['annotation']))
            if flagged:
                pending.append({'label_id':label_id,'count':len(group),**{k:row[k] for k in KEY},
                                'example_query_id':row['query_id'],'evalue':row['evalue'],'probability':row['probability']})
                continue
            d={'decision':'exclude','role':'no_explicit_MCP_evidence','fold_group':'unresolved',
               'rationale':'The completed selected function does not identify a specific major capsid role/family. This is absence of an inclusion anchor, not a biological claim that the contig is non-viral.'}
            basis='non_MCP_function_does_not_satisfy_anchor_definition'
        assert d['decision'] in {'include','exclude','uncertain','conditional'}
        decisions[key]={k:d.get(k,'') for k in ['decision','role','fold_group','rationale','sources']}
        decisions[key].update({'label_id':label_id,'review_basis':basis})
        labels.append({'label_id':label_id,'count':len(group),**{k:row[k] for k in KEY},**decisions[key]})
    write(R/'pending_function_review.tsv',['label_id','count',*KEY,'example_query_id','evalue','probability'],pending)
    if pending:
        (R/'summary.json').unlink(missing_ok=True)
        print(json.dumps({'pending_new_function_labels':len(pending),'file':str(R/'pending_function_review.tsv')}))
        return
    audit=[];anchors=[];unresolved=[]
    for row in proteins:
        key=tuple(row[k] for k in KEY);d=dict(decisions[key]);link=mapping[row['query_id']]
        if link['mode']=='exact_existing_protein':
            old=old_protein[link['source_query_id']]
            d.update({k:old[k] for k in ['decision','role','fold_group','rationale','sources']})
            d['review_basis']='exact_amino_acid_sequence_existing_protein_review'
        if link['source_query_id'] in protein_manual:
            d.update(protein_manual[link['source_query_id']]);d['review_basis']='explicit_source_protein_alignment_review'
        if d['decision']=='conditional':
            unresolved.append({'query_id':row['query_id'],'source_query_id':link['source_query_id'],**{k:row[k] for k in KEY}})
            continue
        detail={'query_id':row['query_id'],'contig_id':row['query_id'].rsplit('_',1)[0],
                **{k:row[k] for k in KEY},
                **{k:row[k] for k in ['length','evalue','bitscore','probability','query_coverage','target_coverage']},
                **{f'confirmation_{k}':(row[k] if d['decision']=='include' and d['role'] in ANCHORS else '')
                   for k in ['database','target_id','probability','evalue']},
                **d,'source_query_id':link['source_query_id']}
        if isinstance(detail['sources'],list):detail['sources']=' | '.join(detail['sources'])
        audit.append(detail)
        if d['decision']=='include' and d['role'] in ANCHORS:anchors.append(detail)
    if unresolved:
        (R/'summary.json').unlink(missing_ok=True)
        write(R/'pending_alignment_review.tsv',list(unresolved[0]),unresolved)
        print(json.dumps({'pending_protein_alignment_reviews':len(unresolved)}));return
    assert len(audit)==11506
    label_header=['label_id','count',*KEY,'decision','role','fold_group','rationale','sources','review_basis']
    for label in labels:
        if isinstance(label['sources'],list):label['sources']=' | '.join(label['sources'])
    write(R/'function_decisions.tsv',label_header,labels)
    write(R/'protein_decisions.tsv',list(audit[0]),audit)
    write(R/'mcp_evidence.tsv',list(audit[0]),anchors)
    by_contig=defaultdict(list)
    for a in anchors:by_contig[a['contig_id']].append(a)
    policy=json.loads((W/'provenance/literature_retention_policy.json').read_text())
    isolated=set(policy['isolated_spindle_exception']['records'])
    spindle=set(policy['literature_spindle_exception']['records'])
    records=json.loads((B/'published_viruses/metadata/sequence_records.json').read_text())
    reports=[];retained=set()
    for r in records:
        rid=r['record_id'];mcp=by_contig.get(rid,[])
        basis=[]
        if mcp:basis.append('reviewed_MCP_annotation')
        if rid in isolated:basis.append('experimentally_isolated_spindle_exception')
        if rid in spindle:basis.append('primary_literature_supported_putative_spindle_exception')
        if basis:retained.add(rid)
        reports.append({'record_id':rid,'original_id':r['original_id'],'study':r['study'],'doi':r['doi'],
                        'length_bp':r['length_bp'],'retained':str(bool(basis)).lower(),
                        'retention_basis':';'.join(basis),'automated_MCP_detected':str(bool(mcp)).lower(),
                        'MCP_count':len(mcp),'MCP_query_ids':';'.join(x['query_id'] for x in mcp),
                        'MCP_fold_groups':';'.join(sorted({x['fold_group'] for x in mcp})),
                        'nonretained_reason':'' if basis else 'no_reviewed_MCP_anchor_and_no_user_confirmed_spindle_exception'})
    assert isolated|spindle<=retained and len(isolated)==3 and len(spindle)==13
    write(B/'published_viruses/published_viruses_mcp_filter.tsv',list(reports[0]),reports)
    write(B/'published_viruses/mcp_filter_exclusions.tsv',list(reports[0]),[r for r in reports if r['record_id'] not in retained])
    write(R/'contig_filter.tsv',list(reports[0]),reports)
    # Preserve the original 337-record literature census; write a separate filtered input.
    with (B/'published_viruses/published_viruses_mcp_retained.fasta').open('wb') as out:
        chosen=False
        for line in (B/'published_viruses/published_viruses.fasta').open('rb'):
            if line.startswith(b'>'):chosen=line[1:].split()[0].decode() in retained
            if chosen:out.write(line)
    summary={'all_literature_records':337,'reviewed_proteins':11506,'retained':len(retained),
             'not_retained':337-len(retained),'MCP_positive_contigs':len(by_contig),
             'MCP_anchor_proteins':len(anchors),'isolated_spindle_records':len(isolated),
             'literature_putative_spindle_records':len(spindle),
             'isolated_without_automated_MCP':len(isolated-set(by_contig)),
             'putative_spindle_without_automated_MCP':len(spindle-set(by_contig)),
             'retained_by_study':dict(Counter(r['study'] for r in records if r['record_id'] in retained)),
             'all_function_and_protein_reviews_resolved':True,
             'interpretation':'MCP-supported inclusion plus explicit user-confirmed spindle exceptions. Nonretained means no qualifying annotation anchor under this procedure, not proof of non-viral origin.'}
    (R/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps(summary,ensure_ascii=False,indent=2))


if __name__=='__main__':main()
