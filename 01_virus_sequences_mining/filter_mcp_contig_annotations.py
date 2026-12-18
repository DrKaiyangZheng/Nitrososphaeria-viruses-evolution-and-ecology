#!/usr/bin/env python3
"""Keep every protein annotation on candidate contigs with reviewed MCP evidence."""
import collections
import csv
import datetime
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parent.parent
FINAL=ROOT/'final'
REPORT=FINAL/'mcp_genome_filter'
# The reviewed pp220 entry is the precursor of the established major inner-capsid
# protein p150, so it is included alongside conventional MCP families.
ANCHOR_ROLES={'major_capsid','major_capsid_domain','inner_capsid_core_shell_precursor'}


def read_tsv(path):
    with path.open() as f:
        reader=csv.DictReader(f,delimiter='\t')
        return reader.fieldnames,list(reader)


def write_tsv(path,fields,rows):
    with path.open('w') as f:
        writer=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n')
        writer.writeheader();writer.writerows(rows)


def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()


def contig_id(query):
    contig,ordinal=query.rsplit('_',1)
    assert ordinal.isdigit(),query
    return contig


def main():
    REPORT.mkdir(exist_ok=True)
    source=FINAL/'protein_annotations.tsv'
    output=FINAL/'protein_annotations_filtered.tsv'
    evidence_path=FINAL/'capsid_filter_review/included_protein_evidence.tsv'
    fasta=ROOT.parent/'01_candidate_viruses.fasta'
    original_hash=digest(source)
    previous=json.loads((FINAL/'capsid_filter_review/summary.json').read_text())
    assert original_hash==previous['source_sha256']
    fields,rows=read_tsv(source)
    evidence_fields,evidence=read_tsv(evidence_path)
    anchors=[r for r in evidence if r['role'] in ANCHOR_ROLES]
    assert all(r['decision']=='include' for r in anchors)
    source_by_id={r['query_id']:r for r in rows}
    assert len(source_by_id)==len(rows)==189634
    with fasta.open() as f:
        fasta_ids=[line[1:].split()[0] for line in f if line.startswith('>')]
    assert len(fasta_ids)==len(set(fasta_ids))
    protein_contigs={contig_id(r['query_id']) for r in rows}
    assert protein_contigs==set(fasta_ids),'Protein to candidate-contig mapping mismatch'
    by_contig=collections.defaultdict(list)
    for a in anchors:
        assert a['query_id'] in source_by_id
        assert a['contig_id']==contig_id(a['query_id'])
        original=source_by_id[a['query_id']]
        assert original['annotation_status']=='annotated'
        assert all(original[k]==a[k] for k in ['database','target_id','annotation'])
        by_contig[a['contig_id']].append(a)
    chosen=set(by_contig)
    selected=[r for r in rows if contig_id(r['query_id']) in chosen]
    assert chosen<=set(fasta_ids)
    protein_counts=collections.Counter(contig_id(r['query_id']) for r in selected)
    known_counts=collections.Counter(contig_id(r['query_id']) for r in selected if r['annotation_status']=='annotated')
    contig_order=[q for q in fasta_ids if q in chosen]
    write_tsv(output,fields,selected)
    write_tsv(REPORT/'mcp_evidence.tsv',evidence_fields,anchors)
    contig_summary=[{
        'contig_id':q,'mcp_evidence_proteins':len(by_contig[q]),
        'total_proteins':protein_counts[q],'annotated_proteins':known_counts[q],
        'unknown_proteins':protein_counts[q]-known_counts[q],
        'mcp_query_ids':';'.join(a['query_id'] for a in by_contig[q]),
        'mcp_reference_fold_groups':';'.join(sorted({a['fold_group'] for a in by_contig[q]}))
    } for q in contig_order]
    write_tsv(REPORT/'selected_contigs.tsv',list(contig_summary[0]),contig_summary)
    (REPORT/'selected_contig_ids.txt').write_text('\n'.join(contig_order)+'\n')
    saved_fields,saved=read_tsv(output)
    assert saved_fields==fields and saved==selected
    assert len({r['query_id'] for r in saved})==len(saved)
    assert set(contig_id(r['query_id']) for r in saved)==chosen
    original_counts=collections.Counter(contig_id(r['query_id']) for r in rows)
    assert all(protein_counts[q]==original_counts[q] for q in chosen),'Missing proteins from selected genome'
    assert digest(source)==original_hash
    status=collections.Counter(r['annotation_status'] for r in selected)
    summary={
        'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'selection_unit':'candidate contig/genome entry, as defined by 01_candidate_viruses.fasta',
        'selection_rule':'At least one reviewed major capsid protein, specific MCP-domain homolog, or established major inner-capsid precursor (pp220/p150); then retain ALL protein rows on that candidate contig, including unknowns.',
        'anchor_roles':sorted(ANCHOR_ROLES),
        'input_proteins':len(rows),'input_candidate_contigs':len(fasta_ids),
        'mcp_evidence_proteins':len(anchors),'selected_candidate_contigs':len(chosen),
        'output_protein_rows':len(selected),'annotation_status_counts':dict(status),
        'source_sha256':original_hash,'output_sha256':digest(output),
        'evidence_sha256':digest(evidence_path),
        'all_verified':True,'all_selected_contig_proteins_retained':True,
        'candidate_contig_mapping_verified_against_fasta':True,
        'original_columns_values_order_preserved':True,'original_source_unchanged':True,
        'limits':'MCP evidence is homology-based annotation including specific MCP-domain evidence, not experimental proof or proof of a complete genome. Minor capsid, decoration/cement-only and unspecified capsid roles are not sufficient anchors. Those proteins are retained when their contig has a separate MCP anchor.'
    }
    (REPORT/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
    files=[source,output,evidence_path,fasta,REPORT/'mcp_evidence.tsv',REPORT/'selected_contigs.tsv',REPORT/'selected_contig_ids.txt',REPORT/'summary.json',Path(__file__)]
    with (REPORT/'checksums.sha256').open('w') as f:
        for path in files:f.write(f'{digest(path)}  {path}\n')
    print(json.dumps(summary,ensure_ascii=False,indent=2))


if __name__=='__main__':main()
