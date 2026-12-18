#!/usr/bin/env python3
"""Trace existing C2 hits to original spacers for the filtered virus table.

Preparation writes a JSON matrix; build_table.mjs authors the requested CSV.
Validation rereads the CSV and independently reconstructs its rows from source
tables, checking the aligned nucleotide intervals against the final FASTA.
No searches, threshold changes, or DR-based accession assignments are made.
"""
from pathlib import Path
import argparse
import collections
import csv
import hashlib
import json
import math
from datetime import datetime
from decimal import Decimal
from fractions import Fraction
from zoneinfo import ZoneInfo

B = Path(__file__).resolve().parents[1]
W = B / '02_filtered_viruses_spacer_match_work'
OUTPUT = B / '02_filtered_viruses_spacer_match.csv'
TEMPLATE = B.parent / '00_original_submission_documents/Supp_Dataset_3_(Spacer_match)_260602.csv'
META = B / '02_filtered_viruses_metadata.csv'
QUERY = B / 'merged_spacers_nr.fasta'
VIRUSES = B / '02_filtered_viruses.fasta'
QMAP = B / 'spacers_vs_mgx_C2/query_id_to_original_NR.tsv'
MEMBERS = B / 'merged_spacers_dedup/cluster_members.tsv'
HIT_FILES = [B / 'spacers_vs_extreme_external_mgx_megahit_merged_contigs.tsv',
             B / 'spacers_vs_public_viromes.tsv']
FIELDS = ['UViG', 'Spacer_ID', 'Genome_Accession', 'Perc_Identity',
          'Perc_spacer_cov', 'Protospacer_start', 'Protospacer_end',
          'Spacer_start', 'Spacer_end', 'Mismatch',
          'Genome_Accession_GTDB_lineage', 'DR_matched_Accession']
COMP = str.maketrans('ACGTRYMKSWBDHVN', 'TGCAYRKMSWVHDBN')


def rc(seq):
    return seq.translate(COMP)[::-1]


def read_table(path, delimiter='\t'):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def read_fasta(path):
    records = {}
    name, parts = None, []
    with path.open() as handle:
        for line in handle:
            if line.startswith('>'):
                if name is not None:
                    assert name not in records, name
                    records[name] = ''.join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        assert name not in records, name
        records[name] = ''.join(parts).upper()
    return records


def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def save(name, value):
    W.mkdir(exist_ok=True)
    path = W / name
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + '\n')


def load_inputs():
    with TEMPLATE.open(encoding='utf-8-sig', newline='') as handle:
        assert [x for x in next(csv.reader(handle)) if x] == FIELDS
    metadata = read_table(META, ',')
    meta = {r['Contigs id']: r for r in metadata}
    assert len(meta) == len(metadata) == 2144
    queries, viruses = read_fasta(QUERY), read_fasta(VIRUSES)
    assert set(viruses) == set(meta)
    assert all(len(viruses[k]) == int(r['Length']) for k, r in meta.items())
    mapping = {r['query_id']: r for r in read_table(QMAP)}
    assert set(mapping) == set(queries)
    for qid, seq in queries.items():
        assert len(seq) == int(mapping[qid]['length'])
        assert hashlib.sha256(seq.encode()).hexdigest() == mapping[qid]['sequence_sha256']
        assert 'N' not in seq
    members = collections.defaultdict(list)
    for member in read_table(MEMBERS):
        members[member['nr_spacer_id']].append(member)
    hits = collections.defaultdict(list)
    for hit_file in HIT_FILES:
        for line_number, hit in enumerate(read_table(hit_file), 2):
            sid = hit['sseqid']
            if sid not in meta:
                continue
            length, qlen = int(hit['length']), int(hit['qlen'])
            qstart, qend = int(hit['qstart']), int(hit['qend'])
            assert 1 <= qstart <= qend <= qlen
            assert int(hit['nident']) * 100 >= 95 * length
            assert (qend - qstart + 1) * 100 >= 95 * qlen
            assert int(hit['mismatch']) <= 1 and float(hit['evalue']) <= 1e-5
            assert qlen == len(queries[hit['qseqid']])
            assert int(hit['slen']) == len(viruses[sid])
            nr = mapping[hit['qseqid']]['original_nr_spacer_id']
            assert nr in members
            hits[sid].append((hit, members[nr], hit_file, line_number))
    return metadata, meta, queries, viruses, mapping, hits


def expanded_rows(data):
    metadata, meta, queries, viruses, mapping, hits = data
    for metadata_row in metadata:
        sid = metadata_row['Contigs id']
        allowed = set(metadata_row['Host Lineage'].split(','))
        for hit, source_members, hit_file, line_number in hits[sid]:
            qid = hit['qseqid']
            query = queries[qid]
            for member in source_members:
                # Keep source ID-taxonomy pairings, rather than expanding two
                # independent comma-separated aggregates into a Cartesian product.
                assert member['taxonomy'] and member['genome_contig_id']
                if member['taxonomy'] not in allowed:
                    continue
                sequence = member['sequence'].upper()
                orientation = member['orientation_to_representative']
                assert orientation in ('+', '-')
                assert sequence == (query if orientation == '+' else rc(query))
                assert 'N' not in sequence
                qstart, qend = int(hit['qstart']), int(hit['qend'])
                sstart, send = int(hit['sstart']), int(hit['send'])
                if orientation == '-':
                    qstart, qend = len(query) - qend + 1, len(query) - qstart + 1
                    sstart, send = send, sstart
                row = [sid, member['original_spacer_id'], member['genome_contig_id'],
                       int(hit['nident']) / int(hit['length']),
                       (int(hit['qend']) - int(hit['qstart']) + 1) / len(query),
                       sstart, send, qstart, qend, int(hit['mismatch']),
                       member['taxonomy'], '-']
                provenance = dict(query_id=qid, original_nr_spacer_id=member['nr_spacer_id'],
                                  source_member_id=member['safe_id'],
                                  source_route=member['source_route'],
                                  source_contig_id=member['source_contig_id'],
                                  source_array_id=member['source_array_id'],
                                  source_start=int(member['source_start']),
                                  source_end=int(member['source_end']),
                                  taxonomy_version=member['taxonomy_version'],
                                  taxonomy_source=member['taxonomy_source'],
                                  orientation_to_query=orientation,
                                  blast_file=str(hit_file), blast_line=line_number,
                                  blast_alignment_length=int(hit['length']),
                                  blast_nident=int(hit['nident']), blast_gaps=int(hit['gaps']),
                                  blast_evalue=hit['evalue'], blast_bitscore=hit['bitscore'])
                yield row, provenance, member, hit


def quality_key(item):
    """Exact-ratio lexicographic ranking; lower tuple means a better HSP."""
    _, _, _, hit = item
    return (-Fraction(int(hit['nident']), int(hit['length'])),
            -Fraction(int(hit['qend']) - int(hit['qstart']) + 1, int(hit['qlen'])),
            int(hit['mismatch']), Decimal(hit['evalue']), -Decimal(hit['bitscore']))


def best_pair_key(item):
    row, provenance, _, _ = item
    ss, se, qs, qe = row[5:9]
    # Equal-quality biological sites remain equally supported. Coordinates
    # choose one reproducible representative without claiming site uniqueness.
    return (*quality_key(item), min(ss, se), max(ss, se), ss > se, qs, qe,
            provenance['blast_file'], provenance['blast_line'], provenance['source_member_id'])


def select_best_pairs(expanded):
    groups = collections.defaultdict(list)
    for original_row, item in enumerate(expanded, 2):
        groups[tuple(item[0][:2])].append((original_row, item))
    selected, audit = [], []
    for (uvig, spacer), candidates in groups.items():
        # A spacer ID must resolve to one source; deduplication cannot merge
        # unrelated source-genome/taxonomy associations under the same ID.
        assert len({(item[0][2], item[0][10]) for _, item in candidates}) == 1
        ranked = sorted(candidates, key=lambda candidate: best_pair_key(candidate[1]))
        original_row, winner = ranked[0]
        selected.append(winner)
        if len(ranked) > 1:
            audit.append(dict(UViG=uvig, Spacer_ID=spacer, candidate_hsp_rows=len(ranked),
                              original_retained_csv_row=original_row,
                              original_discarded_csv_rows=[n for n, _ in ranked[1:]],
                              best_quality_tie_count=sum(quality_key(item) == quality_key(winner)
                                                         for _, item in ranked),
                              candidates=[dict(original_csv_row=n, retained=i == 0,
                                               identity=str(-quality_key(item)[0]),
                                               query_coverage=str(-quality_key(item)[1]),
                                               mismatch=item[0][9],
                                               evalue=item[3]['evalue'], bitscore=item[3]['bitscore'],
                                               protospacer_start=item[0][5], protospacer_end=item[0][6],
                                               blast_file=item[1]['blast_file'],
                                               blast_line=item[1]['blast_line'])
                                          for i, (n, item) in enumerate(ranked)]))
    return selected, audit


def prepare():
    data = load_inputs()
    metadata, meta, queries, viruses, mapping, hits = data
    expanded = list(expanded_rows(data))
    selected, selection_audit = select_best_pairs(expanded)
    rows, provenance = [], []
    for row, source, _, _ in selected:
        rows.append(row)
        provenance.append(dict(csv_row=len(rows) + 1, **source))
    assert len(rows) == len({tuple(row) for row in rows}), 'Unexpected duplicate output row'
    assert len(rows) == len({tuple(row[:2]) for row in rows}), 'Repeated UViG-Spacer_ID pair'
    covered = {row[0] for row in rows}
    absent = [r for r in metadata if r['Contigs id'] not in covered]
    # These are integration-based associations; lack of searched-hit records
    # must never be represented by an invented spacer or a zero-valued match.
    entries = {r['id']: r for r in json.loads((B / '01_candidate_viruses_work/entries.json').read_text())}
    assert len(absent) == 5 and all(entries[r['Contigs id']]['group'] == 'provirus' for r in absent)
    for sid in covered:
        assert {row[10] for row in rows if row[0] == sid} == set(meta[sid]['Host Lineage'].split(','))
    summary = dict(metadata_contigs=len(meta), contigs_with_spacer_matches=len(covered),
                   metadata_contigs_without_existing_spacer_hits=len(absent),
                   candidate_original_blast_hsps=sum(len(v) for v in hits.values()),
                   candidate_expanded_rows=len(expanded),
                   selected_original_blast_hsps=len({(p['blast_file'], p['blast_line']) for p in provenance}),
                   repeated_uvig_spacer_pairs_before_selection=len(selection_audit),
                   discarded_hsp_rows=len(expanded) - len(rows),
                   pairs_tied_for_best_quality=sum(a['best_quality_tie_count'] > 1 for a in selection_audit),
                   selection_priority=['identity descending (exact nident/alignment length)',
                                       'spacer HSP coverage descending (exact query span/query length)',
                                       'mismatch ascending', 'E-value ascending', 'bit score descending'],
                   equal_quality_tie_break='leftmost interval, right endpoint, plus before minus, spacer coordinates, source file/line/member ID',
                   output_rows=len(rows), distinct_consensus_spacers=len({p['query_id'] for p in provenance}),
                   distinct_original_spacers=len({r[1] for r in rows}),
                   distinct_source_genomes_or_contigs=len({r[2] for r in rows}),
                   reverse_complement_expanded_rows=sum(p['orientation_to_query'] == '-' for p in provenance),
                   rows_by_source_route=dict(collections.Counter(p['source_route'] for p in provenance)),
                   gapped_blast_hsps=sum(int(h['gaps']) > 0 for hs in hits.values() for h, *_ in hs),
                   output=str(OUTPUT), fields=FIELDS,
                   dr_matched_accession='-: no DR-based accession assignment made in this table')
    save('table_matrix.json', [FIELDS] + rows)
    save('summary.json', summary)
    save('contigs_without_spacer_matches.json', [dict(contig_id=r['Contigs id'],
         host_lineage=r['Host Lineage'], host_evidence_type='integrated_host_MAG',
         reason='No corresponding subject in the two existing final C2 BLAST tables; not a negative search result') for r in absent])
    with (W / 'row_provenance.jsonl').open('w') as handle:
        for p in provenance:
            handle.write(json.dumps(p, ensure_ascii=False) + '\n')
    with (W / 'pair_selection_audit.jsonl').open('w') as handle:
        for item in selection_audit:
            handle.write(json.dumps(item, ensure_ascii=False) + '\n')
    paths = [META, TEMPLATE, QUERY, VIRUSES, QMAP, MEMBERS, *HIT_FILES,
             B / '01_candidate_viruses_work/entries.json']
    save('input_manifest.json', [dict(path=str(p), bytes=p.stat().st_size, sha256=sha(p)) for p in paths])
    print(json.dumps(summary, ensure_ascii=False, indent=2))


def sequence_alignment_exists(query, subject, nident, mismatch, gaps, aln_length):
    """Verify nucleotide counts without rerunning the search or choosing new hits."""
    def counts(a, b):
        return sum(x == y for x, y in zip(a, b)), sum(x != y for x, y in zip(a, b))
    if gaps == 0:
        return len(query) == len(subject) == aln_length and counts(query, subject) == (nident, mismatch)
    # The selected source HSPs contain exactly two single-base indels. Try each
    # possible gap location and require exactly the BLAST-reported base counts.
    assert gaps == 1, 'Extend independent verifier before accepting another gap count'
    longer, shorter = (query, subject) if len(query) > len(subject) else (subject, query)
    if len(longer) != len(shorter) + 1 or len(longer) != aln_length:
        return False
    return any(counts(longer[:i] + longer[i + 1:], shorter) == (nident, mismatch)
               for i in range(len(longer)))


def validate():
    data = load_inputs()
    metadata, meta, queries, viruses, mapping, hits = data
    with OUTPUT.open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle)
        assert reader.fieldnames == FIELDS
        actual = list(reader)
    expanded = list(expanded_rows(data))
    expected, selection_audit = select_best_pairs(expanded)
    assert len(actual) == len(expected) == 2824
    assert len({tuple(r.items()) for r in actual}) == len(actual)
    assert len({(r['UViG'], r['Spacer_ID']) for r in actual}) == len(actual)
    assert {(r['UViG'], r['Spacer_ID']) for r in actual} == {tuple(item[0][:2]) for item in expanded}
    assert len(selection_audit) == 735 and len(expanded) - len(actual) == 1292
    for row_number, (row, (want, source, member, hit)) in enumerate(zip(actual, expected), 2):
        assert None not in row, (row_number, 'Extra CSV fields')
        for field, value in zip(FIELDS, want):
            if field in ('Perc_Identity', 'Perc_spacer_cov'):
                assert math.isclose(float(row[field]), value, rel_tol=0, abs_tol=1e-12), (row_number, field)
            else:
                assert row[field] == str(value), (row_number, field, row[field], value)
        assert row['Genome_Accession_GTDB_lineage'] in meta[row['UViG']]['Host Lineage'].split(',')
        qs, qe = int(row['Spacer_start']), int(row['Spacer_end'])
        ss, se = int(row['Protospacer_start']), int(row['Protospacer_end'])
        qseq = member['sequence'].upper()[qs - 1:qe]
        viral = viruses[row['UViG']]
        assert 1 <= min(ss, se) <= max(ss, se) <= len(viral)
        sseq = viral[min(ss, se) - 1:max(ss, se)]
        if ss > se:
            sseq = rc(sseq)
        assert sequence_alignment_exists(qseq, sseq, int(hit['nident']), int(hit['mismatch']),
                                         int(hit['gaps']), int(hit['length'])), row_number
    for item in json.loads((W / 'input_manifest.json').read_text()):
        p = Path(item['path'])
        assert p.stat().st_size == item['bytes'] and sha(p) == item['sha256'], p
    summary = json.loads((W / 'summary.json').read_text())
    covered = {r['UViG'] for r in actual}
    assert len(covered) == summary['contigs_with_spacer_matches'] == 2139
    for sid in covered:
        assert {r['Genome_Accession_GTDB_lineage'] for r in actual if r['UViG'] == sid} == set(meta[sid]['Host Lineage'].split(','))
    assert all(r['DR_matched_Accession'] == '-' for r in actual)
    result = dict(passed=True, verified_at=datetime.now(ZoneInfo('Asia/Shanghai')).isoformat(),
                  rows=len(actual), covered_contigs=len(covered),
                  checks=['12 named template columns and no trailing empty columns',
                          'Exactly one best HSP per UViG-Spacer_ID; every original pair retained',
                          'Ranking uses exact identity/coverage, mismatch, E-value and bit score',
                          'Equal-quality sites deterministically represented by leftmost coordinates',
                          'Every row rebuilt from final C2 BLAST plus original cluster member',
                          'Original source ID and taxonomy pairing; exact metadata lineage coverage',
                          'Identity and query coverage ratios independently recomputed',
                          'All rows satisfy existing C2 identity, coverage, mismatch and E-value limits',
                          'Query sequence hashes agree with the original NR mapping',
                          'Every coordinate interval checked against original spacer and filtered viral DNA',
                          'Reverse-complement source members have transformed query/subject coordinates',
                          'Two original gapped HSPs retained and their counts verified',
                          'No duplicated rows, fabricated spacer hits, or inherited legacy DR assignments',
                          'All input SHA256 and sizes unchanged'],
                  output=dict(path=str(OUTPUT), bytes=OUTPUT.stat().st_size, sha256=sha(OUTPUT)))
    save('validation.json', result)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('prepare', 'validate'))
    args = parser.parse_args()
    prepare() if args.action == 'prepare' else validate()
