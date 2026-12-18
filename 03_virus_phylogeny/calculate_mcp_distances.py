#!/usr/bin/env python3
"""Recalculate MCP copy counts and gaps from project annotations and GenBank CDS.

Requires Biopython. All paths are resolved relative to this file; no download is
needed once references/reference_genomes.gb.gz has been saved.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import itertools
import json
import statistics
from collections import Counter, defaultdict
from pathlib import Path

from Bio import SeqIO
from Bio.Data.PDBData import protein_letters_3to1

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
MSA = ROOT / "03_virus_phylogeny/tree/MSA/SIRV2"
MINING = ROOT / "01_virus_sequences_mining"
FAMILIES = ["Chiyouviridae", "Yandiviridae", "Lipothrixviridae", "Tristromaviridae"]


def read_tsv(path):
    with open(path, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(name, rows):
    assert rows, name
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(OUT / name, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def model_sequence(path):
    """Read one full-length BFVD model, one residue per C-alpha atom."""
    residues = {}
    for line in path.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            key = (line[21], line[22:27])
            residues.setdefault(key, protein_letters_3to1[line[17:20]])
    assert residues, path
    assert len({k[0] for k in residues}) == 1, path
    return "".join(residues.values())


def quantile(values, p):
    """Linear interpolation on the original bp scale (NumPy/R type 7)."""
    v = sorted(values)
    h = (len(v) - 1) * p
    lo = int(h)
    hi = min(lo + 1, len(v) - 1)
    return v[lo] + (v[hi] - v[lo]) * (h - lo)


def pair_distance(left, right, genes, mcps):
    left, right = sorted([left, right], key=lambda g: (g["start"], g["end"], g["protein_id"]))
    ordered = sorted(mcps, key=lambda g: (g["start"], g["end"], g["protein_id"]))
    ranks = {g["protein_id"]: i for i, g in enumerate(ordered)}
    i, j = ranks[left["protein_id"]], ranks[right["protein_id"]]
    intervening_mcps = ordered[i + 1:j]
    # Coordinates include the stop codon and are 1-based, closed intervals.
    signed = right["start"] - left["end"] - 1
    overlap = max(0, min(left["end"], right["end"]) - right["start"] + 1)
    between = [g for g in genes if g["start"] > left["end"] and g["end"] < right["start"]]
    return {
        "family": left["family"], "sample_id": left["sample_id"],
        "sample_type": left["sample_type"], "genome_id": left["genome_id"],
        "left_protein_id": left["protein_id"], "left_role": left["role"],
        "left_start": left["start"], "left_end": left["end"], "left_strand": left["strand"],
        "right_protein_id": right["protein_id"], "right_role": right["role"],
        "right_start": right["start"], "right_end": right["end"], "right_strand": right["strand"],
        "signed_gap_bp": signed, "overlap_bp": overlap,
        "distance_bp": max(0, signed),
        "center_distance_bp": abs((right["start"] + right["end"] - left["start"] - left["end"]) / 2),
        "intervening_CDS_count": len(between),
        "left_MCP_order": i + 1, "right_MCP_order": j + 1,
        "intervening_MCP_count": len(intervening_mcps),
        "intervening_MCP_ids": ";".join(g["protein_id"] for g in intervening_mcps),
        "used_for_statistics": not intervening_mcps,
        "pair_type": ("reference_MCP_pair" if left["sample_type"] == "reference_genome" else
                      "same_MCP_type" if left["role"] == right["role"] else "MCP1_MCP2"),
    }


def main():
    checks = {}
    annotations = {r["query_id"]: r for r in read_tsv(MINING / "03_filtered_vOTU_annot.tsv")}
    with open(ROOT / "02_virus_taxonomy/03_filtered_vOTU_metadata.csv", encoding="utf-8-sig", newline="") as f:
        metadata = list(csv.DictReader(f))
    representatives = {}
    for r in metadata:
        v = r["vOTU"]
        if v.endswith("*") or sum(q["vOTU"].rstrip("*") == v.rstrip("*") for q in metadata) == 1:
            key = v.rstrip("*")
            assert key not in representatives, key
            representatives[key] = r
    inputs = [r for r in read_tsv(MSA / "alignment_inputs.tsv")
              if r["source"] == "project" and r["family"] in FAMILIES[:2]]
    reassess = {r["query_id"]: r for r in read_tsv(
        ROOT / "03_virus_phylogeny/colabfold_alphafold2/SIRV2_full_length_MCP_review/project_ORF_reassessment.tsv")}
    selected_ids = {r["query_id"] for r in inputs}
    assert len(selected_ids) == len(inputs), "Duplicate ORF in MSA inputs"
    protein_records = {r.id: r for r in SeqIO.parse(MINING / "03_filtered_vOTU_prot.faa", "fasta") if r.id in selected_ids}
    cds_records = {r.id: r for r in SeqIO.parse(MINING / "03_filtered_vOTU_cds.fna", "fasta") if r.id in selected_ids}
    assert set(protein_records) == set(cds_records) == selected_ids
    project_genes = defaultdict(list)
    for q, a in annotations.items():
        fields = [s.strip() for s in a["original_header"].split(" # ")]
        contig = q.rsplit("_", 1)[0]
        project_genes[contig].append({"start": int(fields[1]), "end": int(fields[2]), "protein_id": q})

    mcps = []
    for r in inputs:
        q, v = r["query_id"], r["vOTU"]
        a, review = annotations[q], reassess[q]
        contig = q.rsplit("_", 1)[0]
        meta = representatives[v]
        assert meta["Contigs id"].strip() == contig, (q, v, meta)
        assert r["family"] in meta["Taxonomy"]
        fields = [s.strip() for s in a["original_header"].split(" # ")]
        start, end, strand = map(int, fields[1:4])
        assert (start, end, strand) == tuple(int(review[k]) for k in ["start", "end", "strand"])
        assert r["project_role_call"] == review["project_role_call"]
        protein = str(protein_records[q].seq).rstrip("*")
        dna = cds_records[q].seq
        assert len(dna) == end - start + 1
        translated = str(dna.translate(table=11)).rstrip("*")
        # Prodigal renders valid alternative initiation codons as methionine.
        assert translated[1:] == protein[1:] and protein[0] == "M", q
        assert len(protein) == int(a["length"]) == int(review["length"]), q
        role = "MCP1-like" if r["project_role_call"].startswith("MCP1") else "MCP2-like"
        assert role in ["MCP1-like", "MCP2-like"]
        mcps.append({
            "family": r["family"], "sample_id": v, "sample_type": "vOTU_representative",
            "genome_id": contig, "genome_name": meta["Genome Name"], "genome_length_bp": int(meta["Length"]),
            "genome_coverage": "project_contig", "protein_id": q, "uniprot_id": "", "role": role,
            "start": start, "end": end, "strand": strand, "length_aa": len(protein),
            "annotation": a["annotation"], "identification_evidence": "Fig5A_MSA_high_support_MCP_ORF",
            "coordinate_source": "03_filtered_vOTU_annot.tsv:original_header",
            "sequence_sha256": hashlib.sha256(protein.encode()).hexdigest(),
            "source_url": "", "model_CDS_sequence_match": "NA",
            "DNA_translation_validated": True,
        })
    checks["project_MCP_ORFs_validated"] = len(inputs)

    with gzip.open(OUT / "references/reference_genomes.gb.gz", "rt") as f:
        genomes = {r.id: r for r in SeqIO.parse(f, "genbank")}
    reference_genes = defaultdict(list)
    for accession, record in genomes.items():
        for f in record.features:
            if f.type == "CDS":
                reference_genes[accession].append({"start": int(f.location.start) + 1, "end": int(f.location.end),
                                                    "protein_id": f.qualifiers.get("protein_id", [""])[0]})
    reference_inputs = [r for r in read_tsv(MSA / "reference_SIRV2_domain_manifest.tsv") if r["family"] in FAMILIES[2:]]
    overrides = {"A0A3Q8Q3L6": "MK064562.1", "A0A3S8NER2": "MK064562.1",
                 "A0A1D8BJ88": "KX467643.1", "A0A1D8BJ93": "KX467643.1"}
    for r in reference_inputs:
        accession = overrides.get(r["accession"], r["genbank_genome_ids"])
        assert accession and ";" not in accession
        record = genomes[accession]
        assert record.annotations.get("topology", "linear") == "linear", accession
        protein = model_sequence(MSA / r["full_pdb"])
        matches = [f for f in record.features if f.type == "CDS" and f.qualifiers.get("translation", [""])[0] == protein]
        assert len(matches) == 1, (r["accession"], accession, len(matches))
        f = matches[0]
        assert len(f.location.parts) == 1 and len(f.extract(record.seq)) % 3 == 0
        translated = str(f.extract(record.seq).translate(table=int(f.qualifiers.get("transl_table", ["11"])[0]))).rstrip("*")
        assert translated[1:] == protein[1:] and protein[0] == "M", r["accession"]
        mcps.append({
            "family": r["family"], "sample_id": accession, "sample_type": "reference_genome",
            "genome_id": accession, "genome_name": record.annotations["organism"], "genome_length_bp": len(record),
            "genome_coverage": "partial_genome_with_complete_MCP_pair" if "partial genome" in record.description.lower() else "complete_or_coding_complete",
            "protein_id": f.qualifiers["protein_id"][0], "uniprot_id": r["accession"], "role": "reference_MCP",
            "start": int(f.location.start) + 1, "end": int(f.location.end), "strand": f.location.strand,
            "length_aa": len(protein), "annotation": f.qualifiers.get("product", [""])[0],
            "identification_evidence": "Fig5A_reference_MCP;full_model_exact_GenBank_CDS_match",
            "coordinate_source": "GenBank_CDS", "sequence_sha256": hashlib.sha256(protein.encode()).hexdigest(),
            "source_url": f"https://www.ncbi.nlm.nih.gov/nuccore/{accession}",
            "model_CDS_sequence_match": True, "DNA_translation_validated": True,
        })
    assert len({(g["genome_id"], g["protein_id"]) for g in mcps}) == len(mcps)
    checks["reference_MCP_ORFs_with_exact_model_CDS_matches"] = len(reference_inputs)
    checks["reference_genome_count"] = len(genomes)
    write_tsv("MCP_coordinates.tsv", sorted(mcps, key=lambda g: (FAMILIES.index(g["family"]), g["sample_id"], g["start"])))

    by_sample = defaultdict(list)
    for g in mcps:
        assert 1 <= g["start"] <= g["end"] <= g["genome_length_bp"]
        by_sample[g["sample_id"]].append(g)
    pairs, distances, copy_counts, cross_type, excluded_pairs, adjacent_ranges = [], [], [], [], [], []
    for sample, selected in sorted(by_sample.items()):
        first = selected[0]
        all_genes = project_genes[first["genome_id"]] if first["sample_type"] == "vOTU_representative" else reference_genes[first["genome_id"]]
        n = len(selected)
        copy_counts.append({"family": first["family"], "sample_id": sample, "genome_id": first["genome_id"],
                            "MCP_copy_count": n, "included_in_boxplot": n >= 2,
                            "exclusion_reason": "" if n >= 2 else "single_MCP_in_Fig5A_set"})
        if n < 2:
            continue
        # Only consecutive MCP genes are eligible. An MCP may be separated from
        # its neighbour by other genes, but a third MCP cannot lie between them.
        ordered = sorted(selected, key=lambda g: (g["start"], g["end"], g["protein_id"]))
        p = [pair_distance(a, b, all_genes, ordered) for a, b in zip(ordered, ordered[1:])]
        assert len(p) == n - 1 and all(z["intervening_MCP_count"] == 0 for z in p)
        skipped = [pair_distance(a, b, all_genes, ordered)
                   for (i, a), (j, b) in itertools.combinations(enumerate(ordered), 2) if j > i + 1]
        assert all(not z["used_for_statistics"] and z["intervening_MCP_count"] > 0 for z in skipped)
        excluded_pairs.extend(skipped)
        pairs.extend(p)
        nearest = min(p, key=lambda z: (z["distance_bp"], z["left_start"], z["right_start"]))
        ties = sum(z["distance_bp"] == nearest["distance_bp"] for z in p)
        distances.append({**nearest, "MCP_copy_count": n, "number_of_pairs": len(p),
                          "minimum_distance_tied_pairs": ties, "genome_name": first["genome_name"],
                          "genome_length_bp": first["genome_length_bp"], "genome_coverage": first["genome_coverage"]})
        adjacent_ranges.append({"family": first["family"], "sample_id": sample,
                                "MCP_copy_count": n, "eligible_adjacent_pairs": len(p),
                                "minimum_adjacent_gap_bp": min(z["distance_bp"] for z in p),
                                "maximum_adjacent_gap_bp": max(z["distance_bp"] for z in p),
                                "excluded_nonadjacent_pairs": len(skipped)})
        c = [z for z in p if z["pair_type"] == "MCP1_MCP2" and first["sample_type"] == "vOTU_representative"]
        if c:
            cross_type.append({**min(c, key=lambda z: z["distance_bp"]), "MCP_copy_count": n})
    order = lambda r: (FAMILIES.index(r["family"]), r["sample_id"])
    write_tsv("all_pairwise_distances.tsv", sorted(pairs, key=order))
    write_tsv("adjacent_MCP_pair_distances.tsv", sorted(pairs, key=order))
    write_tsv("excluded_nonadjacent_MCP_pairs.tsv", sorted(excluded_pairs, key=order))
    write_tsv("per_genome_adjacent_gap_ranges.tsv", sorted(adjacent_ranges, key=order))
    write_tsv("per_genome_minimum_distances.tsv", sorted(distances, key=order))
    write_tsv("MCP1_MCP2_minimum_distances.tsv", sorted(cross_type, key=order))
    write_tsv("copy_counts_and_exclusions.tsv", sorted(copy_counts, key=order))

    sources = []
    for sample, selected in sorted(by_sample.items()):
        first = selected[0]
        if first["sample_type"] != "reference_genome":
            continue
        extra = sample in {"MK064562.1", "KX467643.1"}
        sources.append({"family": first["family"], "accession_version": sample,
                        "virus_name": first["genome_name"], "genome_length_bp": first["genome_length_bp"],
                        "genome_coverage": first["genome_coverage"],
                        "MCP_GenBank_protein_ids": ";".join(g["protein_id"] for g in selected),
                        "MCP_UniProt_ids": ";".join(g["uniprot_id"] for g in selected),
                        "GenBank_url": first["source_url"],
                        "original_record_source": "NCBI_efetch" if extra else "project_MSL41_supplement_cache",
                        "download_date": "2026-11-26" if extra else "see_existing_project_cache",
                        "sampling_note": "additional_Fig5A_isolate_of_an_already_represented_species" if extra else "MSL41_VMR_exemplar"})
    write_tsv("reference_genome_sources.tsv", sorted(sources, key=lambda r: (FAMILIES.index(r["family"]), r["accession_version"])))
    coverage = []
    included_accessions = {a.split(".")[0] for a in genomes}
    reasons = {"AJ854042": "No_high_support_SIRV2_like_MCP_pair_in_Fig5A_set",
               "MK064564": "No_high_support_SIRV2_like_MCP_pair_in_Fig5A_set",
               "X14855": "Partial_genome_and_no_confirmed_SIRV2_like_MCP_pair_in_Fig5A_set;TP1_is_Cas4_derived"}
    for r in read_tsv(ROOT / "03_virus_phylogeny/ICTV_reference_MCP/MSL41_supplement/supplement_targets.tsv"):
        if r["Family"] in FAMILIES[2:]:
            included = r["accession"] in included_accessions
            coverage.append({"family": r["Family"], "species": r["Species"], "virus_name": r["virus_name"],
                             "accession": r["accession"], "genome_coverage": r["genome_coverage"],
                             "included": included, "reason": "Fig5A_supported_MCP_pair" if included else reasons[r["accession"]]})
    write_tsv("MSL41_reference_coverage.tsv", coverage)

    summary = []
    for fam in FAMILIES:
        vals = [r["distance_bp"] for r in distances if r["family"] == fam]
        counts = [r for r in copy_counts if r["family"] == fam]
        q1, q3 = quantile(vals, 0.25), quantile(vals, 0.75)
        inside = [v for v in vals if q1 - 1.5 * (q3-q1) <= v <= q3 + 1.5 * (q3-q1)]
        summary.append({"family": fam, "genomes_in_MCP_set": len(counts),
                        "multi_copy_genomes": len(vals), "single_copy_genomes_excluded": sum(r["MCP_copy_count"] == 1 for r in counts),
                        "minimum_bp": min(vals), "Q1_bp": q1, "median_bp": statistics.median(vals),
                        "Q3_bp": q3, "maximum_bp": max(vals), "mean_bp": statistics.mean(vals),
                        "lower_whisker_bp": min(min(inside), q1), "upper_whisker_bp": max(max(inside), q3)})
    write_tsv("summary_statistics.tsv", summary)
    checks["multi_copy_genomes_by_family"] = dict(Counter(r["family"] for r in distances))
    checks["project_copy_counts_match_full_length_review"] = True
    review_counts = read_tsv(ROOT / "03_virus_phylogeny/colabfold_alphafold2/SIRV2_full_length_MCP_review/vOTU_copy_assessment.tsv")
    for r in review_counts:
        if r["family"] in FAMILIES[:2]:
            ids = set(filter(None, (r["MCP1_or_gp11_like"] + ";" + r["MCP2_like"]).split(";")))
            assert ids == {g["protein_id"] for g in by_sample[r["vOTU"]]}, r["vOTU"]
    expected = {"Chiyouviridae": 15, "Yandiviridae": 4, "Lipothrixviridae": 10, "Tristromaviridae": 2}
    assert checks["multi_copy_genomes_by_family"] == expected
    checks["coordinate_system"] = "1_based_closed_CDS_including_stop_codon"
    checks["distance_definition"] = "min_adjacent_MCP_pairs(max(0, right_CDS_start-left_CDS_end-1));no_intervening_MCP_copy"
    checks["eligible_adjacent_MCP_pairs"] = len(pairs)
    checks["excluded_nonadjacent_MCP_pairs"] = len(excluded_pairs)
    checks["all_statistical_pairs_have_zero_intervening_MCPs"] = all(z["intervening_MCP_count"] == 0 for z in pairs)
    checks["topology"] = "linear_contig_coordinates;no_end_wraparound"
    source_files = [MINING / "03_filtered_vOTU_annot.tsv", MINING / "03_filtered_vOTU_prot.faa", MINING / "03_filtered_vOTU_cds.fna",
                    ROOT / "02_virus_taxonomy/03_filtered_vOTU_metadata.csv", MSA / "alignment_inputs.tsv",
                    MSA / "reference_SIRV2_domain_manifest.tsv", OUT / "references/reference_genomes.gb.gz"]
    checks["input_sha256"] = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in source_files}
    (OUT / "validation.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps({"validation": checks["multi_copy_genomes_by_family"], "summary": summary}, indent=2))


if __name__ == "__main__":
    main()
