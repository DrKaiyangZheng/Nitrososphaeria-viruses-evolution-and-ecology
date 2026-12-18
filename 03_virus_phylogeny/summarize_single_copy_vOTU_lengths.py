#!/usr/bin/env python3
"""Report representative-contig lengths for vOTUs with one supported MCP ORF."""
from pathlib import Path

import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
FAMILIES = ["Chiyouviridae", "Yandiviridae", "Ghrothviridae"]


def main():
    metadata = pd.read_csv(ROOT / "02_virus_taxonomy/03_filtered_vOTU_metadata.csv")
    metadata["Contigs id"] = metadata["Contigs id"].str.strip()
    representatives = metadata[metadata.vOTU.str.endswith("*")].copy()
    representatives["vOTU"] = representatives.vOTU.str.rstrip("*")
    assert not representatives.vOTU.duplicated().any()
    msa = pd.read_csv(ROOT / "03_virus_phylogeny/tree/MSA/SIRV2/alignment_inputs.tsv", sep="\t")
    msa = msa[msa.source.eq("project") & msa.family.isin(FAMILIES)]
    counts = msa.groupby(["family", "vOTU"]).agg(
        supported_MCP_copy_count=("query_id", "size"),
        MCP_query_ids=("query_id", ";".join),
        MCP_roles=("project_role_call", ";".join),
    ).reset_index()
    single = counts[counts.supported_MCP_copy_count.eq(1)].merge(
        representatives, on="vOTU", validate="one_to_one")
    single = single.rename(columns={"Contigs id": "representative_contig", "Length": "representative_length_bp",
                                   "CheckV Completeness/Contamination (%)": "CheckV_completeness_contamination_pct"})
    for row in single.itertuples(index=False):
        assert row.family in row.Taxonomy
        assert row.MCP_query_ids.rsplit("_", 1)[0] == row.representative_contig

    # Independently verify metadata lengths against the actual DNA FASTA.
    fasta_lengths = {}
    key = None
    with open(ROOT / "01_virus_sequences_mining/03_filtered_vOTU.fasta") as handle:
        for line in handle:
            if line.startswith(">"):
                key = line[1:].split()[0]
                assert key not in fasta_lengths
                fasta_lengths[key] = 0
            elif key is not None:
                fasta_lengths[key] += len(line.strip())
    assert all(fasta_lengths[r.representative_contig] == r.representative_length_bp for r in single.itertuples())
    single["fasta_length_verified"] = True
    single["interpretation"] = "one_high_support_MCP_detected_in_representative_contig;genome_may_be_incomplete"
    columns = ["family", "vOTU", "representative_contig", "representative_length_bp", "supported_MCP_copy_count",
               "MCP_query_ids", "MCP_roles", "CheckV_completeness_contamination_pct", "fasta_length_verified", "interpretation"]
    single["family"] = pd.Categorical(single.family, categories=FAMILIES, ordered=True)
    single = single.sort_values(["family", "vOTU"])[columns]
    single.to_csv(OUT / "single_copy_vOTU_lengths.tsv", sep="\t", index=False)
    summary = single.groupby("family", observed=True).representative_length_bp.agg(
        single_copy_vOTUs="count", minimum_bp="min", median_bp="median", maximum_bp="max").reset_index()
    summary.to_csv(OUT / "single_copy_vOTU_length_summary.tsv", sep="\t", index=False)

    # Ghrothviridae vOTU_427 contains a boundary-truncated 65-aa MCP homolog;
    # keep it separate from the confirmed high-support MCP set used above.
    partial = representatives[representatives.vOTU.eq("vOTU_427")].copy()
    assert len(partial) == 1
    assert fasta_lengths[partial.iloc[0]["Contigs id"]] == partial.iloc[0]["Length"]
    partial = partial.rename(columns={"Contigs id": "representative_contig", "Length": "representative_length_bp"})
    review = pd.read_csv(ROOT / "03_virus_phylogeny/colabfold_alphafold2/SIRV2_full_length_MCP_review/project_ORF_reassessment.tsv", sep="\t")
    boundary = review[review.vOTU.eq("vOTU_427")].iloc[0]
    assert boundary.project_role_call == "N_terminal_partial_MCP_homolog"
    partial["family"] = "Ghrothviridae"
    partial["MCP_query_id"] = boundary.query_id
    partial["MCP_fragment_length_aa"] = int(boundary.length)
    partial["MCP_fragment_start"] = int(boundary.start)
    partial["MCP_fragment_end"] = int(boundary.end)
    partial["status"] = "partial_MCP_homolog;not_in_high_support_single_copy_set"
    partial[["family", "vOTU", "representative_contig", "representative_length_bp", "MCP_query_id",
             "MCP_fragment_length_aa", "MCP_fragment_start", "MCP_fragment_end", "status"]].to_csv(
        OUT / "partial_MCP_vOTU_length_notes.tsv", sep="\t", index=False)
    assert len(single) == 16
    print(single.to_string(index=False))
    print("\n", summary.to_string(index=False))
    print("\nvOTU_427: 19,777 bp; only a 65-aa boundary-truncated MCP homolog, reported separately.")


if __name__ == "__main__":
    main()
