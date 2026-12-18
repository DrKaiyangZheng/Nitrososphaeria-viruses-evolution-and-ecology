# Core analyses of viruses associated with the *Nitrososphaeria* group

Zheng et al. · *Unprecedented diversity of viruses related to Nitrososphaeria group archaea provides insights into viral evolution and ecology*

This collection documents the calculations and selection criteria behind the study. It contains 19 analysis scripts and three supporting modules. The links below follow the four parts of the study.

## 1. Viral catalogue and host associations

| Analysis | Code | Related tables |
| --- | --- | --- |
| CRISPR spacer catalogue | [Dereplication](01_virus_sequences_mining/merge_spacers_blast_nr.py), [sequence complexity](01_virus_sequences_mining/filter_spacers_neri2026.py), [CRISPR type assignment](01_virus_sequences_mining/export_merged_array_cctyper.py) | S4 |
| Host associations | [Spacer provenance and best-match selection](01_virus_sequences_mining/build_filtered_viruses_spacer_match.py) | S5 |
| Major capsid protein (MCP) evidence | [Candidate contigs](01_virus_sequences_mining/filter_mcp_contig_annotations.py), [published records and exceptions](01_virus_sequences_mining/review_published_mcp.py) | S6, S8 |
| Viral operational taxonomic units (vOTUs) | [Alignment coverage of the shorter genome](01_virus_sequences_mining/filter_shorter_af.py) | S6 |

## 2. Host distributions and gene sharing

- **Figure 1b–c and Table S6.** The [host and habitat counts](02_virus_taxonomy/build_updated_figure.py) distinguish unique vOTUs from assignments to multiple host families.
- **Figure 2 and Table S7.** The network analysis calculates [protein-cluster sharing ratios](02_virus_taxonomy/add_PC_shared_ratio.py) and identifies [connected components containing study genomes](02_virus_taxonomy/extract_related_components.py).

## 3. Capsid evolution and structure

- **Figures 5–6 and Extended Data 6–7.** [Phylogenetic tree rooting](03_virus_phylogeny/root_outgroup.py) uses the designated outgroups.
- **Figures S4, S7, and S8.** [Structural similarity networks](03_virus_phylogeny/build_networks.py) compare MCPs within each fold group. The [trimer analysis](03_virus_phylogeny/analyze_results.py) summarises model confidence and interfaces for double jelly-roll proteins.
- **Figure S5.** The analysis compares [MCP gene copy numbers and spacing](03_virus_phylogeny/calculate_mcp_distances.py) with [representative sequence lengths for single-copy vOTUs](03_virus_phylogeny/summarize_single_copy_vOTU_lengths.py).
- **Figure S6 and Table S15.** [Structural comparisons with the SIRV2 MCP](03_virus_phylogeny/compare.py) use [secondary structure assignments](03_virus_phylogeny/render.py).

## 4. Ecology and microdiversity

- **Figure 7 and Tables S9–S10.** [Virus-to-host ratios](04_virus_ecology/quantify.py) are calculated from marker depths. The [ecological analysis](04_virus_ecology/vhr_ecology_analysis.py) examines geographic ranges, viral detection, abundance within virus–host pairs, and temperature associations.
- **Figure 8 and Tables S11–S12.** The [microdiversity analysis](04_virus_ecology/microdiversity_analysis.py) compares nucleotide diversity and pN/pS between viral classes and tests associations with temperature.

**Figure 8b and multiple testing.** The manuscript reports Benjamini–Hochberg correction across the three plotted categories. The script also considers the broader metabolism category. If that category yields a sample-level *P* value, the script includes it in the correction, which can change the adjusted values.

## Scope and data

The [inventory](script_inventory.tsv) gives the role, archive path, and SHA-256 checksum of each file. The three supporting modules provide secondary structure assignments, a [reference sequence reader](04_virus_ecology/build_index.py), and [shared definitions for abundance calculations](04_virus_ecology/common.py).

Each of the four directories contains its scripts directly. The code is unchanged. Relative paths inside the scripts still refer to the original project layout. Some scripts also refer to local software, intermediate tables, or earlier figure files. The manuscript describes the methods and data sources. The archive omits download utilities, batch scheduling, monitoring, and historical copies.
