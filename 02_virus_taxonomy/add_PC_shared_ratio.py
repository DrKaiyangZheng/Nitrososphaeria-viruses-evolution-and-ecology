"""Append distinct shared-PC / min(total ORFs) and filter the current VC2 edge list."""
import collections
import csv
import datetime as dt
import hashlib
import json
import math
import shutil
from pathlib import Path

WORK=Path(__file__).resolve().parent
RESULT=WORK.parent/"vConTACT2_result"
PROV=RESULT/"provenance"
NETWORK=RESULT/"c1.ntw"
FILTERED=RESULT/"c1_filtered.ntw"
BASELINE=PROV/"c1_before_PC_shared_ratio.ntw"


def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda:handle.read(2**20),b""):h.update(chunk)
    return h.hexdigest()


def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as handle:
        yield from csv.DictReader(handle)


def main():
    orfs=collections.Counter()
    gene_ids=set()
    for row in rows(RESULT/"inputs/combined_gene2genome.csv"):
        assert row["protein_id"] not in gene_ids
        gene_ids.add(row["protein_id"])
        orfs[row["contig_id"]]+=1
    native_orfs={r["contig_id"]:int(r["proteins"]) for r in rows(RESULT/"vConTACT_contigs.csv")}
    assert dict(orfs)==native_orfs
    nodes={r["id"]:r for r in rows(RESULT/"network_node_metadata.csv")}
    assert len(nodes)==6935 and all(int(r["Proteins"])==orfs[g]>0 for g,r in nodes.items())
    assert all(r["Genus"]!="Felsduovirus" for r in nodes.values())
    known_pcs={r["pc_id"] for r in rows(RESULT/"vConTACT_pcs.csv")}
    profiles=collections.defaultdict(set)
    profile_rows=0
    unassigned_profile_rows=0
    for row in rows(RESULT/"vConTACT_profiles.csv"):
        assert row["contig_id"] in orfs
        profile_rows+=1
        pc=row["pc_id"].strip()
        if not pc or pc.lower() in {"nan","none"}:
            unassigned_profile_rows+=1
            continue
        assert pc in known_pcs
        profiles[row["contig_id"]].add(pc)
    # Independent reconciliation with native protein-to-PC assignments.
    protein_profiles=collections.defaultdict(set)
    protein_rows=0
    for row in rows(RESULT/"vConTACT_proteins.csv"):
        protein_rows+=1
        assert row["protein_id"] in gene_ids
        cluster=row["cluster"].strip()
        if cluster and cluster.lower() not in {"nan","none"}:
            assert cluster in known_pcs
            protein_profiles[row["contig_id"]].add(cluster)
    assert protein_rows==sum(orfs.values())
    assert dict(profiles)==dict(protein_profiles)
    assert all(len(profiles[g])<=orfs[g] for g in orfs)
    if not BASELINE.exists():
        with NETWORK.open() as handle:
            assert all(len(line.split())==3 for line in handle), "An unknown fourth column must not be overwritten"
        shutil.copy2(NETWORK,BASELINE)
    # Preserve the source/target/native-weight sequence when rerunning this script.
    with BASELINE.open() as source,NETWORK.open() as current:
        count=0
        for baseline_line,current_line in zip(source,current):
            assert baseline_line.split()==current_line.split()[:3]
            count+=1
        assert not source.readline() and not current.readline()
    cache={}
    orientations=collections.Counter()
    selected_orientations=collections.Counter()
    full_nodes=set();filtered_nodes=set()
    min_ratio=math.inf;max_ratio=-math.inf
    full_rows=0;filtered_rows=0;threshold_equal_pairs=set()
    enriched_temp=NETWORK.with_suffix(".ntw.part")
    filtered_temp=FILTERED.with_suffix(".ntw.part")
    with BASELINE.open() as source,enriched_temp.open("w") as full,filtered_temp.open("w") as selected:
        for line in source:
            genome_a,genome_b,native_weight=line.split()
            assert genome_a in nodes and genome_b in nodes and genome_a!=genome_b
            key=tuple(sorted((genome_a,genome_b)))
            if key not in cache:
                shared=len(profiles[genome_a] & profiles[genome_b])
                denominator=min(orfs[genome_a],orfs[genome_b])
                assert 0<shared<=denominator
                ratio=shared/denominator
                # Exact inclusive 0.2 threshold; do not compare rounded strings.
                retain=5*shared>=denominator
                cache[key]=(shared,denominator,ratio,retain)
                if 5*shared==denominator:threshold_equal_pairs.add(key)
            shared,denominator,ratio,retain=cache[key]
            ratio_text=format(ratio,".15g")
            assert abs(float(ratio_text)-ratio)<=1e-14
            output=line.rstrip("\r\n")+" "+ratio_text+"\n"
            full.write(output)
            full_rows+=1
            orientations[(genome_a,genome_b)]+=1
            full_nodes.update((genome_a,genome_b))
            min_ratio=min(min_ratio,ratio);max_ratio=max(max_ratio,ratio)
            if retain:
                selected.write(output);filtered_rows+=1
                selected_orientations[(genome_a,genome_b)]+=1
                filtered_nodes.update((genome_a,genome_b))
    assert full_rows==count==2*len(cache)==452360
    for (a,b),number in orientations.items():
        assert number==orientations[(b,a)]==1
    for (a,b),number in selected_orientations.items():
        assert number==selected_orientations[(b,a)]==1
    assert filtered_rows==2*sum(record[3] for record in cache.values())
    # Read back every selected line and reconcile it to its exact integer threshold.
    checked=0
    with filtered_temp.open() as handle:
        for line in handle:
            a,b,w,raw_ratio=line.split()
            shared,denominator,ratio,retain=cache[tuple(sorted((a,b)))]
            assert retain and 5*shared>=denominator and math.isclose(float(raw_ratio),ratio,rel_tol=1e-14,abs_tol=1e-15)
            checked+=1
    assert checked==filtered_rows
    enriched_temp.replace(NETWORK)
    filtered_temp.replace(FILTERED)
    query_ids={g for g,r in nodes.items() if r["Source"]=="query_vOTU"}
    report={"status":"passed","updated_at":dt.datetime.now().astimezone().isoformat(timespec="seconds"),
            "definition":"Number of distinct shared PCs / min(total input ORFs of genome A, total input ORFs of genome B)",
            "numerator":"Set intersection of pc_id memberships in vConTACT_profiles.csv; duplicates and paralogs count once per PC",
            "denominator":"All supplied/predicted protein ORFs in combined_gene2genome.csv, including unclustered ORFs",
            "ORF_counts_match_native_vConTACT_contigs_and_current_node_table":True,
            "PC_profiles_match_independent_native_protein_cluster_assignments":True,
            "native_PC_count":len(known_pcs),"profile_rows":profile_rows,"unique_genome_PC_memberships":sum(map(len,profiles.values())),
            "unassigned_PC_profile_rows_excluded_from_numerator":unassigned_profile_rows,
            "columns":["source","target","native_weight","PC_shared_ratio"],"header":False,"delimiter":"space",
            "original_first_three_columns_preserved_verbatim":True,"native_weight_unchanged":True,
            "threshold":"PC_shared_ratio >= 0.2, inclusive","integer_threshold":"5 * shared_PC_count >= min_ORF_count",
            "ratio_precision":"15 significant decimal digits","full_edge_rows":full_rows,"full_unique_undirected_pairs":len(cache),
            "filtered_edge_rows":filtered_rows,"filtered_unique_undirected_pairs":filtered_rows//2,
            "full_edge_nodes":len(full_nodes),"filtered_edge_nodes":len(filtered_nodes),
            "full_query_nodes_with_edges":len(full_nodes&query_ids),"filtered_query_nodes_with_edges":len(filtered_nodes&query_ids),
            "full_ratio_min":min_ratio,"full_ratio_max":max_ratio,"pairs_exactly_at_0_2":len(threshold_equal_pairs),
            "reverse_rows_and_ratios_consistent":True,"all_filtered_rows_validated":True,
            "source_backup":str(BASELINE),"source_backup_sha256":digest(BASELINE),
            "output_files":{str(p):{"bytes":p.stat().st_size,"sha256":digest(p)} for p in [NETWORK,FILTERED]},
            "input_sha256":{str(RESULT/p):digest(RESULT/p) for p in ["vConTACT_profiles.csv","vConTACT_proteins.csv","inputs/combined_gene2genome.csv"]},
            "software_clustering_or_search_rerun":False,"node_metadata_Degree_context":"Full c1.ntw after Genus exclusion, not c1_filtered.ntw"}
    (PROV/"PC_shared_ratio_validation.json").write_text(json.dumps(report,indent=2)+"\n")
    (PROV/"ntw_column_schema.json").write_text(json.dumps({"files":["c1.ntw","c1_filtered.ntw"],"columns":report["columns"],
        "header":False,"delimiter":"space","threshold_applied_only_to":"c1_filtered.ntw"},indent=2)+"\n")
    for name in ["run_summary.json","provenance/output_validation.json","provenance/genus_filter_validation.json"]:
        path=RESULT/name
        data=json.loads(path.read_text())
        old=data.get("active_ntw_sha256")
        if old and "three_column_network_sha256_before_PC_ratio" not in data:data["three_column_network_sha256_before_PC_ratio"]=old
        data["active_ntw_sha256"]=digest(NETWORK)
        data["active_network_columns"]=report["columns"]
        data["PC_shared_ratio_filter"]={k:report[k] for k in ["definition","threshold","full_edge_rows","filtered_edge_rows","filtered_unique_undirected_pairs","filtered_edge_nodes","filtered_query_nodes_with_edges"]}
        path.write_text(json.dumps(data,indent=2)+"\n")
    shutil.copy2(Path(__file__),PROV/"workflow_scripts"/Path(__file__).name)
    print(json.dumps({k:report[k] for k in ["status","full_edge_rows","full_unique_undirected_pairs","filtered_edge_rows",
        "filtered_unique_undirected_pairs","filtered_edge_nodes","filtered_query_nodes_with_edges","pairs_exactly_at_0_2"]},indent=2),flush=True)


if __name__=="__main__":main()
