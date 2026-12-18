"""Keep complete undirected components containing an exact metadata genome ID."""
import csv
import datetime as dt
import hashlib
import json
import shutil
from pathlib import Path

import networkx as nx

WORK=Path(__file__).resolve().parent
TAX=WORK.parent
RESULT=TAX/"vConTACT2_result"
SOURCE=RESULT/"c1_filtered.ntw"
OUTPUT=RESULT/"c1_filtered_related.ntw"
METADATA=TAX/"03_filtered_vOTU_metadata.csv"


def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda:handle.read(2**20),b""):h.update(chunk)
    return h.hexdigest()


def main():
    source_sha=digest(SOURCE)
    metadata_sha=digest(METADATA)
    with METADATA.open(encoding="utf-8-sig",newline="") as handle:
        metadata=list(csv.DictReader(handle))
    seeds={r["Contigs id"] for r in metadata if r["Contigs id"]}
    assert len(seeds)==len(metadata)
    graph=nx.Graph()
    input_rows=0
    with SOURCE.open() as handle:
        for line in handle:
            fields=line.split()
            assert len(fields)==4 and fields[0]!=fields[1]
            graph.add_edge(fields[0],fields[1])
            input_rows+=1
    components=sorted(nx.connected_components(graph),key=lambda c:(-len(c),min(c)))
    selected=[]
    inventory=[]
    for index,component in enumerate(components,1):
        matches=seeds&component
        retained=bool(matches)
        if retained:selected.append(component)
        inventory.append({"component_id":f"CC{index:04d}","nodes":len(component),
                          "metadata_nodes":len(matches),"retained":retained,
                          "matched_metadata_IDs":sorted(matches)})
    retained_nodes=set().union(*selected) if selected else set()
    expected=graph.subgraph(retained_nodes)
    temporary=OUTPUT.with_suffix(".ntw.part")
    written=0
    with SOURCE.open() as source,temporary.open("w") as output:
        for line in source:
            a,b,*_=line.split()
            if a in retained_nodes:
                assert b in retained_nodes
                output.write(line)
                written+=1
            else:
                assert b not in retained_nodes
    assert input_rows==2*graph.number_of_edges()
    assert written==2*expected.number_of_edges()
    observed=nx.Graph()
    with temporary.open() as handle:
        for line in handle:
            a,b,weight,ratio=line.split()
            observed.add_edge(a,b)
    assert set(observed)==retained_nodes
    assert observed.number_of_edges()==expected.number_of_edges()
    assert {frozenset(c) for c in nx.connected_components(observed)}=={frozenset(c) for c in selected}
    assert all(seeds&c for c in nx.connected_components(observed))
    assert seeds&set(graph)==seeds&retained_nodes
    assert digest(SOURCE)==source_sha and digest(METADATA)==metadata_sha
    temporary.replace(OUTPUT)
    report={"status":"passed","created_at":dt.datetime.now().astimezone().isoformat(timespec="seconds"),
            "method":"Keep each complete undirected connected component of c1_filtered.ntw if it contains at least one exact Contigs id from metadata",
            "metadata":str(METADATA),"metadata_rows":len(metadata),"unique_metadata_IDs":len(seeds),
            "seed_selection":"All nonempty Contigs id entries; no Source or representative-star restriction, and no ID alias propagation",
            "input":str(SOURCE),"input_rows":input_rows,"input_nodes":graph.number_of_nodes(),
            "input_undirected_edges":graph.number_of_edges(),"input_connected_components":len(components),
            "metadata_genomes_present_in_input":len(seeds&set(graph)),
            "metadata_IDs_absent_from_input":sorted(seeds-set(graph)),
            "retained_connected_components":len(selected),"excluded_connected_components":len(components)-len(selected),
            "output":str(OUTPUT),"output_rows":written,"output_nodes":len(retained_nodes),
            "output_undirected_edges":observed.number_of_edges(),"output_metadata_nodes":len(seeds&retained_nodes),
            "output_reference_or_other_nodes":len(retained_nodes-seeds),
            "columns":["source","target","native_weight","PC_shared_ratio"],"header":False,
            "all_retained_component_nodes_and_edges_preserved":True,"every_output_component_contains_metadata_genome":True,
            "original_line_order_and_attributes_preserved":True,"reverse_orientations_preserved":True,
            "new_edges_created":False,"source_and_metadata_unchanged":True,
            "source_sha256":source_sha,"metadata_sha256":metadata_sha,"output_sha256":digest(OUTPUT),
            "component_inventory":inventory}
    (RESULT/"provenance/c1_filtered_related_validation.json").write_text(json.dumps(report,indent=2)+"\n")
    shutil.copy2(Path(__file__),RESULT/"provenance/workflow_scripts"/Path(__file__).name)
    print(json.dumps({k:report[k] for k in ["status","input_connected_components","retained_connected_components",
        "excluded_connected_components","output_rows","output_undirected_edges","output_nodes","output_metadata_nodes",
        "output_reference_or_other_nodes","output_sha256"]},indent=2),flush=True)


if __name__=="__main__":main()
