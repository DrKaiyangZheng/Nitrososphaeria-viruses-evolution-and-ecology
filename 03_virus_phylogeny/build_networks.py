"""Build one Foldseek similarity network per final MCP tree, from the project root."""
from collections import Counter, defaultdict
from pathlib import Path
import csv
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile

import networkx as nx

OUT = Path(__file__).resolve().parent
PHY = OUT.parent
ROOT = PHY.parent
sys.path.insert(0, str(PHY / "tree"))
from root_outgroup import load_graph

FOLDS = ("HK97", "SIRV2", "DJR")
SEED = 314159

def read_table(path, delimiter="\t"):
    with path.open(encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))

def write_table(path, rows, fields):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

def structure_nodes(fold):
    d = PHY / "tree/MSA" / fold
    assigned = read_table(ROOT / "02_virus_taxonomy/03_filtered_vOTU_metadata.csv", ",")
    contigs = {r["Contigs id"]: r for r in assigned}
    votus = {r["vOTU"].strip("*"): r for r in assigned if "*" in r["vOTU"]}
    models = defaultdict(list)
    for row in read_table(PHY / "colabfold_alphafold2/protein_model_map.tsv"):
        models[row["model_id"]].append(row["query_id"].rsplit("_",1)[0])
    sirv = {r["msa_id"]:r for r in read_table(PHY / "tree/MSA/SIRV2/alignment_inputs.tsv")}
    refs = {r["accession"]:r for r in read_table(next(d.glob("reference*manifest.tsv")))}
    proposed = {r["Taxonomy"].split(";")[5].split(" (")[0] for r in assigned if "(FC_" in r["Taxonomy"]}
    assert len(proposed)==21
    rows = []
    for src in read_table(d / "rooted_alignment_inputs.tsv"):
        tip = src["msa_id"]
        pdb = ROOT / src["pdb_path"]
        assert hashlib.sha256(pdb.read_bytes()).hexdigest() == src["sha256"], tip
        source = src["source"]
        vs = ""
        if source == "outgroup":
            fam = {"HK97":"Herpesvirales","SIRV2":"DUF732","DJR":"Singelaviria"}[fold]
            category = "Outgroup"
        elif source == "project":
            if fold == "SIRV2":
                linked = [votus[sirv[tip]["vOTU"]]]
            else:
                linked = [contigs[c] for c in models[tip[:-2]]]
            assert linked, tip
            families = set()
            for member in linked:
                ranks = member["Taxonomy"].split(";")
                family = ranks[5].split(" (")[0].strip() if len(ranks)>5 else ""
                families.add(family or "Unassigned")
            assert len(families)==1, (tip,families)
            fam = families.pop()
            vs = ",".join(sorted({m["vOTU"].strip("*") for m in linked}))
            category = "Proposed family" if fam in proposed else ("Unassigned" if fam=="Unassigned" else "Named family")
        else:
            record = refs[tip[:-2]]
            fam = record.get("ictv_family") or record.get("family") or "Unassigned"
            category = "Named family" if fam!="Unassigned" else "Unassigned"
        rows.append(dict(id=tip, source=source, family_or_outgroup=fam, category=category, vOTU=vs, pdb=src["pdb_path"],sha256=src["sha256"]))
    for method in ("ML","BI"):
        tree = PHY / "tree" / method / fold / f"{fold}_{method}.nwk"
        _, ids = load_graph(tree.read_text())
        assert Counter(ids.values())==Counter(r["id"] for r in rows)
    return rows

def compare(fold, nodes):
    foldseek = os.environ.get("FOLDSEEK") or shutil.which("foldseek") or str(Path.home() / "anaconda3/envs/tree/bin/foldseek")
    with tempfile.TemporaryDirectory(prefix="mcp-foldseek-") as tmp:
        work = Path(tmp)
        inputs=work/"pdb"
        inputs.mkdir()
        names = {}
        for i,node in enumerate(nodes):
            key=f"s{i:04d}"
            names[key]=node["id"]
            shutil.copyfile(ROOT/node["pdb"], inputs/f"{key}.pdb")
        def run(args):
            result=subprocess.run([foldseek,*map(str,args)],cwd=work,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            if result.returncode:
                raise RuntimeError(result.stdout[-3500:])
        run(["createdb",inputs,"db","-v","1"])
        lookup=(work/"db.lookup").read_text().splitlines()
        assert len(lookup)==len(nodes)
        run(["search","db","db","hits","tmp","--exhaustive-search","1","--alignment-type","2","--alignment-mode","3","-a","1","-e","0.00001","--max-seqs","1000","--threads","4","-v","1"])
        run(["convertalis","db","db","hits","hits.tsv","--format-output","query,target,nident,alnlen,evalue,bits,qcov,tcov","--threads","4","-v","1"])
        pairs={}
        self_hits=set()
        def get_id(raw):
            return names[re.fullmatch(r"(s\d+)(?:\.pdb)?(?:_A)?",raw)[1]]
        for line in (work/"hits.tsv").read_text().splitlines():
            q,t,ni,al,ev,bit,qc,tc=line.split("\t")
            q,t=get_id(q),get_id(t)
            if q==t:
                self_hits.add(q)
                continue
            ni,al,ev,bit=int(ni),int(al),float(ev),int(bit)
            if ni*10<3*al or ev>1e-5:
                continue
            edge=tuple(sorted((q,t)))
            rank=(-bit,ev,-ni/al,q)
            if edge not in pairs or rank<pairs[edge][0]:
                pairs[edge]=(rank,dict(source=edge[0],target=edge[1],bitscore=bit,identity_pct=100*ni/al,nident=ni,alnlen=al,evalue=ev,best_query=q,query_coverage=float(qc),target_coverage=float(tc)))
        assert self_hits==set(names.values()),(fold,len(self_hits),len(nodes),set(names.values())-self_hits)
        return [pairs[k][1] for k in sorted(pairs)]

def build(fold):
    nodes=structure_nodes(fold)
    edges=compare(fold,nodes)
    graph=nx.Graph()
    graph.add_nodes_from(sorted(r["id"] for r in nodes))
    graph.add_weighted_edges_from((e["source"],e["target"],e["bitscore"]) for e in edges)
    ordered=lambda seq:sorted(seq,key=lambda group:(-len(group),min(group)))
    components=ordered(nx.connected_components(graph))
    communities=ordered(nx.community.louvain_communities(graph,weight="weight",seed=SEED))
    for key,groups in (("component",components),("community",communities)):
        ids={n:i+1 for i,c in enumerate(groups) for n in c}
        for node in nodes:
            node[key]=ids[node["id"]]
    for node in nodes:
        node["degree"]=graph.degree(node["id"])
    write_table(OUT/f"{fold}_nodes.tsv",nodes,nodes[0].keys())
    write_table(OUT/f"{fold}_edges.tsv",edges,edges[0].keys())
    print(fold,len(nodes),len(edges),[len(c) for c in components],"families",Counter(r['family_or_outgroup'] for r in nodes),flush=True)

if __name__=="__main__":
    for fold in FOLDS:
        build(fold)
