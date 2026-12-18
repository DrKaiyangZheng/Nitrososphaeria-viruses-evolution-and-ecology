"""Score candidate halves and full chains against the experimental SIRV2 MCP core."""
import argparse
import csv
import json
import re
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent
PHY = OUT.parents[1]
AF = PHY / "colabfold_alphafold2"
PDB = AF / "target_MCP_PDB"
REVIEW = AF / "SIRV2_full_length_MCP_review/project_ORF_reassessment.tsv"
ANNOT = PHY.parent / "01_virus_sequences_mining/03_filtered_vOTU_annot.tsv"
MCP = ("MCP1_like_candidate", "MCP2_like_candidate")
FC19_COMPARISONS = {"IMGVR5__002878556_5", "IMGVR5__003020759_12"}
SIRV2_PDB = PHY / "reference_MCP_PDB/SIRV2-like_3J9X_A.pdb"
# Author residue numbers. H1 uses the project's bundle window within the long
# N-terminal helix; H2–H4 use the deposited chain-A helix annotations.
SIRV2_HELICES = "53-65;70-91;93-111;114-126"
SIRV2_CORE = (53, 131)


def table(path):
    with path.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_table(path, rows):
    with path.open("w") as f:
        w = csv.DictWriter(f, delimiter="\t", fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def helices(row):
    return [{i for a, b in re.findall(r"(\d+)(?:-(\d+))?", h)
             for i in range(int(a), int(b or a) + 1)} for h in row["full_H1_H4"].split(";")]


def model(row):
    return PDB / (row["model_id"] + ".pdb")


def prepare(source, lo, hi, dest):
    lines, residues, xyz, plddt = [], [], [], []
    for line in source.read_text().splitlines():
        if not line.startswith("ATOM  "):
            continue
        n = int(line[22:26])
        if lo <= n <= hi:
            lines.append(line)
            if line[12:16].strip() == "CA":
                residues.append(n)
                xyz.append([float(line[i:i+8]) for i in (30, 38, 46)])
                plddt.append(float(line[60:66]))
    dest.write_text("\n".join(lines) + "\nEND\n")
    return residues, np.array(xyz), np.array(plddt)


def alignment_pairs(hit):
    i, j = int(hit["qstart"]) - 2, int(hit["tstart"]) - 2
    qi, ti = [], []
    for a, b in zip(hit["qaln"], hit["taln"], strict=True):
        i += a != "-"
        j += b != "-"
        if a != "-" and b != "-":
            qi.append(i)
            ti.append(j)
    return np.array(qi), np.array(ti)


def superpose(x, y):
    u, s, vt = np.linalg.svd((x-x.mean(0)).T @ (y-y.mean(0)))
    u[:, -1] *= np.sign(np.linalg.det(u @ vt))
    rotation = u @ vt
    translation = y.mean(0) - x.mean(0) @ rotation
    return rotation, translation


def genomic_context(candidates, audit):
    contigs = defaultdict(list)
    for gene in table(ANNOT):
        fields = gene["original_header"].split(" # ")
        contigs[gene["query_id"].rsplit("_", 1)[0]].append(dict(
            gene_id=gene["query_id"], orf=gene["query_id"].rsplit("_", 1)[1],
            start=int(fields[1]), end=int(fields[2]), strand=int(fields[3]),
            annotation=gene["annotation"], database=gene["database"], target=gene["target_id"],
            role=audit.get(gene["query_id"], {}).get("project_role_call", "")))
    output = []
    for c in candidates:
        genes = sorted(contigs[c["contig"]], key=lambda g: (g["start"], g["end"]))
        idx = next(i for i, g in enumerate(genes) if g["gene_id"] == c["query_id"])
        for j in range(max(0, idx-3), min(len(genes), idx+4)):
            output.append(dict(vOTU=c["vOTU"], family=c["family"], candidate=c["query_id"], offset=j-idx, **genes[j]))
    return output


def run(work, pymol_python, foldseek):
    review = [r for r in table(REVIEW) if r["model_id"]]
    audit = {r["query_id"]: r for r in review}
    # Also screen other modeled ORFs that already have one verified bundle and
    # space for two non-overlapping, ~60-residue cores.
    subjects = [r for r in review if r["full_bundle_status"] == "observable" and int(r["length"]) >= 120]
    refs = [r for r in review if r["project_role_call"] in MCP]
    coords, query, target = {}, {}, {}
    for directory in ("query", "target"):
        (work / directory).mkdir(parents=True, exist_ok=False)
    for i, r in enumerate(refs):
        key = f"r{i:03}"
        query[key] = r
        hs = set.union(*helices(r))
        coords[key] = prepare(model(r), min(hs), max(hs), work/"query"/(key+".pdb"))
    query["sirv2"] = {"query_id": "3J9X_A", "project_role_call": "SIRV2 MCP (experimental)",
                      "full_H1_H4": SIRV2_HELICES}
    coords["sirv2"] = prepare(SIRV2_PDB, *SIRV2_CORE, work/"query"/"sirv2.pdb")
    if coords["sirv2"][0] != list(range(SIRV2_CORE[0], SIRV2_CORE[1]+1)):
        raise ValueError("Incomplete 3J9X chain A reference core")
    for i, r in enumerate(subjects):
        n = int(r["length"])
        for fragment, lo, hi in (("N", 1, n//2), ("C", n//2+1, n), ("full", 1, n)):
            key = f"s{i:03}{fragment}"
            target[key] = r, fragment
            coords[key] = prepare(model(r), lo, hi, work/"target"/(key+".pdb"))
    paths = {r["model_id"]: str(model(r)) for r in subjects}
    (work/"models.json").write_text(json.dumps(paths))
    subprocess.run([pymol_python, str(OUT/"render.py"), "ss", str(work)], check=True)
    ss = json.loads((work/"ss.json").read_text())
    names = "query target qstart tstart qaln taln qtmscore ttmscore rmsd".split()
    # Exhaustive TM-align, with permissive output filters so weak fits are recorded too.
    subprocess.run([foldseek, "easy-search", "query", "target", "hits.tsv", "search_tmp",
                    "--alignment-type", "1", "--exhaustive-search", "1", "-e", "1e8",
                    "--max-seqs", "1000", "--format-output", ",".join(names),
                    "--threads", "4", "-v", "1"], cwd=work, check=True)
    metrics = []
    sirv2_by_candidate = defaultdict(dict)
    render_data = {}
    with (work/"hits.tsv").open() as handle:
        for h in csv.DictReader(handle, delimiter="\t", fieldnames=names):
            qkey, tkey = (h[k].split(".")[0].split("_")[0] for k in ("query","target"))
            ref, (cand, part) = query[qkey], target[tkey]
            if qkey != "sirv2" and (ref["contig"] != cand["contig"] or cand["query_id"] == ref["query_id"]):
                continue
            qr, qxyz, _ = coords[qkey]
            tr, txyz, plddt = coords[tkey]
            qi, ti = alignment_pairs(h)
            rr, tt = np.array(qr)[qi], np.array(tr)[ti]
            x, y = qxyz[qi], txyz[ti]
            R, t = superpose(x, y)
            dist = np.linalg.norm(x@R+t-y, axis=1)
            helix_ss = set(ss[cand["model_id"]])
            near = dist <= 4.0
            counts = [sum(int(n in hel and m in helix_ss and close) for n,m,close in zip(rr,tt,near))
                      for hel in helices(ref)]
            ok = min(counts) >= 5 and float(h["qtmscore"]) >= .50 and sum(near)/len(qr) >= .60
            key = f"{tkey}_{qkey}"
            score = dict(vOTU=cand["vOTU"], family=cand["family"], candidate=cand["query_id"], candidate_length=int(cand["length"]), part=part,
                                reference=ref["query_id"], reference_type=ref["project_role_call"].split("_")[0],
                                reference_core=f"{qr[0]}-{qr[-1]}", candidate_part=f"{tr[0]}-{tr[-1]}",
                                query_TM=float(h["qtmscore"]), paired=len(rr), core_length=len(qr),
                                close_pairs=int(sum(near)), close_pct_of_core=round(100*sum(near)/len(qr),2),
                                close_pct_of_full=round(100*sum(near)/int(cand["length"]),2),
                                close_mean_pLDDT=round(float(plddt[ti[near]].mean()),2) if near.any() else "",
                                RMSD_all_A=round(float(np.sqrt(np.mean(dist**2))),3),
                                close_helix_counts=",".join(map(str,counts)), four_helix_match=int(ok),
                                close_residues=",".join(map(str,tt[near])), fit_id=key)
            if qkey == "sirv2":
                if part in sirv2_by_candidate[cand["query_id"]]:
                    raise ValueError(f"Duplicate SIRV2 fit: {cand['query_id']} {part}")
                sirv2_by_candidate[cand["query_id"]][part] = score
            else:
                metrics.append(score)
            render_data[key] = dict(reference=str(SIRV2_PDB if qkey == "sirv2" else model(ref)), ref_span=[qr[0],qr[-1]],
                                    R=R.tolist(), t=t.tolist(), near=tt[near].tolist())
    # Retain the two FC_19 comparisons independently of the N-side result.
    by_id = defaultdict(list)
    for row in metrics:
        by_id[row["candidate"]].append(row)
    selected = []
    for r in subjects:
        fits = by_id[r["query_id"]]
        paired = any(n["four_helix_match"] and c["four_helix_match"] and n["reference"]==c["reference"]
                     for n in fits if n["part"]=="N" for c in fits if c["part"]=="C")
        if r["project_role_call"] == "minor_structural_homolog" or paired or r["query_id"] in FC19_COMPARISONS:
            selected.append(r)
    selected.sort(key=lambda r: (r["project_role_call"]!="minor_structural_homolog",int(r["vOTU"].split("_")[1]),r["query_id"]))
    ids = {r["query_id"] for r in selected}
    if FC19_COMPARISONS - ids:
        raise ValueError(f"Missing FC_19 comparison models: {sorted(FC19_COMPARISONS - ids)}")
    table_rows = [r for r in metrics if r["candidate"] in ids]
    table_rows.sort(key=lambda r:(int(r["vOTU"].split("_")[1]),r["candidate"],r["reference"],r["part"]))
    write_table(OUT/"gene_context.tsv", genomic_context(selected, audit))
    display = []
    sirv2_rows = []
    for cand in selected:
        rows = by_id[cand["query_id"]]
        others = [r for r in refs if r["contig"]==cand["contig"] and r["query_id"]!=cand["query_id"]]
        if not others:
            raise ValueError("No within-contig comparator for "+cand["query_id"])
        # A fixed comparator for both independent fits. Prefer a short canonical MCP1.
        pick = min(others, key=lambda r: (r["project_role_call"] != MCP[0],
                                         abs(int(r["length"])-125), r["query_id"]))
        for v in rows:
            v["same_contig_MCPs"] = len(others)
            v["illustrated_reference"] = int(v["reference"] == pick["query_id"])
        fits = {v["part"]: v for v in rows if v["reference"] == pick["query_id"]}
        if set(fits) != {"N","C","full"}:
            raise ValueError(f"Missing alignments {cand['query_id']}: {list(fits)}")
        sirv2_fits = sirv2_by_candidate[cand["query_id"]]
        if set(sirv2_fits) != {"N", "C", "full"}:
            raise ValueError(f"Missing SIRV2 alignments for {cand['query_id']}: {list(sirv2_fits)}")
        sirv2_rows.extend(sirv2_fits[part].copy() for part in ("N","C","full"))
        for v in (*fits.values(), *sirv2_fits.values()):
            v["render"] = render_data[v["fit_id"]]
        display.append(dict(candidate=cand, fits=fits, sirv2_fits=sirv2_fits, model=str(model(cand))))
    clean_rows = [{k:v for k,v in row.items() if k!="render"} for row in table_rows]
    write_table(OUT/"same_genome_fits.tsv", clean_rows)
    write_table(OUT/"SIRV2_MCP_fits.tsv", sirv2_rows)
    (work/"display.json").write_text(json.dumps(display))
    (work/"all_metrics.json").write_text(json.dumps([{k:v for k,v in r.items() if k!="render"} for r in metrics]))
    for e in display:
        print(e["candidate"]["vOTU"],e["candidate"]["project_role_call"],
              [(p,v["query_TM"],v["close_helix_counts"],v["four_helix_match"]) for p,v in e["sirv2_fits"].items()])

if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("work", type=Path)
    args.add_argument("--pymol-python", required=True)
    args.add_argument("--foldseek", default=shutil.which("foldseek"))
    ns = args.parse_args()
    run(ns.work.resolve(), ns.pymol_python, ns.foldseek)
