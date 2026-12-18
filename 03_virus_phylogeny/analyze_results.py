"""Validate ColabFold homotrimers and export confidence and interface summaries."""
import argparse
import csv
import json
import os
from itertools import combinations
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent
RESIDUES = dict(zip(
    "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
    "ARNDCQEGHILKMFPSTWYV",
))


def write_table(path, rows):
    with path.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def coordinates(path, expected_sequence):
    chains = {}
    for line in path.read_text().splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            chain = chains.setdefault(line[21], dict(sequence=[], xyz=[], plddt=[]))
            chain["sequence"].append(RESIDUES[line[17:20].strip()])
            chain["xyz"].append([float(line[i:i+8]) for i in (30, 38, 46)])
            chain["plddt"].append(float(line[60:66]))
    if len(chains) != 3 or any("".join(c["sequence"]) != expected_sequence for c in chains.values()):
        raise ValueError(f"Expected three complete identical chains in {path}")
    return {key: {name: np.array(value) for name, value in chain.items() if name != "sequence"}
            for key, chain in chains.items()}


def analyze(result_dir):
    records = json.loads((OUT/"input_manifest.json").read_text())
    sources_path = OUT/"model_sources.json"
    sources = json.loads(sources_path.read_text()) if sources_path.exists() else {}
    summaries, interfaces = [], []
    selected = []
    for record in records:
        source = sources.get(record["vOTU"], {})
        model_dir = OUT/source["result_dir"] if source else result_dir
        prefix = source.get("prefix", record["id"])
        expected_models = source.get("expected_models", 5)
        models = sorted(model_dir.glob(prefix+"_unrelaxed_rank_*.pdb"))
        if len(models) != expected_models:
            raise ValueError(f"Expected {expected_models} ranked models for {record['id']}, found {len(models)}")
        for model in models:
            rank = int(model.name.split("_rank_")[1].split("_")[0])
            scores_path = model.with_name(model.name.replace("_unrelaxed_", "_scores_")).with_suffix(".json")
            scores = json.loads(scores_path.read_text())
            chains = coordinates(model, record["sequence"])
            pae = np.array(scores["pae"])
            length = record["length_per_chain"]
            if pae.shape != (3*length, 3*length):
                raise ValueError(f"PAE shape differs from the trimer sequence in {scores_path}")
            names = list(chains)
            block_contacts = []
            for i, j in combinations(range(3), 2):
                a, b = chains[names[i]]["xyz"], chains[names[j]]["xyz"]
                contact = np.linalg.norm(a[:, None, :]-b[None, :, :], axis=-1) <= 8.0
                block_contacts.append(int(contact.sum()))
                forward = pae[i*length:(i+1)*length, j*length:(j+1)*length]
                reverse = pae[j*length:(j+1)*length, i*length:(i+1)*length].T
                interfaces.append(dict(
                    vOTU=record["vOTU"], ORF=record["orf"], rank=rank,
                    chain_pair=names[i]+"/"+names[j], CA_contacts_le8A=int(contact.sum()),
                    interface_residues_chain1=int(contact.any(axis=1).sum()),
                    interface_residues_chain2=int(contact.any(axis=0).sum()),
                    mean_interchain_PAE_A=round(float((forward.mean()+reverse.mean())/2), 3),
                    mean_contact_PAE_A=round(float((forward[contact].mean()+reverse[contact].mean())/2), 3)
                    if contact.any() else "",
                ))
            summary = dict(
                vOTU=record["vOTU"], ORF=record["orf"], rank=rank, chain_length=length,
                chain_count=3, ipTM=float(scores["iptm"]), pTM=float(scores["ptm"]),
                weighted_score_from_reported_TM=round(.8*float(scores["iptm"])+.2*float(scores["ptm"]), 4),
                mean_pLDDT=round(float(np.concatenate([v["plddt"] for v in chains.values()]).mean()), 3),
                min_pair_CA_contacts_le8A=min(block_contacts),
                PDB=os.path.relpath(model.resolve(), OUT),
                scores_JSON=os.path.relpath(scores_path.resolve(), OUT),
            )
            summaries.append(summary)
            if rank == 1:
                selected.append(summary)
    write_table(OUT/"all_model_confidence.tsv", summaries)
    write_table(OUT/"interface_metrics.tsv", interfaces)
    write_table(OUT/"selected_models.tsv", selected)
    for row in selected:
        print(row["vOTU"], "ipTM", row["ipTM"], "pTM", row["pTM"],
              "mean pLDDT", row["mean_pLDDT"], "min contacts", row["min_pair_CA_contacts_le8A"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("result_dir", type=Path)
    analyze(parser.parse_args().result_dir)
