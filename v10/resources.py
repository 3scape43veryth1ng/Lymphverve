"""Annotate candidate pairs with mouse consensus and Reactome membership.

Input is a LIANA wheel, a CRAN sigora archive and the local CellChat screen.
No resources are activated by co-expression or by membership alone.
"""

import csv
import hashlib
import io
import json
import sys
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import rdata


def read_annotations(liana, sigora):
    with ZipFile(liana) as z:
        data = csv.DictReader(
            io.TextIOWrapper(z.open("liana/resource/omni_resource.csv"))
        )
        lr = {
            (k["source_genesymbol"], k["target_genesymbol"])
            for k in data
            if k["resource"] == "mouseconsensus"
        }
    with ZipFile(sigora) as z:
        fetch = lambda key: rdata.read_rda(
            z.open(next(k for k in z.namelist() if k.endswith("/data/" + key + ".rda")))
        )[key]
        m = fetch("idmap")
        genes = defaultdict(set)
        for ens, ent, symbol in m.itertuples(index=False, name=None):
            if str(ens).startswith("ENSMUSG") and str(ent).isdigit():
                genes[int(ent)].add(str(symbol))
        proteins = defaultdict(set)
        paths, accessions, edges = fetch("reaM")["origRepo"][:3]
        for p, a in np.asarray(edges):
            for k in genes[accessions[a - 1]]:
                proteins[k].add(str(paths[p - 1]))
    return lr, proteins


def canonical(k):
    return tuple(sorted(k.replace("_", "+").split("+")))


def annotate(liana, sigora, source, directory):
    lr, proteins = read_annotations(liana, sigora)
    by_symbol = {(canonical(k), canonical(v)) for k, v in lr}
    with source.open() as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        a, b = canonical(r["ligand"]), canonical(r["receptor"])
        r["consensus"] = int((a, b) in by_symbol)
        r["mouse_pathways"] = "|".join(
            sorted(set().union(*(proteins.get(g, set()) for g in a + b)))
        )
    directory.mkdir(exist_ok=True, parents=True)
    with (directory / "review.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with Path("organ/kinases.csv").open() as f:
        kinases = list(csv.DictReader(f))
    kinase_paths = {
        r["accession"]: sorted(proteins.get(r["gene"], set())) for r in kinases
    }
    (directory / "kinase-pathways.json").write_text(json.dumps(kinase_paths))
    candidates = [
        [
            r[k]
            for k in (
                "ligand",
                "receptor",
                "pathway",
                "source",
                "target",
                "consensus",
                "evidence",
                "mouse_pathways",
            )
        ]
        for r in rows
    ]
    (directory / "candidates.json").write_text(
        json.dumps(candidates, separators=(",", ":"))
    )
    summary = {
        "LIANA_mouse_consensus_unique": len(lr),
        "Reactome_mouse_genes": len(proteins),
        "Reactome_pathways": len(set().union(*proteins.values())),
        "kinase_accessions_with_pathways": sum(bool(v) for v in kinase_paths.values()),
        "exact_complex_matches": sum(r["consensus"] for r in rows),
        "matched_and_detected": sum(
            r["consensus"] for r in rows if r["status"] == "review"
        ),
        "files": {
            v.name: hashlib.sha256(v.read_bytes()).hexdigest() for v in [liana, sigora]
        },
    }
    print(summary)
    (directory / "resources.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    annotate(*map(Path, sys.argv[1:5]))
