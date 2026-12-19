"""Verify the pinned mouse AlphaFold Kinome CSVs and reduce every row for offline use."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import shutil
from pathlib import Path
from urllib.request import urlopen

BASE = (
    "https://ftp.ebi.ac.uk/pub/databases/alphafold/annotations/AlphaFold_Kinome/mouse/"
)
SCORES = "afk_phosphosite_kinase_prediction_score.csv"
META = "afk_predicted_kinase_metadata.csv"
# Secondary manifest https://github.com/Sun16z/alphafold-kinome-audit/blob/195a9493c8d4d7b572119468c1ca7fa3a59f0d60/data_manifest.json
PIN = {
    SCORES: "e85f285cd1f1b5a90a6877151d3a9346ddc027f73a4e43ecbf3b24056c97f4c0",
    META: "7749aaa61584d78f193767a6f42a243c221030ec0c7b637f94ecf898ad41c9ed",
}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        while block := f.read(2**20):
            h.update(block)
    return h.hexdigest()


def acquire(folder, download):
    for name in [META, SCORES]:
        file = folder / name
        if not file.exists() and download:
            tmp = file.with_suffix(".part")
            print("Fetching", BASE + name, flush=True)
            with urlopen(BASE + name, timeout=100) as res, tmp.open("wb") as out:
                shutil.copyfileobj(res, out)
            if digest(tmp) != PIN[name]:
                raise ValueError(f"Unexpected AFK release: {tmp}")
            tmp.replace(file)
        if not file.exists():
            raise FileNotFoundError(
                f"Missing {file}. Supply both official mouse tables or use --download"
            )
        if digest(file) != PIN[name]:
            raise ValueError(f"Hash mismatch {name}. Refusing an unverified release.")


def reduce_scores(meta, table, keep=5, expected=(338, 146251)):
    kinases = [
        [r["kinase_accession"], r["kinase_name"], r["kinase_group"], r["kinase_family"]]
        for r in csv.DictReader(meta)
    ]
    ids = {r[0]: j for j, r in enumerate(kinases)}
    if len(ids) != expected[0] or len(ids) != len(kinases):
        raise ValueError("Unexpected kinase metadata")
    wins = [0] * len(ids)
    sites = []
    for r in csv.reader(table):
        if not r or r[0] == "resource_id":
            continue
        scores = json.loads(r[7])
        if scores.keys() != ids.keys():
            raise ValueError(f"Incomplete accession set for {r[0]}")
        order = sorted(
            ((float(v), ids[k]) for k, v in scores.items()), key=lambda p: (-p[0], p[1])
        )
        if not all(math.isfinite(v) for v, _ in order):
            raise ValueError("non-finite AFK score")
        wins[order[0][1]] += 1
        sites.append([r[2], r[6] + r[5], r[9], [[i, v] for v, i in order[:keep]]])
    if len(sites) != expected[1]:
        raise ValueError("Unexpected site count")
    return {"kinases": kinases, "sites": sites, "top1": wins, "keep": keep}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("afk-mouse"))
    parser.add_argument(
        "--download",
        action="store_true",
        help="Fetch original tables from EBI (about 1 GB). Observe AFK terms, CC BY-NC 4.0.",
    )
    parser.add_argument("--keep", type=int, default=5, choices=range(1, 11))
    parser.add_argument("--output", type=Path, default=Path("mouse.afk.json.gz"))
    a = parser.parse_args()
    a.input.mkdir(exist_ok=True, parents=True)
    acquire(a.input, a.download)
    with (
        (a.input / META).open(encoding="utf-8-sig", newline="") as f,
        (a.input / SCORES).open(encoding="utf-8-sig", newline="") as g,
    ):
        obj = reduce_scores(f, g, a.keep)
    obj.update(
        format="mouse-afk-v1",
        taxid=10090,
        sha256=PIN,
        source=BASE,
        license="CC BY-NC 4.0",
    )
    with gzip.open(a.output, "wt", encoding="utf8") as f:
        json.dump(obj, f, separators=(",", ":"), allow_nan=False)
    print(a.output, len(obj["sites"]), "sites", len(obj["kinases"]), "kinases")


if __name__ == "__main__":
    main()
