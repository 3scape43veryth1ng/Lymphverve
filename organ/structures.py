"""Cache and validate Mus musculus AFDB monomers. Python 3.10+, standard library only."""

import argparse
import csv
import hashlib
import json
import math
import re
from pathlib import Path
from urllib.request import urlopen

folder = Path(__file__).resolve().parent
mirror = "https://raw.githubusercontent.com/bperkinsj/peptide_fragments/565b2aa297f31900febeee5c1ea72bdff443c89d/data/peptides/structures/cif_files/"
afdb = "https://alphafold.ebi.ac.uk/files/AF-{}-F1-model_v6.cif"
letters = dict(
    zip(
        [
            "ALA",
            "ARG",
            "ASN",
            "ASP",
            "CYS",
            "GLU",
            "GLN",
            "GLY",
            "HIS",
            "ILE",
            "LEU",
            "LYS",
            "MET",
            "PHE",
            "PRO",
            "SER",
            "THR",
            "TRP",
            "TYR",
            "VAL",
            "SEC",
        ],
        "ARNDCEQGHILKMFPSTWYVU",
    )
)


def parse(data, uid, name):
    text = data.decode()
    if not all(
        re.search(r"(?m)^" + re.escape(a) + r"\s+" + re.escape(b) + r"\s*$", text)
        for a, b in [
            ("_entry.id", "AF-" + uid + "-F1"),
            ("_ma_target_ref_db_details.ncbi_taxonomy_id", "10090"),
            ("_ma_target_ref_db_details.db_accession", uid),
        ]
    ):
        raise ValueError(f"Mismatch or missing AFDB mouse metadata in {uid}")
    keys = [
        t.split(".")[1].strip()
        for t in text.splitlines()
        if t.startswith("_atom_site.")
    ]
    xyz = []
    conf = []
    seq = []
    for line in text.splitlines():
        if not line.startswith("ATOM "):
            continue
        a = dict(zip(keys, line.split()))
        if a["label_atom_id"] != "CA":
            continue
        xyz.append([float(a["Cartn_" + k]) for k in "xyz"])
        conf.append(float(a["B_iso_or_equiv"]))
        seq.append(letters.get(a["label_comp_id"], "X"))
        if (
            int(a["label_seq_id"]) != len(seq)
            or not 0 <= conf[-1] <= 100
            or not all(math.isfinite(x) for x in xyz[-1])
        ):
            raise ValueError(f"Incomplete or invalid model in {uid}")
    if len(xyz) < 12:
        raise ValueError(f"Insufficient coordinates in {uid}")
    return {
        "uid": uid,
        "name": name,
        "seq": "".join(seq),
        "confidence": conf,
        "xyz": xyz,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Local cache of AFDB .cif files")
    parser.add_argument(
        "--mirror",
        action="store_true",
        help="Reproduce bundled AFDB records from the pinned public copy",
    )
    parser.add_argument(
        "--fill",
        action="store_true",
        help="Fetch missing monomer models from AFDB for all accessions",
    )
    parser.add_argument("--output", type=Path, default=folder / "mouse-af.json")
    a = parser.parse_args()
    a.directory.mkdir(exist_ok=True, parents=True)
    meta = folder / "models.csv"
    hashes = {}
    if meta.exists():
        with meta.open() as f:
            hashes = {
                x["accession"]: x["sha256"]
                for x in csv.DictReader(f)
                if x["source"].startswith(mirror)
            }
    genes = json.loads((folder / "kinases.json").read_text())["rows"]
    out = []
    manifest = []
    for row in sorted(genes, key=lambda r: r["accession"]):
        uid = row["accession"]
        if not re.fullmatch("[A-Z0-9]+", uid):
            continue
        url = mirror + uid + ".cif"
        loc = a.directory / (uid + ".cif")
        if not loc.exists() and a.mirror and uid in hashes:
            loc.write_bytes(urlopen(url, timeout=50).read())
        if not loc.exists() and a.fill:
            url = afdb.format(uid)
            try:
                raw = urlopen(url, timeout=40).read()
                parse(raw, uid, row["gene"])
                loc.write_bytes(raw)
            except (ValueError, OSError, KeyError) as exc:
                print(uid, exc)
        if not loc.exists():
            continue
        body = loc.read_bytes()
        sha = hashlib.sha256(body).hexdigest()
        if a.mirror and uid in hashes and hashes[uid] != sha:
            raise ValueError(f"checksum mismatch {uid}")
        protein = parse(body, uid, row["gene"])
        out.append(protein)
        manifest.append(
            [
                uid,
                row["gene"],
                len(protein["xyz"]),
                sha,
                url
                if not hashes
                or hashes.get(uid) == sha
                or url.startswith("https://alphafold.")
                else "local",
            ]
        )
    print("Mouse models", len(out), "of", len(genes))
    if not out:
        raise ValueError("No models. Output unchanged.")
    if a.mirror and len(out) < len(hashes):
        raise ValueError("Incomplete reproduction")
    a.output.write_text(json.dumps(out, separators=(",", ":"), allow_nan=False))
    with a.output.with_name("models.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow(["accession", "gene", "residues", "sha256", "source"])
        w.writerows(manifest)


if __name__ == "__main__":
    main()
