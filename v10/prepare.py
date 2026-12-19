"""Recreate optional local RNA, ligand/receptor, and pathway resources from pinned inputs."""

import argparse
import json
import os
import shutil
import subprocess
import sys
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

base = Path(__file__).resolve().parent
repo = base.parent
cache = repo / ".cache" / "v10"


def fetch(path, url, digest=None):
    def check(p):
        if digest and sha256(p.read_bytes()).hexdigest() != digest:
            raise ValueError("Unexpected checksum " + p.name)

    if not path.exists():
        tmp = path.with_suffix(".part")
        with urlopen(url, timeout=120) as src, tmp.open("wb") as out:
            shutil.copyfileobj(src, out)
        check(tmp)
        tmp.replace(path)
    check(path)
    return path


def run(*args):
    subprocess.run(
        [sys.executable, *args],
        cwd=repo,
        env={**os.environ, "OPENBLAS_NUM_THREADS": "1"},
        check=True,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--catalog", action="store_true")
    args = p.parse_args()
    cache.mkdir(exist_ok=True, parents=True)
    source = json.loads((repo / "atlas/provenance.json").read_text())
    src = source["scRNA"]
    archive = fetch(cache / "sc.rda", src["url"], src["sha256"])
    run("v10/reference.py", archive, cache / "sc.h5ad")
    opts = []
    if args.catalog:
        import rdata

        db = fetch(
            cache / "CellChatDB.mouse.rda",
            "https://raw.githubusercontent.com/jinworks/CellChat/75253cd0c9e68410e6e721a6d3a0419a1d7e358f/data/CellChatDB.mouse.rda",
            "dd59b19646e546b3ed41f394ad2cf64cf44f3d3fcfbb58ac176f0fe1322f9413",
        )
        rod = fetch(cache / "rodda.rda", *source["Rodda"]["source"])
        rdata.read_rda(rod)["ref_lymphnodestromal"].to_csv(cache / "rodda.csv")
        opts = ["--cellchat", db, "--rodda", cache / "rodda.csv"]
    run(
        "v10/omics.py",
        cache / "sc.h5ad",
        cache / "fit",
        "--types",
        "T",
        "B",
        "DC",
        "--holdout",
        "3",
        *opts,
    )
    shutil.copyfile(cache / "fit/model.json", base / "rna.json")
    if args.catalog:
        wheel = cache / "liana-2.1.2-py3-none-any.whl"
        if not wheel.exists():
            run(
                "-m",
                "pip",
                "download",
                "--no-deps",
                "--only-binary=:all:",
                "liana==2.1.2",
                "-d",
                cache,
            )
        if (
            sha256(wheel.read_bytes()).hexdigest()
            != "9d14e00763d0b70f6920421db42295ba6b5ed8c55e9b6706c524c493ebeed43e"
        ):
            raise ValueError("Unexpected LIANA wheel")
        sha = "8764392aeef9b1e5431d57662b8c2c168013ad94"
        sig = fetch(
            cache / "sigora.zip", "https://codeload.github.com/cran/sigora/zip/" + sha
        )
        with ZipFile(sig) as z:
            if z.comment.decode() != sha:
                raise ValueError("Unexpected sigora archive")
        run(
            "-W",
            "ignore",
            "v10/resources.py",
            wheel,
            sig,
            cache / "fit/screen.csv",
            cache / "resources",
        )
        shutil.copyfile(
            cache / "resources/kinase-pathways.json", cache / "kinase-pathways.json"
        )
    print("Reference ready. Rebuild with npm run build:network.")


if __name__ == "__main__":
    main()
