"""Interactive launcher for a user-controlled computer. Inputs stay in private/human."""

import os
import subprocess
import sys
import venv
from datetime import datetime
from pathlib import Path


def launch():
    if sys.version_info < (3, 11):  # noqa: UP036 - also handles older user interpreters
        raise SystemExit(
            "Please install Python 3.11 or later. Python 3.12 is recommended."
        )
    root = Path(__file__).resolve().parents[1]
    os.chdir(root)
    folder = root / "private" / "human"
    folder.mkdir(exist_ok=True, parents=True)
    env = folder / "env"
    binary = env / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    print("Lymphverve was created by Hyeonjun Jeon (KAIST).")
    print("1  Read a local H5AD file")
    print("2  Download the Tabula Sapiens LN H5AD from CZ CELLxGENE")
    print("3  Download the Dominguez Conde Global H5AD and select lymph nodes")
    print("4  Query the CZ CELLxGENE Census (requires TileDB-SOMA support)")
    print("The downloads in options 2 and 3 may span several GB.")
    print(
        "This tool installs Python packages in private/human/env. It uploads no files."
    )
    mode = input("Choose 1-4, or press Enter to quit. ").strip()
    if mode not in {"1", "2", "3", "4"}:
        return
    args = ["v14/import_human.py"]
    if mode == "1":
        file = Path(
            input("Path to a local H5AD file with raw counts: ")
            .strip()
            .strip('"')
            .strip("'")
        ).expanduser()
        if not file.is_file():
            raise SystemExit("The selected file does not exist.")
        args += ["--input", str(file)]
    elif mode in ["2", "3"]:
        args += ["--collection", "tabula" if mode == "2" else "immune"]
    else:
        args = ["v14/census_ln.py"]
    if not binary.is_file():
        venv.create(env, with_pip=True)
    subprocess.run(
        [str(binary), "-m", "pip", "install", "-r", "v14/requirements.txt"]
        + (["cellxgene-census==1.18.0"] if mode == "4" else []),
        check=True,
    )
    if mode == "4":
        subprocess.run([str(binary), *args, "--list"], check=True)
        dataset = input(
            "Enter a dataset UUID, or press Enter for all listed studies. "
        ).strip()
        if dataset:
            args += ["--dataset", dataset]
    result = folder / ("ln-" + datetime.now().strftime("%Y%m%d-%H%M%S") + ".json")
    subprocess.run([str(binary), *args, "--out", str(result)], check=True)
    print(
        "Open Lymphverve-Human-RNA.html or Lymphverve-Human.html and choose Load human cells. Select this file."
    )
    print(result)


if __name__ == "__main__":
    launch()
