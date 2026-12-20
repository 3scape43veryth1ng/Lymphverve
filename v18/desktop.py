"""Windows and macOS launcher. Keep data under the local private directory."""

import os
import subprocess
import sys
import venv
from datetime import datetime
from pathlib import Path


def main():
    if sys.version_info < (3, 11):  # noqa: UP036
        raise SystemExit("Please install Python 3.11 or later.")
    root = Path(__file__).resolve().parents[1]
    os.chdir(root)
    print("Lymphverve was created by Hyeonjun Jeon (KAIST).")
    print(
        "1   Tabula Sapiens, cross-tissue immune and HCA integration separately (default)"
    )
    print("2   Local CELLxGENE-schema human lymph node H5AD")
    print("3   Cross-tissue immune atlas, primary LN records only")
    print("4   Continue a prepared cohort using Node.js 22.12+")
    print("Public H5AD downloads may require several GB. Outputs stay in private/v18.")
    which = input("Study [1] ").strip() or "1"
    if which not in {"1", "2", "3", "4"}:
        raise SystemExit("Invalid study")
    tasks = []
    if which == "1":
        tasks = [
            ["--collection", "tabula"],
            ["--collection", "immune"],
            ["--collection", "hca", "--include-secondary"],
        ]
        print(
            "HCA integration is a secondary study and may overlap with Tabula Sapiens."
        )
    if which == "2":
        f = input("Path to the H5AD file ").strip().strip('"').strip("'")
        label = input("Optional author annotation column ").strip()
        tasks = [["--input", f] + (["--label", label] if label else [])]
    if which == "3":
        tasks = [["--collection", "immune"]]
    if which == "4":
        f = (
            input("Path to the directory containing cohort.json ")
            .strip()
            .strip('"')
            .strip("'")
        )
        tasks = [["--prepared", f]]
    only = which != "4" and input(
        "Run seeds 301, 302 and 303 for seven days? [Y/n] "
    ).lower().startswith("n")
    home = root / "private" / "v18"
    env = home / "env"
    python = env / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    if not python.exists():
        venv.EnvBuilder(with_pip=True).create(env)
    subprocess.run(
        [python, "-m", "pip", "install", "-r", "v14/requirements.txt"], check=True
    )
    dest = home / datetime.now().strftime("%Y%m%d-%H%M%S")
    failed = False
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    for task in tasks:
        result = subprocess.run(
            [
                python,
                "v18/run.py",
                *task,
                "--out",
                dest,
                *(["--prepare-only"] if only else []),
            ],
            check=False,
        )
        if result.returncode:
            failed = True
    print(
        "Use Load human cells in Lymphverve-Human.html to open a prepared cohort.json."
    )
    if failed:
        raise SystemExit("One or more studies did not finish. See individual messages.")


if __name__ == "__main__":
    main()
