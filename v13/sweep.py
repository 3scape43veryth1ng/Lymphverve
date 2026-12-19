"""Launch a reproducible protocol with independent processes and no overwrite."""

import argparse
import concurrent.futures
import json
import subprocess
from pathlib import Path

root = Path(__file__).resolve().parent
plan = json.loads((root / "protocol.json").read_text())
cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("--jobs", type=int, default=3)
cli.add_argument("--out", type=Path, default=root / "runs")
cli.add_argument("--controls", action="store_true")
args = cli.parse_args()
tasks = [(a, f) for f in plan["banks"] for a in plan["main"]]
if args.controls:
    tasks += [(a, 301) for a in plan["controls"]]
args.out.mkdir(parents=True, exist_ok=True)


def simulate(task):
    arm, f = task
    key = arm + "-" + str(f)
    if (args.out / (key + ".json.gz")).exists():
        return
    with (args.out / (key + ".log")).open("w") as file:
        subprocess.run(
            ["node", root / "study.js", arm, str(f), args.out],
            stdout=file,
            stderr=subprocess.STDOUT,
            check=True,
        )
    print("Saved", key, flush=True)


with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
    list(pool.map(simulate, tasks))
