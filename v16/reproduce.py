"""Repeat the matched historical replay, two weekly arms and nine short controls."""

import argparse
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from analyze import long_runs, seeds, short_runs

base = Path(__file__).resolve().parents[1]


def run(*args):
    subprocess.run(list(args), cwd=base, check=True)


def study(task):
    arm, seed = task
    run("node", "v16/study.js", str(seed), arm, "10080" if arm in long_runs else "360")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=2)
    args = parser.parse_args()
    if not (base / "private/v15/payload.json").is_file():
        raise SystemExit(
            "Prepare the private research payload with v15/prepare.py first."
        )
    run("node", "v16/evidence.js")
    run("node", "v16/diagnose.js")
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        tasks = [
            (arm, seed)
            for arm in sorted(long_runs) + sorted(short_runs)
            for seed in sorted(seeds)
        ]
        list(pool.map(study, tasks))
    run(sys.executable, "v16/analyze.py")
    run(sys.executable, "v16/report.py")
