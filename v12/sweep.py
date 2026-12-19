"""Run a fresh predeclared screen. Separate subprocesses keep all random streams local."""

import argparse
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

protocol = json.loads(Path("v12/protocol.json").read_text())


def design(extra=False):
    if extra:
        for arm in ("extend", "lowEntry", "highEntry"):
            for f in protocol["F"]:
                yield arm, f, 0
        return
    for arm in ("rest", "mixed", "pulse"):
        for stream in range(2 if arm == "rest" else 1):
            for f in protocol["F"]:
                yield arm, f, stream
    for arm in protocol["controls"]:
        yield arm, 301, 0


def run(item):
    arm, bank, stream = item
    args = [arm, str(bank), str(stream), str(options.out)]
    subprocess.run(["node", "v12/experiment.js", *args], check=True)
    print("Finished", *args, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("v12/runs"))
    cli.add_argument("--jobs", type=int, default=2)
    cli.add_argument(
        "--extra",
        action="store_true",
        help="Run the separate 14-day and HEV sensitivity analyses",
    )
    options = cli.parse_args()
    if any(options.out.glob("*.json.gz")):
        raise ValueError("Use an empty directory")
    with ThreadPoolExecutor(max_workers=options.jobs) as pool:
        list(pool.map(run, design(options.extra)))
