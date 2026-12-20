"""Collect separate human lymph node study files and run the open-boundary seven-day tests."""

import argparse
import gc
import json
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path

from measure import summarize

from atlas import CATALOG, ROOT, fetch, prepare


def simulate(folder, seeds):
    node = shutil.which("node")
    if not node:
        raise RuntimeError("Install Node.js 22.12+ or use --prepare-only")
    for seed in seeds:
        command = [
            node,
            "v17/study.js",
            str(seed),
            "full",
            "10080",
            str(folder / "runs"),
            str(folder / "cohort.json"),
        ]
        subprocess.run(command, cwd=ROOT, check=True)
    summarize(folder, seeds)


def run():
    ap = argparse.ArgumentParser(description=__doc__)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--collection", choices=list(CATALOG), nargs="+")
    src.add_argument(
        "--input", type=Path, help="Local single-cell H5AD with CELLxGENE fields"
    )
    src.add_argument(
        "--pilot", type=Path, help="Explicit stratified technical control only"
    )
    src.add_argument("--prepared", type=Path, help="A previous direct cohort directory")
    ap.add_argument("--stromal-root")
    ap.add_argument("--root-evidence")
    ap.add_argument("--label", help="Exact author cell label column")
    ap.add_argument("--seeds", type=int, nargs="+", default=[301, 302, 303])
    ap.add_argument("--out", type=Path, help="Parent of one directory per study")
    ap.add_argument("--prepare-only", action="store_true")
    ap.add_argument(
        "--include-secondary",
        action="store_true",
        help="Only with --input or --collection hca alone",
    )
    args = ap.parse_args()
    if args.include_secondary and not (args.input or args.collection == ["hca"]):
        ap.error("Secondary data require their own analysis")
    if any(s < 0 or s >= 2**31 for s in args.seeds) or len(set(args.seeds)) != len(
        args.seeds
    ):
        ap.error("Use distinct, nonnegative 31-bit seeds")
    base = (
        args.out or ROOT / "private/v18" / datetime.now().strftime("%Y%m%d-%H%M%S")
    ).resolve()
    if args.prepared:
        if args.prepare_only:
            ap.error("Already prepared")
        simulate(args.prepared.resolve(), args.seeds)
        return
    todo = []
    failed = []
    for key in args.collection or (["pilot"] if args.pilot else ["local"]):
        folder = base / key
        try:
            if (folder / "cohort.json").exists():
                raise FileExistsError("Use --prepared or a fresh --out directory")
            print("Preparing", key, folder, flush=True)
            path = args.input or args.pilot or fetch(key, ROOT / "private/v18/original")
            prepare(
                path,
                folder,
                key,
                args.label,
                args.include_secondary,
                stromal_root=args.stromal_root,
                root_evidence=args.root_evidence,
            )
            gc.collect()
            audit = json.loads((folder / "audit.json").read_text(encoding="utf-8"))
            print({k: v["cells"] for k, v in audit["programs"].items()}, flush=True)
            todo.append((key, folder))
        except (OSError, ValueError, KeyError, RuntimeError) as exc:
            print(key, "could not be prepared.", exc, file=sys.stderr)
            failed.append(key)
    if not args.prepare_only:
        for key, folder in todo:
            try:
                simulate(folder, args.seeds)
            except (
                OSError,
                ValueError,
                RuntimeError,
                subprocess.CalledProcessError,
            ) as exc:
                print(key, "has no complete simulation report.", exc, file=sys.stderr)
                failed.append(key)
    if failed:
        raise SystemExit("Incomplete studies: " + ", ".join(failed))
    print("Results saved in", base)


if __name__ == "__main__":
    run()
