"""Prepare named human LN data sets independently, checkpoint each seed and export results locally."""

import argparse
import gc
import hashlib
import json
import os
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

from collect import ROOT, STUDIES, digest, obtain, write_json

sys.path.insert(0, str(ROOT / "v18"))
from measure import summarize

from atlas import CATALOG, prepare

SEEDS = (301, 302, 303)
TIMES = sorted({60, 180, *range(0, 10081, 360)})
OUTPUTS = ("run.jsonl", "cohort.json.gz", *[f"map-{i}.json.gz" for i in TIMES])
SUMMARY = (
    "source.json",
    "audit.json",
    "decisions.csv",
    "across-seeds.json",
    "population.csv",
    "structure.csv",
    "lineage.csv",
    "report.html",
)


def fingerprint():
    paths = [
        ROOT / "v10/credit.js",
        ROOT / "v16/analyze.py",
        ROOT / "v18/report.html",
        ROOT / "v14/common.py",
        ROOT / "v14/import_human.py",
    ]
    for version in [14, 15, 16, 17, 18, 19]:
        paths.extend((ROOT / f"v{version}").glob("*.js"))
        paths.extend((ROOT / f"v{version}").glob("*.json"))
    paths.extend(
        [
            ROOT / "v18/atlas.py",
            ROOT / "v18/measure.py",
            ROOT / "v19/collect.py",
            ROOT / "v19/study.py",
        ]
    )
    h = hashlib.sha256()
    for p in sorted(paths):
        h.update(p.relative_to(ROOT).as_posix().encode())
        h.update(p.read_bytes())
    return h.hexdigest()[:16]


def pack(path, items):
    """Create a shareable file on disk. Nothing is automatically uploaded."""
    tmp = path.with_suffix(".tmp")
    with zipfile.ZipFile(
        tmp, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=3
    ) as z:
        for arc, src in items:
            z.write(src, arc)
    os.replace(tmp, path)
    print("Saved", path, flush=True)


def setup(key, work):
    original, provenance = obtain(key, work / "original")
    provenance["sha256"] = digest(original)
    write_json(original.with_suffix(".source.json"), provenance)
    cohort_dir = (
        work / "cohorts" / key / (provenance["sha256"][:16] + "-" + fingerprint())
    )
    cohort_dir.mkdir(parents=True, exist_ok=True)
    meta = cohort_dir / "source.json"
    cohort = cohort_dir / "cohort.json"
    audit = cohort_dir / "audit.json"
    if meta.is_file() and cohort.is_file() and audit.is_file():
        saved = json.loads(meta.read_text(encoding="utf-8"))
        if (
            saved["sha256"] != provenance["sha256"]
            or saved["cohortDigest"] != digest(cohort)
            or saved["auditDigest"] != digest(audit)
        ):
            raise ValueError(
                "A prepared file changed. Preserve the folder and choose a fresh workspace."
            )
        print("Validated saved cohort", key, flush=True)
    else:
        prepare(original, cohort_dir, key, include_secondary=key == "hca")
        gc.collect()
        provenance.update(
            cohortDigest=digest(cohort), auditDigest=digest(audit), engine=fingerprint()
        )
        write_json(meta, provenance)
    a = json.loads(audit.read_text(encoding="utf-8"))
    if (
        a["distinctObservations"] != a["retained"]
        or a["sha256"] != provenance["sha256"]
        or a["source"] != key
    ):
        raise ValueError("Invalid direct observation provenance")
    print(
        key,
        "selected cells",
        a["retained"],
        "donors",
        a["donors"],
        "primary flags",
        a["sourcePrimaryFlag"],
        flush=True,
    )
    print(
        "Annotation counts",
        {k: v["cells"] for k, v in a["programs"].items()},
        flush=True,
    )
    if not a["programs"]["GC"]["cells"]:
        print("No annotated GC B cells. GC persistence is unavailable.", flush=True)
    pack(
        work / ("LN-input-" + key + ".zip"),
        [(p.name, p) for p in [meta, cohort, audit]],
    )
    return cohort_dir


def complete(path, seed, source, signature):
    record = path / "complete.json"
    if not record.is_file():
        return False
    saved = json.loads(record.read_text())
    if set(saved.get("outputs", {})) != set(OUTPUTS):
        return False
    if (saved.get("seed"), saved.get("cohort"), saved.get("engine")) != (
        seed,
        source,
        signature,
    ):
        return False
    return all(
        (path / name).is_file() and digest(path / name) == sha
        for name, sha in saved["outputs"].items()
    )


def across_seeds(rows):
    """Report unavailable seeds explicitly, even if every evaluable seed passed."""
    tests = ("bulk_test", "B_test", "T_test", "multiple_B", "T_shape", "GC_shape")
    if not rows or len({r["seed"] for r in rows}) != len(rows):
        raise ValueError("Expected one decision per seed")
    result = {}
    for column in tests:
        votes = {value: [] for value in ("pass", "fail", "unavailable")}
        for row in rows:
            votes[row[column]].append(int(row["seed"]))
        if votes["fail"]:
            decision = "failed in at least one seed"
        elif votes["unavailable"]:
            decision = "incomplete evidence"
        else:
            decision = "passed all tested seeds"
        result[column] = {"result": decision, **votes}
    return result


def simulate(folder, seeds, node):
    cohort = folder / "cohort.json"
    source = digest(cohort)
    signature = fingerprint()
    for seed in seeds:
        run = folder / "runs" / f"full-{seed}"
        if complete(run, seed, source, signature):
            print("Validated completed seed", seed, flush=True)
            continue
        print("Running 10,080 minutes, seed", seed, flush=True)
        subprocess.run(
            [
                node,
                "v17/study.js",
                str(seed),
                "full",
                "10080",
                str(folder / "runs"),
                str(cohort),
            ],
            cwd=ROOT,
            check=True,
        )
        # Validate all snapshots before publishing the completion marker.
        times = [
            json.loads(l)["minute"]
            for l in (run / "run.jsonl").read_text().splitlines()
        ]
        if times != TIMES:
            raise ValueError("Missing time points")
        write_json(
            run / "complete.json",
            {
                "seed": seed,
                "cohort": source,
                "engine": signature,
                "outputs": {k: digest(run / k) for k in OUTPUTS},
            },
        )
    tables = summarize(folder, seeds)
    consensus = across_seeds(tables["decisions"].to_dict("records"))
    write_json(folder / "across-seeds.json", consensus)
    return tables


def cli():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--work",
        type=Path,
        default=Path("D:/2_/Lymphverve-v19")
        if sys.platform == "win32"
        else ROOT / "private/v19",
    )
    ap.add_argument("--studies", nargs="+", choices=STUDIES, default=STUDIES)
    ap.add_argument("--prepare-only", action="store_true")
    ap.add_argument("--node", default=shutil.which("node"))
    ap.add_argument("--seeds", nargs="+", type=int, default=SEEDS)
    args = ap.parse_args()
    if (
        len(set(args.studies)) != len(args.studies)
        or len(set(args.seeds)) != len(args.seeds)
        or any(s < 0 or s >= 2**31 for s in args.seeds)
    ):
        ap.error("Duplicate study or invalid seeds")
    work = args.work.resolve()
    work.mkdir(exist_ok=True, parents=True)
    print("Lymphverve was created by Hyeonjun Jeon (KAIST).")
    print("Local study folder", work, flush=True)
    ready = {}
    status = {}

    def save():
        write_json(work / "status.json", status)

    for key in args.studies:
        status[key] = {
            "stage": "preparing",
            "version": CATALOG[key]["dataset_version_id"],
        }
        save()
        try:
            ready[key] = setup(key, work)
            status[key].update(
                stage="prepared", folder=str(ready[key].relative_to(work))
            )
        except (
            OSError,
            KeyError,
            RuntimeError,
            ValueError,
            MemoryError,
            TypeError,
        ) as e:
            print(key, "could not be prepared", e, file=sys.stderr, flush=True)
            status[key].update(stage="preparation failed", error=type(e).__name__)
        save()
    if not args.prepare_only and ready:
        if not args.node:
            ap.error(
                "Prepared inputs are available. A supported node runtime is required for simulation."
            )
        version = subprocess.check_output([args.node, "--version"], text=True).strip()
        if tuple(map(int, version.lstrip("v").split(".")[:2])) < (22, 12):
            ap.error("Node.js 22.12 or newer is required.")
        finished = []
        for key, folder in ready.items():
            status[key].update(stage="simulating", seeds=list(args.seeds), node=version)
            save()
            try:
                simulate(folder, args.seeds, args.node)
                status[key]["stage"] = "complete"
                finished.append(key)
                shutil.copyfile(folder / "report.html", work / (key + "-report.html"))
            except (
                OSError,
                KeyError,
                RuntimeError,
                ValueError,
                MemoryError,
                subprocess.CalledProcessError,
            ) as e:
                status[key].update(stage="simulation failed", error=type(e).__name__)
                print("Incomplete simulation", key, e, file=sys.stderr, flush=True)
            save()
            if finished:
                pack(
                    work / "LN-results.zip",
                    [
                        (key + "/" + name, folder / name)
                        for key in finished
                        for name in SUMMARY
                    ]
                    + [("status.json", work / "status.json")],
                )
    bad = [
        k
        for k, s in status.items()
        if s["stage"] != ("prepared" if args.prepare_only else "complete")
    ]
    if bad:
        raise SystemExit(
            "Incomplete studies: "
            + ", ".join(bad)
            + ". See status.json. No pilot substitution was made."
        )
    print("Finished. No files were sent to an external service.", flush=True)


if __name__ == "__main__":
    cli()
