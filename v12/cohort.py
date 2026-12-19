"""Describe the same pre-challenge residents without treating re-entry as continuous motion."""

import argparse
import csv
import gzip
import json
import math
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROTOCOL = json.loads((HERE / "protocol.json").read_text())
START = PROTOCOL["challenge"]["start"]


def load(folder, arm, bank):
    with gzip.open(folder / f"{arm}-{bank}-0.json.gz", "rt") as handle:
        run = json.load(handle)
    if run["cfg"]["F"] != bank or run["arm"] != arm or run["stream"] != 0:
        raise ValueError("Mismatched case")
    return run


def table(path, rows):
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def early(run):
    row = next(r for r in run["rows"] if r["minute"] == 18 * 60)
    arm, bank = run["arm"], run["cfg"]["F"]
    keys = (
        "minute",
        "T",
        "B",
        "admitT",
        "exitsT",
        "deathsT",
        "admitB",
        "exitsB",
        "deathsB",
    )
    return dict(
        key=f"{arm}-{bank}-0",
        F=bank,
        arm=arm,
        **{k: row[k] for k in keys},
        accessT=row["sinusMinT"] / row["cellMinT"],
        accessB=row["sinusMinB"] / row["cellMinB"],
        innerB=row["innerB"],
        outerB=row["outerB"],
    )


def snapshot(run, hour):
    rows = next(f["rows"] for f in run["snapshots"] if f["minute"] == hour * 60)
    by_id = {a[0]: a for a in rows}
    if len(rows) != len(by_id):
        raise ValueError("Duplicate ID")
    return by_id


def follow(run, cohort, hour):
    frame, markers = snapshot(run, hour), run["markers"]
    xyz = run["geometry"]["slots"]
    for uid, base in cohort.items():
        a = frame.get(uid)
        same = a is not None and a[5] == base[5]
        if a and (a[1] != base[1] or a[3] != base[3] or a[5] < base[5]):
            raise ValueError("Invalid lineage, clone or visit history")
        pos = xyz[a[2]][:3] if a else (None,) * 3
        start = xyz[base[2]][:3]
        yield dict(
            F=run["cfg"]["F"],
            arm=run["arm"],
            hour=hour,
            lineage="TB"[base[1]],
            id=uid,
            clone=base[3],
            origin=base[6],
            visitAtStart=base[5],
            visit=a[5] if a else None,
            status=("same" if same else "reentered" if a else "absent"),
            x=pos[0],
            y=pos[1],
            z=pos[2],
            net_um=round(math.dist(start, pos), 4) if same else None,
            hops=a[7] - base[7] if same else None,
            divisions=a[4] - base[4] if a else None,
            **dict(zip(markers, a[8:] if a else [None] * len(markers), strict=True)),
        )


def summarize(rest, pulse, cells, lineage, group, bank, hour):
    keep = [
        uid for uid in cells if rest[uid]["status"] == pulse[uid]["status"] == "same"
    ]
    row = {
        "F": bank,
        "hour": hour,
        "lineage": lineage,
        "group": group,
        "n": len(cells),
        "pairedContinuous": len(keep),
    }
    for arm, x in (("rest", rest), ("pulse", pulse)):
        row[arm + "Present"] = sum(x[uid]["status"] != "absent" for uid in cells)
        row[arm + "SameVisit"] = sum(x[uid]["status"] == "same" for uid in cells)
        row[arm + "MedianUm"] = (
            statistics.median(x[uid]["net_um"] for uid in keep) if keep else None
        )
        for k in ("Cd69", "Ccr7", "Cxcr5", "S1pr1", "Mki67", "Irf4"):
            row[arm + k] = statistics.mean(x[uid][k] for uid in keep) if keep else None
    return row


def analyze(folder, out):
    out.mkdir(parents=True, exist_ok=True)
    early_rows, summaries = [], []
    with gzip.open(
        out / "resident-cells.csv.gz", "wt", newline="", encoding="utf-8"
    ) as handle:
        writer = None
        for bank in PROTOCOL["F"]:
            rest, pulse = (load(folder, k, bank) for k in ("rest", "pulse"))
            early_rows.extend((early(rest), early(load(folder, "mixed", bank))))
            cohort = snapshot(rest, START)
            if (
                cohort != snapshot(pulse, START)
                or rest["geometry"] != pulse["geometry"]
                or rest["markers"] != pulse["markers"]
            ):
                raise ValueError("Pre-challenge populations or geometry differ")
            for hour in (
                START,
                START + 6,
                START + 12,
                START + 24,
                START + 48,
                PROTOCOL["hours"],
            ):
                ref, trial = (
                    {a["id"]: a for a in follow(run, cohort, hour)}
                    for run in (rest, pulse)
                )
                if writer is None:
                    writer = csv.DictWriter(
                        handle, fieldnames=list(next(iter(ref.values())))
                    )
                    writer.writeheader()
                for arm in (ref, trial):
                    writer.writerows(arm.values())
                for lineage in "TB":
                    ids = [i for i in trial if trial[i]["lineage"] == lineage]
                    groups = {"all": ids}
                    if hour > START:
                        # Exploratory stratum defined after exposure. Not a treatment-effect estimator.
                        groups["activeInPulse"] = [
                            i for i in ids if (trial[i]["Cd69"] or 0) > 0.2
                        ]
                    for group, subset in groups.items():
                        summaries.append(
                            summarize(ref, trial, subset, lineage, group, bank, hour)
                        )
    table(out / "matched-18h.csv", early_rows)
    table(out / "resident-summary.csv", summaries)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, default=HERE / "runs")
    parser.add_argument("--out", type=Path, default=HERE / "results")
    args = parser.parse_args()
    analyze(args.runs, args.out)
