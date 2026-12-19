"""Read-only reproducible comparisons. No endpoint feeds the integrator."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.sparse import coo_matrix, eye
from scipy.sparse.csgraph import connected_components

ROOT = Path(__file__).resolve().parent
seeds = {301, 302, 303}
long_runs = {"oldEntry", "reference"}
short_runs = {
    "old3d",
    "closedCortex",
    "halfCortex",
    "sharedLEC",
    "narrow",
    "noS1P",
    "noReceptor",
    "noFlow",
    "noPNAd",
}
domain = json.loads((ROOT.parent / "v15/volume.json").read_text())
n = len(domain["xy"])
i, j = np.array(domain["edges"]).T
adj = coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n)).tocsr()
adj = adj + adj.T
smooth = eye(n) + 0.5 * adj


def read(path):
    with gzip.open(path) as f:
        return json.load(f)


def components(mask):
    """Label face-connected regions of six or more voxels in material space."""
    labels = np.zeros(n, dtype=int)
    if mask.any():
        _k, ids = connected_components(adj[mask][:, mask], directed=False)
        kept = np.bincount(ids) >= 6
        labels[mask] = (np.cumsum(kept) * kept)[ids]
    return labels


def describe(a, b):
    # Maximum total intersection-over-union over one-to-one pairs. A merger
    # cannot preserve multiple original foci. Empty endpoints have zero overlap.
    old, final = a.max(), b.max()
    hist = np.bincount(a * (final + 1) + b, minlength=(old + 1) * (final + 1)).reshape(
        old + 1, final + 1
    )
    overlap = hist[1:, 1:]
    x = hist.sum(1)[1:]
    y = hist.sum(0)[1:]
    iou = overlap / (x[:, None] + y[None, :] - overlap)
    ids = linear_sum_assignment(iou, maximize=True)
    matches = int((iou[ids] >= 0.25).sum())
    return {
        "initial_foci": old,
        "foci": final,
        "matched_foci": matches,
        "matched_fraction": matches / old if old else np.nan,
        "dice": 2 * overlap.sum() / (x.sum() + y.sum())
        if x.sum() + y.sum()
        else np.nan,
        "largest": y.max(initial=0),
        "voxels": y.sum(),
        "original_voxels": x.sum(),
    }


def regions(raw):
    # GC is a proxy abundance. It is not a functional center label.
    b, t, g, total = (smooth @ np.array(raw).T).T
    for name, values, levels in [
        ("B", b / np.maximum(1, total), (0.55, 0.50, 0.60)),
        ("T", t / np.maximum(1, total), (0.55, 0.50, 0.60)),
        ("GC", g, (2, 1.5, 2.5)),
    ]:
        for z, threshold in enumerate(levels):
            mask = (values >= threshold) & (total >= 12)
            yield (name, threshold, z == 0), components(mask)


def inspect_cohort(dirpath):
    # All first-day entrants have at least six days of follow-up in the long runs.
    # Loss is competing. Those without an event stay in the risk denominator.
    data = read(dirpath / "cohort.json.gz")
    assert data["minutes"] == 10080
    obs = pd.DataFrame(data["cohort"], columns=data["columns"])
    for label, ids in [("B", [0]), ("T", [1, 2, 3, 4]), ("NK", [6])]:
        sub = obs[obs.group.isin(ids)]
        assert len(sub) > 0
        first = sub.firstProbe - sub.HEVarrival
        exit_age = (sub.lastSeen - sub.HEVarrival).where(sub.outcome == "drained")
        loss_age = (sub.lastSeen - sub.HEVarrival).where(sub.outcome == "loss")

        def quantile(a, p):
            k = int(np.ceil(p * len(a))) - 1
            return a.sort_values().iloc[k]

        for age in (60, 180, 360, 720, 1440, 2880, 4320, 8640):
            yield {
                "arm": data["arm"],
                "seed": data["seed"],
                "lineage": label,
                "n": len(sub),
                "age_min": age,
                "probed": (first <= age).mean(),
                "exited": (exit_age <= age).mean(),
                "lost": (loss_age <= age).mean(),
                "median_probe_min": quantile(first, 0.5),
                "median_exit_min": quantile(exit_age, 0.5),
            }


def main(folder, partial):
    summaries, shapes, events, profiles, followup = [], [], [], [], []
    seen = set()
    for file in sorted(folder.glob("*/run.jsonl")):
        if not file.stat().st_size:
            continue
        history = [json.loads(line) for line in file.read_text().splitlines()]
        arm = history[0]["arm"]
        if arm not in long_runs | short_runs:
            continue
        seed = history[0]["seed"]
        if not partial:
            assert history[-1]["minute"] == (10080 if arm in long_runs else 360), file
        seen.add((arm, seed))
        original = dict(regions(read(file.parent / "map-0.json.gz")))
        for row in history:
            stamp = {"arm": arm, "seed": seed, "minute": row["minute"]}
            for line, e in zip(["B", "T", "NK"], row.pop("events", [])):
                events.append({**stamp, "lineage": line, **e})
            for name, count, (inflow, outflow, loss) in zip(
                [
                    "B",
                    "CD4",
                    "CD8",
                    "T",
                    "Treg",
                    "Plasma",
                    "NK",
                    "Myeloid",
                    "DC",
                    "Stroma",
                    "Endothelium",
                    "Other",
                ],
                row.pop("counts"),
                row.pop("byGroup"),
                strict=True,
            ):
                profiles.append(
                    dict(
                        **stamp,
                        group=name,
                        resident=count,
                        inflow=inflow,
                        outflow=outflow,
                        loss=loss,
                    )
                )
            summaries.append(row)
            raw = read(file.parent / f"map-{row['minute']}.json.gz")
            for (name, cut, primary), mask in regions(raw):
                result = describe(original[name, cut, primary], mask)
                shapes.append(
                    dict(**stamp, population=name, level=cut, primary=primary, **result)
                )
        if (
            arm in long_runs
            and history[-1]["minute"] == 10080
            and (file.parent / "cohort.json.gz").exists()
        ):
            followup.extend(inspect_cohort(file.parent))
    if not partial:
        assert seen == {(k, i) for k in long_runs | short_runs for i in seeds}
        assert len(followup) == 2 * 3 * 3 * 8
    tables = {
        "timeseries": summaries,
        "structure": shapes,
        "portals": events,
        "lineage": profiles,
        "cohort": followup,
    }
    if (folder / "matched.json").exists():
        diag = pd.DataFrame(json.loads((folder / "matched.json").read_text()))
        for key in [
            "sectionNear",
            "volumeNear",
            "sectionGate",
            "volumeGate",
            "old200",
            "new200",
        ]:
            diag[key] /= diag.eligible
        tables["matched_gates"] = diag
        print(
            diag.groupby(["window", "whole"])
            .mean(numeric_only=True)
            .round(5)
            .to_string()
        )
    df = pd.DataFrame(summaries)
    assert not df.error.abs().max() and df.tracerError.abs().max() < 1e-8
    shapes = pd.DataFrame(shapes)
    decisions = []
    for (arm, seed), rows in df[df.arm.isin(long_runs)].groupby(["arm", "seed"]):
        if rows.minute.max() != 10080:
            continue
        last = rows[rows.minute >= 7200]
        result = {"arm": arm, "seed": seed}
        for name in ["resident", "volume", "B", "T", "GC"]:
            relative = last[name] / rows[name].iloc[0]
            drift = np.polyfit(last.minute / 1440, relative, 1)[0]
            result[name + "_ratio"] = relative.iloc[-1]
            result[name + "_drift_per_day"] = drift
            result[name + "_pass"] = bool(
                relative.between(0.90, 1.10).all() and abs(drift) <= 0.02
            )
        result["bulk_pass"] = result["resident_pass"] and result["volume_pass"]
        for name in ["B", "T", "GC"]:
            rows_s = shapes[
                (shapes.arm == arm)
                & (shapes.seed == seed)
                & (shapes.minute >= 7200)
                & shapes.primary
                & (shapes.population == name)
            ]
            result[name + "_shape_pass"] = bool(
                ((rows_s.dice >= 0.5) & (rows_s.matched_fraction >= 0.5)).all()
            )
        decisions.append(result)
    tables["decisions"] = decisions
    for name, data in tables.items():
        pd.DataFrame(data).to_csv(
            folder / (name + ".csv"), index=False, float_format="%.9g"
        )
    print(
        df[df.minute.isin([0, 360, 1440, 4320, 7200, 10080])]
        .groupby(["arm", "minute"])[
            [
                "resident",
                "volume",
                "HEV",
                "out",
                "loss",
                "B",
                "T",
                "GC",
                "rBplasma",
                "rT",
                "rGC",
            ]
        ]
        .mean()
        .round(4)
        .to_string()
    )
    print(
        shapes[
            shapes.arm.isin(long_runs)
            & shapes.primary
            & shapes.minute.isin([0, 360, 1440, 4320, 10080])
        ]
        .groupby(["arm", "minute", "population"])[
            ["foci", "matched_foci", "dice", "largest"]
        ]
        .mean()
        .round(3)
        .to_string()
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--folder", type=Path, default=ROOT / "results")
    parser.add_argument("--partial", action="store_true")
    args = parser.parse_args()
    main(args.folder, args.partial)
