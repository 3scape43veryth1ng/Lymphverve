"""Read-only transfer checks. Unmatched exposures cannot validate transition rates."""

import argparse
import gzip
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

root = Path(__file__).resolve().parent
conditions = ["earlyRest", "earlyPulse"]
times = [48, 168]


def arrivals(run, key, out):
    prior = {}
    batches = defaultdict(list)
    totals = [0, 0]
    for i, kind, origin, visits, minute, index, state, anchor, pt in run["tracking"][
        "arrivals"
    ]:
        if i in prior:
            assert visits > 0 and prior[i] == (kind, index, anchor)
        prior[i] = (kind, index, anchor)
        source = (
            "return"
            if visits
            else "emigrant"
            if origin in ["thymus", "marrow"]
            else "reservoir"
        )
        if source == "emigrant":
            assert anchor is not None and anchor == pt and state == "Naive"
            totals[int(kind == "B")] += 1
        batches[kind, source].append((anchor, pt))
    end = run["rows"][-1]
    assert totals == [end["newAdmitT"], end["newAdmitB"]]
    for (kind, src), items in batches.items():
        a = np.asarray(items, dtype=float)
        out.append(
            [
                *key,
                kind,
                src,
                len(items),
                np.isfinite(a[:, 1]).sum(),
                *np.nanquantile(a[:, 1], [0.1, 0.5, 0.9]),
                int((np.abs(a[:, 0] - a[:, 1]) > 0.0001).sum()),
            ]
        )


def check_data(folder, out, partial):
    pbs = pd.read_csv(root.parent / "atlas/examples/visium_pbs.csv")
    xy = pbs[["x", "y"]].values
    xy = (xy - xy.mean(axis=0)) / np.max(np.abs(xy - xy.mean(axis=0)), axis=0)
    summaries = []
    spatial = []
    paths = []
    transitions = []
    reference = json.loads((root / "profiles.json").read_text())["profiles"]
    for arm in conditions:
        for F in [301, 302, 303, 304]:
            file = folder / f"{arm}-{F}.json.gz"
            if partial and not file.exists():
                continue
            with gzip.open(file, "rt") as fd:
                run = json.load(fd)
            assert run["cfg"]["early"] and run["arm"] == arm
            arrivals(run, [arm, F], summaries)
            sites = np.array(run["geometry"]["slots"])[:, :3]
            last = {}
            for f in run["snapshots"]:
                hour = f["minute"] // 60
                groups = defaultdict(list)
                current = {}
                for cell, details in zip(f["rows"], f["details"], strict=True):
                    pid, kind, _site, _clone, _gen, visits, origin = cell[:7]
                    idx, fate = details[:2]
                    base, score, parent, _entry = details[10:]
                    t = reference[idx][1]
                    assert (kind == 1) == (t == "B")
                    assert (base is None) == (score is None)
                    if parent is not None:
                        assert origin == "division" and parent != pid
                    if score is not None:
                        assert 0 <= score <= 1
                        groups[t, fate].append((base, score))
                    current[pid] = (idx, visits, fate, score)
                    if pid in last:
                        prev, visit, state, pt = last[pid]
                        assert prev == idx
                        if visits == visit:
                            transitions.append(
                                [
                                    arm,
                                    F,
                                    hour,
                                    t,
                                    state,
                                    fate,
                                    score - pt if pt is not None else np.nan,
                                ]
                            )
                last = current
                for (t, fate), vals in groups.items():
                    data = np.asarray(vals)
                    paths.append(
                        [
                            arm,
                            F,
                            hour,
                            t,
                            fate,
                            len(vals),
                            np.median(data[:, 0]),
                            np.median(data[:, 1]),
                            np.median(data[:, 1] - data[:, 0]),
                        ]
                    )
                if hour not in times:
                    continue
                xyz = sites[[cell[2] for cell in f["rows"]]]
                slab = np.abs(xyz[:, 2]) < 12
                dist, nei = cKDTree(xyz[slab, :2] / [246 * 0.36, 350 * 0.36]).query(
                    xy, k=25
                )
                nei = nei[dist[:, -1] < 0.45]
                value = np.asarray([[cell[1], *cell[8:]] for cell in f["rows"]])[slab][
                    nei
                ].mean(axis=1)
                for i, gene in enumerate(run["markers"][:-2]):
                    a = value[:, i + 1]
                    rho = (
                        spearmanr(value[:, 0], a).statistic
                        if np.ptp(a) > 1e-10
                        else np.nan
                    )
                    spatial.append([arm, F, hour, gene, len(a), rho])

    def write(rows, names, file):
        data = pd.DataFrame(rows, columns=names.split())
        data.to_csv(out / (file + ".csv"), index=False)
        return data

    write(
        summaries,
        "arm F type source entries usable p10 median p90 different",
        "entry-states",
    )
    write(
        paths,
        "arm F hour type fate n medianReference medianProjected medianChange",
        "pseudotime",
    )
    moves = pd.DataFrame(
        transitions, columns=["arm", "F", "hour", "type", "before", "after", "delta"]
    )
    moves.groupby(["arm", "F", "hour", "type", "before", "after"]).delta.agg(
        ["size", "count", "median"]
    ).reset_index().to_csv(out / "transition-pairs.csv", index=False)
    sim = write(spatial, "arm F hour gene locations rho", "simulated-space")
    if partial:
        return
    measured = pd.read_csv(out / "marker-space.csv")
    means = pd.read_csv(out / "marker-means.csv")
    h = pd.read_csv(out / "hourly.csv")

    def agree(obs, values):
        def consensus(x):
            if not np.all(np.isfinite(x)):
                return 0
            if np.all(x > 1e-9):
                return 1
            if np.all(x < -1e-9):
                return -1
            return 0

        a, b = consensus(obs), consensus(values)
        if not a:
            return "empirical unresolved"
        if not b:
            return "model unresolved"
        return "same" if a == b else "opposite"

    result = []
    for hour in times:
        sample = h[(h.minute == hour * 60) & h.arm.isin(conditions)]
        for (lineage, gene), z in means.groupby(["lineage", "gene"]):
            m = z.set_index("batch")["mean"]
            empirical = np.array([m[0] - m[3], m[1] - m[3]])
            a = sample.pivot(index="F", columns="arm", values=lineage + "_" + gene)
            change = (a.earlyPulse - a.earlyRest).to_numpy()
            assert len(change) == 4
            result.append(
                [hour, lineage, gene, *empirical, *change, agree(empirical, change)]
            )
        for gene, z in measured[measured.section != "PBS"].groupby("gene"):
            observed = z.sort_values("section").rho.to_numpy()
            predicted = (
                sim[(sim.arm == "earlyPulse") & (sim.hour == hour) & (sim.gene == gene)]
                .sort_values("F")
                .rho.to_numpy()
            )
            assert len(observed) == 2 and len(predicted) == 4
            result.append(
                [
                    hour,
                    "spatial",
                    gene,
                    *observed,
                    *predicted,
                    agree(observed, predicted),
                ]
            )
    write(
        result,
        "hour comparison gene MSa MSb F301 F302 F303 F304 direction",
        "concordance",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, default=root / "runs")
    parser.add_argument("--out", type=Path, default=root / "results")
    parser.add_argument("--partial", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    check_data(args.runs, args.out, args.partial)
