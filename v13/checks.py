"""Model to data comparisons. Histology, identity pairs and temporal outcomes are distinct."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

root = Path(__file__).resolve().parent


def read(p):
    with gzip.open(p, "rt") as f:
        return json.load(f)


def coords(result, frame):
    if "geometry" in result:
        return {
            a[0]: (a[1], np.asarray(result["geometry"]["slots"][a[2]][:3]))
            for a in frame["rows"]
        }
    return {
        a[0]: (a[1], np.array(a[2:5]) * 0.36 / frame["scale"])
        for a in frame["rows"]
        if a[1] < 2
    }


def first_hour(folder, out):
    rows = []
    for F in [301, 302]:
        fine = read(folder / f"emergence-baseline-{F}-301-401.json.gz")
        hybrid = read(folder / f"hybrid-{F}.json.gz")
        ref = coords(fine, fine["samples"][0])
        for case, record, frames, obs in [
            ("2s", fine, fine["samples"], fine["records"]),
            ("hybrid", hybrid, hybrid["snapshots"], hybrid["rows"]),
        ]:
            a, b = coords(record, frames[0]), coords(record, frames[-1])
            assert set(a) == set(ref)
            assert all(
                a[i][0] == ref[i][0] and np.allclose(a[i][1], ref[i][1], atol=0.002)
                for i in ref
            )
            for t, key in enumerate("TB"):
                d = [
                    np.linalg.norm(a[i][1] - b[i][1])
                    for i in set(a) & set(b)
                    if a[i][0] == t
                ]
                before = obs[0]
                end = obs[-1]
                rows.append(
                    [
                        case,
                        F,
                        key,
                        before[key],
                        end[key],
                        end[("entered" if case == "2s" else "admit") + key],
                        end[("exited" if case == "2s" else "exits") + key],
                        end.get("deaths" + key, 0),
                        end["volume"],
                        len(d),
                        np.median(d),
                    ]
                )
    pd.DataFrame(
        rows,
        columns=[
            "engine",
            "F",
            "type",
            "initial",
            "final",
            "entered",
            "exited",
            "death",
            "volume",
            "matched",
            "medianDisplacement_um",
        ],
    ).to_csv(out / "matched-engines.csv", index=False)


def compare(runs, out):
    pbs = pd.read_csv(root.parent / "atlas/examples/visium_pbs.csv")
    xy = pbs[["x", "y"]].values
    xy = (xy - xy.mean(axis=0)) / np.max(np.abs(xy - xy.mean(axis=0)), axis=0)
    held = ((pbs.Ms4a1 + 1) / (pbs.Ms4a1 + pbs.Cd3e + 2)).values
    rows = []
    domains = []
    distances = []
    for path in sorted(runs.glob("*.json.gz")):
        d = read(path)
        arm, F = d["arm"], d["cfg"]["F"]
        sites = np.array(d["geometry"]["slots"])[:, :3]
        nodes = np.array(d["geometry"]["nodes"])
        for f in d["snapshots"]:
            a = np.array([r[:3] for r in f["rows"]])
            ids = a[:, 2]
            b = a[:, 1]
            pos = sites[ids]
            hour = f["minute"] // 60
            fates = np.array([x[1] for x in f["details"]])
            gc = pos[fates == "GC B"]
            tfh = pos[fates == "Tfh"]
            fdc = nodes[np.asarray(f["fdc"]) >= 0.5]
            clusters = largest = 0
            if len(gc):
                tree = cKDTree(gc)
                n, comp = connected_components(
                    tree.sparse_distance_matrix(tree, 16, output_type="coo_matrix"),
                    directed=False,
                )
                for j in range(n):
                    group = gc[comp == j]
                    largest = max(largest, len(group))
                    if (
                        len(group) >= 10
                        and len(tfh)
                        and len(fdc)
                        and cKDTree(group).query(tfh)[0].min() <= 22
                        and cKDTree(group).query(fdc)[0].min() <= 22
                    ):
                        clusters += 1
            domains.append([arm, F, hour, len(gc), len(tfh), largest, clusters])
            if hour not in [0, 24, 36, 48, 72, 168]:
                continue
            slab = np.abs(pos[:, 2]) < 12
            measure = pos[slab, :2] / np.array([246 * 0.36, 350 * 0.36])
            distance, index = cKDTree(measure).query(xy, k=25)
            keep = distance[:, -1] < 0.45
            local = b[slab][index].mean(axis=1)
            rho = spearmanr(local[keep], held[keep]).statistic
            flipped = -1 * xy
            neg = b[slab][cKDTree(measure).query(flipped, k=25)[1]].mean(axis=1)
            rows.append(
                [
                    arm,
                    F,
                    hour,
                    keep.sum(),
                    rho,
                    spearmanr(neg[keep], held[keep]).statistic,
                ]
            )
            # Simulated distance is a 3D wall clearance. This is not a 2D distance to a sequenced LEC.
            wall = np.maximum(0, np.array(f["wall"])[ids])
            for t, kind in enumerate("TB"):
                distances.append(
                    [arm, F, hour, kind, *np.quantile(wall[b == t], [0.1, 0.5, 0.9])]
                )
    for fn, data, labels in [
        (
            "registered",
            rows,
            ["arm", "F", "hour", "spots", "rho_Ms4a1_Cd3e", "rotated180"],
        ),
        (
            "gc-neighborhoods",
            domains,
            ["arm", "F", "hour", "GCB", "Tfh", "largest", "foci"],
        ),
        (
            "wall",
            distances,
            ["arm", "F", "hour", "type", "p10_um", "median_um", "p90_um"],
        ),
    ]:
        pd.DataFrame(data, columns=labels).to_csv(out / (fn + ".csv"), index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, default=root / "runs")
    parser.add_argument("--out", type=Path, default=root / "results")
    parser.add_argument("--fine", type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    if args.fine:
        first_hour(args.fine, args.out)
    compare(args.runs, args.out)
