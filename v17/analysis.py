"""Score complete trajectories and estimate the contribution of population depletion."""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
folder = ROOT / "results"
sys.path.insert(0, str(ROOT.parent / "v16"))
import analyze as metrics

long_runs = {"full", "residual", "doubleNetwork", "combined"}
short_runs = {
    "noS2",
    "noHelp",
    "noSubtypes",
    "halfArea",
    "doubleFlow",
    "lowBlood",
    "highBlood",
    "sparse",
}
seeds = metrics.seeds


def check():
    rows = []
    for arm in sorted(long_runs | short_runs):
        for seed in sorted(seeds):
            d = folder / f"{arm}-{seed}"
            records = [
                json.loads(line) for line in (d / "run.jsonl").read_text().splitlines()
            ]
            assert records[-1]["minute"] == (10080 if arm in long_runs else 1440), d
            assert (d / "cohort.json.gz").is_file()
            assert metrics.read(d / "map-0.json.gz") == metrics.read(
                folder / f"full-{seed}" / "map-0.json.gz"
            )
            start = records[0]
            assert [r["minute"] for r in records] == [0, 60, 180] + list(
                range(360, records[-1]["minute"] + 1, 360)
            )
            for r in records:
                p = r["phys"]
                assert r["arm"] == arm and r["seed"] == seed
                assert (
                    r["resident"]
                    == start["resident"]
                    + r["entered"]
                    + p["divisions"]
                    - r["out"]
                    - r["loss"]
                )
                assert p["divisions"] == r["births"] and (
                    arm in {"residual", "combined"} or p["divisions"] == 0
                )
                basal = (
                    start["GC"] + p["divisions"] - p["gcLoss"] - p["gcExit"] - r["GC"]
                )
                assert basal >= 0
                counts = np.asarray(metrics.read(d / f"map-{r['minute']}.json.gz"))
                assert list(counts.sum(axis=1)) == [
                    r[k] for k in ["B", "T", "GC", "resident"]
                ]
                assert (counts[0] >= counts[2]).all() and (
                    counts[3] >= counts[0] + counts[1]
                ).all()
                flat = {
                    k: v
                    for k, v in p.items()
                    if k not in ["expected", "delivered", "means"]
                }
                rows.append(
                    dict(
                        arm=arm,
                        seed=seed,
                        minute=r["minute"],
                        **flat,
                        **p["means"],
                        otherGcLoss=basal,
                        passed=sum(p["delivered"]),
                        contacted=sum(e["presented"] for e in r["events"]),
                        rolled=sum(e["rolled"] for e in r["events"]),
                        admitted=r["HEV"],
                        **dict(
                            zip(
                                ["passB", "passT", "passNK"],
                                p["delivered"],
                                strict=True,
                            )
                        ),
                    )
                )
    pd.DataFrame(rows).to_csv(
        folder / "mechanisms.csv", index=False, float_format="%.9g"
    )


def strata(a):
    b, t, g, n = np.asarray(a, dtype=int)
    return np.array([b - g, t, g, n - b - t])


def thin(initial, sizes, rng):
    # Fixed initial locations for this diagnostic only. Rare excess draws use the initial empirical distribution.
    def change(a, n):
        if n <= a.sum():
            return rng.multivariate_hypergeometric(a, n)
        return a + rng.multinomial(n - a.sum(), a / a.sum())

    b, t, g, o = [change(a, n) for a, n in zip(initial, sizes, strict=True)]
    return np.array([b + g, t, g, b + t + g + o])


def primary(a):
    b, t, g, n = (metrics.smooth @ np.asarray(a).T).T
    return [
        metrics.components((z >= k) & (n >= 12))
        for z, k in [(b / np.maximum(1, n), 0.55), (t / np.maximum(1, n), 0.55), (g, 2)]
    ]


def dilution(reps=100):
    rng = np.random.default_rng(20260317)
    rows = []
    for arm in sorted(long_runs):
        for seed in sorted(seeds):
            d = folder / f"{arm}-{seed}"
            a = np.asarray(metrics.read(d / "map-0.json.gz"))
            orig = primary(a)
            assert all(
                np.array_equal(x, y)
                for x, y in zip(
                    orig,
                    [m for (_, _, main), m in metrics.regions(a) if main],
                    strict=True,
                )
            )
            for day in (1, 3, 7):
                final = np.asarray(metrics.read(d / f"map-{1440 * day}.json.gz"))
                obs = primary(final)
                sizes = strata(final).sum(axis=1)
                reference = strata(a)
                simulated = []
                for _ in range(reps):
                    sample = thin(reference, sizes, rng)
                    assert (sample.sum(axis=1) == final.sum(axis=1)).all()
                    simulated.append(
                        [
                            metrics.describe(x, y)["dice"]
                            for x, y in zip(orig, primary(sample), strict=True)
                        ]
                    )
                for j, k in enumerate(["B", "T", "GC"]):
                    null = np.asarray(simulated)[:, j]
                    inside = orig[j] > 0
                    amount = final[j].sum()
                    rows.append(
                        {
                            "arm": arm,
                            "seed": seed,
                            "day": day,
                            "population": k,
                            "observed": metrics.describe(orig[j], obs[j])["dice"],
                            "null_mean": null.mean(),
                            "null_p05": np.quantile(null, 0.05),
                            "null_p95": np.quantile(null, 0.95),
                            "reps": reps,
                            "initial_voxel_share": inside.mean(),
                            "initial_cell_share": a[j][inside].sum() / a[j].sum(),
                            "final_cell_share": final[j][inside].sum() / amount
                            if amount
                            else np.nan,
                            "final_agents": amount,
                        }
                    )
    pd.DataFrame(rows).to_csv(folder / "dilution.csv", index=False, float_format="%.9g")


def main():
    check()
    metrics.long_runs = long_runs
    metrics.short_runs = short_runs
    # Run lengths and exact completeness are verified by check() above for this design.
    metrics.main(folder, True)
    table = pd.read_csv(folder / "timeseries.csv")
    table = table.drop(columns="phys")
    table.to_csv(folder / "timeseries.csv", index=False, float_format="%.9g")
    assert (
        len(pd.read_csv(folder / "cohort.csv")) == len(long_runs) * len(seeds) * 3 * 8
    )
    assert len(pd.read_csv(folder / "decisions.csv")) == len(long_runs) * len(seeds)
    # Publish a small set of aggregate endpoints with the study, without any donor records.
    times = table[table.minute.isin([1440, 10080])][
        [
            "arm",
            "seed",
            "minute",
            "resident",
            "volume",
            "B",
            "T",
            "GC",
            "Tfh",
            "HEV",
            "DCin",
            "births",
            "out",
            "loss",
        ]
    ]
    keys = ["arm", "seed", "minute"]
    endpoints = times.merge(
        pd.read_csv(folder / "mechanisms.csv")[
            keys
            + [
                "A",
                "Q",
                "passed",
                "contacted",
                "rolled",
                "gcExit",
                "gcLoss",
                "otherGcLoss",
                "fdc",
                "trc",
            ]
        ],
        on=keys,
        validate="one_to_one",
    )
    structure = pd.read_csv(folder / "structure.csv")
    for name in ["B", "T", "GC"]:
        cols = ["initial_foci", "foci", "matched_foci", "dice"]
        subset = structure[structure.primary & (structure.population == name)][
            keys + cols
        ]
        endpoints = endpoints.merge(
            subset.rename(columns={k: name + "_" + k for k in cols}),
            on=keys,
            validate="one_to_one",
        )
    assert len(endpoints) == len(seeds) * (2 * len(long_runs) + len(short_runs))
    endpoints.to_csv(folder / "outcomes.csv", index=False, float_format="%.9g")
    # B lineage ledgers use distinct inflow and local birth columns.
    lineage = pd.read_csv(folder / "lineage.csv")
    lineage = lineage.merge(table[keys + ["births"]], on=keys, validate="many_to_one")
    lineage.loc[lineage.group != "B", "births"] = 0
    start = lineage.groupby(["arm", "seed", "group"]).resident.transform("first")
    assert (
        lineage.resident
        == start + lineage.inflow + lineage.births - lineage.outflow - lineage.loss
    ).all()
    lineage.to_csv(folder / "lineage.csv", index=False)
    dilution()
    print(
        "Checked",
        len(table),
        "snapshots of",
        len(seeds) * (len(long_runs) + len(short_runs)),
        "runs.",
    )


if __name__ == "__main__":
    main()
