"""Summarize all matched trajectories. No selected runs or pooled spot tests."""

import sys, json, gzip, csv
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest

root = Path(__file__).resolve().parent
data = Path(sys.argv[1])
preview = "--partial" in sys.argv
dest = root / "results"
dest.mkdir(exist_ok=True)
plan = json.loads((root / "protocol.json").read_text())
experiments = [
    ("baseline", ["v5"], "baseline"),
    ("mechanism", ["freeze", "blind", "off"], "mechanism"),
    ("development", plan["development"], "exploration"),
    ("validation", plan["primary"], "validation"),
    ("sensitivity", plan["sensitivity"], "sensitivity_seeds"),
]
ext = json.loads((root / "extension.json").read_text())
plan["larger_seeds"] = ext["seeds"]
experiments.append(("extension", ext["arms"], "larger_seeds"))
series = []
events = []
regions = []
measurements = []
verification = {}
for phase, arms, group in experiments:
    for a in arms:
        for seed in plan[group]:
            name = f"{a}-{seed}"
            p = data / "scores" / (name + ".json")
            if not p.exists() and preview:
                continue
            d = json.loads(p.read_text())
            assert (a, seed) == (d["arm"], d["seed"])
            end = (
                1200
                if (phase == "validation" and a in plan["secondary"])
                or phase == "extension"
                else 600
            )
            assert len(d["series"]) == end // 10 + 1
            if not preview:
                raw = json.load(gzip.open(data / "raw" / (name + ".gz")))
                assert all(
                    h["tEver"] == h["bEver"] == h["antigen"] == 0
                    for h in raw["history"]
                )
                assert all(len(q["nodes"]) == d["summary"]["nF"] for q in raw["frames"])
                family = (seed, d["config"]["size"])
                v0 = (raw["sites"], raw["nodes"], raw["edges"], raw["frames"][0]["uid"])
                assert verification.setdefault(family, v0) == v0
                if phase == "mechanism":
                    ref = json.load(gzip.open(data / "raw" / f"v5-{seed}.gz"))
                    assert raw["frames"][:25] == ref["frames"][:25]
            measurements.append(dict(phase=phase, arm=a, seed=seed, **d["summary"]))
            events.extend(dict(phase=phase, **e) for e in d["events"])
            for v in d["series"]:
                base = dict(phase=phase, arm=a, seed=seed, minute=v["minute"])
                regions.extend(dict(**base, **r) for r in v["regions"])
                for cut, m in zip([65, 70, 75], v["stats"]):
                    series.append(
                        dict(
                            **base,
                            cut=cut,
                            fdc=v["fdc"],
                            excess=v["excess"],
                            face=v["face"],
                            faceGiant=v["faceGiant"],
                            **m,
                        )
                    )
df = pd.DataFrame(series)
ev = pd.DataFrame(events)
reg = pd.DataFrame(regions)
end = df[df.minute.isin([600, 1200])].copy()
end["two"] = end["count"].ge(2).astype(int)
end["two30"] = end["fdc30"].ge(2).astype(int)
end["through"] = ((end.minute == 1200) & (end.minutes >= 600)).astype(int)
assert not end.duplicated(["arm", "seed", "cut", "minute"]).any()
if not preview:
    assert len(measurements) == 181
    legacy = df[(df.phase == "baseline") & (df.cut == 70)]
    archived = pd.read_csv(root.parent / "naive/results/series.csv").query(
        'arm=="m_rest"'
    )
    match = legacy.merge(archived, on=["seed", "minute"], suffixes=["", "_v5"])
    assert (
        len(match) == 366
        and np.allclose(match.excess, match.Bexcess)
        and (match.old30 == match.persistent).all()
        and (match.candidate == match.candidate_v5).all()
    )
g = end.groupby(["phase", "arm", "cut", "minute"], sort=False)
out = g.agg(
    n=("seed", "size"),
    stable=("stable", "sum"),
    through=("through", "sum"),
    giant=("giant", "sum"),
    two=("two", "sum"),
    two30=("two30", "sum"),
    pairNow=("pairs", lambda v: int((v > 0).sum())),
    meanShare=("share", "mean"),
    meanCount=("count", "mean"),
    meanArea=("area", "mean"),
    meanExcess=("excess", "mean"),
    meanFDC=("fdc", "mean"),
    faceGiant=("faceGiant", "sum"),
).reset_index()
for name, v in [
    ("series", df),
    ("end", end),
    ("events", ev),
    ("regions", reg),
    ("summary", out),
    ("tissue", pd.DataFrame(measurements)),
]:
    v.to_csv(
        dest / (name + ".csv"), encoding="utf-8-sig", index=False, float_format="%.9g"
    )
print(out.query("cut==70").round(3).to_string(index=False))


def records(x):
    return json.loads(x.to_json(orient="records", double_precision=6))


summary = {"stats": records(out), "validation": records(end[end.phase == "validation"])}
tests = []
for stage, basearm, newarm in [
    ("validation", "v5", "strong"),
    ("extension", "bigV5", "larger"),
]:
    for t in [600, 1200]:
        for metric in ["giant", "stable", "two", "through"]:
            if metric == "through" and t == 600:
                continue
            a = end.query("phase==@stage and cut==70 and minute==@t").pivot(
                index="seed", columns="arm", values=metric
            )
            if not set([basearm, newarm]) <= set(a):
                continue
            x = a[newarm] - a[basearm]
            n = int(x.count())
            p = int((x > 0).sum())
            m = int((x < 0).sum())
            tests.append(
                dict(
                    phase=stage,
                    minute=t,
                    metric=metric,
                    n=n,
                    higher=p,
                    lower=m,
                    pairedDifference=x.mean(),
                    pExact=binomtest(p, p + m).pvalue if p + m else 1,
                )
            )
print(tests)
pd.DataFrame(tests).to_csv(dest / "paired.csv", index=False)
(dest / "study.json").write_text(json.dumps(summary, separators=(",", ":")))
