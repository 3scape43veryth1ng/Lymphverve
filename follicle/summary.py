"""Aggregate the five seeds and keep contrasts paired. Python 3 standard library."""

from pathlib import Path
from statistics import mean, stdev, median
import csv

p = Path(__file__).resolve().parent / "examples"


def rows(key):
    return list(csv.DictReader((p / (key + ".csv")).open(encoding="utf-8-sig")))


end = rows("end")


def collect(name):
    return sorted([r for r in end if r["arm"] == name], key=lambda r: int(r["seed"]))


arms = list(dict.fromkeys(r["arm"] for r in end))
assert len(arms) == 12 and all(
    [r["seed"] for r in collect(a)] == list("42 43 44 45 46".split()) for a in arms
)
out = []
for a in arms:
    rs = collect(a)

    def vals(key):
        return [float(r[key]) for r in rs]

    s = vals("persistent")
    d = dict(
        arm=a,
        seeds_with_persistence=sum(x > 0 for x in s),
        seeds_beating_null_max=sum(v > q for v, q in zip(s, vals("nullMax"))),
    )
    for key in [
        "candidate",
        "persistent",
        "fdcNear",
        "loose",
        "strict",
        "b_pp",
        "t_pp",
        "fdc",
        "frc",
        "nullMax",
        "nullMean",
        "stableB",
    ]:
        d[key] = mean(vals(key))
    for key in ["b_pp", "persistent"]:
        anchor = "gain4" if a.startswith("gain4") and a != "gain4" else "atlas"
        deltas = [x - float(y[key]) for x, y in zip(vals(key), collect(anchor))]
        d["comparator"] = anchor
        d[key + "_delta"] = mean(deltas)
        d[key + "_delta_sd"] = stdev(deltas)
    for pref in ["near", "far"]:
        bases = sum(vals(pref + "FRC"))
        d[pref + "_fdc_pct"] = 100 * sum(vals(pref + "FDC")) / bases if bases else None
    prof = [r for r in rows("profiles") if r["arm"] == a and r["r"] == "45"]
    for k in ["b_pp", "t_pp"]:
        d["median2D_" + k] = median(float(r[k]) for r in prof)
    out.append(d)
    print(
        a,
        d["seeds_with_persistence"],
        d["seeds_beating_null_max"],
        s,
        "B",
        round(d["b_pp"], 2),
        "FDC",
        round(100 * d["fdc"] / d["frc"], 1),
        "2D",
        round(d["median2D_b_pp"], 2),
        round(d["median2D_t_pp"], 2),
    )
with (p / "summary.csv").open("w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)
