"""Offline aggregation and unit checks. Only simulation data, no animal observations."""

from pathlib import Path
from statistics import mean, stdev
import csv, json, sys

out = Path(__file__).resolve().parent / "runs"
out.mkdir(exist_ok=True)
src = Path(sys.argv[1])
rows = []
episodes = []
arms = "model naive noTCR noCD40 noIL21 noICOS fixed noOx broad noIFN noBVEGF noLV noIL7 noBAFF gain4 reference".split()
follow = "--followup" in sys.argv
if follow:
    arms = "gainNoTCR gainFixed gainBroad gainNaive gainLV prior4".split()
for arm in arms:
    for seed in range(42, 45):
        f = src / f"{arm}-{seed}.json"
        if not f.exists() and "--partial" in sys.argv:
            continue
        data = json.loads(f.read_text())
        rs, pairs = data["rows"], data["pairs"]
        assert [x["time"] for x in rs] == list(range(0, 1201, 60))
        end = rs[-1]
        assert end["formed"] == len(pairs)
        assert end["over600"] == sum(x["duration_s"] >= 600 for x in pairs)
        assert abs(sum(x["duration_s"] for x in pairs) / 60 - end["minutes"]) < 1e-7
        assert end["helped"] == len({x["b_id"] for x in pairs if x["help_s"]})
        assert max(x["balance"] for x in rs) < 1e-5
        assert all(x["count"] == 4000 + x["entry"] - x["exit"] for x in rs)
        if arm in ("naive", "noTCR"):
            assert not pairs
        if arm in ("noCD40", "noIL21"):
            assert end["helpIndex"] == end["helped"] == 0
        if arm == "noICOS":
            assert end["ICOS"] == 0
        if arm == "noBAFF":
            assert end["BAFFR"] == 0
        if arm == "noIL7":
            assert end["IL7R"] == 0
        if arm in ("reference", "prior4"):
            old = next(
                x
                for x in csv.DictReader(
                    (out.parents[1] / "follicle/examples/end.csv").open()
                )
                if x["arm"] == ("atlas" if arm == "reference" else "gain4")
                and int(x["seed"]) == seed
            )
            for k in ["b_pp", "t_pp", "persistent", "fdc"]:
                assert abs(float(old[k]) - end[k]) < 1e-7, (k, old[k], end[k])
        rows.extend(rs)
        episodes.extend(pairs)


def write(name, rs):
    if not rs:
        return
    with (out / (name + ".csv")).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rs[0].keys())
        writer.writeheader()
        writer.writerows(rs)


final = [r for r in rows if r["time"] == 1200]
agg = []
for a in arms:
    v = [x for x in final if x["arm"] == a]
    if not v:
        continue
    d = {"arm": a, "n": len(v)}
    for k in [
        "contactsTB",
        "match",
        "wrong",
        "formed",
        "paired",
        "minutes",
        "over600",
        "helped",
        "CD40",
        "IL21",
        "ICOS",
        "helpIndex",
        "IL7R",
        "BAFFR",
        "bFRC",
        "LV",
        "Q",
        "exit",
        "fdc",
        "frc",
        "candidate",
        "persistent",
        "b_pp",
        "t_pp",
    ]:
        d[k] = mean(x[k] for x in v)
        if len(v) == 3 and len([r for r in final if r["arm"] == "model"]) == 3:
            diff = [
                x[k]
                - next(
                    y[k]
                    for y in final
                    if y["arm"] == "model" and y["seed"] == x["seed"]
                )
                for x in v
            ]
            d[k + "_delta"] = mean(diff)
            d[k + "_delta_sd"] = stdev(diff)
    agg.append(d)
    print(
        a,
        *[
            round(d[k], 3)
            for k in [
                "formed",
                "over600",
                "helped",
                "helpIndex",
                "IL7R",
                "BAFFR",
                "LV",
                "Q",
                "fdc",
                "persistent",
                "b_pp",
            ]
        ],
    )
if "--partial" not in sys.argv:
    assert len(final) == (18 if follow else 48)
    for k, r in [
        ("series", rows),
        ("end", final),
        ("pairs", episodes),
        ("summary", agg),
    ]:
        write(("extra_" if follow else "") + k, r)
