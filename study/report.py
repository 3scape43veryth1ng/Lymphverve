"""Collect the three threshold traces, calculate unreplicated 2**3 contrasts, check replay."""

from pathlib import Path
from itertools import combinations
from statistics import mean
import json, csv, math
from local import load, save, cache, native, out
from design import sets


def span(s):
    return max([0] + [r["minutes"] for r in s])


def form(s):
    return next((e["t"] for e in s if e["pairs"]), None)


def take(s):
    return next((e["t"] for e in s if e["stable"]), None)


def unique(s):
    assert len(set(s)) == 1
    return s[0]


def fields(run):
    return {k: run[k] for k in ("id", "mode", "F", "P", "M", "condition")}


def measure(run):
    meta = run["meta"]
    q = fields(meta)
    timeline = []
    for s in run["series"]:
        m = {k: v for k, v in s.items() if k not in ["info", "bridge", "cores", "regs"]}
        metrics = {
            **q,
            **m,
            "saddle": s["bridge"].get("frac"),
            "coreCount75": s["info"][2]["count"],
        }
        for k, c in enumerate(s["cores"]):
            for l, x in zip("xyz", c["center"]):
                metrics["center" + str(k) + l] = x
            metrics["n" + str(k)] = c["n"]
        for k in (0, 1):
            for l in "xyz":
                metrics.setdefault("center" + str(k) + l, None)
            metrics.setdefault("n" + str(k), None)
        for cut, z in zip([65, 70, 75], s["info"]):
            timeline.append({**metrics, "cut": cut, **z})
    if meta["id"] in [native(301), native(302)]:
        f = Path("organ") / ("long-access-" + str(meta["F"]) + ".csv")
        original = list(csv.DictReader(f.open(encoding="utf-8-sig")))
        match = [v for v in timeline if v["t"] % 10 == 0 and v["t"] <= 360]
        assert len(original) == len(match) == 111
        for a, b in zip(original, match):
            for k, v in a.items():
                if k == "init":
                    continue
                key = {"seed": "F", "FDC": "fdc"}.get(k, k)
                assert float(v) == float(b[key]), (meta["id"], k, v, b[key], b["t"])
    summaries = []
    for cut in [65, 70, 75]:
        st = [
            v
            for v in timeline
            if v["t"] % 10 == 0 and v["t"] <= 360 and v["cut"] == cut
        ]
        assert len(st) == 37 and not st[0]["count"] and not st[0]["fdc"]
        assert all(
            e["N"]
            == e["B"] + e["T"] + e["DC"] + e["Mac"] + e["FRC"]
            == st[0]["N"] + e["entered"] - e["exited"]
            for e in st
        )
        end = st[-1]
        last = st[24:]
        allS = [v["saddle"] for v in last if v["saddle"] is not None]
        summaries.append(
            {
                **q,
                "cut": cut,
                "firstPair": form(st),
                "firstStable": take(st),
                "peak": span(st),
                "minutes": end["minutes"],
                "stable": end["stable"],
                "count": end["count"],
                "candidates": end["candidate"],
                "pairs": end["pairs"],
                "nPairs4to6h": sum(x["pairs"] > 0 for x in last),
                "nJoins": sum(x["joins"] for x in st),
                "giant4to6h": sum(x["giant"] for x in last),
                "bridgeSamples": len(allS),
                "saddle4to6h": mean(allS) if allS else None,
                "saddle6h": end["saddle"],
                "minB": min(e["B"] for e in st),
                "B": end["B"],
                "T": end["T"],
                "FDC": end["fdc"],
                "Bshare": end["B"] / (end["B"] + end["T"]),
                "FDCsoft": end["fdcSum"],
                "within20_pp": end["within20_pp"],
                "cx": end["cx"],
                "c19": end["c19"],
                "c21": end["c21"],
                "bound": end["bound"],
                "lt": end["lt"],
                "tnf": end["tnf"],
                "meanFlow": end["flow_um_s"],
                "volume": end["volume"],
                "frcMove": end["displacement_um"],
                "tension": end["tension"],
                "peakOverlap": end["peakOverlap"],
                "peakFluxError": max(e["fluxError"] for e in st),
                "rejected": end["rejected"],
            }
        )
    return timeline, summaries


def contrasts(arms):
    # Coefficients are twice the regression coefficients for +/-1 coding.
    out = []
    for cut in [65, 70, 75]:
        q = [
            r
            for r in arms
            if r["mode"] == "fixed"
            and r["condition"] == "base"
            and r["M"] <= 302
            and r["cut"] == cut
        ]
        if len(q) != 8:
            continue
        for size in [1, 2, 3]:
            for group in combinations("FPM", size):
                for y in [
                    "minutes",
                    "stable",
                    "peak",
                    "nPairs4to6h",
                    "FDC",
                    "Bshare",
                    "saddle4to6h",
                ]:
                    if any(e[y] == None for e in q):
                        continue
                    sign = lambda r: math.prod(1 if r[k] == 302 else -1 for k in group)
                    a = mean(e[y] for e in q if sign(e) < 0)
                    b = mean(e[y] for e in q if sign(e) > 0)
                    out.append(
                        dict(
                            cut=cut,
                            term="".join(group),
                            metric=y,
                            minus=a,
                            plus=b,
                            contrast=b - a,
                        )
                    )
    return out


def main():
    runlist = sorted(f.stem for f in cache.glob("*.done"))
    time, ends, meta = [], [], []
    for id in runlist:
        r = load(id)
        d = r["meta"]
        meta.append(
            {
                **fields(d),
                **d["hashes"],
                "sizeSeed": d["cfg"].get("sizeSeed", d["cfg"]["seed"]),
                "trafficSeed": d["cfg"].get("trafficSeed", d["cfg"]["seed"]),
                "n": d["initial"]["N"],
                "nFRC": d["initial"]["nFRC"],
                "moved": d["initial"].get("relocated", 0),
                "meanShift": d["initial"].get("meanShift_um", 0),
            }
        )
        rows, table = measure(r)
        time += rows
        ends += table
        print(
            id,
            "  ".join(str(a["minutes"]) for a in table),
            table[1]["FDC"],
            round(table[1]["saddle6h"] or 0, 3),
        )
    allfixed = [d for d in meta if d["mode"] == "fixed"]
    for d in allfixed:
        if not d["condition"].startswith("rewire"):
            continue
        ref = next(
            a
            for a in allfixed
            if a["condition"] == "base"
            and (a["F"], a["P"], a["M"]) == (d["F"], d["P"], d["M"])
        )
        for k in (
            "placement",
            "radii",
            "motion",
            "n",
            "nFRC",
            "sizeSeed",
            "trafficSeed",
        ):
            assert ref[k] == d[k]
        assert ref["graph"] != d["graph"]
    balances = [d for d in allfixed if not d["condition"].startswith("rewire")]
    if balances:
        for k in ["radii", "trafficSeed", "sizeSeed", "n", "nFRC"]:
            unique([d[k] for d in balances])
        for a, b in [("F", "graph"), ("P", "placement"), ("M", "motion")]:
            for value in {d[a] for d in balances}:
                unique([d[b] for d in balances if d[a] == value])
            assert len(set(d[b] for d in balances)) == len(set(d[a] for d in balances))
    save("identity", meta)
    for e in time:
        for k in ("minutes", "stable", "joins", "old30", "fdc30", "tracks120"):
            e.setdefault(k, None)
    save("trajectory", time)
    save("endpoints", ends)
    m = contrasts(ends)
    if m:
        save("factorial", m)
    effect = []
    for r in ends:
        if r["condition"] == "base":
            continue
        baseline = [
            a
            for a in ends
            if all(r[k] == a[k] for k in ("mode", "F", "P", "M", "cut"))
            and a["condition"] == "base"
        ]
        if baseline:
            effect.append(
                {
                    **fields(r),
                    "cut": r["cut"],
                    **{
                        "d_" + k: r[k] - baseline[0][k]
                        for k in [
                            "minutes",
                            "stable",
                            "nPairs4to6h",
                            "count",
                            "FDC",
                            "FDCsoft",
                            "Bshare",
                            "cx",
                            "c19",
                            "bound",
                            "tension",
                            "frcMove",
                            "meanFlow",
                        ]
                    },
                }
            )
    if effect:
        save("controls", effect)


if __name__ == "__main__":
    main()
