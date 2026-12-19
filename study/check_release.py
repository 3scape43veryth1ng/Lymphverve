"""Verify the public tables and browser records without rerunning the simulation.

Requires Python 3.10+ only. Run in the data or source package with
python3 study/check_release.py
"""

import csv
import gzip
import json
import struct
from pathlib import Path
from statistics import mean, median
from itertools import product


HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE / "results" / (name + ".csv")).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def key(s):
    return s["id"], s["view"], int(s["cut"])


def bytes_of(name):
    return gzip.decompress((HERE / "assets" / name).read_bytes())


def main():
    assert __debug__, "Do not disable assertions"
    outcomes = read("dual-endpoints")
    end = {key(r): r for r in outcomes}
    assert len(end) == len(outcomes) == 28 * 6
    states = {(key(r), int(r["t"])): r for r in read("stages")}
    data = json.loads(bytes_of("study.json.gz"))
    probes = data["xyz"]
    assert len(states) == 6720 and len(probes) == 1795 and len(data["runs"]) == 28
    for trial in data["runs"]:
        name = trial["id"]
        series = trial["series"]
        grid = bytes_of(name + ".bin.gz")
        net = json.loads(bytes_of(name + ".net.gz"))
        assert len(grid) == len(series) * len(probes) * 4
        assert len(net["nodes"]) == len(series)
        for ix, s in enumerate(series):
            hist = net["nodes"][ix]
            assert sum(n[3] >= 0.5 for n in hist) == s["fdc"]
            for scope, layer in [("all", "original"), ("tissue", "tissue")]:
                for k, cut in enumerate([65, 70, 75]):
                    e = (name, scope, cut)
                    q = states[e, s["t"]]
                    r = s[layer][k]
                    assert [int(q[x]) for x in ["regions", "candidates", "pairs"]] == r[
                        :3
                    ]
                    assert (int(q["minutes"]) if q["minutes"] else None) == r[3]
                    if s["t"] == 0:
                        assert r[0] == 0 and not s["fdc"]
                    if s["t"] != 360:
                        continue
                    item = end[e]
                    assert int(item["minutes"]) == r[3] and int(item["pairs"]) == r[2]
                    assert int(item["stable"]) == (r[3] >= 120)
            if name == "native-302-302-302-base" and s["t"] == 340:
                offset = (ix * len(probes) + probes.index([48, 0, 36])) * 4
                assert struct.unpack_from("<HH", grid, offset) == (77, 27)
                assert s["original"][1][0] == 1 and s["tissue"][1][0] == 2
    print(
        "Checked the three thresholds and both spatial supports for 28 runs and 1,120 time points."
    )
    ids = read("identity")
    main_ids = [
        q
        for q in ids
        if q["mode"] == "fixed" and q["condition"] == "base" and q["M"] != "303"
    ]
    factors = "FPM"
    seeds = ("301", "302")
    assert {tuple(r[x] for x in factors) for r in main_ids} == set(
        product(seeds, repeat=3)
    )
    for field in ["radii", "n", "nFRC", "trafficSeed", "sizeSeed"]:
        assert len({r[field] for r in main_ids}) == 1
    for factor, column in zip(factors, ["graph", "placement", "motion"]):
        assert (
            len({(q[factor], q[column]) for q in main_ids})
            == len({q[column] for q in main_ids})
            == 2
        )
    for scope in ["all", "tissue"]:
        screen = [end[q["id"], scope, 70] for q in main_ids]
        rates = sum(int(v["stable"]) for v in screen)
        effects = {}
        for f in factors:
            lo, hi = [
                mean(int(r["minutes"]) for r in screen if r[f] == seed)
                for seed in seeds
            ]
            effects[f] = hi - lo
        print(
            scope,
            "70% stable",
            rates,
            "/ 8, mean paired differences in minutes",
            effects,
        )
        assert rates == {"all": 3, "tissue": 7}[scope]
        assert (
            effects
            == {
                "all": dict(F=-140, P=-35, M=-60),
                "tissue": dict(F=-57.5, P=2.5, M=-2.5),
            }[scope]
        )
    rows = read("map-agreement")
    for t in (0, 60, 180, 360):
        values = [
            float(r["pearson"])
            for r in rows
            if int(r["t"]) == t and r["includes303"] == "0" and "P" in r["changed"]
        ]
        assert len(values) == 16
        print(
            "Different P, t=", t, "median spatial correlation", round(median(values), 3)
        )
    x = read("extension")
    assert len(x) == (211 + 43) * 6
    for q in x:
        if q["step_min"] == "10" and int(q["t"]) <= 360:
            p = states[key(q), int(q["t"])]
            assert all(q[col] == p[col] for col in ["pairs", "minutes", "giant"])
        if q["t"] == "420" and q["view"] == "tissue" and q["cut"] == "70":
            print(
                "Follow-up at 420 min, sampling interval",
                q["step_min"],
                "min, continuous duration",
                q["minutes"],
                "min",
            )
    print("Passed")


if __name__ == "__main__":
    main()
