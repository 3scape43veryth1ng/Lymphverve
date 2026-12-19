"""Check matched runs, report biological endpoints separately from numerical sensitivity."""

import csv
import statistics
from pathlib import Path

root = Path(__file__).resolve().parent


def read(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(p, rr):
    with p.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rr[0]))
        w.writeheader()
        w.writerows(rr)


def overall():
    merged = []
    summary = []
    for seed in (301, 302):
        for init in ("access", "shuffle", "uniform"):
            name = f"long-{init}-{seed}.csv"
            main = read(root / name)
            baseline = read(root / "unconstrained" / name)
            for group in (main, baseline):
                assert len(group) == 111
                assert all(
                    int(x["N"])
                    == int(group[0]["N"]) + int(x["entered"]) - int(x["exited"])
                    for x in group
                )
                assert all(
                    float(x["fluxError"]) < 1e-6
                    and int(x["stable"]) == int(int(x["minutes"]) >= 120)
                    for x in group
                )
            assert all(x[k] == y[k] for x, y in zip(main[:3], baseline[:3]) for k in y)
            assert max(float(x["peakOverlap"]) for x in main) < 0.29
            merged.extend(main)
            for cut in [65, 70, 75]:
                a, b = (
                    [r for r in group if int(r["cut"]) == cut]
                    for group in (main, baseline)
                )
                assert [int(x["time_s"]) for x in a] == list(range(0, 21601, 600))
                last = a[-1]
                old = b[-1]
                summary.append(
                    {
                        "seed": seed,
                        "init": init,
                        "cut": cut,
                        "components3h": a[18]["count"],
                        "components6h": last["count"],
                        "candidates6h": last["candidate"],
                        "largestFraction": last["share"],
                        "pairedMinutes6h": last["minutes"],
                        "peakPairedMinutes": max(int(r["minutes"]) for r in a),
                        "stable6h": last["stable"],
                        "baselineComponents6h": old["count"],
                        "baselineMinutes6h": old["minutes"],
                        "baselineStable6h": old["stable"],
                        "changed": int(old["stable"] != last["stable"]),
                        "maxOverlapAllSteps": last["peakOverlap"],
                        "maxOverlapSampled": max(float(r["maxOverlap"]) for r in a),
                        "baselineMaxOverlapSampled": max(
                            float(r["maxOverlap"]) for r in b
                        ),
                        "rejectedMoves": last["rejected"],
                        "maxSampledBalanceError": max(float(r["fluxError"]) for r in a),
                    }
                )
    write(root / "endpoints.csv", summary)
    write(root / "timecourses.csv", merged)
    print("Threshold 70% at 6h")
    for r in summary:
        if r["cut"] == 70:
            print(
                r["init"],
                r["seed"],
                r["components6h"],
                r["pairedMinutes6h"],
                r["stable6h"],
                r["changed"],
            )
    raw = read(root / "results.csv")
    assert len(raw) == 25
    estimates = []
    for group in ["access", "shuffle", "uniform"]:
        sub = [x for x in raw if x["arm"] == group]
        assert {int(x["seed"]) for x in sub} == set(range(301, 307))
        r = {"arm": group, "n": len(sub)}
        for k in [
            "within20_pp",
            "nearHEV",
            "displacement_um",
            "volume",
            "speed_um_min",
            "flow_um_s",
            "absorption",
        ]:
            q = [float(x[k]) for x in sub]
            r[k + "_mean"] = statistics.mean(q)
            r[k + "_sd"] = statistics.stdev(q)
        estimates.append(r)
    write(root / "short.csv", estimates)


if __name__ == "__main__":
    overall()
