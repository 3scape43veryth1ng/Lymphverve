"""Post hoc alignment of the two largest cores and threshold-free B/T similarity.
All comparisons are descriptive. Pairs of runs share seeds and are not replicates.
"""

from local import *
from itertools import combinations
from collections import defaultdict


def analyze():
    groups = defaultdict(list)
    with (out / "regions.csv").open(encoding="utf-8-sig") as fi:
        for r in csv.DictReader(fi):
            if r["view"] == "tissue" and r["cut"] == "75" and int(r["t"]) % 10 == 0:
                groups[r["id"], int(r["t"])].append(r)
    orientation = []
    for (id, t), regs in groups.items():
        if len(regs) < 2:
            continue
        a, b = sorted(
            (np.array([float(v[k]) for k in "xyz"]) for v in regs[:2]),
            key=lambda u: u[1],
        )
        gap = np.linalg.norm(a - b)
        orientation.append(
            dict(
                id=id,
                t=t,
                regions=len(regs),
                x0=a[0],
                y0=a[1],
                z0=a[2],
                x1=b[0],
                y1=b[1],
                z1=b[2],
                distance=gap,
                angleToY_deg=math.degrees(math.acos(min(1, (b[1] - a[1]) / gap)))
                if gap
                else None,
            )
        )
    save("alignment", orientation)
    p = np.loadtxt(out / "probes.csv", delimiter=",", skiprows=1)
    use = p[:, 6].astype(bool)
    fields = {}
    runs = {}
    for f in sorted(cache.glob("fixed-*-base.done")):
        key = f.stem
        d = load(key)
        runs[key] = d["meta"]
        data = read_gz(cache / (key + ".json.gz"))
        assert np.array_equal(p[:, 1:4], np.array(data["points"]))
        fields[key] = {}
        for row, counts in zip(d["series"], data["map"]):
            b, c = np.array(counts)[use].T
            fields[key][row["t"]] = np.divide(
                b, b + c, out=np.full(len(b), np.nan), where=b + c > 0
            )
    rr = []
    for a, b in combinations(runs.keys(), 2):
        x, y = runs[a], runs[b]
        diff = "".join(k for k in "FPM" if x[k] != y[k])
        for t in range(0, 361, 10):
            A, B = fields[a][t], fields[b][t]
            valid = np.isfinite(A) & np.isfinite(B)
            err = np.abs(A[valid] - B[valid])
            if t == 0 and "P" not in diff:
                assert err.max() == 0
            rr.append(
                dict(
                    run1=a,
                    run2=b,
                    changed=diff,
                    includes303=int(303 in (x["M"], y["M"])),
                    t=t,
                    probes=valid.sum(),
                    pearson=np.corrcoef(A[valid], B[valid])[0, 1],
                    meanAbs_pp=100 * err.mean(),
                )
            )
    save("map-agreement", rr)
    for t in [0, 60, 180, 360]:
        part = [
            r
            for r in rr
            if r["t"] == t and not r["includes303"] and "P" in r["changed"]
        ]
        c = [r["pearson"] for r in part]
        print(
            t,
            len(c),
            "correlation",
            min(c),
            np.median(c),
            max(c),
            "MAE",
            np.median([r["meanAbs_pp"] for r in part]),
        )
    for field in ("angleToY_deg", "distance", "x0", "y0", "z0", "x1", "y1", "z1"):
        v = [
            r[field]
            for r in orientation
            if r["id"] in runs and runs[r["id"]]["M"] != 303 and r["t"] == 360
        ]
        print(field, len(v), min(v), max(v))


if __name__ == "__main__":
    analyze()
