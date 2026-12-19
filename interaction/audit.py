"""Compare the original floating-point tie rule with stable FRC edge order."""

from pathlib import Path
from statistics import mean
import sys, csv, json

out = Path(__file__).resolve().parent / "runs"


def write(name, v):
    with (out / (name + ".csv")).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(v[0]))
        w.writeheader()
        w.writerows(v)


def trials(folder):
    points = [
        json.loads(f.read_text())["rows"][-1] for f in sorted(folder.glob("*.json"))
    ]
    assert len(points) == 66
    return {(v["arm"], v["seed"]): v for v in points}


old = trials(Path(sys.argv[1]))
write("legacy_end", list(old.values()))
if len(sys.argv) == 2:
    quit()
new = trials(Path(sys.argv[2]))
assert new.keys() == old.keys()
assert all(v["time"] == 1200 for v in new.values())


def load(name):
    with (out / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


ends = load("end") + load("extra_end")
assert len(ends) == 66
for v in ends:
    r = new[(v["arm"], int(v["seed"]))]
    assert all(float(x) == r[k] for k, x in v.items() if k != "arm")
write("all_end", ends)
arms = list(dict.fromkeys(v["arm"] for v in ends))
audit = []
for arm in arms:
    d = dict(arm=arm)
    for k in [
        "formed",
        "helped",
        "over600",
        "helpIndex",
        "b_pp",
        "t_pp",
        "fdc",
        "persistent",
        "LV",
        "Q",
    ]:
        for key, ds in [("stable", new), ("legacy", old)]:
            d[key + "_" + k] = mean(ds[arm, i][k] for i in range(42, 45))
        d["difference_" + k] = d["stable_" + k] - d["legacy_" + k]
    audit.append(d)
write("sensitivity", audit)
for a in audit:
    print(
        a["arm"],
        *[
            round(a[x], 3)
            for x in [
                "stable_formed",
                "stable_helped",
                "stable_fdc",
                "stable_persistent",
                "legacy_persistent",
                "stable_b_pp",
            ]
        ],
    )
