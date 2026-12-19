"""Assemble all 69 endpoints after recheck.sh and stability.sh."""

from pathlib import Path
import csv

root = Path(__file__).resolve().parent / "runs"


def get(name):
    with (root / (name + ".csv")).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


r = (
    get("end")
    + get("extra_end")
    + [row for row in get("short") if row["time"] == "1200"]
)
assert len(r) == 69 == len({(v["arm"], v["seed"]) for v in r})
assert all(set(v.keys()) == set(r[0].keys()) for v in r)
with (root / "results.csv").open("w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(r[0]))
    w.writeheader()
    w.writerows(r)
