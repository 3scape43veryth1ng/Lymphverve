"""Create the flat 110-run endpoint table from the four experiments."""

import csv
from pathlib import Path

dest = Path(__file__).resolve().parent / "examples"


def read(name):
    with (dest / (name + ".csv")).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


out = []
for label, file in [
    ("main", "series"),
    ("additional", "check"),
    ("secretion", "followup"),
    ("boundary", "boundary"),
]:
    data = read(file)
    tenth = {(x["arm"], x["seed"]): x for x in data if x["time"] == "600"}
    finals = (
        read("end") if file == "series" else [x for x in data if x["time"] == "1200"]
    )
    for row in finals:
        v = tenth[row["arm"], row["seed"]]
        r = {"experiment": label, "arm": row["arm"], "seed": row["seed"]}
        for i, x in [(10, v), (20, row)]:
            for k in [
                "candidate",
                "persistent",
                "b_pp",
                "t_pp",
                "fdc",
                "frc",
                "fdcNear",
                "loose",
                "strict",
            ]:
                r[k + "_" + str(i) + "min"] = x[k]
        r["nullMax_20min"] = row["nullMax"]
        r["exceeds_99_permutations_20min"] = int(
            int(row["persistent"]) > int(row["nullMax"])
        )
        r["fdc_pct_20min"] = (
            round(100 * int(row["fdc"]) / int(row["frc"]), 5)
            if row["arm"] != "v2"
            else ""
        )
        out.append(r)

assert len(out) == len(set((r["arm"], r["seed"]) for r in out)) == 110
with (dest / "endpoints.csv").open("w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=out[0].keys())
    w.writeheader()
    w.writerows(out)
