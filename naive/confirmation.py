"""Post-selection validation with six new seeds. Kept separate from discovery data."""

from pathlib import Path
import csv, sys, json, statistics

root = Path(__file__).resolve().parent / "results"
check = []
for label, folder, seeds in [
    ("exploration", Path(sys.argv[1]), (42, 43, 44, 101, 102, 103)),
    ("followup", Path(sys.argv[2]), range(201, 207)),
]:
    for arm in ["m_rest", "m_high"]:
        for s in seeds:
            q = json.loads((folder / f"{arm}-{s}.json").read_text())
            v = q["rows"]
            end = v[-1]
            assert end["minute"] == 600 and q["seed"] == s and q["arm"] == arm
            assert all(
                r["tEver"] == r["bEver"] == r["bonds"] == r["antigen"] == 0 for r in v
            )
            assert (
                q["cfg"]["pulse"] == 0
                and q["cfg"]["normal"]
                and q["cfg"]["depth"] == (8 if arm == "m_rest" else 6)
            )
            a = [o for o in q["centers"] if o["minute"] == 600 and o["streak"] >= 4]
            assert len(a) == end["persistent"]
            check.append(
                dict(
                    cohort=label,
                    arm=arm,
                    seed=s,
                    density=q["geometry"]["density"],
                    start_count=q["geometry"]["cellCount"],
                    early=v[24]["persistent"],
                    persistent=end["persistent"],
                    withFDC=end["withFDC"],
                    strict=end["strict"],
                    loose=end["loose"],
                    internal=end["internal"],
                    earlyB=v[24]["Bexcess"],
                    endB=end["Bexcess"],
                    first_minute=next(
                        (o["minute"] for o in v if o["persistent"]), None
                    ),
                    longest_at_end_min=max(
                        [(o["streak"] - 1) * 10 for o in a], default=0
                    ),
                    longest_anywhere_min=max(
                        [(o["streak"] - 1) * 10 for o in q["centers"]], default=0
                    ),
                    null_end=q["atEnd"]["nullPositive"],
                )
            )
        group = check[-6:]
        print(
            label,
            arm,
            *[
                sum(d[k] > 0 for d in group)
                for k in ["early", "persistent", "withFDC", "strict", "internal"]
            ],
            [d["longest_at_end_min"] for d in group],
        )
with (root / "confirmation.csv").open("w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=check[0])
    w.writeheader()
    w.writerows(check)
