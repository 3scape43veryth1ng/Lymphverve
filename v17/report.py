"""Bundle paired trajectories, aggregate event counts and material sections for offline review."""

import base64
import json

import numpy as np
import pandas as pd
from analysis import ROOT, long_runs, metrics, seeds

domain, read, regions = metrics.domain, metrics.read, metrics.regions

folder = ROOT / "results"
series = pd.read_csv(folder / "timeseries.csv")
series = series.merge(
    pd.read_csv(folder / "mechanisms.csv"),
    on=["arm", "seed", "minute"],
    validate="one_to_one",
)
decisions = pd.read_csv(folder / "decisions.csv")
dilution = pd.read_csv(folder / "dilution.csv")
shapes = pd.read_csv(folder / "structure.csv")
cohort = pd.read_csv(folder / "cohort.csv")
days = [0, 360, 1440, 4320, 7200, 10080]
summary = (
    series[series.minute == 1440]
    .groupby("arm")[
        [
            "HEV",
            "out",
            "resident",
            "volume",
            "B",
            "T",
            "GC",
            "gcLoss",
            "gcExit",
            "Tfh",
            "divisions",
        ]
    ]
    .mean()
    .round(5)
)
data = {
    "controls": summary.to_dict(orient="index"),
    "runs": {},
    "xy": np.rint(np.array(domain["xy"]) / domain["pitch"]).astype(int).tolist(),
}
for arm in sorted(long_runs):
    for seed in sorted(seeds):
        name = f"{arm}-{seed}"
        history = series[(series.seed == seed) & (series.arm == arm)].copy()
        shape = shapes[(shapes.seed == seed) & (shapes.arm == arm) & shapes.primary]
        for k in ["B", "T", "GC"]:
            table = shape[shape.population == k].set_index("minute")
            for key in ["dice", "foci", "matched_foci"]:
                history[k + key] = history.minute.map(table[key])
        maps = []
        for minute in days:
            raw = read(folder / name / f"map-{minute}.json.gz")
            b, t, g = (mask for (_, _, primary), mask in regions(raw) if primary)
            encoded = ((b > 0) * 1 + (t > 0) * 2 + (g > 0) * 4).astype(np.uint8)
            maps.append(base64.b64encode(encoded.tobytes()).decode())
        c = cohort[
            (cohort.arm == arm) & (cohort.seed == seed) & (cohort.age_min == 1440)
        ]
        data["runs"][name] = {
            "series": json.loads(history.to_json(orient="records", double_precision=6)),
            "maps": maps,
            "tests": json.loads(
                decisions[(decisions.arm == arm) & (decisions.seed == seed)].to_json(
                    orient="records"
                )
            )[0],
            "dilution": json.loads(
                dilution[(dilution.arm == arm) & (dilution.seed == seed)].to_json(
                    orient="records"
                )
            ),
            "cohort": json.loads(c.to_json(orient="records", double_precision=5)),
        }
template = (ROOT / "report.html").read_text()
payload = json.dumps(data, separators=(",", ":"), allow_nan=False)
path = folder / "Lymphverve-maintenance.html"
path.write_text(template.replace("/*RUN_DATA*/ null", payload))
assert len(path.read_text()) > len(payload)
print(path)
