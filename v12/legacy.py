"""Track material-frame displacements and the measured decomposition of the older 18 h run."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd


def read(file):
    with gzip.open(file, "rt") as f:
        trial = json.load(f)
    coords = trial["samples"]
    if len(coords) != 19 or trial["cfg"]["trafficSeed"] != 302:
        raise ValueError("Expected the original 18-hour trajectory")
    data = trial["records"]
    result = []
    for t, name in enumerate("TB"):
        xyz = [
            {r[0]: np.array(r[2:5]) * 0.36 / a["scale"] for r in a["rows"] if r[1] == t}
            for a in coords
        ]
        for hour in (0, 6, 12):
            displacement = np.array(
                [
                    np.linalg.norm(v - b[k])
                    for a, b in zip(xyz[hour : hour + 6], xyz[hour + 1 : hour + 7])
                    for k, v in a.items()
                    if k in b
                ]
            )
            a, b = data[6 * hour], data[6 * (hour + 6)]

            def delta(key, a=a, b=b, name=name):
                return b[key + name] - a[key + name]

            exposure = delta("exposure") / 3600
            hours = delta("person") / 3600
            entry, exit = delta("entered"), delta("exited")
            if exit - entry != a[name] - b[name]:
                raise ValueError("Unexplained flux")
            rate = exit / exposure
            if not hour:
                first_fraction = exposure / hours
            result.append(
                {
                    "lineage": name,
                    "start": hour,
                    "end": hour + 6,
                    "entry": entry,
                    "exit": exit,
                    "net": entry - exit,
                    "hours": hours,
                    "exposure": exposure,
                    "fraction": exposure / hours,
                    "exits_per_exposed_hour": rate,
                    "exits_at_first_fraction": hours * first_fraction * rate,
                    "adjacent_observations": len(displacement),
                    "median_1h_um": np.median(displacement),
                    "share_over_10um": np.mean(displacement > 10),
                    "initial_survivors": len(set(xyz[0]) & set(xyz[hour + 6])),
                }
            )
    return pd.DataFrame(result)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("file", type=Path)
    cli.add_argument("--out", type=Path, default=Path("v12/results"))
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    table = read(args.file)
    table.to_csv(args.out / "v11-displacements.csv", index=False)
    print(table.round(3).to_string(index=False))
