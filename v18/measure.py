"""Read-only tests for direct observation studies. Missing initial regions cannot pass or fail."""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "v16"))
import analyze as metrics

STAMPS = list(range(7200, 10081, 360))
KEYS = [
    "seed",
    "minute",
    "resident",
    "volume",
    "B",
    "T",
    "GC",
    "Tfh",
    "Tfr",
    "FDC",
    "FRC",
    "measured",
    "modeled",
    "ordered",
    "linked",
    "entered",
    "HEV",
    "DCin",
    "out",
    "loss",
    "births",
    "error",
    "tracerError",
]


def assess(history, region_rows):
    last = history[history.minute >= 7200]
    if last.minute.tolist() != STAMPS:
        raise ValueError("Incomplete days 5 to 7")
    start = history.iloc[0]
    result = {"seed": int(start.seed)}
    for name in ["resident", "volume", "B", "T", "GC", "Tfh", "Tfr", "FDC", "FRC"]:
        result[name + "_start"] = start[name]
        result[name + "_end"] = last[name].iloc[-1]
        if not start[name]:
            result[name + "_test"] = "unavailable"
            continue
        if name in {"FDC", "FRC"}:
            result[name + "_test"] = "no modeled turnover"
            continue
        ratio = last[name] / start[name]
        drift = np.polyfit(last.minute / 1440, ratio, 1)[0]
        result[name + "_drift_day"] = drift
        result[name + "_test"] = (
            "pass" if ratio.between(0.90, 1.10).all() and abs(drift) <= 0.02 else "fail"
        )
    result["bulk_test"] = (
        "pass" if result["resident_test"] == result["volume_test"] == "pass" else "fail"
    )
    for name in ["B", "T", "GC"]:
        rows = region_rows[
            (region_rows.minute >= 7200)
            & (region_rows.population == name)
            & region_rows.primary
        ]
        if rows.minute.tolist() != STAMPS:
            raise ValueError("Incomplete overlap data")
        count = rows.initial_foci.iloc[0]
        result[name + "_initial_foci"] = count
        result[name + "_final_foci"] = rows.foci.iloc[-1]
        match = (rows.dice >= 0.5) & (rows.matched_fraction >= 0.5)
        result[name + "_shape"] = (
            "unavailable" if not count else ("pass" if match.all() else "fail")
        )
        if name == "B":
            result["multiple_B"] = (
                "unavailable"
                if count < 2
                else ("pass" if (match & (rows.matched_foci >= 2)).all() else "fail")
            )
    return result


def summarize(directory, seeds):
    directory = Path(directory)
    audit = json.loads((directory / "audit.json").read_text(encoding="utf-8"))
    if len(set(seeds)) != len(seeds) or not seeds:
        raise ValueError("Use distinct seeds")
    ts = []
    shapes = []
    outcomes = []
    lineages = []
    for seed in seeds:
        d = directory / "runs" / ("full-" + str(seed))
        frames = [
            json.loads(line)
            for line in (d / "run.jsonl").read_text(encoding="utf-8").splitlines()
        ]
        expected = sorted({60, 180, *range(0, 10081, 360)})
        if [r["minute"] for r in frames] != expected or frames[0]["measured"] != audit[
            "distinctObservations"
        ]:
            raise ValueError("Different cohort size or incomplete run")
        base = dict(metrics.regions(metrics.read(d / "map-0.json.gz")))
        records = []
        for r in frames:
            if (
                r["sha256"] != audit["sha256"]
                or r["seed"] != seed
                or r["arm"] != "full"
            ):
                raise ValueError("Mixed source or seed")
            if (
                r["error"]
                or abs(r["tracerError"]) >= 1e-8
                or r["measured"] + r["modeled"] != r["resident"]
            ):
                raise ValueError("Unbalanced observation ledger")
            for pop, idx in [("B", [0]), ("T", [1, 2, 3, 4])]:
                addition, out, loss = np.array(r["byGroup"])[idx].sum(axis=0)
                birth = r["births"] if pop == "B" else 0
                if r[pop] != frames[0][pop] + addition - out - loss + birth:
                    raise ValueError("Lineage ledger mismatch")
                lineages.append(
                    {
                        "seed": seed,
                        "minute": r["minute"],
                        "lineage": pop,
                        "initial": frames[0][pop],
                        "entered": addition,
                        "exited": out,
                        "lost": loss,
                        "divided": birth,
                        "resident": r[pop],
                    }
                )
            raw = metrics.read(d / ("map-" + str(r["minute"]) + ".json.gz"))
            if [sum(row) for row in raw] != [
                r[k] for k in ["B", "T", "GC", "resident"]
            ]:
                raise ValueError("Spatial ledger mismatch")
            for key, mask in metrics.regions(raw):
                name, cut, primary = key
                z = metrics.describe(base[key], mask)
                if z["initial_foci"] == 0:
                    z["dice"] = np.nan
                records.append(
                    dict(
                        seed=seed,
                        minute=r["minute"],
                        population=name,
                        level=cut,
                        primary=primary,
                        **z,
                    )
                )
        pops = pd.DataFrame(frames)[KEYS]
        if not pops.measured.is_monotonic_decreasing:
            raise ValueError("Newly measured records after time zero")
        shaped = pd.DataFrame(records)
        outcomes.append(assess(pops, shaped))
        shapes.append(shaped)
        ts.append(pops)
    tables = {
        "population": pd.concat(ts),
        "structure": pd.concat(shapes),
        "lineage": pd.DataFrame(lineages),
        "decisions": pd.DataFrame(outcomes),
    }
    for name, data in tables.items():
        data.to_csv(directory / (name + ".csv"), index=False, float_format="%.9g")
    print(
        tables["decisions"][
            [
                "seed",
                "resident_end",
                "volume_end",
                "bulk_test",
                "multiple_B",
                "T_shape",
                "GC_shape",
            ]
        ].to_string(index=False)
    )
    payload = json.dumps(
        {
            "audit": audit,
            "series": tables["population"].to_dict("records"),
            "decisions": json.loads(tables["decisions"].to_json(orient="records")),
        },
        allow_nan=False,
        ensure_ascii=True,
    ).replace("<", "\\u003c")
    template = (ROOT / "v18/report.html").read_text(encoding="utf-8")
    (directory / "report.html").write_text(
        template.replace("__DATA__", payload), encoding="utf-8"
    )
    return tables


if __name__ == "__main__":
    summarize(sys.argv[1], [int(i) for i in sys.argv[2:]] or [301, 302, 303])
