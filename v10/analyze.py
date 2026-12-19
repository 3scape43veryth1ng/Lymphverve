"""Validate independent seed banks, store raw coordinates in HDF5 and derive paired endpoints."""

import argparse
import gzip
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


def section(x, y, b):
    if len(b) < 2:
        return {}
    xy = np.column_stack((x, y))
    nn = cKDTree(xy)
    i, j = nn.query_pairs(20, output_type="ndarray").T
    n = len(b)
    random = 2 * b.sum() * (n - b.sum()) / (n * (n - 1))
    return {
        "n": n,
        "b_share": float(b.mean()),
        "pairs": len(i),
        "nearest_um": float(np.median(nn.query(xy, k=2)[0][:, 1])),
        "same_excess_pp": float((random - (b[i] != b[j]).mean()) * 100)
        if len(i)
        else None,
    }


def section_bins(data):
    mask = (np.abs(data[:, 4]) < 12) & (data[:, 1] < 2)
    pts = data[mask]
    # Axial hexagon coordinates with cube rounding. No labels enter the mesh.
    q = (pts[:, 2] - pts[:, 3] / np.sqrt(3)) / 9
    r = 2 * pts[:, 3] / (np.sqrt(3) * 9)
    cube = np.column_stack((q, r, -q - r))
    rounded = np.rint(cube).astype(int)
    j = np.abs(cube - rounded).argmax(axis=1)
    rounded[np.arange(len(j)), j] -= rounded.sum(axis=1)
    bins, inverse = np.unique(rounded[:, :2], axis=0, return_inverse=True)
    n = np.bincount(inverse.ravel())
    b = np.bincount(inverse.ravel(), weights=pts[:, 1]).astype(int)
    return np.column_stack((bins, b, n)).tolist()


def analyze(folder, out, strict=True):
    out.mkdir(parents=True, exist_ok=True)
    creator = "Lymphverve was created by Hyeonjun Jeon (KAIST)."
    (out / "CREDIT.txt").write_text(creator + "\n")
    glob = sorted(folder.glob("emergence-baseline-*.json.gz"))
    if not glob:
        raise ValueError("No complete experiments")
    checks = {"graph": {}, "positions": {}, "motion": {}}
    rows = []
    series = []
    panels = {}
    endpoints = []
    stats = []
    input_hash = None
    cfg0 = None
    with h5py.File(out / "trajectories.h5", "w") as h5:
        h5.attrs["credit"] = creator
        for file in glob:
            with gzip.open(file, "rt") as handle:
                run = json.load(handle)
            cfg = run["cfg"]
            F, P, M = cfg["bankF"], cfg["bankP"], cfg["motionSeed"]
            key = f"{F}-{P}-{M}"
            common = {
                k: v
                for k, v in cfg.items()
                if k not in ["bankF", "bankP", "motionSeed"]
            }
            if cfg0 is None:
                cfg0 = common
            if common != cfg0:
                raise ValueError("Non-matched settings")
            if strict and rows and run["hashes"]["input"] != input_hash:
                raise ValueError("Different input files")
            input_hash = run["hashes"]["input"]
            for name, code in zip(checks, (F, P, M)):
                if (
                    checks[name].setdefault(code, run["hashes"][name])
                    != run["hashes"][name]
                ):
                    raise ValueError("Mismatched " + name)
            if strict and (
                cfg["mode"] != "emergence"
                or cfg["evidence"] != "baseline"
                or cfg["antigen"]
                or cfg["length"] != 252
            ):
                raise ValueError("Unexpected model or stimulus")
            if strict and [snap["time"] for snap in run["samples"]] != list(
                range(0, 21601, 3600)
            ):
                raise ValueError("Missing hourly coordinates")
            records = run["records"]
            df = pd.DataFrame(records)
            if not np.array_equal(df.time_s, np.arange(len(df)) * 600):
                raise ValueError("Missing sample")
            if not np.isfinite(df).all().all() or df.fluxError.max() > 1e-6:
                raise ValueError("Invalid solver state")
            if not (df.N == df.N.iloc[0] + df.entered - df.exited).all():
                raise ValueError("Cell balance")
            if strict and df.time_s.iloc[-1] != 21600:
                raise ValueError("Incomplete observation")
            rec = records[-1]
            end = {
                "F": F,
                "P": P,
                "M": M,
                "all": rec["all70_minutes"],
                "tissue": rec["tissue70_minutes"],
                "peak": int(df.tissue70_minutes.max()),
                "fdc": rec["fdc"],
                "speed": rec["speed_um_min"],
                "duration": rec["time_s"] // 60,
                "segregation": rec["within20_pp"],
                "volume": rec["volume"],
                "max_flux_error": float(df.fluxError.max()),
                "last_N": rec["N"],
                "conductance": rec["relative_conductance"],
            }
            for name in ["all", "tissue"]:
                for level in (65, 70, 75):
                    pre = f"{name}{level}_"
                    end[pre + "minutes"] = rec[pre + "minutes"]
                    end[pre + "count"] = rec[pre + "count"]
                    end[pre + "giant"] = rec[pre + "giant"]
                    end[pre + "samples_with_pair"] = int((df[pre + "pairs"] > 0).sum())
            endpoints.append(end)
            series.extend(records)
            rows.append(
                {
                    **end,
                    "history": df[
                        [
                            "time_s",
                            "all70_minutes",
                            "tissue70_minutes",
                            "tissue70_count",
                            "fdc",
                            "all70_count",
                        ]
                    ]
                    .to_numpy()
                    .tolist(),
                }
            )
            grp = h5.create_group(key)
            grp.attrs["cfg"] = json.dumps(cfg)
            grp.attrs["hashes"] = json.dumps(run["hashes"])
            grp.attrs["columns"] = (
                "uid,type,x_um,y_um,z_um,speed_um_min,fdc,erk,akt,nfk,activation,differentiation"
            )
            panels[key] = []
            for snap in run["samples"]:
                data = np.asarray(snap["rows"])
                if (
                    not np.isfinite(data).all()
                    or np.any(data[:, 10:])
                    or (snap["time"] == 0 and data[:, 6].any())
                ):
                    raise ValueError("Invalid baseline activation or initial FDC state")
                q = grp.create_dataset(
                    str(snap["time"]), data=data, compression="gzip", shuffle=True
                )
                q.attrs["scale"] = snap["scale"]
                panels[key].append(section_bins(data))
                sl = data[(np.abs(data[:, 4]) < 4) & (data[:, 1] < 2)]
                stats.append(
                    dict(
                        run=key,
                        seconds=snap["time"],
                        **section(sl[:, 2], sl[:, 3], sl[:, 1] == 1),
                    )
                )
    for k, v in checks.items():
        if len(set(v.values())) != len(v):
            raise ValueError("Identical random banks: " + k)
    if strict and (
        {(r["F"], r["P"], r["M"]) for r in rows}
        != {(a, b, c) for a in (301, 302) for b in (301, 302) for c in (301, 302, 303)}
        or len(rows) != 12
    ):
        raise ValueError("Expected 12 runs")
    endpoints = pd.DataFrame(endpoints).sort_values(["M", "P", "F"])
    endpoints.to_csv(out / "endpoints.csv", index=False)
    pd.DataFrame(series).to_csv(out / "timecourses.csv", index=False)
    pd.DataFrame(stats).to_csv(out / "sections.csv", index=False)
    effects = []
    for column in ["F", "P", "M"]:
        group = [k for k in "FPM" if k != column]
        for ix, t in endpoints.groupby(group):
            e = t.set_index(column)
            if not {301, 302}.issubset(e.index):
                continue
            effect = {"factor": column, **dict(zip(group, ix))}
            for name in ("all", "tissue", "peak", "segregation", "fdc", "conductance"):
                effect[name] = float(e.loc[302, name] - e.loc[301, name])
            effects.append(effect)
    pd.DataFrame(effects).to_csv(out / "effects.csv", index=False)
    xfile = Path("atlas/examples/xenium_A.csv")
    benchmark = {}
    if xfile.exists():
        x = pd.read_csv(xfile)
        x = x[x.cell_type.isin(["B cells", "T cells"])]
        benchmark = section(
            x.x.to_numpy(), x.y.to_numpy(), (x.cell_type == "B cells").to_numpy()
        )
    report = {
        "credit": creator,
        "rows": rows,
        "hashes": checks,
        "stable": int((endpoints.tissue >= 120).sum()),
        "stable_all": int((endpoints["all"] >= 120).sum()),
        "xenium_day42": benchmark,
        "config": cfg0,
    }
    for name, data in [("summary", report), ("hex", panels)]:
        (out / (name + ".json")).write_text(
            json.dumps(data, allow_nan=False, separators=(",", ":")) + "\n"
        )
    print(
        endpoints[
            [
                "F",
                "P",
                "M",
                "all",
                "tissue",
                "peak",
                "fdc",
                "tissue70_count",
                "tissue70_giant",
            ]
        ].to_string(index=False)
    )
    print("Xenium day 42 (out of domain)", benchmark)
    print("Stable on tissue mask", report["stable"], "/", len(rows))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--partial", action="store_true")
    a = p.parse_args()
    analyze(a.folder, a.out, not a.partial)
