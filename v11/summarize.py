"""Verify the paired analysis and report the lineage-specific budget at six hours."""

import json
from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import pandas as pd


def results(out):
    paired = pd.read_csv(out / "screen.csv")
    zones = pd.read_csv(out / "zoning.csv")
    flux = pd.read_csv(out / "timecourses.csv")
    by = ["F", "P", "M"]
    old = paired[paired.version == 10].set_index(by).sort_index()
    new = paired[paired.version == 11].set_index(by).sort_index()
    if len(new) != 12 or not new.index.equals(old.index) or not new.index.is_unique:
        raise ValueError("Expected 12 pairs")
    post = flux[flux.time_s == 21600].set_index(by).sort_index()
    for k in ["N", "T", "B", "entered", "exited", "tissue70_minutes", "all70_minutes"]:
        if not post[k].equals(new[k]):
            raise ValueError("Inconsistent endpoint " + k)
    if not np.allclose(post.volume, new.volume, rtol=1e-12):
        raise ValueError("Volume mismatch")
    pre = flux[flux.time_s == 0].set_index(by).sort_index()
    effects = pd.DataFrame(index=new.index)
    for key in [
        "entered",
        "exited",
        "N",
        "T",
        "B",
        "volume",
        "tissue70_minutes",
        "all70_minutes",
    ]:
        effects["change_" + key] = new[key] - old[key]
    if not (effects.change_N == effects.change_entered - effects.change_exited).all():
        raise ValueError("The paired count change has an unexplained residual")
    effects.to_csv(out / "paired.csv")
    detail = post[
        [
            "offered",
            "arrested",
            "expired",
            "overflow",
            "waiting",
            "returned",
            "entered",
            "exited",
            "N",
            "T",
            "B",
            "volume",
            "tissue70_minutes",
        ]
    ].copy()
    for t in ["T", "B"]:
        entered = post["entered" + t]
        exited = post["exited" + t]
        dt = post["person" + t]
        exposure = post["exposure" + t]
        detail["in_" + t] = entered
        detail["out_" + t] = exited
        detail["net_" + t] = entered - exited
        detail["sinus_fraction_" + t] = exposure / dt
        detail["exit_per_sinus_hour_" + t] = exited * 3600 / exposure
        detail["hours_per_exit_" + t] = dt / (3600 * exited)
        if not (post[t] - pre[t] == entered - exited).all():
            raise ValueError("Lineage residual")
    detail["mean_wait_s"] = post.waitSeconds / post.entered
    detail["balance"] = new.balance
    detail["pair"] = new.pair
    detail["joint"] = new.joint
    detail.to_csv(out / "lineages.csv")
    summary = {"credit": "Lymphverve was created by Hyeonjun Jeon (KAIST)."}
    for ver, frame in [(10, old), (11, new)]:
        z = zones[(zones.version == ver) & (zones.hour == 6)].set_index(by).sort_index()
        if (
            not z.index.equals(new.index)
            or z.activation.any()
            or z.differentiation.any()
        ):
            raise ValueError("Invalid baseline zoning or activation")
        summary[str(ver)] = {
            "passes": {
                k: int(frame[k].sum()) for k in ["bounded", "balance", "pair", "joint"]
            },
            "sensitivity": {
                k: int((frame[k] >= 120).sum())
                for k in [
                    "tissue65_minutes",
                    "tissue70_minutes",
                    "tissue75_minutes",
                    "all70_minutes",
                ]
            },
            "end": frame[["N", "T", "B", "entered", "exited", "volume", "drift"]]
            .agg(["min", "mean", "max"])
            .to_dict(),
            "zoning": z[
                [
                    "inner_B",
                    "outer_B",
                    "gap",
                    "T_largest_share",
                    "T_main",
                    "T_total",
                    "B_total",
                    "B_components",
                    "FDC_total",
                    "FDC_near_B",
                    "adjusted_B_components",
                ]
            ]
            .agg(["min", "mean", "max"])
            .to_dict(),
            "b_more_peripheral_than_null": int((z.gap > z.gap_null_hi).sum()),
            "loss": {k: float((pre[k] - frame[k]).mean()) for k in ["N", "T", "B"]},
        }
    summary["paired_mean"] = effects.mean().to_dict()
    summary["F_means"] = detail.groupby("F").mean().T.to_dict()
    summary["relative_changes"] = (
        detail[["N", "T", "B"]].div(pre[["N", "T", "B"]]).mean().sub(1).to_dict()
    )
    summary["legacy_first_floor_min"] = old.floor_min.agg(["min", "max"]).to_dict()
    summary["max_flux_error"] = float(flux.fluxError.max())
    summary["mean_wait_s"] = float(post.waitSeconds.sum() / post.entered.sum())
    (out / "findings.json").write_text(json.dumps(summary, indent=2, allow_nan=False))
    print(paired.groupby("version")[["balance", "pair", "joint"]].sum())
    print(
        detail.groupby("F")[
            ["net_T", "net_B", "sinus_fraction_T", "sinus_fraction_B", "N", "volume"]
        ]
        .mean()
        .to_string()
    )
    print("Mean paired differences, open minus legacy")
    print(effects.mean().to_string())


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path, nargs="?", default=Path("v11/results"))
    results(cli.parse_args().out)
