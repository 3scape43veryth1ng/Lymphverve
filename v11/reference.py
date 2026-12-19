"""Read-only zonal marker associations in the bundled PBS Visium mouse LN section."""

import json
from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr


def assess(frame):
    if not (frame.total > 0).all():
        raise ValueError("Missing library totals")
    # Use lineage genes absent from the stromal/chemokine panels below.
    b = frame[["Cd79a", "Cd79b", "Ms4a1", "Cd19"]].mean(axis=1)
    t = frame[["Cd3d", "Cd3e", "Trac"]].mean(axis=1)
    contrast = np.log1p(10000 * b / frame.total) - np.log1p(10000 * t / frame.total)
    xy = frame[["x", "y"]].to_numpy()
    dist, near = cKDTree(xy).query(xy, k=7)
    nearest = np.median(dist[:, 1])
    weights = dist[:, 1:] < nearest * 1.2
    if np.any(weights.sum(axis=1) == 0):
        raise ValueError("Isolated spot")
    neighbors = (contrast.to_numpy()[near[:, 1:]] * weights).sum(axis=1) / weights.sum(
        axis=1
    )
    genes = [
        "Cxcl13",
        "Ccl19",
        "Ccl21a",
        "Cr2",
        "Fcer2a",
        "Mfge8",
        "Tnfsf13b",
        "Ccr7",
        "Cxcr5",
        "Aicda",
        "Bcl6",
    ]
    rows = []
    for gene in genes:
        y = np.log1p(10000 * frame[gene] / frame.total)
        rho = float(spearmanr(contrast, y).statistic) if y.nunique() > 1 else None
        rows.append({"gene": gene, "detected": int((y > 0).sum()), "rho": rho})
    return {
        "source": "GSE173778 PBS Visium",
        "spots": len(frame),
        "neighbor_rho": float(spearmanr(contrast, neighbors).statistic),
        "genes": rows,
    }


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("v11/results"))
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    result = assess(pd.read_csv("atlas/examples/visium_pbs.csv"))
    result["credit"] = "Lymphverve was created by Hyeonjun Jeon (KAIST)."
    (args.out / "reference.json").write_text(
        json.dumps(result, indent=2, allow_nan=False)
    )
    print(result)
