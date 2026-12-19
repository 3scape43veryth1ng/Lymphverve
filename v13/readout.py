"""Offline RNA association fit. Inputs and targets are disjoint. No simulated outcomes used."""

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument(
    "file", type=Path, help="GSE173778 reference created by v10/reference.py"
)
cli.add_argument("--out", type=Path, default=root / "results")
args = cli.parse_args()
a = ad.read_h5ad(args.file)
features = [
    "Cd69",
    "Mki67",
    "Irf4",
    "Bcl6",
    "Icos",
    "Pdcd1",
    "Prdm1",
    "Aicda",
    "Ifng",
    "Ccr7",
    "Cxcr5",
    "S1pr1",
]
targets = [
    "Ltb",
    "Bcl2",
    "Il7r",
    "Tnfrsf13c",
    "Sell",
    "Cd40",
    "Cd40lg",
    "Foxo1",
    "Myc",
    "Bach2",
    "Prdm16",
    "Nfkbia",
    "Rel",
    "Egr1",
    "Fos",
    "Jun",
    "Dusp1",
    "Dusp6",
    "Id2",
    "Id3",
    "Stat3",
    "Stat5a",
    "Syk",
    "Mapk1",
    "Akt1",
    "Cd79a",
    "Ms4a1",
    "Tcf7",
    "Pou2af1",
    "Bcl2l11",
    "Cxcr4",
    "Gpr183",
    "Jchain",
    "Mzb1",
    "Xbp1",
]
targets = [k for k in targets if k in a.var_names]
matrix = a[:, features + targets].X.toarray()
x = np.log1p(matrix * 10000 / np.maximum(1, a.X.sum(axis=1).A))
X = x[:, : len(features)]
Y = x[:, len(features) :]
models = {}
rows = []
for kind, annotation in [
    ("CD4", "CD4 T cells"),
    ("CD8", "CD8 T cells"),
    ("B", "Mature B cells"),
]:
    select = a.obs.annotation == annotation
    tr = (select & (a.obs.batch.astype(str) == "2")).values
    va = (select & (a.obs.batch.astype(str) == "3")).values
    center = X[tr].mean(0)
    z = X[tr] - center
    mu = Y[tr].mean(0)
    w = np.linalg.solve(z.T @ z + 50 * np.eye(len(features)), z.T @ (Y[tr] - mu))
    pred = np.maximum(0, mu + (X[va] - center) @ w)
    err = lambda y, va=va: np.sqrt(((Y[va] - y) ** 2).mean(axis=0))
    base, test = err(mu), err(pred)
    for k, gene in enumerate(targets):
        rows.append(
            [kind, gene, tr.sum(), va.sum(), base[k], test[k], (Y[tr, k] > 0).sum()]
        )
    models[kind] = {
        "center": center.tolist(),
        "mean": mu.tolist(),
        "coeff": w.tolist(),
        "spread": X[tr].std(axis=0).tolist(),
        "max": X[tr].max(axis=0).tolist(),
        "rmse": test.tolist(),
        "base": base.tolist(),
    }
args.out.mkdir(exist_ok=True, parents=True)
pd.DataFrame(
    rows,
    columns=["type", "gene", "train", "test", "typeRMSE", "ridgeRMSE", "detectedTrain"],
).to_csv(args.out / "rna-holdout.csv", index=False)
(root / "readout.json").write_text(
    json.dumps(
        {"features": features, "targets": targets, "models": models},
        separators=(",", ":"),
    )
    + "\n"
)
