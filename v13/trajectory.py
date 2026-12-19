"""Build a root-relative diffusion map. Held-out cells are projected only."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import rdata
from scipy.linalg import eigh
from scipy.sparse import csc_matrix
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr

from atlas import LABELS, validate

root = Path(__file__).resolve().parent
n = 24
markers = ["Bcl2", "Cd69", "Ccr7", "Cxcr5", "S1pr1", "Mki67", "Irf4", "Ifng", "Bcl6", "Aicda", "Prdm1", "Icos", "Pdcd1", "Gpr183"]
naive = {
    "T": "Sell Ccr7 Il7r S1pr1",
    "B": "Sell Tnfrsf13c S1pr1 Bcl2",
}
independent = {"T": "Tcf7 Lef1 Klf2", "B": "Ighd Fcer2a Bach2"}


def load_rna(file):
    validate(file, "scRNA")
    data = rdata.read_rda(file)["MouseDLN.SCE"]
    a = data.assays.data.listData[0]
    obs = pd.DataFrame(
        {
            k: np.asarray(data.colData.listData[k]).astype(str)
            for k in ["cell_types", "batch", "MS", "doublet_predictions"]
        }
    )
    obs["type"] = obs.cell_types.map(LABELS)
    keep = obs.doublet_predictions.astype(float).eq(0) & obs.type.isin(
        ["B", "CD4", "CD8"]
    )
    counts = csc_matrix((a.x, a.i, a.p), shape=a.Dim).T.tocsr()[keep.values]
    names = np.asarray(a.Dimnames[0])
    genes = set(
        markers + ["Il7r", "Sell", "Tnfrsf13c", "Tcf7", "Lef1", "Klf2", "Ighd", "Fcer2a", "Bach2"]
    )
    idx = np.isin(names, list(genes))
    x = np.log1p(counts[:, idx].toarray() * 1e4 / np.maximum(1, counts.sum(axis=1).A))
    df = obs.loc[keep].reset_index(drop=True).join(pd.DataFrame(x, columns=names[idx]))
    df["lineage"] = np.where(df.type == "B", "B", "T")
    assert set(df[df.MS == "True"].batch) == {"0", "1"}
    assert set(df[df.MS == "False"].batch) == {"2", "3"}
    return df


def fit(points, baseline):
    # Collapse nearby observations to avoid zero-distance ties in sparse UMI profiles.
    vox, row, mass = np.unique(
        np.rint(points * n) / n, axis=0, return_inverse=True, return_counts=True
    )
    root_set = (
        baseline
        & (points[:, 0] >= np.quantile(points[baseline, 0], 0.9))
        & (points[:, 1:].sum(1) == 0)
    )
    if not root_set.any():
        raise ValueError("No resting anchor")
    kernel = np.exp(-cdist(vox, vox, "sqeuclidean") / (2 * 0.105**2))
    weights = mass / np.sqrt(kernel @ mass)
    d = kernel @ weights
    scale = np.sqrt(weights / d)
    vals, vec = eigh(
        kernel * scale[:, None] * scale[None, :],
        subset_by_index=[max(0, len(vox) - 9), len(vox) - 1],
    )
    # Multiscale diffusion coordinates, omitting the constant eigenfunction.
    modes = vec[:, :-1] / np.sqrt(d * weights)[:, None]
    modes *= vals[:-1] / (1 - vals[:-1])
    origin = modes[row[root_set]].mean(0)
    dist = np.linalg.norm(modes - origin, axis=1)
    dist = np.minimum(1, dist / np.quantile(dist[row], 0.99))
    # Cache a small interpolation grid for the CPU worker.
    grid = np.indices((n + 1,) * 3).reshape(3, -1).T / n
    delta, idx = cKDTree(vox).query(grid, k=min(10, len(vox)))
    w = 1 / (delta**2 + 1.0e-6)
    lookup = (w * dist[idx]).sum(1) / w.sum(1)
    return np.round(lookup.reshape((n + 1,) * 3), 5), int(root_set.sum())


def build(sc, st, out, library):
    out.mkdir(parents=True, exist_ok=True)
    df = load_rna(sc)
    bundle = {"n": n, "byType": {}}
    diag = []
    for kind, z in df.groupby("type"):
        lineage = z.lineage.iloc[0]
        groups = [
            naive[lineage].split(),
            ["Cd69", "Irf4", "Icos", "Pdcd1", "Ifng"],
            ["Mki67", "Bcl6", "Prdm1", "Aicda"],
        ]

        def module(g, z=z):
            x = z[g].to_numpy()
            return (x / (1 + x)).mean(1)

        pt = np.column_stack([module(g) for g in groups])
        usable = pt.sum(1) > 0
        fit_mask = z.batch.isin(["2", "0"]).to_numpy() & usable
        lookup, nroot = fit(pt[fit_mask], (z.batch == "2").to_numpy()[fit_mask])
        bundle["byType"][kind] = {
            "groups": groups,
            "grid": np.rint(lookup.ravel() * 10000).astype(int).tolist(),
            "anchors": nroot,
        }
        bins = np.floor(pt * n + 0.5).astype(int)
        estimates = lookup[tuple(bins.T)]
        genes = [g for g in independent[lineage].split() if g in z.columns]
        signature = z[genes].mean(axis=1).to_numpy()
        for batch in ["3", "1"]:
            test = (z.batch == batch).to_numpy()
            known = test & usable
            rho = spearmanr(estimates[known], signature[known]).statistic
            diag.append(
                [
                    kind,
                    batch,
                    nroot,
                    test.sum(),
                    known.sum(),
                    np.median(estimates[known]),
                    " ".join(genes),
                    rho,
                ]
            )
    library.write_text(json.dumps(bundle, separators=(",", ":")) + "\n")
    pd.DataFrame(
        diag,
        columns=[
            "type",
            "batch",
            "anchors",
            "total",
            "projected",
            "median",
            "heldGenes",
            "rhoHeld",
        ],
    ).to_csv(out / "trajectory-holdout.csv", index=False)
    # Descriptive empirical contrasts. These two MS samples differ from the simulated pulse.
    empirical = []
    for (kind, batch), z in df.groupby(["lineage", "batch"]):
        if batch == "2":
            continue
        for gene in markers:
            empirical.append([kind, batch, gene, len(z), z[gene].mean()])
    pd.DataFrame(
        empirical, columns=["lineage", "batch", "gene", "cells", "mean"]
    ).to_csv(out / "marker-means.csv", index=False)
    validate(st, "Visium")
    assay = rdata.read_rda(st)["MouseDLN.ST"]
    x = assay.assays.data.listData[0]
    section = np.asarray(assay.colData.listData["lymph_node"]).astype(str)
    den = np.maximum(x.sum("dim_0").values, 1)

    def get(gene):
        return x.sel(dim_0=gene).values.astype(float)

    b = (1 + get("Ms4a1")) / (2 + get("Ms4a1") + get("Cd3e"))
    rows = []
    for label in np.unique(section):
        m = section == label
        for gene in markers:
            if gene not in x.dim_0.values:
                continue
            y = np.log1p(get(gene) * 10000 / den)[m]
            rho = spearmanr(b[m], y).statistic if np.ptp(y) > 0 else np.nan
            rows.append([label, gene, m.sum(), int((y > 0).sum()), rho])
    pd.DataFrame(rows, columns=["section", "gene", "spots", "detected", "rho"]).to_csv(
        out / "marker-space.csv", index=False
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("sc", type=Path)
    cli.add_argument("st", type=Path)
    cli.add_argument("--out", type=Path, default=root / "results")
    cli.add_argument("--library", type=Path, default=root / "diffusion.json")
    args = cli.parse_args()
    build(args.sc, args.st, args.out, args.library)
