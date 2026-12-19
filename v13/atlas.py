"""Build the profile library and external checks. No IDs from the test batch enter the library."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import rdata
from scipy.sparse import csc_matrix
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
LABELS = {
    "CD4 T cells": "CD4",
    "CD8 T cells": "CD8",
    "Mature B cells": "B",
    "cDC1s": "cDC1",
    "cDC2s": "cDC2",
    "Migratory DCs": "mDC",
    "Macrophages": "Mac",
}
GENES = [
    "Ccr7",
    "Cxcr5",
    "S1pr1",
    "Gpr183",
    "Il7r",
    "Tnfrsf13c",
    "Bcl2",
    "Cd69",
    "Mki67",
    "Irf4",
    "Ifng",
    "Bcl6",
    "Aicda",
    "Prdm1",
    "Icos",
    "Pdcd1",
    "Cd40",
    "Cd40lg",
    "Cd3d",
    "Trac",
    "Ms4a1",
    "Ltb",
    "Cd79a",
    "Sell",
    "Lck",
    "Syk",
    "Akt1",
    "Mapk1",
    "Mzb1",
    "Jchain",
]
TARGET = GENES[:14]
FEATURES = GENES[14:] + [
    "Cd79b",
    "Cd3e",
    "Cd4",
    "Cd8a",
    "Cr2",
    "Fcer2a",
    "H2-Ab1",
    "Itgax",
    "Lyz2",
]


def validate(path, key):
    meta = json.loads((ROOT / "atlas/provenance.json").read_text())[key]
    if hashlib.sha256(path.read_bytes()).hexdigest() != meta["sha256"]:
        raise ValueError(key + " file mismatch")


def model(x, y, labels, train):
    # One hot baselines with residual ridge regression, fit without test labels' expression.
    one = np.stack([labels == t for t in LABELS.values()], axis=1).astype(float)
    centers = one @ np.linalg.lstsq(one[train], x[train], rcond=None)[0]
    means = one @ np.linalg.lstsq(one[train], y[train], rcond=None)[0]
    centered = x - centers
    z = centered[train]
    coef = np.linalg.solve(z.T @ z + 50 * np.eye(z.shape[1]), z.T @ (y - means)[train])
    return means, np.maximum(0, means + centered @ coef)


def prepare(sc, st, md, out, library):
    out.mkdir(parents=True, exist_ok=True)
    validate(sc, "scRNA")
    validate(st, "Visium")
    data = rdata.read_rda(sc)["MouseDLN.SCE"]
    meta = data.colData.listData
    a = data.assays.data.listData[0]
    obs = pd.DataFrame(
        {
            k: np.asarray(meta[k]).astype(str)
            for k in ["cell_types", "batch", "MS", "doublet_predictions"]
        }
    )
    obs["type"] = obs.cell_types.map(LABELS)
    take = (obs.doublet_predictions.isin(["0", "0.0"])) & obs.type.notna()
    x = csc_matrix((a.x, a.i, a.p), shape=a.Dim).T.tocsr()[take.values]
    genes = list(a.Dimnames[0])
    ids = np.array(a.Dimnames[1])[take]
    obs = obs[take].reset_index(drop=True)
    train = ((obs.batch == "2") & (obs.MS == "False")).values
    test = ((obs.batch == "3") & (obs.MS == "False")).values
    treated = (obs.MS == "True").values
    assert train.sum() > 3000 and test.sum() > 2000 and treated.sum() > 3000
    lib = np.maximum(1, x.sum(axis=1).A1)

    def counts(panel):
        return np.stack(
            [
                x[:, genes.index(g)].toarray().ravel()
                if g in genes
                else np.zeros(len(obs))
                for g in panel
            ],
            axis=1,
        )

    def norm(panel):
        return np.log1p(counts(panel) * 10000 / lib[:, None])

    observed = norm(GENES)
    y = norm(TARGET)
    means, pred = model(norm(FEATURES), y, obs.type.values, train)
    rows = []
    for mask, name in [(test, "PBS batch 3"), (treated, "MS condition")]:
        for k, gene in enumerate(TARGET):
            for kind, select in [
                ("all", mask),
                ("T", mask & obs.type.isin(["CD4", "CD8"]).values),
                ("B", mask & (obs.type == "B").values),
            ]:
                rmse = lambda v, select=select, k=k: np.sqrt(
                    np.mean((y[select, k] - v[select, k]) ** 2)
                )
                rows.append(
                    [
                        name,
                        kind,
                        gene,
                        select.sum(),
                        np.mean(y[select, k] > 0),
                        rmse(means),
                        rmse(pred),
                    ]
                )
    pd.DataFrame(
        rows,
        columns=["split", "lineage", "gene", "n", "detected", "typeRMSE", "ridgeRMSE"],
    ).to_csv(out / "expression.csv", index=False)
    # Hydrodynamic mobilities are computed offline, separately from the expression panel.
    kin = pd.read_csv(ROOT / "organ/kinases.csv")
    motion = {m["accession"]: m["mean_D_um2s"] for m in json.loads(md.read_text())}
    kin["D"] = kin.accession.map(motion)
    kin["measured"] = kin.gene.isin(genes)
    kin["training_detection"] = (counts(kin.gene)[train] > 0).mean(axis=0)
    kin[["gene", "accession", "group", "D", "measured", "training_detection"]].to_csv(
        out / "kinome-coverage.csv", index=False
    )
    W = norm(kin.gene)[train]
    ok = kin.D.notna().values
    # Contact probability in a fixed time window is an exploratory mobility proxy.
    d = kin.D.fillna(0).values
    prob = 1 - np.exp(-6 * d * 0.05 / (3.3**2))
    avail = W[:, ok].sum(axis=1)
    total = W.sum(axis=1)
    baseline = prob[ok].mean()
    mobility = (W @ prob + 2 * baseline) / (avail + 2)
    fraction = avail / np.maximum(total, 1.0e-12)
    train_ids = np.flatnonzero(train)
    profiles = [
        [
            str(ids[i]),
            str(obs.type[i]),
            round(mobility[j], 5),
            round(fraction[j], 5),
            *np.round(observed[i], 4).tolist(),
        ]
        for j, i in enumerate(train_ids)
    ]
    ref = pd.read_csv(ROOT / "atlas/examples/visium_pbs.csv")
    # Estimate B enrichment from a disjoint marker panel. Reserve Ms4a1 and Cd3e.
    b = ref.Cd79a + ref.Cd79b + ref.Cd19
    t = ref.Cd3d + ref.Trac
    ratio = ((b + 1) / (b + t + 2)).values
    xy = ref[["x", "y"]].values
    xy = (xy - xy.mean(axis=0)) / np.max(np.abs(xy - xy.mean(axis=0)), axis=0)
    spots = np.round(np.c_[xy, ratio], 5).tolist()
    assay = rdata.read_rda(st)["MouseDLN.ST"]
    expr = assay.assays.data.listData[0]
    labels = np.asarray(assay.colData.listData["lymph_node"]).astype(str)

    def stack(panel):
        return (
            expr.sel(dim_0=[g for g in panel.split() if g in expr.dim_0.values])
            .sum("dim_0")
            .values.astype(float)
        )

    b = stack("Cd79a Cd79b Cd19")
    t = stack("Cd3d Trac")
    spatial = []
    for section in np.unique(labels):
        sel = labels == section
        score = ((b + 1) / (b + t + 2))[sel]
        held = ((stack("Ms4a1") + 1) / (stack("Ms4a1 Cd3e") + 2))[sel]
        spatial.append(
            [
                section,
                int(sel.sum()),
                spearmanr(score, held).statistic,
                float(np.mean(score >= 0.7)),
                int((stack("Aicda")[sel] > 0).sum()),
                int((stack("Bcl6")[sel] > 0).sum()),
            ]
        )
    pd.DataFrame(
        spatial,
        columns=[
            "section",
            "spots",
            "rho_independent_markers",
            "B_rich",
            "Aicda_detected",
            "Bcl6_detected",
        ],
    ).to_csv(out / "spatial.csv", index=False)
    stroma = (
        pd.read_csv(ROOT / "atlas/examples/rodda.csv")
        .set_index("cell_type")
        .to_dict(orient="index")
    )
    info = {
        "inventory": len(kin),
        "structures": int(ok.sum()),
        "rna": int(kin.measured.sum()),
        "overlap": int((ok & kin.measured).sum()),
        "expressedStructures": int((ok & (kin.training_detection > 0)).sum()),
        "profiles": len(profiles),
        "visium": len(spots),
    }
    bundle = {
        "info": info,
        "genes": GENES,
        "profiles": profiles,
        "spots": spots,
        "stroma": stroma,
    }
    library.write_text(
        json.dumps(bundle, separators=(",", ":"), allow_nan=False) + "\n"
    )
    print(info, obs[train].type.value_counts().to_dict())


def xenium(file, out):
    validate(file, "Xenium")
    df = pd.read_csv(
        file, sep="\t", usecols=["slide", "fov", "tm", "x_cell", "y_cell", "cell_type"]
    )
    rows = []
    df = df.dropna(subset=["x_cell", "y_cell"]).copy()
    for (slide, region, day), area in df.groupby(["slide", "fov", "tm"]):
        coords = lambda name, area=area: (
            area.loc[area.cell_type == name, ["x_cell", "y_cell"]].values
        )
        if not len(coords("LEC")):
            continue
        tree = cKDTree(coords("LEC"))
        for label in ["T cells", "B cells"]:
            cells = coords(label)
            if len(cells):
                rows.append(
                    [
                        slide,
                        region,
                        day,
                        label,
                        len(cells),
                        len(coords("LEC")),
                        *np.quantile(tree.query(cells)[0], [0.1, 0.5, 0.9]),
                    ]
                )
    pd.DataFrame(
        rows,
        columns=[
            "slide",
            "region",
            "day",
            "type",
            "n",
            "lec",
            "p10_um",
            "median_um",
            "p90_um",
        ],
    ).to_csv(out / "xenium.csv", index=False)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ["sc", "st", "md"]:
        cli.add_argument(name, type=Path)
    cli.add_argument("--xenium", type=Path)
    cli.add_argument("--out", type=Path, default=ROOT / "v13/results")
    cli.add_argument("--library", type=Path, default=ROOT / "v13/profiles.json")
    args = cli.parse_args()
    prepare(args.sc, args.st, args.md, args.out, args.library)
    if args.xenium:
        xenium(args.xenium, args.out)
