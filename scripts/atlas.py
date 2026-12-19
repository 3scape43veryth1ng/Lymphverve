"""Rebuild the small spatial reference, MLP ensemble and AlphaFold coarse-grained models."""

import os, sys, json, io, urllib.request, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.neural_network import MLPRegressor
from sklearn.metrics import mean_absolute_error, r2_score

ROOT = Path(__file__).resolve().parents[1]
CACHE = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / ".cache"
CACHE.mkdir(exist_ok=True, parents=True)
OUT = ROOT / "data"
meta = {}


def fetch(name, repo, path):
    url = "https://raw.githubusercontent.com/" + repo + "/" + path
    f = CACHE / name
    if not f.exists():
        f.write_bytes(urllib.request.urlopen(url, timeout=40).read())
    meta[name] = dict(url=url, sha256=hashlib.sha256(f.read_bytes()).hexdigest())
    return f


cellRepo = "AidaKhaleghi/lymph-node-spatial/54a2c685d3de177bad255ef51dcce2ae5312be9e"
geneRepo = (
    "qkrvlfg123/visium-lymph-node-spatial/bfec1868086b5a399095f22f5a17d24798263ef9"
)
spatial = "Qasim-Hussain-Code/Spatial_Transcriptomics_Atlas/d7078a21cad848af5b15620d2f421b51a696d98f"
afRepo = "thompgt/alphafold-explorer/f4080714c1ed525cc8a58c6d980b467277d0523d"
prefix = "data/Human_Lymph_Node/spatial/"
s = pd.read_csv(
    fetch("cells.csv", cellRepo, "results/04_cell_abundance_q05.csv"), index_col=0
)
labels = (
    pd.read_csv(
        fetch("labels.csv", geneRepo, "results/cluster_labels.csv"), index_col=0
    )
    .loc[s.index, "cluster"]
    .values
)
genes = pd.read_csv(
    fetch("genes.csv", geneRepo, "results/known_marker_means.csv"), index_col=0
)
pos = pd.read_csv(
    fetch("lymph.csv", spatial, prefix + "tissue_positions_list.csv"),
    header=None,
    index_col=0,
).loc[s.index]
(OUT / "section.png").write_bytes(
    fetch("he.png", spatial, prefix + "tissue_lowres_image.png").read_bytes()
)
scale = json.loads(
    fetch("scale.json", spatial, prefix + "scalefactors_json.json").read_text()
)["tissue_lowres_scalef"]
assert (pos[1] == 1).all() and s.shape == (3991, 34)
# Keep only identified lineages, excluding ILC, mast and monocytes. Group NKT with T.
groups = [
    [x for x in s if x.startswith("T_") or x == "NKT"],
    [x for x in s if x.startswith("B_") and x != "B_plasma"],
    [x for x in s if x.startswith("DC_")],
    ["Macrophages_M1", "Macrophages_M2"],
    ["B_plasma"],
    ["Endo", "FDC", "VSMC"],
    ["NK"],
]
X = np.stack([s[g].sum(axis=1) for g in groups], 1)
X = X / X.sum(1, keepdims=True)
Y = genes.loc[labels].values
# Spatial blocking, all statistics fit only on the training area. Targets are weak cluster means.
hold = ((pos[2].values // 14 + 3 * (pos[3].values // 22)) % 5) == 0


def fit(ix, n):
    x0 = X[ix].mean(0)
    xs = X[ix].std(0)
    y0 = Y[ix].mean(0)
    ys = Y[ix].std(0)
    params = []
    pred = []
    for seed in range(n):
        model = MLPRegressor(
            hidden_layer_sizes=(24,),
            activation="tanh",
            alpha=0.08,
            max_iter=650,
            early_stopping=True,
            n_iter_no_change=10,
            tol=0.00045,
            random_state=seed + 83,
        )
        model.fit((X[ix] - x0) / xs, (Y[ix] - y0) / ys)
        pred.append(model.predict((X - x0) / xs) * ys + y0)
        params.append(
            [a.round(6).tolist() for a in [*model.coefs_, *model.intercepts_]]
        )
    return dict(
        norm=[v.round(7).tolist() for v in [x0, xs, y0, ys]], nets=params
    ), np.mean(pred, 0)


_, p = fit(~hold, 4)
test = dict(
    n=int(sum(hold)),
    mae=round(mean_absolute_error(Y[hold], p[hold]), 4),
    meanBaseline=round(float(np.abs(Y[hold] - Y[~hold].mean(0)).mean()), 4),
    r2=r2_score(Y[hold], p[hold], multioutput="raw_values").round(3).tolist(),
)
print(test)
model, _ = fit(np.ones(len(X), dtype=bool), 4)
spots = [
    [
        b,
        round(r[5] * scale, 2),
        round(r[4] * scale, 2),
        int(k),
        *np.round(x * 10000).astype(int).tolist(),
    ]
    for (b, r), k, x in zip(pos.iterrows(), labels, X)
]
atlas = dict(
    groups=groups,
    genes=genes.columns.tolist(),
    means=genes.values.tolist(),
    spots=spots,
    model=model,
    test=test,
)
(OUT / "atlas.json").write_text(json.dumps(atlas, separators=(",", ":")))
proteins = []
for name, uid in [("ERK2", "P28482"), ("AKT1", "P31749"), ("LCK", "P06239")]:
    f = fetch(uid + ".cif", afRepo, "data/structures/AF-" + uid + "-F1.cif")
    residues = [
        l.split()
        for l in f.read_text().splitlines()
        if l.startswith("ATOM ") and l.split()[3] == "CA"
    ]
    xyz = np.array([r[10:13] for r in residues], float)
    assert np.all(np.linalg.norm(np.diff(xyz, axis=0), axis=1) < 4.3)
    proteins.append(
        dict(
            name=name,
            uid=uid,
            xyz=(xyz - xyz.mean(0)).round(3).tolist(),
            confidence=[round(float(r[14]), 1) for r in residues],
            seq="".join(r[-1] for r in residues),
        )
    )
    print(uid, len(xyz), np.mean(proteins[-1]["confidence"]))
(OUT / "af.json").write_text(json.dumps(proteins, separators=(",", ":")))
(OUT / "sources.json").write_text(json.dumps(meta, indent=2))
