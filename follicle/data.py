"""Build the reference profiles. Pass a local cache dir, optionally --fetch."""

import argparse, hashlib, subprocess, pathlib, io, json, zipfile
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import rdata

parser = argparse.ArgumentParser()
parser.add_argument("cache", type=pathlib.Path)
parser.add_argument("--fetch", action="store_true")
args = parser.parse_args()
base = "https://raw.githubusercontent.com/rnabioco/antigen-exchange/99d011c2ab14ce24282083ee42f07ab529456a68/"
files = {
    "rodda.rda": (
        "https://raw.githubusercontent.com/rnabioco/antigen-tracking/ecf998a923d455a1fcb25464415a3b78230885c8/ref/ref_lymphnodestromal.rda",
        "e9a78f836408cae69d953f199af78f9c40ef10b1f7e85dd681b2f73ec6728ee4",
    ),
    "dcc.zip": (
        base + "results/geomx/counts/DCC-20230718.zip",
        "643e7c365144e4dcf438489415f360861a1cc0f339081fd00a530db2d53bee97",
    ),
    "wta.pkc": (
        base + "ref/Mm_R_NGS_WTA_v1.0.pkc",
        "37dccc0632797b9ca9705e4bd328b048f76413a5ae0d254ad4cca432fddfa4dc",
    ),
    "geomx.gz": (
        base + "results/geo/geomx_metadata.tsv.gz",
        "295cc90bff042bd2f3b2876333e5130a3c2430c18065b8a9cdc0f3bd0b34b7e8",
    ),
    "meta.gz": (
        base + "results/geo/xenium_metadata.tsv.gz",
        "8c90023e25f6c6166a5d1617c73437096018242f4eccd93ae323242ca7ffc732",
    ),
}
args.cache.mkdir(exist_ok=True, parents=True)
for k, (url, sha) in files.items():
    p = args.cache / k
    if args.fetch and not p.exists():
        subprocess.run(["curl", "-fLsS", "--retry", "2", url, "-o", str(p)], check=True)
    if hashlib.sha256(p.read_bytes()).hexdigest() != sha:
        raise ValueError(k)
dest = pathlib.Path(__file__).resolve().parent
x = rdata.read_rda(args.cache / "rodda.rda")["ref_lymphnodestromal"]
markers = [
    "Cxcl13",
    "Ccl19",
    "Ccl21a",
    "Cr2",
    "Tnfsf11",
    "Mfge8",
    "Madcam1",
    "Cxcl12",
    "Pdgfrb",
    "Il7",
    "Ltbr",
    "Tnfrsf1a",
]
assert x.shape == (16773, 9)
atlas = x.loc[markers].round(6)
df = pd.read_csv(args.cache / "geomx.gz", sep="\t").set_index("dcc")
mp = json.load(open(args.cache / "wta.pkc"))["Targets"]
genes = [
    "Cxcl13",
    "Ccl19",
    "Ccl21a",
    "Cr2",
    "Ltb",
    "Tnfsf11",
    "Madcam1",
    "Cd19",
    "Cd79a",
    "Ms4a1",
    "Cd3d",
    "Cd3e",
]
ids = {
    a["DisplayName"]: [pr["RTS_ID"] for pr in a["Probes"]]
    for a in mp
    if a["DisplayName"] in genes
}
endo = [
    p["RTS_ID"] for a in mp if a["CodeClass"].startswith("Endog") for p in a["Probes"]
]
with zipfile.ZipFile(args.cache / "dcc.zip") as z:
    for f in df.index:
        dat = z.read(f).split(b"<Code_Summary>")[1].split(b"</Code_Summary>")[0]
        s = pd.read_csv(io.BytesIO(dat), header=None, index_col=0)[1]
        q3 = np.percentile(np.maximum(1, s.reindex(endo).dropna().values), 75)
        for g, code in ids.items():
            df.loc[f, g] = s.reindex(code).mean() / q3
        df.loc[f, "q3"] = q3
df = df.dropna(
    subset=["Cd19", "Cd79a", "Ms4a1", "Cd3d", "Cd3e", "Cxcl13", "Ccl19", "Ccl21a"]
).copy()
df["BT"] = np.log1p(df[["Cd19", "Cd79a", "Ms4a1"]]).mean(axis=1) - np.log1p(
    df[["Cd3e", "Cd3d"]]
).mean(axis=1)
subsets = [df[df.BT >= df.BT.quantile(0.75)], df[df.BT <= df.BT.quantile(0.25)]]
data = {}
for g in genes:
    hi, lo = [float(t[g].median()) for t in subsets]
    data[g] = dict(
        high=hi, low=lo, ratio=hi / lo, rho=df[g].corr(df.BT, method="spearman")
    )
df[["sample", "LN", "region_3", "Segment", "q3", "BT"] + genes].round(6).to_csv(
    dest / "geomx.csv"
)
out = dict(
    atlas=atlas.T.to_dict("index"),
    spatial=data,
    files=files,
    counts=[len(df), df.LN.nunique()] + [len(d) for d in subsets],
)
(dest / "atlas.json").write_text(json.dumps(out, indent=2, allow_nan=False))
print(out["counts"], flush=True)
# The held-out Xenium summaries never enter the simulator.
d = pd.read_csv(
    args.cache / "meta.gz",
    sep="\t",
    usecols=["slide", "fov", "cell_type", "x_cell", "y_cell"],
)
result = []
radii = [30.0, 45.0, 75.0, 150.0]
for (slide, fov), f in d.groupby(["slide", "fov"]):
    clean = f.dropna(subset=["x_cell", "y_cell"])
    print(slide, fov, len(f), len(clean), flush=True)
    if clean.empty:
        continue
    b, t = [
        cKDTree(clean.loc[clean.cell_type == a, ["x_cell", "y_cell"]].to_numpy())
        for a in ["B cells", "T cells"]
    ]
    bb = (b.count_neighbors(b, radii) - b.n) // 2
    tt = (t.count_neighbors(t, radii) - t.n) // 2
    bt = b.count_neighbors(t, radii)
    for r, h, j, k in zip(radii, bb, bt, tt):
        result.append(
            dict(
                slide=slide,
                fov=fov,
                n=len(clean),
                nB=b.n,
                nT=t.n,
                r_um=r,
                bb=h,
                bt=j,
                tt=k,
                b_pp=100 * (2 * h / (2 * h + j) - (b.n - 1) / (b.n + t.n - 1)),
                t_pp=100 * (2 * k / (2 * k + j) - (t.n - 1) / (b.n + t.n - 1)),
            )
        )
v = pd.DataFrame(result)
v.to_csv(dest / "xenium.csv", index=False)
print(v.groupby("r_um")[["b_pp", "t_pp"]].median(), flush=True)
