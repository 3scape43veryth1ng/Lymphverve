"""Extract only the PBS section of GSE173778 from a versioned SpatialExperiment."""

from pathlib import Path
import sys, hashlib, json
import numpy as np, pandas as pd, rdata
from scipy.spatial import distance_matrix
from scipy.sparse.csgraph import connected_components

root = Path(__file__).resolve().parent
url = "https://raw.githubusercontent.com/diegommcc/SpatialDDLSdata/9e60e67ccb42da479d274b57d60563f5c8301447/data/MouseDLN.ST.rda"
src = Path(sys.argv[1])
checksum = hashlib.sha256(src.read_bytes()).hexdigest()
assert checksum == "f41437afa01b5216fefcd2c68f96b687cb3f7a848eed153d333662b457f779ed"
a = rdata.read_rda(src)["MouseDLN.ST"]
md = a.colData.listData
xy = a.int_colData.listData["spatialCoords"].values
x = a.assays.data.listData[0]
assert x.shape == (13948, 1092) and np.all(x.dim_1.values == md["CellID"])
sel = md["lymph_node"] == "PBS"
assert sum(sel) == 369
l = "Cd79a Cd79b Ms4a1 Cd19 Cd3d Cd3e Trac Cxcl13 Ccl21a Ccl19 Gpr183 Ch25h Hsd3b7 Cyp7b1 Cxcr5 Ccr7 Ltbr Ltb Tnfsf13b Cr2 Fcer2a Mfge8 Bcl6 Aicda Pdpn Col1a1 Hspg2 Tnfsf11".split()
v = pd.DataFrame(x.sel(dim_0=l).values[:, sel].T, columns=l)
y = v.div(md["total_counts"][sel], axis=0) * 1e4
b = y[["Cd79a", "Cd79b", "Ms4a1"]].mean(axis=1)
t = y[["Cd3d", "Cd3e", "Trac"]].mean(axis=1)
z = b / b.mean() - t / t.mean()
D = distance_matrix(xy[sel], xy[sel])
unit = np.median(np.sort(D, axis=1)[:, 1])
A = (D > 0) & (D < unit * 1.2)
hi = z >= z.quantile(0.75)
lo = z <= z.quantile(0.25)
rim = (A @ hi.astype(int).values > 0) & ~hi
other = ~(rim | hi)
tab = pd.DataFrame(
    {
        "total": v.sum(),
        "positive": (v > 0).sum(),
        "rho": y.corrwith(z, method="spearman"),
        "low": y[lo].mean(),
        "high": y[hi].mean(),
        "rim": y[rim].mean(),
        "other": y[other].mean(),
    }
)
tab.to_csv(root / "genes.csv", float_format="%.7g")
print(tab.loc[["Cxcl13", "Ccl19", "Ccl21a"]])
coords = pd.DataFrame(
    {
        "id": md["CellID"][sel],
        "x": xy[sel, 0],
        "y": xy[sel, 1],
        "total": md["total_counts"][sel],
        "score": z,
        "high": hi.astype(int),
        "rim": rim.astype(int),
    }
)
pd.concat([coords, v.astype(int)], axis=1).to_csv(
    root / "pbs.csv", index=False, float_format="%.8g"
)


def sizes(mask):
    n, o = connected_components(A[mask][:, mask], directed=False)
    return sorted(np.bincount(o).tolist(), reverse=True)


W = tab.loc[["Ccl19", "Ccl21a"]]
# Within-gene contrasts, not cross-transcript abundances.
contrast = (W.low - W.high) / (W.low + W.high)
weights = contrast / contrast.sum()
clusters = {str(q): sizes(z >= z.quantile(q)) for q in [0.65, 0.7, 0.75, 0.8, 0.85]}
adj = A @ np.array(z) / A.sum(1).clip(min=1)
val = dict(
    url=url,
    sha256=checksum,
    section="PBS",
    n=int(sel.sum()),
    high=int(sum(hi)),
    rim=int(sum(rim)),
    pitch=float(unit),
    neighbors=int(A.sum() // 2),
    lag_r=float(np.corrcoef(z, adj)[0, 1]),
    components=clusters,
    weights=weights.to_dict(),
)
print(val)
(root / "spatial.json").write_text(json.dumps(val, indent=2))
