"""Independent areal density and LN conduit graph statistics. No cell-type labels enter the density computation."""

from pathlib import Path
import hashlib, io, zipfile, json, sys
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import load_npz
import pandas as pd

root = Path(__file__).resolve().parent
atlas = json.loads((root.parent / "follicle/atlas.json").read_text())["files"]
meta = Path(sys.argv[1])
assert hashlib.sha256(meta.read_bytes()).hexdigest() == atlas["meta.gz"][1]
x = pd.read_csv(meta, sep="\t", usecols=["slide", "fov", "x_cell", "y_cell"]).dropna()
assert len(x) == 933233
rows = []
for (s, f), g in x.groupby(["slide", "fov"]):
    p = g[["x_cell", "y_cell"]].values
    d = cKDTree(p).query(p, k=[2, 21, 51, 101])[0]
    rows.append(
        dict(
            slide=s,
            fov=f,
            n=len(p),
            nearest=float(np.median(d[:, 0])),
            **{
                f"density{k}": float(
                    np.median((k - 1) * 1e6 / (np.pi * d[:, i + 1] ** 2))
                )
                for i, k in enumerate([20, 50, 100])
            },
        )
    )
raw = Path(sys.argv[2]).read_bytes()
if (
    hashlib.sha256(raw).hexdigest()
    != "bdd750b0b2fecf43e6ec31657e1648d5760da5930cc2b51780f5bc37b20a3605"
):
    z = zipfile.ZipFile(io.BytesIO(raw))
    raw = z.read(next(p for p in z.namelist() if p.endswith("/Adjacency_matrices.zip")))
assert (
    hashlib.sha256(raw).hexdigest()
    == "bdd750b0b2fecf43e6ec31657e1648d5760da5930cc2b51780f5bc37b20a3605"
)
a = load_npz(
    io.BytesIO(zipfile.ZipFile(io.BytesIO(raw)).read("Adjacency_matrices/A_LN.npz"))
)
assert (a != a.T).nnz == 0 and a.nnz == 549812
r = dict(
    xenium=atlas["meta.gz"][0],
    conduits="https://github.com/SoleneS/RW_lymph_node/tree/513a4736957457ea9b26c25d70270905ae1bf765",
    areas=rows,
    density=float(np.median([r["density50"] for r in rows])),
    conduitDegree=a.nnz / a.shape[0],
    degrees=np.bincount(np.asarray(a.sum(1)).astype(int).ravel()).tolist(),
)
(root / "reference.json").write_text(json.dumps(r, indent=2))
print(r["density"], r["conduitDegree"])
