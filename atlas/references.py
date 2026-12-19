"""Export compact, annotated control cell x gene matrices and an independent, immunized coordinate example."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import rdata
from scipy.sparse import csc_matrix

here = Path(__file__).resolve().parent
out = here / "examples"
sc, xe = map(Path, sys.argv[1:3])


def digest(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


url = "https://raw.githubusercontent.com/diegommcc/SpatialDDLSdata/9e60e67ccb42da479d274b57d60563f5c8301447/data/MouseDLN.SCE.rda"
assert digest(sc) == "2ee90618363f57965908942badec86c5f8769cf4590e0fde6eb781c335ee7a76"
a = rdata.read_rda(sc)["MouseDLN.SCE"]
m = a.colData.listData
d = a.assays.data.listData[0]
x = csc_matrix((d.x, d.i, d.p), shape=d.Dim)
assert x.shape == (12854, 14989) and np.array_equal(m["CellID"], d.Dimnames[1])
assert np.allclose(m["total_counts"], np.asarray(x.sum(axis=0)).ravel())
sel = (np.asarray(m["MS"]).astype(str) == "False") & (m["doublet_predictions"] == 0)
genes = [
    "Cd79a",
    "Cd79b",
    "Ms4a1",
    "Cd19",
    "Cd3d",
    "Cd3e",
    "Trac",
    "Cxcr5",
    "Ccr7",
    "Ltb",
    "Cr2",
    "Fcer2a",
    "Bcl6",
    "Gpr183",
    "Ccl19",
    "Ccl21a",
    "Cxcl13",
    "Itgax",
    "Flt3",
    "Zbtb46",
    "H2-Ab1",
    "Xcr1",
    "Siglech",
    "Ly75",
    "Clec10a",
    "Csf1r",
    "Lyz2",
    "Fcgr1",
    "Adgre1",
    "Cd68",
    "C1qa",
    "Ncr1",
    "Klrb1c",
    "Nkg7",
    "Prf1",
]
g = list(d.Dimnames[0])
gs = [v for v in genes if v in g]
obs = pd.DataFrame(
    {
        "id": m["CellID"][sel],
        "sample": ["batch" + str(k) for k in m["batch"][sel]],
        "cell_type": m["cell_types"][sel],
        "total": m["total_counts"][sel].astype(int),
    }
)
obs[gs] = x[[g.index(v) for v in gs]][:, sel].toarray().T.astype(int)
print(obs.groupby(["cell_type", "sample"]).size().unstack(), len(obs), gs)
obs.to_csv(out / "sc_mouse.csv", index=False)
# Existing marker/reference tables derived from GSE112903
d0 = json.loads((here.parent / "follicle/atlas.json").read_text())["atlas"]
d1 = json.loads((here.parent / "interaction/markers.json").read_text())
pd.DataFrame([dict(cell_type=k, **(d0[k] | d1[k])) for k in d0]).to_csv(
    out / "rodda.csv", index=False
)
# Visium control reuses the matched barcodes, coordinates and the same total as v6.
ref = pd.read_csv(here.parent / "boundary/pbs.csv").drop(
    columns=["score", "high", "rim"]
)
if len(sys.argv) > 3:
    st = Path(sys.argv[3])
    assert (
        digest(st)
        == json.loads((here.parent / "boundary/spatial.json").read_text())["sha256"]
    )
    b = rdata.read_rda(st)["MouseDLN.ST"]
    sx = b.assays.data.listData[0]
    extra = [v for v in gs if v in sx.dim_0.values and v not in ref.columns]
    ref[extra] = sx.sel(dim_0=extra, dim_1=ref.id.tolist()).values.T.astype(int)
ref.to_csv(out / "visium_pbs.csv", index=False)
cells = []
for frame in pd.read_csv(
    xe,
    sep="\t",
    chunksize=50000,
    usecols=["slide", "fov", "mouse", "cell_id", "cell_type", "x_cell", "y_cell"],
):
    cells.append(frame.query('slide=="section 1" and fov=="A"'))
xe0 = pd.concat(cells)
assert (
    len(xe0) == 88480
    and xe0.cell_id.is_unique
    and not xe0[["x_cell", "y_cell"]].isna().any().any()
)
xe0[["cell_id", "x_cell", "y_cell", "cell_type"]].rename(
    columns={"cell_id": "id", "x_cell": "x", "y_cell": "y"}
).to_csv(out / "xenium_A.csv", index=False, float_format="%.5f")
print(xe0.mouse.value_counts(), xe0.cell_type.value_counts())
meta = {
    "scRNA": {
        "url": url,
        "sha256": digest(sc),
        "subset": "MS=False and doublet_predictions=0",
        "cells": len(obs),
        "batches": obs["sample"].value_counts().to_dict(),
    },
    "Visium": json.loads((here.parent / "boundary/spatial.json").read_text()),
    "Xenium": {
        "url": json.loads((here.parent / "naive/reference.json").read_text())["xenium"],
        "sha256": digest(xe),
        "sample": "section 1, A, 42 day",
        "n": len(xe0),
    },
    "Rodda": {
        "accession": "GSE112903",
        "source": json.loads((here.parent / "follicle/atlas.json").read_text())[
            "files"
        ]["rodda.rda"],
    },
}
(here / "provenance.json").write_text(json.dumps(meta, indent=2))
