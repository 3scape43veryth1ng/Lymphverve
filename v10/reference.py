"""Create a lossless counts reference and a bounded default prior from MouseDLN.SCE."""

import hashlib
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import rdata
from scipy.sparse import csc_matrix, csr_matrix

root = Path(__file__).resolve().parent


def extract(source, output):
    meta = json.loads((root.parent / "atlas/provenance.json").read_text())["scRNA"]
    if hashlib.sha256(source.read_bytes()).hexdigest() != meta["sha256"]:
        raise ValueError("MouseDLN.SCE input checksum mismatch")
    a = rdata.read_rda(source)["MouseDLN.SCE"]
    m = a.colData.listData
    x = a.assays.data.listData[0]
    subset = (np.asarray(m["MS"]).astype(str) == "False") & (
        m["doublet_predictions"] == 0
    )
    types = {
        "Mature B cells": "B",
        "Ifit3-high B cells": "B",
        "CD8 T cells": "T",
        "CD4 T cells": "T",
        "GD T cells": "T",
        "Tregs": "T",
        "cDC1s": "DC",
        "Migratory DCs": "DC",
        "cDC2s": "DC",
        "pDCs": "DC",
    }
    obs = (
        pd.DataFrame(
            {
                "cell_type": [types.get(str(t), str(t)) for t in m["cell_types"]],
                "annotation": np.asarray(m["cell_types"]).astype(str),
                "batch": np.asarray(m["batch"]).astype(str),
            },
            index=x.Dimnames[1],
        )
        .loc[subset]
        .copy()
    )
    data = ad.AnnData(
        X=csr_matrix(csc_matrix((x.x, x.i, x.p), shape=x.Dim).T[subset]),
        obs=obs,
        var=pd.DataFrame(index=x.Dimnames[0]),
    )
    data.var_names_make_unique()
    data.write_h5ad(output, compression="gzip")
    cp = data.X.multiply(10000 / np.maximum(1, np.asarray(data.X.sum(axis=1)))).tocsr()
    ref = {}
    for t in ("B", "T", "DC"):
        sel = obs.cell_type == t
        vals = np.mean(
            [
                np.asarray(cp[(sel & (obs.batch == b)).values].mean(axis=0)).ravel()
                for b in sorted(obs.batch.unique())
            ],
            axis=0,
        )
        ref[t] = {
            s.upper(): round(float(v), 6) for s, v in zip(data.var_names, vals) if v > 0
        }
    path = output.with_suffix(".json")
    path.write_text(json.dumps(ref))
    print(data.shape, {t: r.get("IFNG") for t, r in ref.items()})


def reduced(source):
    import re

    genes = set(re.findall(r"[a-zA-Z][a-zA-Z0-9]*", (root / "catalog.js").read_text()))
    genes = {v.upper() for v in genes} | {
        "TNFSF13B",
        "IFNG",
        "CCL21A",
        "MAPK1",
        "AKT1",
        "LCK",
        "SYK",
    }
    ref = json.loads(source.with_suffix(".json").read_text())
    panel = {t: {k: v for k, v in r.items() if k in genes} for t, r in ref.items()}
    d = ad.read_h5ad(source, backed="r")
    mask = d.obs.cell_type == "T"
    freq = float(np.mean(d[mask, "Ifng"].X.toarray() > 0))
    d.file.close()
    (root / "priors.json").write_text(
        json.dumps({"T_Ifng_detected": freq, "ref": panel}, indent=2) + "\n"
    )


if __name__ == "__main__":
    extract(*map(Path, sys.argv[1:3]))
    reduced(Path(sys.argv[2]))
