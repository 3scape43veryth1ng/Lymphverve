"""Rebuild the mouse kinase reference from the pinned prokvis2 and mouse lymph node archives."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import rdata
from scipy.sparse import csc_matrix

out = Path(__file__).resolve().parent
p, q = map(Path, sys.argv[1:3])
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
source = json.loads((out.parent / "atlas/provenance.json").read_text())["scRNA"]
assert sha(q) == source["sha256"]
d = next(iter(rdata.read_rda(p).values()))["mm"]["kinome"]
d = d.drop_duplicates("Uniprot_Accession").fillna("")
a = rdata.read_rda(q)["MouseDLN.SCE"]
m = a.colData.listData
s = a.assays.data.listData[0]
matrix = csc_matrix((s.x, s.i, s.p), shape=s.Dim)
genes = list(s.Dimnames[0])
allcells = (np.asarray(m["MS"]).astype(str) == "False") & (
    m["doublet_predictions"] == 0
)
kinds = {
    "B": ["Mature B cells", "Ifit3-high B cells"],
    "T": ["CD8 T cells", "CD4 T cells", "GD T cells", "Tregs"],
    "DC": ["cDC1s", "Migratory DCs", "cDC2s", "pDCs"],
}
avgs = {}
counts = {}
for kind, labels in kinds.items():
    vals = []
    for batch in [2, 3]:
        take = allcells & np.isin(m["cell_types"], labels) & (m["batch"] == batch)
        n = int(take.sum())
        counts[kind + str(batch)] = n
        vals.append(
            np.array(matrix[:, take] @ (10000.0 / m["total_counts"][take])).ravel() / n
        )
    avgs[kind] = np.mean(vals, axis=0)
rows = []
for _, r in d.iterrows():
    sym = r.MGI_Name or r.Uniprot_Gene_Name or r.Manning_Name
    idx = next(
        (genes.index(k) for k in [sym, r.Uniprot_Gene_Name] if k and k in genes), None
    )
    rows.append(
        dict(
            gene=sym,
            accession=r.Uniprot_Accession,
            group=r.Kinase_Group,
            family=r.Kinase_Family,
            name=r.Kinase_Name,
            **{
                k: None if idx is None else round(float(v[idx]), 6)
                for k, v in avgs.items()
            },
        )
    )
info = {
    "source": "https://raw.githubusercontent.com/yasche/prokvis2/78dca01324353f3ea59f1654bf8b473c8e82c182/data/kinome_data.rda",
    "sha256": sha(p),
    "rna": source,
    "counts": counts,
    "n_catalogue": 572,
    "accessions": len(rows),
    "matched": sum(r["B"] is not None for r in rows),
}
print(info)
print([r for r in rows if r["gene"] in ["Mapk1", "Mapk3", "Akt1", "Syk", "Lck"]])
pd.DataFrame(rows).to_csv(out / "kinases.csv", index=False)
(out / "kinases.json").write_text(
    json.dumps({"info": info, "rows": rows}, separators=(",", ":"), allow_nan=False)
)
