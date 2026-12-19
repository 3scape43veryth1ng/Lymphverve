"""Sensitivity of regional marker contrasts to specimen and segment selection. No simulation input."""

import pandas as pd
from pathlib import Path

base = Path(__file__).resolve().parent
data = pd.read_csv(base / "geomx.csv")
sets = [("pooled", "all", data)]
for key in ["sample", "Segment"]:
    for k, x in data.groupby(key):
        sets.append((key, k, x))
for label in data["LN"].unique():
    sets.append(("omit_LN", label, data[data["LN"] != label]))
rows = []
for method, subset, x in sets:
    h = x[x.BT >= x.BT.quantile(0.75)]
    l = x[x.BT <= x.BT.quantile(0.25)]
    for gene in ["Cxcl13", "Ccl19", "Ccl21a", "Ltb"]:
        rows.append(
            [
                method,
                subset,
                len(x),
                len(h),
                len(l),
                gene,
                h[gene].median() / l[gene].median(),
                x[gene].corr(x.BT, method="spearman"),
            ]
        )
v = pd.DataFrame(
    rows,
    columns=["method", "subset", "n", "high_n", "low_n", "gene", "median_ratio", "rho"],
)
v.to_csv(base / "spatial_audit.csv", index=False)
print(v.query("gene=='Cxcl13' and method!='omit_LN'").round(3).to_string(index=False))
print(
    v.query("method=='omit_LN'")
    .groupby("gene")
    .median_ratio.agg(["min", "max"])
    .round(3)
)
