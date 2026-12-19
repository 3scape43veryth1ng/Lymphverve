"""Descriptive audit of selected signaling transcripts and pairwise coverage.
No inferred cell contacts. The original 90-region sample is locked by ID.
"""

import hashlib, sys, io, json, zipfile
from pathlib import Path
import pandas as pd
import numpy as np

root = Path(__file__).resolve().parent
cache = Path(sys.argv[1])
ref = json.loads((root.parent / "follicle/atlas.json").read_text())["files"]
for n in ["wta.pkc", "dcc.zip"]:
    assert hashlib.sha256((cache / n).read_bytes()).hexdigest() == ref[n][1]
df = pd.read_csv(root.parent / "follicle/geomx.csv").set_index("dcc")
assert len(df) == 90
panel = json.loads((cache / "wta.pkc").read_text())["Targets"]
ends = "Il7 Il7r Tnfsf13b Tnfrsf13c Ccl19 Ccl21a Ccr7 Cxcl13 Cxcr5 Ch25h Cyp7b1 Hsd3b7 Gpr183 Cd40lg Cd40 Icos Icosl Il21 Il21r H2-Ab1 Cd4 Ifng Ifngr1 Vegfa Vegfc Prox1 Lyve1 Flt4 Il17a Il4 Il13".split()
cols = ["sample", "LN", "Segment", "region_3", "q3"]
out = df[cols].copy()
codes = {
    r["DisplayName"]: [p["RTS_ID"] for p in r["Probes"]]
    for r in panel
    if r["DisplayName"] in ends
}
with zipfile.ZipFile(cache / "dcc.zip") as f:
    for i in out.index:
        b = f.read(i).split(b"<Code_Summary>")[1].split(b"</Code_Summary>")[0]
        s = pd.read_csv(io.BytesIO(b), header=None, index_col=0)[1]
        for k in ends:
            out.loc[i, k] = s.reindex(codes.get(k, [])).mean() / out.loc[i, "q3"]
assert np.allclose(df["Cxcl13"], out["Cxcl13"], atol=1e-6)
out.to_csv(root / "regions.csv", float_format="%.6g")
pairs = []
for a, b in [
    ("Il7", "Il7r"),
    ("Tnfsf13b", "Tnfrsf13c"),
    ("Ccl19", "Ccr7"),
    ("Ccl21a", "Ccr7"),
    ("Cxcl13", "Cxcr5"),
    ("Cd40lg", "Cd40"),
    ("Icos", "Icosl"),
    ("Il21", "Il21r"),
    ("Ifng", "Ifngr1"),
    ("Vegfc", "Flt4"),
]:
    n = int(out[[a, b]].notna().all(axis=1).sum())
    pairs.append(
        dict(
            gene1=a,
            gene2=b,
            available1=out[a].count(),
            available2=out[b].count(),
            available_both=n,
            regions_total=len(out),
            median1=out[a].median(),
            median2=out[b].median(),
        )
    )
v = pd.DataFrame(pairs)
print(v.round(3).to_string(index=False))
v.to_csv(root / "coverage.csv", index=False, float_format="%.6g")
