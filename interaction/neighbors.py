"""A descriptive, held-out comparison of two-dimensional lymphocyte mixing.
Shuffling B/T identities within each plane gives exact finite-sample expectations.
No position, annotation or statistic from this file enters model dynamics.
"""

from pathlib import Path
import json, sys, hashlib
from math import comb
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

root = Path(__file__).resolve().parent
cache, sections = map(Path, sys.argv[1:3])
ref = json.loads((root.parent / "follicle/atlas.json").read_text())["files"]
raw = cache / "meta.gz"
assert hashlib.sha256(raw.read_bytes()).hexdigest() == ref["meta.gz"][1]
a = pd.read_csv(
    raw, sep="\t", usecols=["cell_type", "slide", "fov", "x_cell", "y_cell"]
)
assert len(a) == 981557
a = a.dropna(subset=["x_cell", "y_cell"])
assert len(a) == 933233
a["t"] = a.cell_type.map({"T cells": 0, "B cells": 1, "Fibroblasts": 5})
out = []


def check(origin, ident, planes):
    results = []
    for x in planes:
        y = x[x[:, 0] < 2]
        f = x[x[:, 0] == 5, 1:3]
        n = len(y)
        if n < 2:
            continue
        tree = cKDTree(y[:, 1:3])
        t = y[:, 0]
        b = int(sum(t))
        dist, ids = tree.query(y[:, 1:3], k=2)
        idx = np.where(ids[:, 0] == np.arange(n), ids[:, 1], ids[:, 0])
        results.append(
            dict(
                metric="opposite",
                k=1,
                n=n,
                positive=int((t[idx] != t).sum()),
                expected=2 * b * (n - b) / (n - 1),
                dist=dist[:, 1],
            )
        )
        if not len(f):
            continue
        d, i = tree.query(f, k=min(n, 10))
        for k in [2, 6, 10]:
            if n < k:
                continue
            m = t[i[:, :k]].sum(1)
            null = 1 - (comb(b, k) + comb(n - b, k)) / comb(n, k)
            results.append(
                dict(
                    metric="mixed",
                    k=k,
                    n=len(f),
                    positive=int(((m > 0) & (m < k)).sum()),
                    expected=null * len(f),
                    dist=d[:, k - 1],
                )
            )
    for k in [1, 2, 6, 10]:
        sub = [z for z in results if z["k"] == k]
        n = sum(z["n"] for z in sub)
        obs = sum(z["positive"] for z in sub) / n
        exp = sum(z["expected"] for z in sub) / n
        r = np.concatenate([z["dist"] for z in sub])
        assert n == r.size and 0 <= obs <= 1 and 0 <= exp <= 1
        out.append(
            dict(
                source=origin,
                sample=ident,
                metric=sub[0]["metric"],
                k=k,
                n=n,
                observed=obs * 100,
                random=exp * 100,
                difference=(obs - exp) * 100,
                median_radius_um=np.median(r),
            )
        )


for (slide, fov), v in a.groupby(["slide", "fov"]):
    check(
        "Xenium",
        slide.replace(" ", "_") + "_" + fov,
        [v[["t", "x_cell", "y_cell"]].dropna().to_numpy()],
    )
for seed in range(42, 45):
    for snap in json.loads((sections / f"model-{seed}.json").read_text()):
        x = np.array(snap["cells"])
        z = np.floor(x[:, 3] / 20.0)
        check("model" + str(snap["time"]), str(seed), [x[z == v] for v in np.unique(z)])
v = pd.DataFrame(out)
assert len(v) == 68
v.to_csv(root / "neighbors.csv", float_format="%.6f", index=False)
med = v.groupby(["source", "k"], as_index=False)[
    ["observed", "random", "difference", "median_radius_um"]
].median()
print(med.to_string(index=False))
med.to_csv(root / "neighbors_summary.csv", float_format="%.6f", index=False)
