"""Post hoc spatial check using only spot adjacency and the B minus T score."""

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse.csgraph import connected_components, shortest_path
from scipy.spatial import distance_matrix

base = Path(__file__).resolve().parent
x = pd.read_csv(base / "pbs.csv")
D = distance_matrix(x[["x", "y"]], x[["x", "y"]])
A = (D > 0) & (D < 1.2 * np.median(np.sort(D, axis=1)[:, 1]))
H = shortest_path(A, directed=False, unweighted=True)
out = []
for quantile in [0.70, 0.75, 0.80]:
    high = x.score.ge(x.score.quantile(quantile)).values
    n, ids = connected_components(A[high][:, high], directed=False)
    groups = [np.where(high)[0][ids == j] for j in range(n)]
    J = np.array([H[g].min(0) for g in groups if len(g) >= 10])
    for radius in [1, 2, 3]:
        mask = (~high) & ((J <= radius).sum(0) >= 2)
        if quantile == 0.75 and radius == 2:
            x.loc[mask, ["id", "x", "y", "score"]].to_csv(
                base / "results/intermediate_spots.csv", index=False
            )
        genes = ["Cxcl13", "Ccl19", "Ccl21a", "Cxcr5", "Ccr7", "Cr2", "Mfge8"]
        y = x.loc[mask, genes].div(x.total[mask], axis=0) * 1e4
        out.append(
            dict(
                quantile=quantile,
                hops=radius,
                components=len(J),
                spots=int(mask.sum()),
                **y.mean().to_dict(),
            )
        )
pd.DataFrame(out).to_csv(base / "results/between.csv", index=False, float_format="%.7g")
