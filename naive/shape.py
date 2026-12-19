"""Independent audit of domain merging and scaffold pores using archived coordinates."""

import numpy as np, pandas as pd, sys, json
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from pathlib import Path

src = Path(sys.argv[1])
out = Path(__file__).resolve().parent / "results"
out.mkdir(exist_ok=True)


def radius(xyz):
    x, y, z = xyz.T / 0.36
    v = y / 350
    w = z / 198
    exp = np.exp(-10 * v * v - 2 * w * w)
    u = (x + 71 * exp - 30 * v * v) / (
        246 * (1 - 0.115 * v + 0.035 * np.sin(6 * v)) - 64 * exp
    )
    return u * u + v * v + w * w


def grid(r):
    q = np.mgrid[-120:121:r, -132:133:r, -84:85:r].reshape(3, -1).T
    return q[radius(q) <= 1]


def shape(sites, truth):
    r = np.array(truth)[:, :3].astype(int)
    x = sites[r[:, 2]]
    tree = cKDTree(x)
    p = grid(12)
    # Probe connectivity before the shape and inner/outer contrast filters.
    counts = tree.query_ball_point(p, 32, return_length=True)
    b = cKDTree(x[r[:, 1] == 1]).query_ball_point(p, 32, return_length=True)
    core = p[(b >= 50) & (b >= 0.7 * counts)]
    if not len(core):
        return dict(
            components=0, probes=0, dominant_share=0, largest=0, compactness=0, inside=0
        )
    i, j = cKDTree(core).query_pairs(18, output_type="ndarray").T
    k, labels = connected_components(
        csr_matrix((np.ones(len(i)), (i, j)), shape=(len(core), len(core))),
        directed=False,
    )
    n = np.bincount(labels)
    q = core[labels == n.argmax()]
    center = q.mean(0)
    v = np.einsum("ij,ij->i", q - center, q - center)
    R = max(32, np.sqrt(sorted(v)[int(np.ceil(len(q) * 0.8)) - 1]))
    C = (q - center).T @ (q - center)
    shape = 27 * np.linalg.det(C) / max(1, np.trace(C) ** 3)
    inside = r[tree.query_ball_point(center, R), 1].mean()
    return dict(
        components=int(sum(n >= 14)),
        probes=len(core),
        dominant_share=len(q) / len(core),
        largest=len(q),
        compactness=shape,
        inside=inside,
    )


def pores(sites, d):
    nodes = sites[np.array(d["nodes"])[:, 0].astype(int)]
    edges = np.array(d["edges"])
    a = nodes[edges[:, 0]]
    b = nodes[edges[:, 1]]
    samples = np.concatenate([a + t * (b - a) for t in np.linspace(0, 1, 41)])
    pts = grid(2)
    r = np.minimum(
        cKDTree(nodes).query(pts)[0] - 4, cKDTree(samples).query(pts)[0] - 1.3
    )
    # Exclude surface shells from summary. Greedy packing with grid centre updates.
    qi = pts[r > 2]
    r = r[r > 2]
    tree = cKDTree(qi)
    import heapq

    heap = [(-v, i) for i, v in enumerate(r)]
    heapq.heapify(heap)
    spheres = []
    while heap:
        val, i = heapq.heappop(heap)
        if r[i] < 2:
            continue
        if -val > r[i] + 1e-7:
            heapq.heappush(heap, (-r[i], i))
            continue
        if radius(qi[i]) < 0.6:
            spheres.append(r[i] * 2)
        ids = tree.query_ball_point(qi[i], 2 * r[i])
        r[ids] = np.minimum(r[ids], np.linalg.norm(qi[ids] - qi[i], axis=1) - r[i])
    v = np.array(spheres)
    return dict(
        spheres=len(v),
        volume_weighted_um=np.average(v, weights=v**3),
        median_um=np.median(v),
        number_mean_um=np.mean(v),
    )


results = []
gaps = []
for label in ["m_rest", "rest"]:
    for seed in [42, 43, 44, 101, 102, 103]:
        d = json.loads((src / f"{label}-{seed}.json").read_text())
        sites = np.array(d["sites"])
        for key, m in [("baseline", 240), ("cells", 600)]:
            results.append(
                dict(
                    arm=label,
                    seed=seed,
                    minute=m,
                    persistent=d["rows"][m // 10]["persistent"],
                    **shape(sites, d[key]),
                )
            )
        gaps.append(dict(arm=label, seed=seed, **pores(sites, d)))
        print(results[-1], gaps[-1], flush=True)
for rows, name in [(results, "domains"), (gaps, "mesh")]:
    df = pd.DataFrame(rows)
    df.to_csv(out / (name + ".csv"), float_format="%.6f", index=False)
    print(
        df.groupby(["arm", "minute"] if name == "domains" else "arm")
        .mean()
        .round(3)
        .to_string()
    )
