"""Read-only spatial diagnostics in the 252 µm reference configuration."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
from pathlib import Path
import json, gzip, math, csv
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, shortest_path
from collections import deque

out = Path("study/results")
out.mkdir(exist_ok=True, parents=True)
raw = Path("study/raw")
cache = Path("study/cache")


def read_gz(f):
    with gzip.open(f) as z:
        return json.load(z)


def save(name, rr):
    with (out / (name + ".csv")).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, list(rr[0]))
        w.writeheader()
        w.writerows(rr)


def frame(id, t):
    return read_gz(raw / id / f"{t}.json.gz")


def load(id):
    return json.loads((cache / (id + ".json")).read_text())


def native(s):
    return "native-" + ("-".join([str(s)] * 3)) + "-base"


def ids(a, centers):
    B = a[a[:, 0] == 1, :]
    p = B[:, 1:4] * 0.36
    return [
        set(B[np.sum((p - c) ** 2, axis=1) <= 32**2, 4].astype(int)) for c in centers
    ]


def exchange(id, d, start=300, stop=360):
    ref = next(a for a in d if a["t"] == start)
    if len(ref["cores"]) < 2:
        return []
    cs = np.array([g["center"] for g in ref["cores"]])
    distance = np.linalg.norm(cs[0] - cs[1])
    if distance <= 64:
        return []
    seq = [ids(np.array(frame(id, t)["rows"]), cs) for t in range(start, stop + 1, 10)]
    rr = []
    for j in [0, 1]:
        any_visit = set()
        cross = set()
        for pair in seq:
            cross |= any_visit & pair[1 - j]
            any_visit |= pair[j]
        origin = seq[0][j]
        rr.append(
            dict(
                id=id,
                start=start,
                stop=stop,
                side=j,
                centerX=cs[j, 0],
                centerY=cs[j, 1],
                centerZ=cs[j, 2],
                distance=distance,
                B_at_start=len(origin),
                B_at_end=len(seq[-1][j]),
                startPresentEnd=len(origin & seq[-1][j]),
                startVisitedOther=len(origin & cross),
                everInOrigin=len(any_visit),
                observedTransfers=len(cross),
            )
        )
    return rr


def graph(id):
    meta = load(id)["meta"]
    a = np.array(frame(id, 0)["rows"])
    xy = a[a[:, 0] == 4, 1:4] * 0.36
    edges = np.array(meta["links"])
    i, j = edges[:, :2].astype(int).T
    G = np.zeros((len(xy), len(xy)))
    G[i, j] = G[j, i] = 1
    L = G.sum(0)
    eig = np.linalg.eigvalsh(np.diag(L) - G)
    S = shortest_path(csr_matrix(G), unweighted=True)
    E = xy[j] - xy[i]
    dir = E / np.linalg.norm(E, axis=1)[:, None]
    # Mid-plane statistics are anatomical descriptions, never inputs to the assay.
    central = abs(xy[:, 1]) <= 24
    crosses = xy[i, 1] * xy[j, 1] < 0
    return dict(
        id=id,
        F=meta["F"],
        nodes=len(xy),
        edges=len(i),
        meanDegree=L.mean(),
        degreeSD=L.std(),
        meanLength=edges[:, 2].mean(),
        degree1=int((L == 1).sum()),
        nComponents=connected_components(csr_matrix(G))[0],
        algebraicConnectivity=eig[1],
        diameter=S.max(),
        meanPath=S.sum() / len(xy) / (len(xy) - 1),
        axialAlignment=(dir[:, 1] ** 2).mean(),
        centerSlabFRC=central.sum(),
        crossingY0=crosses.sum(),
        upperNodes=(xy[:, 1] > 0).sum(),
        lowerNodes=(xy[:, 1] < 0).sum(),
    )


def inspect(id):
    d = load(id)["series"]
    packed = read_gz(cache / (id + ".json.gz"))
    pts = np.array(packed["points"])
    tree = cKDTree(pts)
    near = tree.query_ball_tree(tree, 18)
    rr = []
    for e, ct in zip(d, packed["map"]):
        if not 320 <= e["t"] <= 360:
            continue
        cnt = np.array(ct)
        f = np.divide(cnt[:, 0], np.maximum(1, cnt.sum(1)))
        f[cnt[:, 0] < 50] = 0
        allow = f >= 0.70
        # A single articulation probe disconnects the two high-density cores.
        bridge = e["bridge"]
        cutpoints = []
        connected = None
        if len(e["cores"]) == 2:
            pair = [tree.query(c["at"])[1] for c in e["cores"]]

            def path(skip=-1):
                start, end = pair
                path = [start]
                prev = {start: None, skip: None}
                for k in path:
                    if k == end:
                        ans = []
                        while k != None:
                            ans.append(k)
                            k = prev[k]
                        return ans
                    for q in near[k]:
                        if allow[q] and q not in prev:
                            path.append(q)
                            prev[q] = k
                return []

            q = path()
            connected = int(bool(q))
            assert connected == int(bridge.get("frac", 0) >= 0.7)
            if q:
                cutpoints = [k for k in q[1:-1] if not path(k)]
        m = e["info"][1]
        rr.append(
            dict(
                id=id,
                t=e["t"],
                n65=e["info"][0]["count"],
                n70=m["count"],
                n75=e["info"][2]["count"],
                pair70=m["pairs"],
                pair75=e["info"][2]["pairs"],
                n70_faces=e["face70"],
                coresConnected70=connected,
                articulationCount=len(cutpoints),
                criticalProbes=" ".join("/".join(map(str, pts[k])) for k in cutpoints),
                saddle=bridge.get("frac"),
                x=bridge.get("at", [None] * 3)[0],
                y=bridge.get("at", [None] * 3)[1],
                z=bridge.get("at", [None] * 3)[2],
                **{
                    k: bridge.get(k)
                    for k in [
                        "b",
                        "t" + "Cells",
                        "frc",
                        "fdc",
                        "cx",
                        "c19",
                        "c21",
                        "bound",
                        "flow",
                        "tension",
                    ]
                },
            )
        )
        rr[-1]["tCells"] = bridge.get("t")
    return rr


if __name__ == "__main__":
    runs = [f.stem for f in sorted(cache.glob("*.done"))]
    samples = [native(s) for s in [301, 302]]
    if all(i in runs for i in samples):
        fine = sum((inspect(q) for q in samples), [])
        save("minute-320-360", fine)
        for q in samples:
            for r in fine:
                if r["id"] == q and (r["t"] % 10 == 0 or r["n70"] == 1):
                    print(
                        q,
                        r["t"],
                        r["n70"],
                        r["n75"],
                        r["n70_faces"],
                        r["articulationCount"],
                        r["saddle"],
                        r["b"],
                        r["tCells"],
                        r["x"],
                        r["y"],
                        r["z"],
                    )
    exch = []
    seen = set()
    baseline = []
    for id in runs:
        d = load(id)
        F = d["meta"]["hashes"]["graph"]
        if F not in seen:
            seen.add(F)
            baseline.append(graph(id))
        exch += exchange(id, d["series"])
        if id in samples:
            exch += exchange(id, d["series"], 300, 420)
            exch += exchange(id, d["series"], 240, 360)
    save("networks", baseline)
    save("exchange", exch)
