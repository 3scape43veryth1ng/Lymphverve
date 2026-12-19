"""Generate a human-scale anatomical hypothesis and solve a volumetric flow graph."""

import json
from pathlib import Path

import numpy as np
from hydraulics import solve
from scipy.interpolate import CubicSpline
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
H = 292.0
A, B, C = 3040.0, 4320.0, 2350.0


def wall(u, v, w):
    bump = np.exp(-10 * v * v - 2 * w * w)
    return [
        (A * (1 - 0.10 * v + 0.034 * np.sin(6 * v)) - 740 * bump) * u
        - 815 * bump
        + 360 * v * v,
        B * v,
        C * w,
    ]


def radius(coords):
    x, y, z = coords.T
    v = y / B
    w = z / C
    bump = np.exp(-10 * v * v - 2 * w * w)
    u = (x + 815 * bump - 360 * v * v) / (
        A * (1 - 0.1 * v + 0.034 * np.sin(6 * v)) - 740 * bump
    )
    return np.sqrt(u * u + v * v + w * w)


def networks():
    # Centerlines for an illustrative node. Tube widths are enlarged on screen.
    lines = []

    def add(kind, r, *pts):
        t = np.arange(len(pts))
        p = CubicSpline(t, pts, bc_type="natural")(
            np.linspace(0, t[-1], 1 + 16 * t[-1])
        )
        lines.append({"kind": kind, "r": r, "p": p.round(2).tolist()})

    for v, w, dx, dy in [
        (-0.89, 0.1, -540, -1030),
        (-0.48, -0.21, -1140, -700),
        (0.20, 0.32, -1480, 0),
        (0.76, -0.16, -860, 1020),
    ]:
        u = -np.sqrt(1 - v * v - w * w)
        tip = np.array(wall(u, v, w))
        add(
            "afferent",
            94,
            tip + [dx, dy, 250],
            tip + [0.55 * dx, 0.67 * dy, 70],
            tip,
            wall(0.92 * u, 0.92 * v, 0.92 * w),
        )
    hilum = wall(1, 0, 0)
    drain = wall(0.63, 0, 0)
    add(
        "efferent",
        175,
        drain,
        hilum,
        [2800, 260, 20],
        [4160, 160, 60],
        [5360, -340, 270],
    )
    art = [-365, -165, 210]
    vein = [-310, 180, -170]
    add("artery", 80, [5120, -1090, 500], [3200, -610, 330], [1720, -420, 240], art)
    add(
        "vein",
        105,
        vein,
        [1590, 470, -210],
        [3040, 850, -240],
        [4500, 990, -180],
        [5180, 760, -160],
    )
    for sign in [-1, 1]:
        hub = [-680, sign * 1440, -220]
        stem = [-880, sign * 1370, 270]
        add("vein", 65, vein, [-450, sign * 650, -300], hub)
        add("artery", 51, art, [-650, sign * 660, 300], stem)
        forks = []
        # Paired arterioles and venules share regional trunks. Each trunk splits again
        # near its HEV loops, retaining three-dimensional offsets between the trees.
        for u, v, w in [
            (-0.53, 0.45, -0.02),
            (-0.08, 0.59, 0.04),
            (0.20, 0.41, -0.12),
            (-0.35, 0.17, 0.38),
            (-0.17, 0.29, -0.40),
        ]:
            junction = np.array(wall(u, v * sign, w * sign))
            va = junction + [-95, sign * 55, -100]
            aa = junction + [102, sign * 55, 124]
            add("vein", 39, hub, 0.5 * (hub + va) + [-37, sign * 83, -94], va)
            add("artery", 33, stem, 0.5 * (stem + aa) + [66, sign * 77, 65], aa)
            forks.append((va, aa))
        for k, (u, v, w) in enumerate(
            [
                (-0.68, 0.33, -0.2),
                (-0.48, 0.62, 0.15),
                (-0.13, 0.78, -0.13),
                (0.28, 0.69, 0.04),
                (0.52, 0.41, 0.23),
                (0.32, 0.40, -0.49),
                (-0.27, 0.32, 0.63),
                (-0.18, 0.35, -0.61),
                (-0.54, 0.12, 0.34),
                (0.02, 0.14, -0.68),
            ]
        ):
            end = np.array(wall(u, v * sign, w * sign))
            delta = np.array([60 * (-1) ** k, sign * 75, 110])
            neck = 0.77 * end + 0.23 * np.array(hub) + delta
            va, aa = forks[[0, 0, 1, 1, 2, 2, 3, 4, 3, 4][k]]
            bend = np.array(
                [125 * np.sin(k * 2.3), -sign * 150 * np.cos(k * 1.7), 125 * np.cos(k)]
            )
            add(
                "vein",
                24,
                va,
                0.6 * va + 0.4 * neck + bend,
                0.25 * va + 0.75 * neck + 0.68 * bend + 0.35 * delta,
                neck,
            )
            add("HEV", 55, neck, 0.5 * (neck + end) + delta * 0.47, end)
            tip = end + delta * 1.5
            add(
                "artery",
                19,
                aa,
                0.65 * aa + 0.35 * tip - 0.75 * bend,
                0.34 * aa + 0.66 * tip - 0.92 * bend + 0.47 * delta,
                tip,
            )
            add("capillary", 14, tip, end + delta * 0.5 + [65, 65, 0], end)
        branch = wall(0.27, sign * 0.32, -0.1)
        add("medullary", 134, branch, wall(0.46, sign * 0.16, 0.04), drain)
        for j, (u, v, w) in enumerate(
            [
                (0.25, 0.75, -0.42),
                (-0.38, 0.69, 0.46),
                (-0.74, 0.36, -0.24),
                (0.64, 0.33, 0.4),
                (-0.2, 0.15, 0.79),
            ]
        ):
            tip = np.array(wall(u, v * sign, w * sign))
            mid = 0.5 * (tip + branch) + np.array([-135, sign * 95, -160])
            add("sinus", 62, tip, mid, branch)
            add(
                "sinus",
                36,
                0.79 * tip + 0.21 * np.array(branch) + [180, -180 * sign, 80],
                mid,
            )
    return lines


def pair(xy, section):
    # Recursively match equal-size bins, preserving coarse XY ranks.
    # Depth, section orientation and barcode-to-voxel assignment are hypotheses.
    order = np.empty(len(xy), int)

    def cut(i, j):
        if len(i) == 1:
            order[j] = i
            return
        axis = np.ptp(xy[i, :2], axis=0).argmax()
        i = i[np.argsort(xy[i, axis], kind="stable")]
        j = j[np.argsort(section[j, axis], kind="stable")]
        m = len(i) // 2
        cut(i[:m], j[:m])
        cut(i[m:], j[m:])

    cut(np.arange(len(xy)), np.arange(len(xy)))
    return order


def build():
    section = json.loads((HERE.parent / "v14/atlas.json").read_text())["section"]
    fields = np.array(json.loads((HERE / "maps.json").read_text())["fields"])
    n = len(section["xy"])
    grid = H * np.mgrid[-13:14, -16:17, -10:11].reshape(3, -1).T
    xyz = grid[np.argsort(radius(grid), kind="stable")[:n]]
    xyz = xyz[pair(xyz, np.asarray(section["xy"]))]
    r = radius(xyz)
    assert r.max() < 0.98
    edges = cKDTree(xyz).query_pairs(H * 1.01, output_type="ndarray")
    edges = edges[np.lexsort(edges[:, ::-1].T)]
    i, j = edges.T
    assert (
        connected_components(
            coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n)), directed=False
        )[0]
        == 1
    )
    lines = networks()

    def dist(*keys):
        cloud = np.vstack([q["p"] for q in lines if q["kind"] in keys])
        return cKDTree(cloud).query(xyz)[0]

    d_hev = dist("HEV")
    d_blood = dist("artery", "vein", "HEV", "capillary")
    d_sinus = dist("sinus", "medullary", "efferent")
    d_entry = dist("afferent")
    near = (r > r.max() - 0.095) | (d_sinus < H * 0.71)
    inlet = np.clip(1 - d_entry / (1.72 * H), 0, 1) * (r > 0.79)
    arterial = (0.2 + 0.8 * fields[6]) * np.exp(-((d_blood / 370) ** 2))
    effluent = 2.8 * np.exp(-((dist("efferent") / 380) ** 2))
    access = np.exp(-((d_sinus / 460) ** 2))
    data = {
        "volume": True,
        "pitch": H,
        "axes": [A, B, C],
        "xy": xyz.tolist(),
        "edges": edges.tolist(),
        "inlet": inlet.round(6).tolist(),
        "sinus": near.tolist(),
        "lines": lines,
        "diffusion": 360 / H**2,
        "hev": np.where(
            d_hev < 1.25 * H, np.exp(-((d_hev / 204) ** 2)) * (0.2 + 0.8 * fields[6]), 0
        )
        .round(6)
        .tolist(),
        "lymph": (access * (0.25 + 0.75 * fields[7])).round(6).tolist(),
        "radius": r.round(6).tolist(),
        "boundary": float(r.max()),
        "hevDistance": d_hev.round(2).tolist(),
        "sinusDistance": d_sinus.round(2).tolist(),
    }
    data["fluid"] = solve(data, arterial, effluent, fields[8])
    print(
        n,
        len(edges),
        r.max(),
        np.count_nonzero(data["hev"]),
        np.count_nonzero(inlet),
        data["fluid"]["audit"],
    )
    (HERE / "volume.json").write_text(
        json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    build()
