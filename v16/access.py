"""Prepare a synthetic, connected human cortical sinus alternative from the v15 inputs."""

import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "v15"))
from organ import radius, solve, wall


def generate():
    organ = json.loads((ROOT / "v15/volume.json").read_text())
    section = json.loads((ROOT / "v14/atlas.json").read_text())["section"]
    vis = ad.read_h5ad(ROOT / "private/v15/Visium-4035-counts.h5ad")
    vis = vis[section["barcodes"]].copy()
    assert len(vis) == len(organ["xy"]) and vis.obs["matched"].all()
    x = np.asarray(organ["xy"])
    i, j = np.array(section["edges"]).T
    n = len(x)
    lib = np.array(vis.X.sum(axis=1)).ravel()
    assert lib.min() > 0
    counts = {}

    def field(genes):
        # Use the original slide edges for smoothing. Never connect B or T labels.
        y = np.zeros(n)
        for gene in genes.split():
            ix = np.where(vis.var.gene_symbol.values == gene)[0]
            if not len(ix):
                raise ValueError(gene)
            u = np.asarray(vis.X[:, ix].sum(axis=1)).ravel()
            counts[gene] = [int(np.count_nonzero(u)), int(u.sum())]
            y += np.log1p(1e4 * u / lib)
        a = np.r_[i, j]
        b = np.r_[j, i]
        y = (y + 0.5 * np.bincount(a, y[b], minlength=n)) / (
            1 + 0.5 * np.bincount(a, minlength=n)
        )
        return np.minimum(y / (np.quantile(y, 0.99) or y.max() or 1), 1)

    lec = field("PROX1 FLT4 LYVE1 PDPN")
    para = field("PTX3 NRP2 CD36")
    med = field("CLEC4M MARCO CLEC4G")
    candidate = np.sqrt(lec * para) / (1 + med)
    shared = field("CD209 CLEC4G CLEC4M LYVE1 MARCO")
    hev = field("ACKR1 CHST4 CD34")
    arrest = field("ICAM1 VCAM1")
    source = field("SPHK1 SPHK2 SPNS2")
    sink = field("SGPL1 PLPP3")
    field("S1PR1 KLF2 CD69")
    lines = organ["lines"]

    def cloud(*kinds):
        return np.vstack([q["p"] for q in lines if q["kind"] in kinds])

    def distances(*kinds):
        return cKDTree(cloud(*kinds)).query(x)[0]

    def segment(kind, thickness, start, end):
        steps = int(np.ceil(np.linalg.norm(start - end) / 40))
        points = np.linspace(start, end, steps + 1)
        if radius(points).max() > 0.96:
            raise ValueError("Branch outside the tissue")
        lines.append({"kind": kind, "r": thickness, "p": points.round(2).tolist()})

    roots = cloud("sinus", "medullary")
    tree = cKDTree(roots)
    # Human trabecular invaginations are hydraulic paths, not egress gates.
    for k in range(10):
        v = (-1) ** k * (0.18 + 0.14 * (k // 2))
        theta = 2.4 * k
        direction = np.array(
            [np.cos(theta) * np.sqrt(1 - v * v), v, np.sin(theta) * np.sqrt(1 - v * v)]
        )
        segment(
            "trabecular",
            40,
            np.array(wall(*(0.938 * direction))),
            np.array(wall(*(0.59 * direction))),
        )
    # Proximal blind ends lie near HEVs. Additional termini sample a nonuniform
    # cortical shell. Farthest-point weighting avoids parallel duplicates.
    ends = np.array([l["p"][-1] for l in lines if l["kind"] == "HEV"])
    r = np.array(organ["radius"])
    nearest = tree.query(x)[0]
    for k in range(len(ends) + 64):
        if k < len(ends):
            d = np.linalg.norm(x - ends[k], axis=1)
            priority = np.exp(-(((d - 205) / 190) ** 2)) * np.minimum(nearest / 300, 1)
        else:
            priority = ((r > 0.47) & (r < 0.91)) * np.minimum(nearest / 830, 1) ** 2
        tip = x[(priority * (0.26 + candidate)).argmax()]
        # Join the nearest surface of the growing tree, with an unbroken
        # centerline path to a medullary collector and then to the efferent.
        join = roots[tree.query(tip)[1]]
        segment("cortical", 26, tip, join)
        segment_tree = cKDTree(lines[-1]["p"])
        roots = np.vstack([roots, lines[-1]["p"]])
        tree = cKDTree(roots)
        nearest = np.minimum(nearest, segment_tree.query(x)[0])
    cortical = distances("cortical")
    old = distances("sinus", "medullary")
    trab = distances("trabecular")
    # Re-solve the same mixed flow equations after adding fluid paths.
    organ["sinus"] = (
        np.array(organ["sinus"]) | (np.minimum(trab, cortical) < organ["pitch"] * 0.71)
    ).tolist()
    fields = np.array(json.loads((ROOT / "v15/maps.json").read_text())["fields"])
    arterial = (0.2 + 0.8 * fields[6]) * np.exp(
        -((distances("artery", "vein", "HEV", "capillary") / 370) ** 2)
    )
    out = 2.8 * np.exp(-((distances("efferent") / 380) ** 2))
    flow = solve(organ, arterial, out, fields[8])
    print(counts, flow["audit"])
    for name, d in [
        ("old", old),
        ("cortical", cortical),
        ("combined", np.minimum(old, cortical)),
    ]:
        print(name, np.quantile(d, [0.1, 0.5, 0.9]), (d < 200).mean())
    data = {
        "detected": counts,
        "fluid": flow,
        "lines": [q for q in lines if q["kind"] in ("cortical", "trabecular")],
    }
    for name, a in {
        "shared": shared,
        "cortex": cortical,
        "collector": old,
        "lec": lec,
        "para": candidate,
        "hev": hev,
        "arrest": arrest,
        "source": source,
        "sink": sink,
    }.items():
        data[name] = a.round(5).tolist()
    (HERE / "access.json").write_text(
        json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    generate()
