"""Species and specimen labels. No ontology inference from gene capitalization."""

import hashlib
import json
import re
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
INPUTS = json.loads((HERE / "sources.json").read_text())
PANEL = [
    "MS4A1",
    "CD79A",
    "CD79B",
    "CD19",
    "CD22",
    "CD37",
    "CD74",
    "CD40",
    "CD27",
    "CD38",
    "CD83",
    "CD86",
    "CXCR5",
    "CR2",
    "FCER2",
    "FCRL5",
    "FDCSP",
    "BCL6",
    "AICDA",
    "RGS13",
    "MKI67",
    "MYC",
    "IRF4",
    "PRDM1",
    "XBP1",
    "MZB1",
    "JCHAIN",
    "IGHD",
    "CD3D",
    "CD3E",
    "CD3G",
    "TRAC",
    "CD4",
    "CD8A",
    "CD8B",
    "IL7R",
    "IL2RA",
    "CCR7",
    "SELL",
    "TCF7",
    "LEF1",
    "KLF2",
    "BCL2",
    "S1PR1",
    "ICOS",
    "PDCD1",
    "CD69",
    "FOXP3",
    "GPR183",
    "LTB",
    "IFNG",
    "ITGAX",
    "CLEC9A",
    "CLEC10A",
    "CD14",
    "CD68",
    "LYZ",
    "C1QA",
    "NKG7",
    "PRF1",
    "GZMB",
    "PECAM1",
    "VWF",
    "LYVE1",
    "COL1A1",
    "PDPN",
    "CXCL13",
    "CCL19",
    "CCL21",
    "IL7",
    "TNFSF13B",
    "VEGFA",
    "VEGFC",
    "FLT4",
    "LTBR",
    "ICAM1",
    "VCAM1",
    "CH25H",
    "CYP7B1",
    "HSD3B7",
    "LCK",
    "SYK",
    "AKT1",
    "MAPK1",
    "TCL1A",
    "CD44",
    "BACH2",
    "STAT3",
    "TNFRSF13C",
    "CD40LG",
    "PAX5",
    "ZEB2",
    "SDC1",
    "TLR7",
    "LAMP3",
]
RNA_PANEL = PANEL + ["CXCR4", "CXCL12"]
GROUPS = [
    "CD4",
    "CD8",
    "T",
    "Treg",
    "B",
    "Plasma",
    "DC",
    "Myeloid",
    "NK",
    "Endothelium",
    "Stroma",
    "Other",
]


def classify(label):
    s = str(label).lower()
    if "follicular dendritic" in s:
        return "Stroma"
    if "dendritic" in s or s in ["dc", "cdc1", "cdc2", "pdc"]:
        return "DC"
    if (
        "nk t" in s
        or "natural killer" in s
        or s.startswith("nk")
        or "innate lymphoid" in s
    ):
        return "NK"
    if "regulatory t" in s or "treg" in s:
        return "Treg"
    if "plasma cell" in s or s == "plasma" or "plasmablast" in s:
        return "Plasma"
    if "mast cell" in s:
        return "Myeloid"
    if "cd4" in s or "follicular helper" in s:
        return "CD4"
    if "cd8" in s:
        return "CD8"
    if re.search(r"\bb[ -](?:cell|lymphocyte)", s) or s == "b":
        return "B"
    if re.search(r"\bt[ -](?:cell|lymphocyte)", s) or s == "t":
        return "T"
    if any(k in s for k in ["macrophage", "monocyte", "neutrophil", "myeloid"]):
        return "Myeloid"
    if "endotheli" in s:
        return "Endothelium"
    if any(k in s for k in ["stromal", "fibroblast", "pericyte", "reticular", "mural"]):
        return "Stroma"
    return "Other"


def role(label):
    s = label.lower()
    if "naive" in s or "naïve" in s:
        return "Naive"
    if "memory" in s:
        return "Memory"
    if "germinal" in s:
        return "GC"
    if "plasma cell" in s or s == "plasma" or "plasmablast" in s:
        return "Plasma"
    if "helper" in s and "follic" in s:
        return "Tfh"
    return "Unspecified"


def source(folder, key, fetch=False):
    entry = INPUTS[key]
    p = folder / key
    if fetch and not p.exists():
        folder.mkdir(exist_ok=True, parents=True)
        with urllib.request.urlopen(entry["url"], timeout=120) as f:
            data = f.read()
        if hashlib.sha256(data).hexdigest() != entry["sha256"]:
            raise ValueError(key + " response checksum")
        p.write_bytes(data)
    if hashlib.sha256(p.read_bytes()).hexdigest() != entry["sha256"]:
        raise ValueError(key + " checksum")
    return p


def write(path, data):
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_text(
        json.dumps(data, separators=(",", ":"), allow_nan=False, ensure_ascii=True)
        + "\n",
        encoding="utf8",
    )


def orthologs(file):
    f = pd.read_csv(file, sep="\t")
    f.columns = ["hid", "human", "mid", "mouse", "type", "confidence"]
    f = f[(f.type == "ortholog_one2one") & (f.confidence == 1)].dropna()
    for col in ("hid", "mid", "human", "mouse"):
        f = f[~f[col].duplicated(keep=False)]
    return f.set_index("hid")


def profile_extent(X, root, valid):
    """Root-relative diffusion distances with a compact Gaussian kernel."""
    from scipy.cluster.vq import kmeans2
    from scipy.linalg import eigh
    from scipy.spatial import cKDTree
    from scipy.spatial.distance import cdist

    present = np.isfinite(X).all(1) & valid
    if (root & present).sum() < 1 or present.sum() < 3:
        return [None] * len(X)
    u = X[present]
    scale = u.std(0)
    u = (u - u.mean(0)) / np.maximum(scale, 0.12)
    if np.max(scale) < 1e-8:
        return [None] * len(X)
    if len(u) > 256:
        landmarks, _ = kmeans2(
            u, min(96, len(np.unique(u, axis=0))), minit="++", seed=34, iter=12
        )
    else:
        landmarks = np.unique(u, axis=0)
    if len(landmarks) < 3:
        return [None] * len(X)
    sq = cdist(landmarks, landmarks, "sqeuclidean")
    kernel = np.exp(-sq / (np.median(sq[sq > 0]) + 0.00001))
    degree = kernel.sum(1)
    z = kernel / np.sqrt(degree[:, None] * degree[None, :])
    vals, v = eigh(z)
    dims = slice(-9, -1)
    space = (
        v[:, dims]
        / np.sqrt(degree[:, None])
        * vals[dims]
        / np.maximum(1 - vals[dims], 1e-6)
    )
    dist, idx = cKDTree(landmarks).query(u, k=min(6, len(space)))
    weights = 1 / (1e-8 + dist**2)
    coords = (space[idx] * weights[:, :, None]).sum(1) / weights.sum(1)[:, None]
    t = np.linalg.norm(coords - coords[root[present]].mean(0), axis=1)
    cap = np.quantile(t, 0.99)
    if cap < 1e-10:
        return [None] * len(X)
    out = np.full(len(X), np.nan)
    out[present] = np.minimum(1, t / cap)
    return [round(float(a), 4) if np.isfinite(a) else None for a in out]
