"""One original RNA observation per starting agent. No cross-study joins."""

import argparse
import hashlib
import json
import os
import re
import sys
import urllib.request
from collections import Counter
from itertools import chain
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "v14"))
from common import RNA_PANEL, classify, role, write
from import_human import col, column, index, matrix_slice, select

CATALOG = json.loads((ROOT / "v18/catalog.json").read_text(encoding="utf-8"))["sources"]
PILOT = json.loads((ROOT / "v15/sources.json").read_text(encoding="utf-8"))["sub.h5ad"][
    "sha256"
]
SPATIAL = set(
    json.loads((ROOT / "v14/atlas.json").read_text(encoding="utf-8"))["section"][
        "types"
    ]
)
PROGRAMS = {
    "GC": "AICDA RGS13 BCL6 MEF2B S1PR2 CD83 CXCR4 GCSAM LMO2 MKI67",
    "Tfh": "CXCR5 PDCD1 ICOS BCL6 CD40LG IL21 SH2D1A MAF",
    "Tfr": "FOXP3 IL2RA CTLA4 TIGIT CXCR5 BCL6 ICOS PDCD1",
    "FDC": "FDCSP CR1 CR2 CXCL13 VCAM1 MFGE8 CLU",
    "TRC": "PDPN CCL19 CCL21 IL7",
    "MRC": "TNFSF11 MADCAM1 ENPP2",
    "CRC": "CXCL12 CXCL14 DCN",
    "PRC": "PI16 CD34 COL15A1 PDGFRA ACTA2",
    "FRC": "PDPN COL1A1 COL3A1 DCN LUM PDGFRA",
}
PROGRAMS = {k: v.split() for k, v in PROGRAMS.items()}
GENES = list(
    dict.fromkeys(
        RNA_PANEL
        + [
            "S1PR2",
            "ARHGEF1",
            "GNA13",
            "P2RY8",
            "SGPL1",
            "PLPP3",
            "ITGAL",
            "ITGB2",
            "ITGA4",
            "ITGB1",
            "KLF2",
            "ACKR1",
            "TNF",
            "TNFRSF1A",
            "TNFRSF1B",
            "CD24",
            "NT5E",
            "CHST4",
            "LTB",
            "ICOS",
            "BACH2",
            "CXCR4",
            "CD44",
            "BCL2",
            "BCL6",
            "LMO2",
            "CD22",
            "FCER2",
            "HLA-DRA",
            "FAS",
            "FASLG",
            "FOXO1",
            "IGHG1",
            "IGHM",
            "PRF1",
            "GZMA",
            "GZMK",
            "GZMB",
            "NKG7",
            "CCL5",
            "CD247",
            "IL15",
            "CXCL9",
            "TNFRSF4",
            "MYC",
            "HLA-DPB1",
            "LEF1",
        ]
        + list(chain.from_iterable(PROGRAMS.values()))
    )
)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def fetch(key, folder):
    """Download a pinned version without blindly switching to a different study."""
    source = CATALOG[key]
    url = source["h5ad_url"]
    version = source["dataset_version_id"]
    if url != "https://datasets.cellxgene.cziscience.com/" + version + ".h5ad":
        raise ValueError("Unexpected catalog URL")
    folder.mkdir(parents=True, exist_ok=True)
    dest = folder / (version + ".h5ad")
    part = dest.with_suffix(".part")
    if not dest.exists():
        with urllib.request.urlopen(url, timeout=180) as res, part.open("wb") as out:
            if not res.geturl().startswith("https://"):
                raise ValueError("Insecure redirect")
            length = res.headers.get("Content-Length")
            while block := res.read(4 << 20):
                out.write(block)
        if length and part.stat().st_size != int(length):
            raise ValueError("Truncated download")
        if not h5py.is_hdf5(part):
            raise ValueError("Invalid HDF5 response")
        with h5py.File(part) as f:
            if len(index(f["obs"])) != int(source["total_cell_count"]):
                raise ValueError("Catalog count mismatch")
        os.replace(part, dest)
    return dest


def annotate(label, broad=""):
    """Only author labels or ontology terms establish cell identity. Marker scores are descriptive."""
    raw = str(label).strip()
    x = re.sub(r"[_+\-/]+", " ", raw.lower()).replace("naïve", "naive")
    x = re.sub(r"\s+", " ", x).strip()
    if x in {"unknown", "unassigned", "nan", ""}:
        x = str(broad).lower().replace("naïve", "naive")
    g = classify(x)
    if g == "Other":
        g = classify(broad)
    state = role(x)
    if re.search(
        r"\btfrs?\b|follicular regulatory|regulatory follicular|follicular regulator|follicular t regulatory",
        x,
    ):
        g, state = "Treg", "Tfr"
    elif re.search(
        r"\btfhs?\b|follicular helper|helper follicular|follicular b helper", x
    ):
        g, state = "CD4", "Tfh"
    elif re.search(r"\bfdcs?\b|follicular dendritic", x):
        g, state = "Stroma", "FDC"
    elif re.search(r"\btrcs?\b|t (cell )?zone reticular", x):
        g, state = "Stroma", "TRC"
    elif re.search(r"\bmrcs?\b|marginal reticular", x):
        g, state = "Stroma", "MRC"
    elif re.search(r"cxcl12.*reticular|\bcrcs?\b.*reticular|^crcs?$", x):
        g, state = "Stroma", "CRC"
    elif re.search(r"perivascular (reticular|fibroblast)|\bprcs?\b", x):
        g, state = "Stroma", "PRC"
    elif re.search(r"\bfrcs?\b|fibroblastic reticular|reticular fibroblast", x):
        g, state = "Stroma", "FRC"
    elif x.startswith("endo "):
        g = "Endothelium"
    elif x in {"vsmc", "vascular smooth muscle cell"}:
        g = "Stroma"
    elif (
        x.startswith("b ")
        or x
        in {
            "gc b",
            "gcb",
            "gc b cells",
            "centroblast",
            "centrocyte",
            "centroblasts",
            "centrocytes",
        }
        or g == "B"
        or re.search(r"\bb\b.*\bgc\b|\bgc\b.*\bb\b", x)
    ):
        if "plasma" in x or "plasmablast" in x:
            g, state = "Plasma", "Plasma"
        else:
            g = "B"
            if (
                "germinal cent" in x
                or re.search(r"\bgc\b|\bgcb\b|centroblast|centrocyte", x)
            ) and not re.search(r"pre ?gc|pre germinal|post germinal", x):
                state = "GC"
            elif re.search(r"\bmem\b", x):
                state = "Memory"
            elif "activated" in x:
                state = "Activated"
            elif state == "GC":
                state = "Unspecified"
    elif x.startswith(("dc ", "cdc")):
        g = "DC"
    elif x.startswith("ilc") or x == "nkt":
        g = "NK"
    elif x.startswith("t ") and g == "Other":
        g = "T"
    elif x == "mast" or x.startswith(("macrophages", "monocytes")):
        g = "Myeloid"
    if g in ["CD4", "CD8", "T"] and "cytotoxic" in x:
        state = "Cytotoxic"
    if state == "GC" and g != "B":
        state = "Unspecified"
    spatial = (
        raw
        if raw in SPATIAL
        else {
            "FDC": "FDC",
            "Tfr": "T_TfR",
            "Tfh": "T_CD4+_TfH_GC"
            if re.search(r"\bgc\b|germinal", x)
            else "T_CD4+_TfH",
        }.get(state)
    )
    if state == "GC" and not spatial:
        if "dark zone" in x or "centroblast" in x:
            spatial = "B_GC_DZ"
        if "light zone" in x or "centrocyte" in x:
            spatial = "B_GC_LZ"
    return g, state, spatial


def refine_subtypes(obs, keep, labels, broad, cats, chosen):
    """Use explicit subtype names only where author labels agree with the broad lineage."""
    fields = [
        "author_cell_type",
        "cell_type_in_publication",
        "free_annotation",
        "cell_type_original",
        "cell_type_fine",
        "fine_cell_type",
        "cell_subtype",
        "cell_type_l2",
        "cell_ontology_class",
        "Subset_all",
        "CellTypist",
        "cell_type",
    ]
    targets = {
        "GC": {"B"},
        "Tfh": {"T", "CD4"},
        "Tfr": {"T", "CD4", "Treg"},
        "FDC": {"Stroma"},
        "FRC": {"Stroma"},
        "TRC": {"Stroma"},
        "CRC": {"Stroma"},
        "PRC": {"Stroma"},
        "MRC": {"Stroma"},
    }
    choices = {}
    stats = {}
    labels = labels.astype(object, copy=True)
    for name in fields:
        if name == chosen or name not in obs:
            continue
        values = col(obs, [name]).values[keep]
        unique = set(values)
        if len(unique) > 1500:
            continue
        info = stats[name] = {"categories": len(unique), "refined": 0, "discordant": 0}
        explicit = {v: annotate(v) for v in unique}
        for i, v in enumerate(values):
            typ = explicit[v]
            state = typ[1]
            if cats[i][1] != "Unspecified":
                continue
            if state in {"Naive", "Memory"} and typ[0] in {"B", "CD4", "CD8"}:
                compatible = {"B"} if typ[0] == "B" else {typ[0], "T"}
            elif state in targets:
                compatible = targets[state]
            else:
                continue
            if cats[i][0] not in compatible or classify(broad[i]) not in compatible | {
                "Other"
            }:
                info["discordant"] += 1
                continue
            choices.setdefault(i, {})[typ[:2]] = (name, v, typ)
    for i, candidates in choices.items():
        if len(candidates) != 1:
            for name, _, _ in candidates.values():
                stats[name]["discordant"] += 1
            continue
        name, v, typ = next(iter(candidates.values()))
        stats[name]["refined"] += 1
        labels[i] = v
        cats[i] = typ
    return labels, cats, stats


def graph(x, genes, groups, states, *, stromal=None, directory=None):
    """Within-lineage kNN geodesics in observed marker space, with no disconnected-root imputation."""
    n = len(x)
    pt = np.full(n, np.nan)
    uncertainty = np.full(n, np.nan)
    edges = []
    audit = {}
    which = np.array([{"Plasma": "B", "Treg": "CD4"}.get(g, g) for g in groups])
    for kind in ["B", "CD4", "CD8", "Stroma"]:
        panel = {
            "B": "MS4A1 CD19 CD79A CD27 IGHD IGHM TCL1A CD38 CD83 CCR7 CXCR5 CXCR4 BCL6 RGS13 AICDA GCSAM FOXO1 MEF2B BACH2 S1PR2 FAS MKI67 PRDM1 XBP1 JCHAIN IRF4",
            "CD4": "CD3D CD4 TCF7 LEF1 SELL CCR7 IL7R KLF2 S1PR1 CXCR5 PDCD1 ICOS BCL6 IL21 CD40LG CTLA4 IL2RA FOXP3 TIGIT MAF MKI67",
            "CD8": "CD3D CD8A CD8B TCF7 LEF1 CCR7 IL7R SELL S1PR1 KLF2 NKG7 PRF1 GZMA GZMB GZMK IFNG MKI67 CCL5",
            "Stroma": " ".join(
                dict.fromkeys(
                    chain.from_iterable(
                        PROGRAMS[t] for t in ("FRC", "FDC", "MRC", "TRC", "PRC", "CRC")
                    )
                )
            ),
        }[kind].split()
        cols = [genes.index(k) for k in panel if k in genes]
        subset = np.flatnonzero(which == kind)
        info = audit[kind] = {
            "records": len(subset),
            "markers": [genes[i] for i in cols],
            "ordered": 0,
            "anchors": 0,
        }
        if len(cols) < 5 or len(subset) < 8:
            info["reason"] = "Fewer than five marker genes or eight observations"
            continue
        y = x[np.ix_(subset, cols)]
        valid = (y > 0).sum(1) >= 2
        ix = subset[valid]
        info["eligible"] = len(ix)
        if len(ix) < 8:
            info["reason"] = "Fewer than eight observations with two detected markers"
            continue
        y = y[valid].astype(float)
        y = (y - y.mean(0)) / np.maximum(0.4, y.std(0))
        _, vectors = np.linalg.eigh(y.T @ y)
        pc = y @ vectors[:, -min(10, len(cols)) :]
        d, nn = cKDTree(pc).query(pc, k=min(len(ix), 12), workers=1)
        u = np.repeat(np.arange(len(ix)), nn.shape[1])
        v = nn.ravel()
        ok = u != v
        a = coo_matrix(
            (np.maximum(1e-6, d.ravel()[ok]), (u[ok], v[ok])), shape=(len(ix), len(ix))
        ).tocsr()
        a = a.maximum(a.T)
        co = a.tocoo()
        unique = co.row < co.col
        roots = np.flatnonzero((states[ix] == "Naive") & (groups[ix] == kind))
        if kind == "Stroma":
            roots = (
                np.flatnonzero(stromal[ix])
                if stromal is not None
                else np.array([], dtype=int)
            )
        if directory is not None:
            np.savez_compressed(
                directory / (kind + "-neighbors.npz"),
                edge_i=ix[co.row[unique]],
                edge_j=ix[co.col[unique]],
                distance=co.data[unique],
                indices=ix,
                anchors=ix[roots],
            )
        info.update(eligible=len(ix), anchors=len(roots), edges=int(unique.sum()))
        if len(roots) < 3:
            info["reason"] = (
                "No validated stromal root"
                if kind == "Stroma" and stromal is None
                else "Fewer than three eligible roots"
            )
            continue

        def distance(z, graph=a):
            r = dijkstra(graph, directed=False, indices=z, min_only=True)
            r[~np.isfinite(r)] = np.nan
            scale = np.nanquantile(r, 0.99)
            return np.minimum(1, r / scale) if scale > 0 else np.full_like(r, np.nan)

        p = distance(roots)
        pt[ix] = p
        trials = np.stack(
            [distance(np.delete(roots, np.arange(k, len(roots), 3))) for k in range(3)]
        )
        good = np.isfinite(trials).all(0) & np.isfinite(p)
        uncertainty[ix[good]] = trials[:, good].std(axis=0)
        info["ordered"] = int(np.isfinite(p).sum())
        mask = unique & np.isfinite(p[co.row]) & np.isfinite(p[co.col])
        # Keep graph edges once. Int pairs are serialized after all lineages.
        edges.extend(np.stack([ix[co.row[mask]], ix[co.col[mask]]], axis=1).tolist())

    def clean(z):
        return [round(float(v), 6) if np.isfinite(v) else None for v in z]

    return clean(pt), clean(uncertainty), edges, audit


def prepare(
    path,
    out,
    key="local",
    label=None,
    include_secondary=False,
    *,
    stromal_root=None,
    root_evidence=None,
):
    path = Path(path)
    out = Path(out)
    sha = digest(path)
    pilot = key == "pilot"
    # The pinned Tabula LN release is the tissue export of All Cells. All
    # its entries are flagged secondary by CELLxGENE. Keep it separate.
    include_secondary = include_secondary or key == "tabula"
    if include_secondary and key not in ("hca", "tabula", "local"):
        raise ValueError("Keep secondary input separate from primary collections")
    if pilot and sha != PILOT:
        raise ValueError(
            "Only the verified Kleshchevnikov subset is eligible for pilot mode"
        )
    if key in CATALOG and path.name != CATALOG[key]["dataset_version_id"] + ".h5ad":
        raise ValueError("Pinned asset filename mismatch")
    with h5py.File(path) as f:
        obs = f["obs"]
        identity = index(obs).astype(str)
        if key in CATALOG and len(identity) != int(CATALOG[key]["total_cell_count"]):
            raise ValueError("Unexpected observation count")
        if pilot:
            tissue = column(obs, "Tissue")
            keep = np.isin(tissue, ["mLN", "tLN", "iLN"]) & (
                column(obs, "predicted_doublet").astype(str) == "False"
            )
        else:
            keep, tissue = select(obs, allow_secondary=include_secondary)
            if "predicted_doublet" in obs:
                keep &= (
                    col(obs, ["predicted_doublet"])
                    .str.lower()
                    .isin(["false", "0"])
                    .values
                )
            if "assay" in obs:
                keep &= (
                    ~col(obs, ["assay"])
                    .str.contains(
                        "spatial|visium|xenium|slide.seq|merfish",
                        case=False,
                        regex=True,
                    )
                    .values
                )
        if not keep.any():
            raise ValueError("No suitable single-cell observations")
        ids = identity[keep]
        for join_key in ("observation_joinid", "observation_join_id"):
            if join_key in obs:
                values = col(obs, [join_key]).values[keep]
                if len(np.unique(values)) != len(values) or any(
                    not v.strip() for v in values
                ):
                    raise ValueError("Invalid or repeated observation join IDs")
        if key in CATALOG and "uns/dataset_id" in f:
            stored = f["uns/dataset_id"][()]
            if isinstance(stored, bytes):
                stored = stored.decode()
            if str(stored) != CATALOG[key]["dataset_id"]:
                raise ValueError("Wrong dataset identifier")
        if len(np.unique(ids)) != len(ids) or any(
            v.strip().lower() in {"", "nan", "none", "null"} for v in ids
        ):
            raise ValueError("Empty or repeated observation identities")
        if len(ids) > 300000:
            raise ValueError(
                "Split into separate donor or anatomical cohorts for the viewer"
            )
        explicit_label = label is not None
        if label and label not in obs:
            raise ValueError("Unknown author annotation field")
        if (
            not label
            and not pilot
            and key in ("tabula", "hca", "immune")
            and "cell_type" in obs
        ):
            label = "cell_type"
        label = label or next(
            (
                k
                for k in [
                    "Subset_all",
                    "author_cell_type",
                    "cell_type",
                    "cell_ontology_class",
                ]
                if k in obs
            ),
            None,
        )
        if not label:
            raise ValueError("No cell-type column")
        broad = col(obs, ["cell_type", "cell_ontology_class", label]).values[keep]
        labels = col(obs, [label]).values[keep]
        donor = col(obs, ["donor_id", "donor", "Donor"], "unspecified").values[keep]
        donor_known = ~np.isin(
            np.char.lower(donor.astype(str)),
            ["", "unknown", "unspecified", "na", "nan", "none"],
        )
        donor = np.where(donor_known, donor, "unspecified")
        codes, donors = pd.factorize(donor)
        methods = col(obs, ["assay", "Method"], "unspecified").values[keep]
        raw = "raw/X" if "raw/X" in f else "X"
        totals = column(obs, "n_counts") if pilot else None
        ambiguous = {}
        genes, x, library, detected = matrix_slice(
            f, raw, keep, GENES, full_totals=totals, ambiguous=ambiguous
        )
        if pilot:
            detected = column(obs, "n_genes")[keep]
            library = totals[keep]
        if not np.isfinite(x).all() or not np.all(library > 0):
            raise ValueError("Invalid RNA counts")
        cats = [annotate(l, b) for l, b in zip(labels, broad, strict=True)]
        annotation_fields = {}
        if not explicit_label and not pilot and key in ("tabula", "hca", "immune"):
            labels, cats, annotation_fields = refine_subtypes(
                obs, keep, labels, broad, cats, label
            )
        named = [
            v if v.lower() not in ("unknown", "nan", "") else b
            for v, b in zip(labels, broad, strict=True)
        ]
        typed = [(v, *t) for v, t in zip(named, cats, strict=True)]
        keys = list(dict.fromkeys(typed))
        if len(keys) > 1500:
            raise ValueError("Use a cell type column, not a cell ID")
        mapping = {v: i for i, v in enumerate(keys)}
        cat = {
            "type": [k[0] for k in keys],
            "donor": [
                "D" + str(j + 1) if v != "unspecified" else "Unspecified"
                for j, v in enumerate(donors)
            ],
        }
        arrays = [np.array([mapping[v] for v in typed]), codes]
        for k, v in [("site", tissue[keep]), ("method", methods)]:
            enc, names = pd.factorize(v)
            arrays.append(enc)
            cat[k] = names.tolist()
        rowids = np.flatnonzero(keep)
        matrix_rows = np.column_stack(
            [*arrays, library, detected, np.full(len(ids), -1)]
        ).astype(int)
        groups = np.array([c[0] for c in cats])
        states = np.array([c[1] for c in cats])
        if bool(stromal_root) != bool(root_evidence and root_evidence.strip()):
            raise ValueError(
                "A stromal root requires an exact author label and a supporting reference"
            )
        root = None
        if stromal_root:
            root = labels == stromal_root
            if root.sum() < 3 or np.any(groups[root] != "Stroma"):
                raise ValueError(
                    "Stromal root must identify at least three annotated stromal observations"
                )
        out.mkdir(parents=True, exist_ok=True)
        pt, uncertainty, edges, stats = graph(
            x, genes, groups, states, stromal=root, directory=out
        )
        if root is not None:
            stats["Stroma"].update(rootLabel=stromal_root, rootEvidence=root_evidence)
        withheld = {}
        if len(set(codes[donor_known])) > 1:
            most = int(np.bincount(codes[donor_known]).argmax())
            other = codes != most
            for kind in ["B", "CD4", "CD8"]:
                ix = other & (groups == kind) & (states == "Naive")
                cols = [genes.index(g) for g in stats[kind]["markers"]]
                withheld[kind] = int(((x[np.ix_(ix, cols)] > 0).sum(1) >= 2).sum())
        primary = col(obs, ["is_primary_data"], "unknown").str.lower().values[keep]
        audit = {
            "source": key,
            "sha256": sha,
            "sourceRows": len(keep),
            "retained": len(ids),
            "distinctObservations": len(set(ids)),
            "donors": len(set(codes[donor_known])),
            "missingDonor": int((~donor_known).sum()),
            "sourcePrimaryFlag": dict(Counter(primary.tolist())),
            "naiveRootsWithoutLargestDonor": withheld,
            "panelSize": len(genes),
            "ambiguousMarkers": ambiguous,
            "missingMarkers": [g for g in GENES if g not in genes],
            "largestKnownDonor": int(np.bincount(codes[donor_known]).max(initial=0)),
            "matrix": raw,
            "label": label,
            "annotationFields": annotation_fields,
            "datasetVersion": CATALOG.get(key, {}).get("dataset_version_id"),
            "matrixFeatures": len(index(f["raw/var" if raw == "raw/X" else "var"])),
            "includeSecondary": include_secondary,
            "sites": dict(Counter(tissue[keep].tolist())),
            "groups": dict(Counter(groups.tolist())),
            "trajectory": stats,
            "programs": {},
        }
        for k, panel in PROGRAMS.items():
            own = (
                states == k
                if k != "FRC"
                else np.isin(states, ["TRC", "MRC", "CRC", "PRC", "FRC"])
            )
            audit["programs"][k] = {
                "cells": int(own.sum()),
                "donors": len(set(codes[own & donor_known])),
                "ordered": sum(pt[i] is not None for i in np.flatnonzero(own)),
                "states": dict(Counter(states[own].tolist())),
                "genes": {
                    gene: {
                        "positive": int((x[own, genes.index(gene)] > 0).sum()),
                        "meanLogCP10k": float(x[own, genes.index(gene)].mean()),
                    }
                    if gene in genes and own.any()
                    else None
                    for gene in panel
                },
            }
        data = {
            "format": "Lymphverve-human-1",
            "collection": ("Measured LN pilot" if pilot else "Human LN · " + key),
            "source": key,
            "dataset": CATALOG.get(key, {}).get("dataset_id", ""),
            "direct": True,
            "total": len(keep),
            "sha256": sha,
            "matrix": raw,
            "units": "log1p CP10K",
            "categories": cat,
            "types": [k[1] for k in keys],
            "states": [k[2] for k in keys],
            "spatialTypes": [k[3] for k in keys],
            "rows": matrix_rows.tolist(),
            "sourceRows": rowids.tolist(),
            "genes": genes,
            "expression": x.astype(float).round(5).tolist(),
            "pt": pt,
            "stromalRoot": stromal_root,
            "uncertainty": uncertainty,
            "links": edges,
            "audit": audit,
        }
        # Keep original IDs local. Public outputs contain only aggregate distributions.
        pd.DataFrame(
            {
                "source_row_zero_based": rowids,
                "observation_id": ids,
                "donor_code": codes + 1,
                "type": named,
                "group": groups,
                "state": states,
                "pseudotime": pt,
                "root_sensitivity_sd": uncertainty,
            }
        ).to_csv(out / "observations.csv.gz", index=False)
        write(out / "cohort.json", data)
        (out / "audit.json").write_text(
            json.dumps(audit, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
            encoding="utf-8",
        )
    print(
        key,
        len(ids),
        "distinct records",
        len(genes),
        "genes",
        len(edges),
        "links",
        flush=True,
    )
    return data


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    opt = ap.add_mutually_exclusive_group(required=True)
    opt.add_argument("--collection", choices=list(CATALOG))
    opt.add_argument("--input", type=Path)
    opt.add_argument("--pilot", type=Path)
    ap.add_argument("--label")
    ap.add_argument("--stromal-root")
    ap.add_argument("--root-evidence")
    ap.add_argument("--include-secondary", action="store_true")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    path = (
        args.input
        or args.pilot
        or fetch(args.collection, ROOT / "private/v18/original")
    )
    prepare(
        path,
        args.out,
        args.collection or ("pilot" if args.pilot else "local"),
        args.label,
        args.include_secondary,
        stromal_root=args.stromal_root,
        root_evidence=args.root_evidence,
    )
