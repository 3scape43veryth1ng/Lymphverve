"""Rebuild observed human RNA and the two-domain transport lookup from public study files."""

import argparse
import hashlib
import json
import sys
import tarfile
import urllib.request
from pathlib import Path
from zipfile import ZipFile

import h5py
import numpy as np
import pandas as pd
from hydraulics import solve
from scipy import sparse as sp
from scipy.sparse.csgraph import dijkstra
from scipy.spatial.distance import cdist
from scipy.stats import rankdata, spearmanr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v14"))
from common import RNA_PANEL, write

sources = json.loads((HERE / "sources.json").read_text())
section = json.loads((HERE.parent / "v14" / "atlas.json").read_text())["section"]
genes = list(
    dict.fromkeys(
        RNA_PANEL
        + [
            "ACKR1",
            "CHST4",
            "SELP",
            "SELE",
            "SELPLG",
            "CCL14",
            "PROX1",
            "FLT4",
            "PLVAP",
            "ITGAL",
            "ITGB2",
            "ITGB1",
            "CXCL14",
            "COL3A1",
            "C7",
            "CXCL9",
            "CXCL10",
            "IL15",
            "TNF",
            "NFKBIA",
            "JUN",
            "FOS",
            "DUSP1",
            "CD34",
            "PECAM1",
            "NT5E",
            "CD24",
            "CR1",
            "RAG1",
            "RAG2",
            "KLF2",
            "MAL",
            "CDH5",
            "FAS",
            "FASLG",
            "ENPP2",
            "PDGFRB",
            "ITGA4",
            "KDR",
            "DCN",
            "LUM",
            "CCL5",
            "CD247",
            "CTLA4",
            "GZMK",
            "LAMP1",
            "IGHM",
            "TCL1A",
            "BACH2",
            "KLF6",
            "CCR6",
            "GPR183",
        ]
        + section["genes"]
    )
)


def load(folder, key, fetch):
    f = folder / key
    if fetch and not f.exists():
        folder.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(sources[key]["url"], timeout=240) as r:
            data = r.read()
        if hashlib.sha256(data).hexdigest() != sources[key]["sha256"]:
            raise ValueError("Checksum mismatch " + key)
        f.write_bytes(data)
    with f.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != sources[key]["sha256"]:
            raise ValueError("Checksum mismatch " + key)
    return f


def role(name):
    if name == "T_Treg":
        return "Treg"
    for prefix, g in [
        ("B_", "B"),
        ("T_CD4", "CD4"),
        ("T_CD8", "CD8"),
        ("T_", "T"),
        ("DC_", "DC"),
        ("Endo", "Endothelium"),
        ("VSMC", "Stroma"),
        ("FDC", "Stroma"),
    ]:
        if name.startswith(prefix):
            return g
    return "NK" if name in ("NK", "ILC", "NKT") else "Myeloid"


def state(t):
    for token, category in [
        ("naive", "Naive"),
        ("_mem", "Memory"),
        ("TfH", "Tfh"),
        ("_GC", "GC"),
        ("activated", "Activated"),
        ("cytotoxic", "Cytotoxic"),
    ]:
        if token in t:
            return category
    return "Unspecified"


ROOTS = ["B_naive", "T_CD4+_naive", "T_CD8+_naive"]


def lineage_markers(g):
    return (
        "MS4A1 CD79A CD79B CD27 IGHD IGHM CD24 CD38 AICDA BCL6 MKI67 GPR183 PRDM1 CCR7 CXCR5 TCL1A FCRL5 CD37 IRF4 BACH2 CD83 CD40 CXCR4"
        if g == "B"
        else "CD3D CD3E TCF7 LEF1 CCR7 SELL IL7R S1PR1 LTB GZMK GZMB PRF1 IFNG PDCD1 ICOS FOXP3 NKG7 CXCR5 CCR6 CD69 CD27 CD44 IL2RA CCL5 MAL CTLA4"
    ).split()


def rooted(x, group, labels, names):
    """No positioning, donor or type label is used for distances. Labels set lineage and naive roots."""
    pt = [None] * len(x)
    edges = []
    uncertainty = [None] * len(x)
    summary = {}
    for g in ["B", "CD4", "CD8"]:
        ids = np.flatnonzero(group == g)
        roots = np.flatnonzero([labels[j] in ROOTS for j in ids])
        if len(ids) < 10 or len(roots) < 5:
            continue
        panel = lineage_markers(g)
        mat = x[ids][:, [names.index(t) for t in panel if t in names]]
        # A valid observation needs two detected features. Excluded observations receive no score.
        valid = (mat > 0).sum(1) >= 2
        ids = ids[valid]
        mat = mat[valid]
        roots = np.flatnonzero([labels[j] in ROOTS for j in ids])
        if len(ids) < 10 or len(roots) < 5:
            continue
        z = (mat - mat.mean(0)) / np.maximum(0.5, mat.std(0))
        dist = cdist(z, z)
        np.fill_diagonal(dist, np.inf)
        k = min(5, len(ids) - 1)
        knn = np.argsort(dist, axis=1)[:, :k]
        graph = np.zeros_like(dist)
        np.put_along_axis(
            graph, knn, np.take_along_axis(dist, knn, axis=1) + 1e-6, axis=1
        )
        graph = np.maximum(graph, graph.T)
        # Mean geodesic distance to naive cells. The spread across omitted roots is a sensitivity readout.
        D = dijkstra(graph, directed=False, indices=roots)

        def score(a):
            v = a.mean(0)
            ok = np.isfinite(v)
            if not ok.any():
                return np.full(len(v), np.nan)
            lo, hi = np.quantile(v[ok], [0, 0.99])
            return np.where(ok, np.clip((v - lo) / max(hi - lo, 1e-6), 0, 1), np.nan)

        p = score(D)
        drop = np.std(
            [score(np.delete(D, i, axis=0)) for i in range(len(roots))], axis=0
        )
        for i, v in enumerate(p):
            if np.isfinite(v):
                pt[ids[i]] = round(float(v), 5)
                uncertainty[ids[i]] = round(float(drop[i]), 5)
        edges.extend(
            [
                [int(ids[i]), int(ids[j])]
                for i, j in zip(*np.triu(graph, 1).nonzero(), strict=True)
                if np.isfinite(p[i] + p[j])
            ]
        )
        summary[g] = {
            "observations": int(np.isfinite(p).sum()),
            "roots": len(roots),
            "features": mat.shape[1],
            "medianOmitRootSD": float(np.nanmedian(drop)),
        }
    return pt, uncertainty, edges, summary


def donor_sensitivity(obs, expr, names, out):
    """Refit after omitting a donor. Compare only shared records with a supported axis."""
    rows = []
    group = obs.group.to_numpy()
    labels = obs.source_type.to_numpy()
    reference = obs.rna_pseudotime.to_numpy(float)
    for removed in obs.donor.unique():
        keep = obs.donor.to_numpy() != removed
        pt, _, _, _ = rooted(expr[keep], group[keep], labels[keep], names)
        for g in ["B", "CD4", "CD8"]:
            full = reference[keep]
            restricted = np.asarray(pt, dtype=float)
            common = (group[keep] == g) & np.isfinite(full) & np.isfinite(restricted)
            roots = int(np.isin(labels[keep & (group == g)], ROOTS).sum())
            ok = common.sum() >= 10
            rows.append(
                {
                    "omitted": removed,
                    "group": g,
                    "remaining_roots": roots,
                    "retained": int(common.sum()),
                    "rank_rho": float(
                        spearmanr(full[common], restricted[common]).statistic
                    )
                    if ok
                    else None,
                    "mean_abs_shift": float(
                        np.abs(full[common] - restricted[common]).mean()
                    )
                    if ok
                    else None,
                }
            )
    df = pd.DataFrame(rows)
    df.to_csv(out / "donor-sensitivity.csv", index=False)
    return {
        "refits": len(df),
        "supported": int(df.rank_rho.notna().sum()),
        "medianRankRho": float(df.rank_rho.median()),
        "minRankRho": float(df.rank_rho.min()),
    }


def singles(file, out):
    import anndata as ad

    a = ad.read_h5ad(file)
    a = a[
        a.obs.Tissue.isin(["mLN", "iLN", "tLN"])
        & a.obs.predicted_doublet.astype(str).str.lower().eq("false")
    ].copy()
    X = sp.csr_matrix(a.X)
    X.eliminate_zeros()
    X.sort_indices()
    assert a.shape == (225, 10237) and a.obs_names.is_unique and a.var_names.is_unique
    assert np.all(X.data == np.rint(X.data)) and X.min() >= 0
    libraries = a.obs.n_counts.to_numpy(float)
    assert (libraries >= X.sum(1).A1).all() and min(libraries) > 0
    selected = [g for g in genes if g in a.var_names]
    counts = X[:, a.var_names.get_indexer(selected)].toarray()
    expr = np.log1p(counts * 10000 / libraries[:, None])
    labels = a.obs.Subset_all.astype(str).values
    codes, donors = pd.factorize(a.obs.Donor)
    cat = {
        "type": labels,
        "donor": ["D" + str(i + 1) for i in codes],
        "site": a.obs.Tissue.astype(str),
        "method": a.obs.Method.astype(str),
    }
    categories = {k: sorted(set(v)) for k, v in cat.items()}
    cols = [pd.Categorical(v, categories[k]).codes for k, v in cat.items()]
    rows = (
        np.stack([*cols, libraries, a.obs.n_genes, np.full(a.n_obs, -1)], axis=1)
        .astype(int)
        .tolist()
    )
    types = [role(t) for t in categories["type"]]
    states = [state(t) for t in categories["type"]]
    pt, sd, edges, summary = rooted(
        expr, np.array([role(t) for t in labels]), labels, selected
    )
    profile = {
        "format": "Lymphverve-human-1",
        "collection": "LN scRNA · stratified",
        "source": "Kleshchevnikov et al. · LN subset",
        "categories": categories,
        "rows": rows,
        "types": types,
        "states": states,
        "genes": selected,
        "expression": expr.round(5).tolist(),
        "pt": pt,
        "uncertainty": sd,
        "links": edges,
        "units": "log1p CP10K",
        "spatialTypes": [a.obs.Subset[labels == l].iloc[0] for l in categories["type"]],
        "matrix": "X",
        "sha256": sources["sub.h5ad"]["sha256"],
        "observed": {
            "symbols": list(a.var_names),
            "ptr": X.indptr.tolist(),
            "index": X.indices.tolist(),
            "counts": X.data.astype(int).tolist(),
        },
    }
    assert all(t in section["types"] for t in profile["spatialTypes"])
    obs = pd.DataFrame(
        {
            "record": np.arange(1, a.n_obs + 1),
            "source_type": labels,
            "group": [role(t) for t in labels],
            "donor": cat["donor"],
            "site": list(cat["site"]),
            "study": list(a.obs.Study),
            "assay": list(cat["method"]),
            "library": libraries.astype(int),
            "panel_sum": X.sum(1).A1.astype(int),
            "rna_pseudotime": pt,
            "omit_one_root_sd": sd,
        }
    )
    obs["naive_root"] = obs.source_type.isin(ROOTS)
    checks = donor_sensitivity(obs, expr, selected, out)
    obs.to_csv(out / "measured-cells.csv", index=False)
    pd.DataFrame(edges, columns=["from", "to"]).add(1).to_csv(
        out / "rna-edges.csv", index=False
    )
    # Local derivative with only study annotations and pseudonyms. Source barcodes never enter the app.
    obs.index = ["LN" + str(i + 1) for i in range(len(obs))]
    obs["organism"] = "Homo sapiens"
    reduced = ad.AnnData(
        X.astype(np.int32), obs=obs, var=pd.DataFrame(index=a.var_names.copy())
    )
    reduced.uns["source_sha256"] = profile["sha256"]
    reduced.uns["source_url"] = sources["sub.h5ad"]["url"]
    rows_i, cols_j = np.asarray(edges).T
    net = sp.csr_matrix(
        (np.ones(len(edges), np.int8), (rows_i, cols_j)), shape=(len(obs), len(obs))
    )
    reduced.obsp["rna_connectivities"] = net + net.T
    reduced.uns["trajectory_method"] = (
        "Symmetric 5-NN by lineage. Mean distance from naive roots scaled by minimum and 99th percentile. Cross-sectional only."
    )
    reduced.uns["software_credit"] = "Lymphverve was created by Hyeonjun Jeon (KAIST)."
    reduced.uns["trajectory_markers"] = {
        g: [k for k in lineage_markers(g) if k in selected] for g in summary
    }
    reduced.write_h5ad(out / "LN-225.h5ad", compression="gzip")
    reread = ad.read_h5ad(out / "LN-225.h5ad")
    assert (reread.X != X).nnz == 0
    assert reread.obsp["rna_connectivities"].nnz == 2 * len(edges)
    return profile, {
        "cells": len(rows),
        "features": a.n_vars,
        "panel": len(selected),
        "UMI_in_matrix": int(X.sum()),
        "donors": len(donors),
        "cellsByDonor": obs.donor.value_counts().to_dict(),
        "donorSensitivity": checks,
        "sites": obs.site.value_counts().to_dict(),
        "types": len(types),
        "lineages": summary,
        "assigned": sum(x is not None for x in pt),
        "edges": len(edges),
    }


def spatial(h5, archive, out):
    with h5py.File(h5) as f:
        m = f["matrix"]
        barcodes = pd.Index(m["barcodes"].asstr()[:])
        names = pd.Index(m["features/name"].asstr()[:])
        x = sp.csr_matrix(
            (m["data"][:], m["indices"][:], m["indptr"][:]),
            shape=tuple(m["shape"][:][::-1]),
        )
        feature_ids = m["features/id"].asstr()[:]
    assert (
        x.shape == (4035, 36601)
        and barcodes.is_unique
        and x.min() >= 0
        and x.sum() == 83676723
    )
    with tarfile.open(archive) as f:
        coord = pd.read_csv(
            f.extractfile("spatial/tissue_positions_list.csv"), header=None, index_col=0
        )
    assert set(coord[coord[1] == 1].index) == set(barcodes)
    ix = barcodes.get_indexer(section["barcodes"])
    assert min(ix) >= 0 and len(set(ix)) == len(ix)
    pixels = coord.loc[section["barcodes"], [5, 4]].to_numpy(float)
    xy = np.asarray(section["xy"])[:, :2]
    fit = np.linalg.lstsq(np.c_[pixels, np.ones(len(pixels))], xy, rcond=None)[0]
    error = np.abs(np.c_[pixels, np.ones(len(pixels))] @ fit - xy).max()
    assert error < 0.01
    ref = {t: j for j, t in enumerate(names) if t in genes}
    assert len(ref) == sum(t in genes for t in names)
    totals = x.sum(1).A1
    panel = x[:, list(ref.values())].toarray()
    log = np.log1p(1e4 * panel / np.maximum(1, totals[:, None]))
    df = pd.DataFrame(log[ix], columns=list(ref), index=section["barcodes"])
    raw = pd.DataFrame(panel, columns=list(ref), index=barcodes)
    raw.insert(0, "library", totals)
    raw.insert(1, "matched", barcodes.isin(section["barcodes"]))
    raw.to_csv(out / "visium-counts.csv.gz", index_label="barcode")
    physical = pd.DataFrame(
        coord.loc[barcodes, [5, 4]].values,
        index=barcodes,
        columns=["pixel_x", "pixel_y"],
    )
    physical["library"] = totals
    import anndata as ad

    obj = ad.AnnData(
        x,
        obs=physical,
        var=pd.DataFrame({"gene_symbol": names.to_list()}, index=feature_ids),
    )
    obj.obsm["spatial"] = physical[["pixel_x", "pixel_y"]].to_numpy()
    obj.uns["source_sha256"] = sources["visium.h5"]["sha256"]
    obj.uns["source_url"] = sources["visium.h5"]["url"]
    obj.uns["software_credit"] = "Lymphverve was created by Hyeonjun Jeon (KAIST)."
    obj.obs["matched"] = barcodes.isin(section["barcodes"])
    obj.write_h5ad(out / "Visium-4035-counts.h5ad", compression="gzip")
    assert (ad.read_h5ad(out / "Visium-4035-counts.h5ad").X != x).nnz == 0

    def frac(keys):
        a = df[keys].mean(axis=1).values
        return np.clip(a / np.quantile(a, 0.98), 0, 1)

    vascular = frac(["PECAM1", "VWF", "ACKR1"])
    drainage = frac(["LYVE1", "PDPN", "PROX1"])
    matrix = frac(["COL1A1", "DCN", "LUM"])
    flow = solve(section, vascular, drainage, matrix)
    return (
        {
            "genes": list(ref),
            "raw": panel[ix].tolist(),
            "library": totals[ix].tolist(),
            "fluid": flow,
        },
        {
            "spots": len(barcodes),
            "used": len(ix),
            "features": len(names),
            "counts": int(x.sum()),
            "panel": len(ref),
            "coordinateMaxErrorUm": float(error),
            "flow": flow["audit"],
        },
        df,
    )


def validate_section(df, manual):
    d = pd.read_csv(manual, index_col=0).loc[df.index, "GC"].eq("GC").values

    def auc(v):
        m = d.sum()
        return float((rankdata(v)[d].sum() - m * (m + 1) / 2) / (m * (len(d) - m)))

    return {
        "positive": int(d.sum()),
        "total": len(d),
        "gcMarkerAUC": auc(df[["AICDA", "BCL6", "RGS13"]].mean(axis=1)),
        "bMarkerAUC": auc(df[["MS4A1", "CD79A", "CD19"]].mean(axis=1)),
    }


def compare_processed(archive, table):
    """A third party processed the same named slide. Never substitute its totals for raw counts."""
    from io import BytesIO

    with (
        ZipFile(archive) as z,
        h5py.File(BytesIO(z.read("V1_Human_Lymph_Node.h5ad"))) as f,
    ):
        obs = f["obs"]
        names = obs[obs.attrs["_index"]].asstr()[:]
        totals = pd.Series(obs["total_counts"][:], index=names)
        genes = len(f["var"][f["var"].attrs["_index"]])
    raw = pd.read_csv(table, index_col=0)["library"]
    index = raw.index.intersection(totals.index)
    return {
        "spots": len(names),
        "features": genes,
        "shared": len(index),
        "sameTotals": int((raw[index] == totals[index]).sum()),
        "medianTotalRatio": float((totals[index] / raw[index]).median()),
        "libraryRankRho": float(spearmanr(raw[index], totals[index]).statistic),
    }


def other_sections(path):
    import anndata as ad

    a = ad.read_h5ad(path)
    genes = ["CD79A", "MS4A1", "CD3D", "CD3E"]
    assert all((a.var_names == g).sum() == 1 for g in genes)
    z = a.X[:, [np.flatnonzero(a.var_names == g)[0] for g in genes]].toarray()
    y = np.log1p(10000 * z / np.maximum(1, a.X.sum(1).A1[:, None]))
    return {
        "shape": a.shape,
        "B_marker_rho": float(spearmanr(y[:, 0], y[:, 1]).statistic),
        "T_marker_rho": float(spearmanr(y[:, 2], y[:, 3]).statistic),
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input", type=Path, default=Path("private/v15/raw"))
    cli.add_argument("--out", type=Path, default=Path("private/v15"))
    cli.add_argument("--fetch", action="store_true")
    cli.add_argument("--manual", type=Path)
    cli.add_argument("--extra", action="store_true")
    args = cli.parse_args()
    out = args.out
    out.mkdir(exist_ok=True, parents=True)
    get = lambda key: load(args.input, key, args.fetch)
    cells, report = singles(get("sub.h5ad"), out)
    print("scRNA", report, flush=True)
    spots, spatial_report, df = spatial(get("visium.h5"), get("visium.tar.gz"), out)
    audit = {"single": report, "spatial": spatial_report}
    if args.manual:
        from common import INPUTS

        assert (
            hashlib.sha256(args.manual.read_bytes()).hexdigest()
            == INPUTS["gc.csv"]["sha256"]
        )
        audit["sectionEvaluation"] = validate_section(df, args.manual)
    if args.extra:
        assert get("check.h5").read_bytes() == get("visium.h5").read_bytes()
        audit["identicalIndependentCopies"] = True
        audit["processedVisium"] = compare_processed(
            get("visium.zip"), out / "visium-counts.csv.gz"
        )
        audit["otherSpatial"] = {
            key: other_sections(get(key)) for key in ["A1.h5ad", "D1.h5ad"]
        }
    print(audit, flush=True)
    write(out / "evidence.json", audit)
    write(out / "payload.json", {"cells": cells, "spots": spots})


if __name__ == "__main__":
    main()
