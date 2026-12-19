"""Verify the published source files and compile a de-identified human reference."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from common import HERE, PANEL, classify, orthologs, profile_extent, role, source, write
from scipy.spatial import cKDTree
from scipy.stats import rankdata


def roster(get, out):
    meta = pd.read_csv(
        get("ts1.csv.gz"),
        usecols=[
            "tissue",
            "donor",
            "cell_id",
            "cell_ontology_class",
            "anatomical_position",
            "method",
            "n_counts",
            "n_genes",
        ],
    )
    z = meta[meta.tissue.eq("Lymph_Node")].copy()
    assert len(z) == 53275 and z.cell_id.is_unique and len(meta) == 503886
    # Preserve the two source spellings in the audit and merge them only for display.
    raw = z.anatomical_position.fillna("Unspecified")
    z["site"] = raw.str.lower().replace({"supradiaphagmatic": "supradiaphragmatic"})
    ir = pd.read_csv(
        get("immune.tsv"), sep="\t", usecols=["cell_identifier", "clone_id"]
    ).set_index("cell_identifier")
    assert ir.index.is_unique
    z["clone"] = z.cell_id.map(ir.clone_id)
    assert z.clone.notna().sum() == 1349
    z["type"] = z.cell_ontology_class
    z["class"] = z.type.map(classify)
    z.groupby(["donor", "site", "method", "type", "class"]).size().rename("n").to_csv(
        out / "cohorts.csv"
    )
    raw.value_counts().to_csv(out / "anatomical-positions.csv")
    keys = ["type", "donor", "site", "method"]
    categories = {k: sorted(z[k].unique().tolist()) for k in keys}
    columns = [pd.Categorical(z[k], categories[k]).codes for k in keys]
    # Release no sequences or original identifiers. Clone numbers are local and donor-qualified.
    clone = pd.factorize((z.donor + "#" + z.clone.astype(str)).where(z.clone.notna()))[
        0
    ]
    rows = (
        np.stack([*columns, z.n_counts, z.n_genes, clone], axis=1).astype(int).tolist()
    )
    z[["cell_id"]].reset_index(drop=True).rename_axis("index").to_csv(
        out / "local-index.csv.gz"
    )
    return {
        "categories": categories,
        "types": [classify(t) for t in categories["type"]],
        "states": [role(t) for t in categories["type"]],
        "rows": rows,
        "collection": "Tabula Sapiens v1 · LN author metadata",
        "total": len(meta),
        "dataset": "18eb630b-a754-4111-8cd4-c24ec80aa5ec",
    }


def spatial(get, out):
    pos = pd.read_csv(
        get("lymph.csv"),
        header=None,
        names=["barcode", "in_tissue", "row", "col", "py", "px"],
        index_col=0,
    )
    section = pos[pos.in_tissue == 1]
    profiles = pd.read_csv(get("cells.csv"), index_col=0)
    labels = pd.read_csv(get("labels.csv"), index_col=0)
    genes = pd.read_csv(get("genes.csv"), index_col=0)
    assert (
        profiles.index.is_unique and labels.index.is_unique and section.index.is_unique
    )
    assert set(profiles.index) == set(labels.index) and set(profiles.index) <= set(
        section.index
    )
    pos = section.loc[profiles.index]
    labels = labels.loc[profiles.index, "cluster"]
    diameter_px = json.loads(get("scale.json").read_text())["spot_diameter_fullres"]
    pixels = pos[["px", "py"]].values.astype(float)
    # Use the nominal Visium center pitch. Early image scale factors use a different footprint.
    pitch_px = float(np.median(cKDTree(pixels).query(pixels, k=2)[0][:, 1]))
    pixel = 100 / pitch_px
    xy = pixels * pixel
    xy -= (xy.max(0) + xy.min(0)) / 2
    nbr = cKDTree(xy)
    nn = nbr.query_ball_tree(nbr, 118)
    edges = [[i, j] for i, k in enumerate(nn) for j in k if j > i]
    assert 95 < np.median(nbr.query(xy, k=2)[0][:, 1]) < 105
    edge = np.array([len(v) < 7 for v in nn])
    # The central section supplies xy. The tapered z clearance is a modeling assumption.
    clearance = cKDTree(xy[edge]).query(xy)[0]
    depth = 1400 * np.sqrt(np.minimum(1, (clearance + 28) / (clearance.max() + 28)))
    manual = pd.read_csv(get("gc.csv"), index_col=0)
    assert set(pos.index) <= set(manual.index)
    mask = manual.loc[pos.index, "GC"].eq("GC").to_numpy()
    gc = profiles[["B_GC_DZ", "B_GC_LZ", "B_GC_prePB"]].sum(1) / profiles.sum(1)

    # Binary labels are used here for an external readout only.
    def auc(pred):
        a, b = mask.sum(), (~mask).sum()
        return (rankdata(pred)[mask].sum() - a * (a + 1) / 2) / (a * b)

    bscore = profiles.filter(regex="^B_").sum(1) / profiles.sum(1)
    outgeo = {
        "spot_diameter_um": diameter_px * pixel,
        "nominal_pitch_um": 100,
        "raw": len(section),
        "used": len(xy),
        "pitch_um": float(np.median(nbr.query(xy, k=2)[0][:, 1])),
        "width_um": float(np.ptp(xy[:, 0])),
        "height_um": float(np.ptp(xy[:, 1])),
        "gc_labels": int(mask.sum()),
        "gc_auc": auc(gc),
        "b_auc": auc(bscore),
        "edges": len(edges),
    }
    write(out / "spatial-audit.json", outgeo)
    pd.DataFrame(
        {
            "barcode": pos.index,
            "gc_heldout": mask.astype(int),
            "gc_score": gc.to_numpy(),
            "b_score": bscore.to_numpy(),
        }
    ).to_csv(out / "spatial-test.csv", index=False)
    reg = pd.read_csv(get("rega.tsv"), sep="\t", index_col=0).loc[pos.index]
    names = reg.groupby("region_cluster")["region_name"].first().sort_index()
    assert names.index.tolist() == list(range(len(names)))
    assert genes.sort_index().index.tolist() == list(range(len(genes))) and set(
        labels
    ) <= set(genes.index)
    # Pooled human lymphoid reference. Absent interactions are unobserved.
    lr = pd.read_csv(get("lr.tsv"), sep="\t")
    ref = pd.read_csv(get("l01.tsv"), sep="\t")
    tissue = ref[ref.column == "Tissue"].set_index("level").n_cells.to_dict()
    axes = {}
    for pair in [
        "CXCL13^CXCR5",
        "CCL19^CCR7",
        "CCL21^CCR7",
        "CXCL12^CXCR4",
        "TNFSF13B^TNFRSF13C",
        "CD40LG^CD40",
        "IL7^IL2RG_IL7R",
    ]:
        q = lr.loc[lr.interaction == pair]
        assert len(q)
        axes[pair] = {
            "sender": q.groupby("source").ligand_means.mean().round(5).to_dict(),
            "receiver": q.groupby("target").receptor_means.mean().round(5).to_dict(),
            "pairs": len(q),
        }
    return {
        "regions": reg.region_cluster.tolist(),
        "names": names.tolist(),
        "axes": axes,
        "reference": tissue,
        "geometry": outgeo,
        "xy": np.c_[xy, depth].round(2).tolist(),
        "barcodes": list(pos.index),
        "clusters": labels.tolist(),
        "genes": list(genes.columns),
        "means": genes.sort_index().values.tolist(),
        "types": list(profiles.columns),
        "abundance": profiles.values.round(4).tolist(),
        "edges": edges,
    }


def states(get):
    b = pd.read_csv(get("mb.tsv.gz"), sep="\t").pivot(
        index="group", columns="gene", values="mean_cp10k"
    )
    b = np.log1p(b.reindex(columns=[k for k in PANEL if k in b.columns])).dropna(axis=1)
    t = pd.read_csv(get("mln.tsv"), sep="\t")
    t["weighted"] = t.n_cells * t.mean_log1p_cp10k
    a = t.groupby(["cell_type", "gene"])[["weighted", "n_cells"]].sum()
    pooled = (a.weighted / a.n_cells).unstack()
    result = {}
    for name, df, root in [
        ("B", b, "B_naive"),
        (
            "CD4",
            pooled.loc[["T_CD4+_naive", "T_CD4+", "T_CD4+_TfH", "T_CD4+_TfH_GC"]],
            "T_CD4+_naive",
        ),
        (
            "CD8",
            pooled.loc[["T_CD8+_naive", "T_CD8+_CD161+", "T_CD8+_cytotoxic"]],
            "T_CD8+_naive",
        ),
    ]:
        df = df.dropna(axis=1)
        pt = profile_extent(
            df.values, np.array(df.index == root), np.ones(len(df), bool)
        )
        result[name] = {
            "genes": list(df.columns),
            "profiles": df.round(5).to_dict(orient="split"),
            "pt": pt,
        }
    return result


def bridge(get, out):
    o = orthologs(get("orth.tsv.gz"))
    t = pd.read_csv(get("tsmean.csv"), index_col=0)
    m = pd.read_csv(get("tsm.csv"), index_col=0)
    check = pd.read_csv(get("hca.csv"), index_col=0)
    assert t.index.equals(m.index) and t.columns.equals(m.columns)
    ids = t.columns.intersection(o.index)
    g = o.loc[ids]
    t = t[ids]
    m = m[ids]
    groups = [
        "B cell",
        "CD4-positive, alpha-beta T cell",
        "CD8-positive, alpha-beta T cell",
        "T cell",
        "plasma cell",
        "myeloid dendritic cell",
        "macrophage",
        "monocyte",
        "natural killer cell",
        "neutrophil",
        "endothelial cell",
        "fibroblast",
        "stromal cell",
        "mature NK T cell",
    ]
    t, m = t.loc[groups], m.loc[groups]
    # Keep a larger one-to-one map for local H5AD users.
    g.to_csv(out / "orthologs.csv")
    top = set()
    for values in (t, m):
        contrasts = values - values.mean(0)
        for _, row in contrasts.iterrows():
            top.update(row.nlargest(35).index)
    selected = g[g.human.isin(PANEL) | g.index.isin(top)]
    indices = selected.index
    # Counts for this panel are type means across tissues, never per-barcode measurements.
    data = {
        "genes": selected.human.tolist(),
        "mouse": selected.mouse.tolist(),
        "hid": list(indices),
        "mid": selected.mid.tolist(),
        "types": groups,
        "humanMeans": t[indices].round(5).values.tolist(),
        "mouseMeans": m[indices].round(5).values.tolist(),
        "available": len(ids),
    }
    comparison = check.loc[check.index.intersection(groups), indices]
    comparison.to_csv(out / "comparison-reference.csv")
    data["pooled"] = {t: comparison.loc[t].round(5).tolist() for t in comparison.index}
    return data


def build(folder, assets, out, fetch=False):
    out.mkdir(parents=True, exist_ok=True)
    get = lambda k: source(folder, k, fetch)
    lib = roster(get, out)
    spots = spatial(get, out)
    anchors = states(get)
    x = bridge(get, out)
    write(assets / "atlas.json", {"cells": lib, "section": spots, "states": anchors})
    write(assets / "bridge.json", x)
    print(
        "LN observations",
        len(lib["rows"]),
        "annotations",
        len(lib["types"]),
        "paired features",
        len(x["genes"]),
    )
    print(spots["geometry"])
    print({k: (len(v["genes"]), v["pt"]) for k, v in anchors.items()})


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path, default=Path("private/human"))
    ap.add_argument("--fetch", action="store_true")
    ap.add_argument("--assets", type=Path, default=HERE)
    ap.add_argument("--out", type=Path, default=HERE / "results")
    args = ap.parse_args()
    build(args.input, args.assets, args.out, args.fetch)
