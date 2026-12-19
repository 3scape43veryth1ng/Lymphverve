"""Subset an H5AD or 10x Matrix Market folder for Lymphverve Atlas (Python >=3.11).

H5AD counts are read from X, raw.X or a named layer. The full RNA library size
is computed BEFORE gene filtering. Coordinates remain in their original units.
No network requests or model fitting. See ATLAS.md for examples.
"""

import argparse
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import io, sparse

PANEL = [
    "Cd79a",
    "Cd79b",
    "Ms4a1",
    "Cd19",
    "Cd3d",
    "Cd3e",
    "Trac",
    "Cxcr5",
    "Ccr7",
    "Ltb",
    "Cr2",
    "Fcer2a",
    "Bcl6",
    "Gpr183",
    "Ccl21a",
    "Cxcl13",
    "Ccl19",
    "Itgax",
    "Flt3",
    "Zbtb46",
    "H2-Ab1",
    "Xcr1",
    "Siglech",
    "Ly75",
    "Clec10a",
    "Csf1r",
    "Lyz2",
    "Fcgr1",
    "Adgre1",
    "Cd68",
    "C1qa",
    "Ncr1",
    "Klrb1c",
    "Nkg7",
    "Prf1",
    "Pdpn",
    "Col1a1",
    "Col3a1",
    "Dcn",
    "Lyve1",
    "Prox1",
    "Flt4",
    "Vwf",
    "Plvap",
    "Emcn",
    "Ch25h",
    "Hsd3b7",
    "Cyp7b1",
    "Ltbr",
    "Tnfsf13b",
    "Mfge8",
    "Aicda",
    "Hspg2",
    "Tnfsf11",
    "Madcam1",
    "Cxcl12",
    "Pdgfrb",
    "Il7",
    "Tnfrsf1a",
    "Vegfa",
    "Vegfc",
    "Icam1",
    "Vcam1",
    "Ifngr1",
]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def locate(folder, *names):
    for name in names:
        for ext in ["", ".gz"]:
            p = folder / (name + ext)
            if p.is_file():
                return p
    raise ValueError(f"Missing {names[0]} in {folder}")


def tenx(args):
    root = args.input
    m = root / "filtered_feature_bc_matrix"
    if not m.is_dir():
        m = root
    require(args.scale == "counts", "10x input expects RNA counts.")
    barcodes = pd.read_csv(
        locate(m, "barcodes.tsv"), sep="\t", header=None, dtype=str, na_filter=False
    )[0]
    features = pd.read_csv(
        locate(m, "features.tsv", "genes.tsv"),
        sep="\t",
        header=None,
        dtype=str,
        na_filter=False,
    )
    x = io.mmread(locate(m, "matrix.mtx")).T.tocsr()
    require(
        x.shape == (len(barcodes), len(features)), "Matrix dimensions do not match."
    )
    if features.shape[1] >= 3:
        keep = features[2].eq("Gene Expression").to_numpy()
        features = features[keep]
        x = x[:, keep]
    obs = pd.DataFrame(index=pd.Index(barcodes, name="barcode"))
    require(obs.index.is_unique, "Duplicate barcodes.")
    coord = None
    if args.kind in ("cell", "spot"):
        positions = args.positions or locate(
            m.parent / "spatial", "tissue_positions.csv", "tissue_positions_list.csv"
        )
        fields = [
            "barcode",
            "in_tissue",
            "array_row",
            "array_col",
            "pxl_row_in_fullres",
            "pxl_col_in_fullres",
        ]
        tab = pd.read_csv(
            positions, header=None, names=fields, dtype=str, na_filter=False
        )
        if tab.iloc[0, 0] == "barcode":
            tab = tab.iloc[1:]
        require(tab.barcode.is_unique, "Duplicate tissue barcodes.")
        tab = tab.set_index("barcode").reindex(obs.index)
        require(
            tab.in_tissue.isin(["0", "1"]).all(),
            "Unmatched or invalid tissue positions.",
        )
        mask = tab.in_tissue.eq("1").to_numpy()
        coord = tab.loc[mask, ["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy(
            dtype=float
        )
        obs = obs.iloc[mask]
        x = x[mask]
    return x, features[1], obs, coord


def subset_indices(genes, names, explicit):
    positions = {}
    for i, g in enumerate(genes):
        positions.setdefault(str(g).strip().upper(), []).append(i)
    selected = {}
    for name in names:
        indices = positions.get(name.upper(), [])
        if not indices and not explicit:
            continue
        require(
            len(indices) == 1,
            f"Missing or ambiguous gene symbol {name}. Resolve duplicate symbols first.",
        )
        require(
            name.upper()
            not in {"ID", "SAMPLE", "CELL_TYPE", "N_CELLS", "TOTAL", "X", "Y"}
            and not name.startswith(("=", "+", "-", "@")),
            f"Invalid gene column {name}.",
        )
        selected[name] = indices[0]
    require(
        len(selected) > 0, "No requested genes matched. Check --symbol and --genes."
    )
    return selected


def convert(args):
    atlas = args.kind == "atlas"
    spatial = args.kind in ("spot", "cell")
    h5 = None
    if args.input.is_dir():
        require(
            not any([args.layer, args.raw, args.xy, args.symbol]),
            "H5AD arguments cannot be used for a 10x directory.",
        )
        x, genes, obs, coord = tenx(args)
    else:
        import anndata

        h5 = anndata.read_h5ad(args.input, backed="r")
        assay = h5.raw if args.raw else h5
        require(assay is not None, "Missing raw.X")
        x = h5.layers[args.layer] if args.layer else assay.X
        require(x is not None, "Missing expression matrix.")
        genes = assay.var[args.symbol] if args.symbol else assay.var_names
        obs = h5.obs.copy()
        coord = None
        if spatial and not args.xy:
            coord = np.asarray(h5.obsm[args.key], dtype=float)
            require(
                coord.ndim == 2 and coord.shape[1] == 2,
                "Expected two spatial coordinates. Use --xy with two obs columns for other layouts.",
            )
    if args.labels:
        lab = pd.read_csv(
            args.labels, dtype=str, na_filter=False, sep=None, engine="python"
        ).set_index("id")
        require(
            lab.index.is_unique and obs.index.is_unique,
            "Labels require globally unique IDs.",
        )
        require(not set(lab.columns) & set(obs.columns), "Conflicting metadata fields.")
        obs = obs.join(lab, how="left", validate="one_to_one")
    require(len(obs) > 0, "No observations to export.")
    if args.xy:
        require(spatial, "--xy is for spatial data.")
        coord = obs[list(args.xy)].to_numpy(dtype=float)
    if spatial:
        require(
            coord.shape == (len(obs), 2) and np.isfinite(coord).all(),
            "Invalid coordinates.",
        )

    def strings(name):
        s = obs[name].reset_index(drop=True)
        require(not s.isna().any(), f"Missing {name}.")
        v = s.astype(str).str.strip()
        require((v != "").all(), f"Blank {name}.")
        return v.to_numpy()

    info = pd.DataFrame({"id": obs.index.astype(str).str.strip().to_numpy()})
    if args.sample:
        info["sample"] = strings(args.sample)
    require(
        (info.id != "").all() and not info.duplicated().any(),
        "Duplicate or empty IDs within sample.",
    )
    label = args.label or (
        "cell_type" if "cell_type" in obs and args.kind != "spot" else None
    )
    require(
        label or args.kind == "spot",
        "Provide --label or a labels table with id,cell_type.",
    )
    if label:
        info["cell_type"] = strings(label)
    if spatial:
        info[["x", "y"]] = coord
    if args.total_column:
        require(args.scale == "counts", "--total-column is only valid for counts.")
        totals = pd.to_numeric(obs[args.total_column]).to_numpy(dtype=float)
    names = args.genes.replace(",", " ").split() if args.genes else PANEL
    if getattr(args, "all_genes", False):
        require(not args.genes, "Choose --all-genes or --genes.")
        names = [str(s).strip() for s in genes]
    require(len(names) == len({g.upper() for g in names}), "Duplicate requested genes.")
    selected = subset_indices(genes, names, bool(args.genes))
    indices = list(selected.values())
    require(args.chunk > 0, "--chunk must be positive.")
    sums = {}
    require(
        not args.output.exists() or args.overwrite,
        "Output already exists. Use --overwrite if needed.",
    )
    require(
        args.output.resolve() != args.input.resolve()
        and args.output.name.lower().endswith((".csv", ".csv.gz")),
        "Output must be a separate .csv or .csv.gz file.",
    )
    import tempfile

    with tempfile.NamedTemporaryFile(dir=args.output.parent, delete=False) as tmp:
        target = Path(tmp.name)
    try:
        writer = gzip.open if args.output.name.lower().endswith(".gz") else open
        with writer(target, "wt", encoding="utf-8", newline="") as out:
            for start in range(0, len(obs), args.chunk):
                end = min(start + args.chunk, len(obs))
                block = x[start:end]
                nonzero = block.data if sparse.issparse(block) else np.asarray(block)
                require(
                    np.isfinite(nonzero).all() and np.all(nonzero >= 0),
                    "Expected finite, nonnegative expression. Check --layer or --scale.",
                )
                if args.scale == "counts":
                    require(
                        np.allclose(nonzero, np.rint(nonzero), rtol=0, atol=1e-5),
                        "Counts contain fractional values. Check --scale.",
                    )
                    total = (
                        totals[start:end]
                        if args.total_column
                        else np.asarray(block.sum(axis=1, dtype=np.float64)).ravel()
                    )
                    require(
                        np.isfinite(total).all() and np.all(total > 0),
                        "Missing or zero library size. Filter empty cells first.",
                    )
                a = block[:, indices]
                a = np.asarray(a.toarray() if sparse.issparse(a) else a, dtype=float)
                if args.scale == "counts":
                    require(
                        np.allclose(total, np.rint(total), rtol=0, atol=1e-5),
                        "Expected integer RNA library sizes.",
                    )
                    a = np.rint(a)
                    total = np.rint(total)
                    require(
                        np.all(a.sum(axis=1) <= total + 1e-5), "Panel exceeds total."
                    )
                    if atlas:
                        a *= 1e4 / total[:, None]
                else:
                    if args.scale == "log":
                        a = np.expm1(a)
                    require(
                        np.all(a.sum(axis=1) <= 10050),
                        "Expected CP10K or ln(1 + CP10K).",
                    )
                meta = info.iloc[start:end].reset_index(drop=True).copy()
                if atlas:
                    for i, k in enumerate(
                        meta.drop(columns="id").itertuples(index=False, name=None)
                    ):
                        acc = sums.setdefault(k, [0, np.zeros(len(indices))])
                        acc[0] += 1
                        acc[1] += a[i]
                else:
                    if args.scale == "counts":
                        meta["total"] = total
                    pd.concat(
                        [meta, pd.DataFrame(a, columns=list(selected))], axis=1
                    ).to_csv(out, index=False, header=start == 0, float_format="%.12g")
            if atlas:
                rows = [[*k, n, *(s / n)] for k, (n, s) in sums.items()]
                pd.DataFrame(
                    rows, columns=[*info.columns[1:], "n_cells", *selected]
                ).to_csv(out, index=False, float_format="%.12g")
        require(
            target.stat().st_size <= 85 * 2**20,
            "File exceeds 85 MiB. Reduce panel size or split samples.",
        )
        if writer == gzip.open:
            with gzip.open(target, "rb") as fh:
                n = 0
                while part := fh.read(2**20):
                    n += len(part)
                    require(
                        n <= 96 * 2**20,
                        "Decompressed file exceeds 96 MiB. Split it into smaller samples.",
                    )
        target.replace(args.output)
    finally:
        target.unlink(missing_ok=True)
        if h5 is not None:
            h5.file.close()
    print(
        f"{args.output} | {len(sums) if atlas else len(info)} rows | {len(indices)} genes | {args.kind} | select "
        + ("CP10K" if atlas or args.scale != "counts" else "counts + total")
        + (
            " | full-resolution px"
            if spatial and args.input.is_dir()
            else " | native coordinates"
            if spatial
            else ""
        )
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path, help="H5AD, 10x outs/ or matrix directory")
    p.add_argument("output", type=Path)
    p.add_argument("--kind", choices=["sc", "atlas", "spot", "cell"], required=True)
    p.add_argument("--label", help="obs or metadata cell type column")
    p.add_argument("--sample", help="obs or metadata sample/section column")
    p.add_argument("--labels", type=Path, help="metadata CSV/TSV keyed by id")
    p.add_argument(
        "--positions",
        type=Path,
        help="10x tissue_positions CSV, with or without header",
    )
    p.add_argument("--symbol", help="var gene symbol column")
    p.add_argument("--key", default="spatial", help="obsm key")
    p.add_argument(
        "--xy", nargs=2, metavar=("X", "Y"), help="two obs coordinate columns"
    )
    m = p.add_mutually_exclusive_group()
    m.add_argument("--layer")
    m.add_argument("--raw", action="store_true")
    p.add_argument("--scale", choices=["counts", "cp", "log"], default="counts")
    p.add_argument(
        "--total-column",
        help="original RNA size in obs when matrix is already panel-filtered",
    )
    p.add_argument(
        "--genes", help="comma-separated gene symbols (default panel when omitted)"
    )
    p.add_argument("--all-genes",action="store_true",help="Export all unambiguous gene symbols within the browser file-size limit.")
    p.add_argument("--chunk", type=int, default=512)
    p.add_argument("--overwrite", action="store_true")
    try:
        convert(p.parse_args())
    except (KeyError, IndexError, ValueError, OSError, TypeError) as exc:
        sys.exit(f"Conversion failed: {exc}")


if __name__ == "__main__":
    main()
