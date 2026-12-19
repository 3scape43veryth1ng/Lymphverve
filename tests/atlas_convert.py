"""Integration tests for the optional local H5AD / Space Ranger exporter."""

import gzip
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import anndata as ad
import numpy as np
import pandas as pd
from scipy import io, sparse


def run(p, out, *args, ok=True):
    result = subprocess.run(
        [sys.executable, "atlas/convert.py", str(p), str(out), *args],
        capture_output=True,
        check=False,
        text=True,
    )
    assert (result.returncode == 0) == ok, result.stderr
    if ok:
        print(result.stdout.strip())
        return pd.read_csv(out)
    assert not out.exists()
    print("Rejected:", result.stderr.strip())


with TemporaryDirectory() as f:
    d = Path(f)
    x = np.array([[2, 1, 7], [3, 1, 16], [4, 0, 6], [0, 2, 18]])
    a = ad.AnnData(
        sparse.csr_matrix(x),
        obs=pd.DataFrame(
            {
                "label": ["B", "B", "B", "T"],
                "replicate": ["one", "one", "two", "two"],
                "source_total": [10, 20, 10, 20],
            },
            index=list("abcd"),
        ),
        var=pd.DataFrame({"name": ["Cd79a", "Cd3d", "Gapdh"]}, index=["a", "b", "c"]),
    )
    a.raw = a
    a.layers["normalized"] = sparse.csr_matrix(
        np.log1p(x / x.sum(axis=1, keepdims=True) * 1e4)
    )
    a.obsm["spatial"] = np.arange(8).reshape(4, 2)
    h = d / "mini.h5ad"
    a.write_h5ad(h)
    common = [
        "--symbol",
        "name",
        "--label",
        "label",
        "--sample",
        "replicate",
        "--chunk",
        "1",
    ]
    df = run(h, d / "cells.csv.gz", "--kind", "cell", *common)
    assert (
        list(df.total) == [10, 20, 10, 20]
        and list(df.x) == [0, 2, 4, 6]
        and "Gapdh" not in df
    )
    df = run(h, d / "atlas.csv", "--kind", "atlas", "--raw", *common)
    assert list(df.n_cells) == [2, 1, 1] and list(df.Cd79a) == [1750, 4000, 0]
    df = run(
        h,
        d / "sc.csv",
        "--kind",
        "sc",
        "--layer",
        "normalized",
        "--scale",
        "log",
        *common,
    )
    assert np.allclose(df.Cd79a, [2000, 1500, 4000, 0]) and "total" not in df
    run(h, d / "bad.csv", "--kind", "sc", "--layer", "normalized", *common, ok=False)
    run(h, d / "bad.csv", "--kind", "cell", "--genes", "Missing", *common, ok=False)
    a = a[:, :2].copy()
    a.X = a.X.toarray()
    a.write_h5ad(d / "panel.h5ad")
    df = run(
        d / "panel.h5ad",
        d / "panel.csv",
        "--kind",
        "sc",
        "--total-column",
        "source_total",
        *common,
    )
    assert list(df.total) == [10, 20, 10, 20]
    m = d / "filtered_feature_bc_matrix"
    m.mkdir()
    (d / "spatial").mkdir()
    (m / "features.tsv").write_text(
        "a\tCd79a\tGene Expression\nb\tCd3d\tGene Expression\nc\tGapdh\tGene Expression\nd\tADT\tAntibody Capture\n"
    )
    (m / "barcodes.tsv").write_text("a\nb\nc\nd\n")
    with gzip.open(m / "matrix.mtx.gz", "wb") as fh:
        io.mmwrite(fh, sparse.coo_matrix(np.column_stack([x, np.ones(4) * 10]).T))
    positions = "c,1,1,2,9,10\nb,0,1,1,3,4\nd,0,1,3,15,16\na,1,1,4,19,20\n"
    p = d / "spatial/tissue_positions.csv"
    p.write_text(
        "barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres\n"
        + positions
    )
    df = run(d, d / "visium.csv", "--kind", "spot")
    assert (
        list(df.id) == ["a", "c"]
        and list(df.x) == [20, 10]
        and list(df.y) == [19, 9]
        and list(df.total) == [10, 10]
    )
    old = d / "old.csv"
    old.write_text(positions)
    pd.testing.assert_frame_equal(
        df, run(d, d / "vis2.csv", "--kind", "spot", "--positions", str(old))
    )
    old.write_text(positions.replace("a,1", "x,1"))
    run(d, d / "bad.csv", "--kind", "spot", "--positions", str(old), ok=False)
    lab = d / "labels.csv"
    lab.write_text("id,cell_type\nd,T\na,B\nb,B\nc,B\n")
    df = run(m, d / "10x.csv", "--kind", "sc", "--labels", str(lab))
    assert list(df.cell_type) == ["B", "B", "B", "T"] and list(df.total) == [
        10,
        20,
        10,
        20,
    ]
print("H5AD and Matrix Market cases passed")
