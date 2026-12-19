"""Small checks of whole-gene input, held-out prediction, and explicit pairing."""

import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from v10.omics import normalized, reference, train

with TemporaryDirectory() as temp:
    f = Path(temp)
    x = ad.AnnData(
        X=sparse.csr_matrix(
            [
                [2, 3, 2, 1],
                [4, 2, 4, 1],
                [5, 0, 2, 2],
                [1, 5, 2, 3],
                [4, 1, 2, 1],
                [3, 3, 2, 1],
            ],
            dtype=float,
        ),
        obs=pd.DataFrame(
            {"cell_type": ["B", "T"] * 3, "animal": ["a", "a", "b", "b", "c", "c"]},
            index=list("abcdef"),
        ),
        var=pd.DataFrame(index=["Akt1", "NewGene1", "Unknown2", "Marker"]),
    )
    r = reference(x, "cell_type")
    assert "NEWGENE1" in r["B"]
    np.testing.assert_allclose(
        np.asarray(normalized(x).sum(axis=1)).ravel(), np.full(6, 10000.0)
    )
    summary = train(x, f / "test", "c", split="animal")
    assert summary["targets"] == 3 and summary["test"] == 2 and summary["seconds"] == 0
    assert summary["excluded_inputs"] == ["Akt1"]
    paired = f / "states.csv"
    pd.DataFrame(
        {
            "field.IL7": [1.0, 2.0, 1.5, 1.0, 1.0, 0.0],
            "ERK": [0.5, 0.8, 0.6, 0.0, 0.3, 0.6],
        },
        index=x.obs_names,
    ).to_csv(paired)
    stats = train(x, f / "forward", "c", split="animal", pair=paired, dt=60)
    assert (
        stats["seconds"] == 60 and stats["mode"] == "paired" and stats["targets"] == 4
    )
    with h5py.File(f / "forward.h5") as h:
        assert h["weights"].shape == (4, 4)
    # Holdout RNA must never affect the weights.
    x.X[-2:, :] *= 2
    x.X[-1, 0] = 20.0
    train(x, f / "second", "c", split="animal", pair=paired, dt=60)
    with h5py.File(f / "forward.h5") as h, h5py.File(f / "second.h5") as j:
        np.testing.assert_array_equal(h["weights"][:], j["weights"][:])
    for bad in ["unknown", ""]:
        try:
            train(x, f / "bad", bad, split="animal")
        except ValueError:
            pass
        else:
            raise AssertionError("Missing holdout accepted")
    try:
        train(x, f / "bad", "c", split="animal", pair=paired)
    except ValueError:
        pass
    else:
        raise AssertionError("Missing horizon accepted")
    print("H5AD full panel, temporal pairing, independent split and HDF5 export OK")
