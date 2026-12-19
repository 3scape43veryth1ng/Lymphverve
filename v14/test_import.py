"""Local, synthetic schema tests. No network or study records are required."""

import io
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from common import classify, role
from import_human import COLLECTIONS, extract, fetch
from scipy.sparse import csr_matrix


def fixture(path, dense=False):
    rng = np.random.default_rng(77)
    n = 33
    obs = pd.DataFrame(
        {
            "organism": ["Homo sapiens"] * n,
            "tissue": ["inguinal lymph node"] * n,
            "disease": ["normal"] * n,
            "cell_type": ["naive B cell"] * 10
            + ["memory B cell"] * 10
            + ["CD4-positive T cell"] * (n - 20),
            "is_primary_data": [True] * n,
            "donor_id": ["fake-a"] * 16 + ["fake-b"] * (n - 16),
        }
    )
    obs.loc[25, "organism"] = "Mus musculus"
    obs.loc[26, "disease"] = "unknown"
    obs.loc[27, "is_primary_data"] = False
    obs.loc[28:31, "tissue"] = [
        "blood",
        "lymph node, liver",
        "blood and lymph node",
        "spleen",
    ]
    obs.loc[32, "tissue"] = "thoracic lymph node"
    obs.index = ["test" + str(i) for i in range(n)]
    genes = [
        "IGHD",
        "BCL6",
        "CCR7",
        "TCL1A",
        "CD27",
        "MS4A1",
        "CD79A",
        "CD3D",
        "LEF1",
        "ICOS",
        "PRF1",
        "ADDITIONAL",
    ]
    x = rng.poisson(2, (n, len(genes))).astype(np.float32)
    x[:10, 0] += 10
    x[10:20, 1] += 15
    x[:, -1] += 800
    obj = ad.AnnData(
        x if dense else csr_matrix(x),
        obs=obs,
        var=pd.DataFrame(
            {"feature_name": genes}, index=["g" + str(i) for i in range(len(genes))]
        ),
    )
    obj.raw = obj.copy()
    obj.write_h5ad(path)
    return x


class SchemaCheck(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.folder = Path(self.temp.name)
        self.src = self.folder / "toy.h5ad"
        self.out = self.folder / "toy.json"
        self.x = fixture(self.src)

    def test_counts(self):
        d = extract(self.src, self.out)
        self.assertEqual(len(d["rows"]), 26)
        self.assertEqual(d["matrix"], "raw/X")
        self.assertEqual(d["categories"]["donor"], ["D1", "D2"])
        self.assertNotIn("fake-a", self.out.read_text())
        self.assertEqual(
            d["categories"]["site"], ["inguinal lymph node", "thoracic lymph node"]
        )
        self.assertEqual(len(d["genes"]), 11)
        expected = np.log1p(self.x[0, 0] * 10000 / self.x[0].sum())
        self.assertAlmostEqual(
            d["expression"][0][d["genes"].index("IGHD")], expected, places=3
        )
        self.assertEqual(len([p for p in d["pt"] if p is not None]), 20)
        self.assertTrue(all(p is None for p in d["pt"][20:]))
        self.assertEqual(
            extract(self.src, self.out, site="inguinal lymph node")["pt"], d["pt"][:-1]
        )

    def test_dense_and_uns(self):
        fixture(self.src, True)
        with h5py.File(self.src, "r+") as h:
            del h["obs/organism"]
            h.create_dataset("uns/organism_ontology_term_id", data="NCBITaxon:9606")
        a = extract(self.src, self.out, matrix="X", allow_secondary=True)
        self.assertEqual(len(a["rows"]), 28)
        self.assertEqual(a["matrix"], "X")
        with self.assertRaises(ValueError):
            extract(self.src, self.out, site="liver")

    def test_logged_requires_flag(self):
        fixture(self.src, True)
        with h5py.File(self.src, "r+") as h:
            x = h["X"][:]
            h["X"][:] = np.log1p(1e4 * x / x.sum(1, keepdims=True))
        with self.assertRaises(ValueError):
            extract(self.src, self.out, matrix="X")
        self.assertEqual(extract(self.src, self.out, logged=True)["rows"][0][4], -1)

    def test_name_boundaries(self):
        self.assertEqual(classify("mast cell"), "Myeloid")
        self.assertEqual(role("plasmacytoid dendritic cell"), "Unspecified")
        self.assertEqual(classify("follicular dendritic cell"), "Stroma")
        self.assertEqual(classify("B cell"), "B")

    def test_census_join(self):
        from unittest.mock import MagicMock

        from census_ln import RELEASE, download

        root = MagicMock()
        client = MagicMock()
        a = ad.read_h5ad(self.src)[:25].copy()
        a.raw = None
        a.obs["dataset_id"] = ["study-a"] * 15 + ["study-b"] * 10
        a.obs["raw_sum"] = np.asarray(a.X.sum(1)).ravel()
        a.obs["nnz"] = a.X.getnnz(1)
        a.obs["soma_joinid"] = np.arange(25)
        a.var["soma_joinid"] = np.arange(12)
        client.get_obs.return_value = a.obs
        client.get_var.return_value = a.var
        root["census_info"][
            "datasets"
        ].read().concat().to_pandas.return_value = pd.DataFrame(
            {"dataset_id": ["study-a", "study-b"], "soma_joinid": [1, 0]}
        )
        present = np.ones((2, 12))
        present[0, 1] = 0
        client.get_presence_matrix.return_value = csr_matrix(present)
        client.get_anndata.side_effect = lambda *args, **kwargs: a[
            :, kwargs["var_coords"]
        ].copy()
        result = download(client, root, RELEASE, self.out)
        self.assertEqual(result["datasets"], ["study-a", "study-b"])
        self.assertNotIn("BCL6", result["genes"])
        self.assertEqual(result["study"], [0] * 15 + [1] * 10)
        self.assertEqual(len(result["categories"]["donor"]), 3)
        expect = np.log1p(10000 * self.x[0, 0] / self.x[0].sum())
        self.assertAlmostEqual(
            result["expression"][0][result["genes"].index("IGHD")], expect, places=3
        )

    def test_asset(self):
        asset = {
            "filetype": "H5AD",
            "url": "https://example.invalid/file",
            "filesize": self.src.stat().st_size,
        }
        reply = {
            "datasets": [{"dataset_id": COLLECTIONS["tabula"][1], "assets": [asset]}]
        }

        def answer(url, timeout):
            return io.BytesIO(
                self.src.read_bytes()
                if "example.invalid" in url
                else json.dumps(reply).encode()
            )

        with patch("urllib.request.urlopen", answer):
            target = fetch("tabula", self.folder)
        self.assertEqual(target.read_bytes(), self.src.read_bytes())


if __name__ == "__main__":
    unittest.main()
