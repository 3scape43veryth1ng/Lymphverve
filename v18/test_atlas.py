"""Schema and decision tests on small generated inputs only."""

import io
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import h5py
import numpy as np
import pandas as pd
from measure import STAMPS, assess

from atlas import CATALOG, annotate, fetch, graph, prepare

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "v14"))
from test_import import fixture


class DirectTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)
        self.path = self.out / "demo.h5ad"
        self.raw = fixture(self.path)

    def test_ontology(self):
        for k, v in {
            "germinal center B cell": ("B", "GC"),
            "centrocyte": ("B", "GC"),
            "T_CD4+_TfH_GC": ("CD4", "Tfh"),
            "T_TfR": ("Treg", "Tfr"),
            "follicular dendritic cell": ("Stroma", "FDC"),
            "TRC": ("Stroma", "TRC"),
            "marginal reticular cell": ("Stroma", "MRC"),
            "CXCL12-expressing reticular cell": ("Stroma", "CRC"),
            "perivascular reticular cell": ("Stroma", "PRC"),
            "fibroblastic reticular cell": ("Stroma", "FRC"),
        }.items():
            self.assertEqual(annotate(k)[:2], v)
        for k in [
            "B_preGC",
            "B cell",
            "pre-germinal center B cell",
            "dendritic cell",
            "CD4 T cell",
            "regulatory T cell",
            "fibroblast",
        ]:
            self.assertNotIn(annotate(k)[1], ["GC", "FDC", "Tfr", "Tfh", "FRC"])

    def test_rows(self):
        d = prepare(self.path, self.out)
        self.assertEqual(d["sourceRows"], [*range(25), 32])
        self.assertEqual(d["audit"]["distinctObservations"], 26)
        self.assertEqual(d["audit"]["programs"]["Tfr"]["cells"], 0)
        self.assertTrue(d["links"])
        self.assertTrue(all(d["pt"][i] is None for i in range(20, 26)))
        self.assertAlmostEqual(
            d["expression"][0][d["genes"].index("IGHD")],
            np.log1p(10000 * self.raw[0, 0] / self.raw[0].sum()),
            places=4,
        )
        self.assertNotIn(
            "test32", (self.out / "cohort.json").read_text(encoding="utf-8")
        )
        self.assertEqual(
            pd.read_csv(self.out / "observations.csv.gz").observation_id.iloc[-1],
            "test32",
        )
        alt = prepare(self.path, self.out, include_secondary=True)
        self.assertEqual(len(alt["rows"]), 27)

    def test_stroma(self):
        x = np.random.default_rng(22).random((14, 6))
        names = ["PDPN", "COL1A1", "COL3A1", "DCN", "LUM", "PDGFRA"]
        groups = np.repeat("Stroma", 14)
        states = np.repeat("FRC", 14)
        pt, _, _, details = graph(x, names, groups, states, directory=self.out)
        self.assertEqual(pt, [None] * 14)
        self.assertGreater(details["Stroma"]["edges"], 0)
        self.assertTrue((self.out / "Stroma-neighbors.npz").exists())
        pt, _, edges, _ = graph(x, names, groups, states, stromal=np.arange(14) < 3)
        self.assertEqual(pt[:3], [0.0] * 3)
        self.assertGreater(max(pt), 0)
        self.assertTrue(edges)
        with self.assertRaisesRegex(ValueError, "supporting reference"):
            prepare(self.path, self.out, stromal_root="FRC")

    def test_identity(self):
        with h5py.File(self.path, "r+") as f:
            f["obs/_index"][1] = f["obs/_index"][0]
        with self.assertRaisesRegex(ValueError, "repeated"):
            prepare(self.path, self.out)
        with self.assertRaisesRegex(ValueError, "verified"):
            prepare(self.path, self.out, key="pilot")

    def test_fetch(self):
        hit = CATALOG["tabula"].copy()
        hit["total_cell_count"] = "33"
        payload = io.BytesIO(self.path.read_bytes())
        payload.geturl = lambda: hit["h5ad_url"]
        payload.headers = {"Content-Length": str(self.path.stat().st_size)}
        with (
            patch.dict(CATALOG, tabula=hit),
            patch("urllib.request.urlopen", return_value=payload) as get,
        ):
            file = fetch("tabula", self.out)
            get.assert_called_once_with(hit["h5ad_url"], timeout=180)
            cohort = prepare(file, self.out, key="tabula")
            self.assertEqual(cohort["sourceRows"][0], 0)
            self.assertIn(27, cohort["sourceRows"])
            self.assertTrue(cohort["audit"]["includeSecondary"])
            self.assertEqual(fetch("tabula", self.out), file)
        with (
            patch("urllib.request.urlopen", side_effect=OSError("blocked")),
            self.assertRaises(OSError),
        ):
            fetch("hca", self.out)

    def test_decisions(self):
        pop = pd.DataFrame(
            {
                k: 100
                for k in [
                    "seed",
                    "resident",
                    "volume",
                    "B",
                    "T",
                    "GC",
                    "Tfh",
                    "Tfr",
                    "FDC",
                    "FRC",
                ]
            },
            index=[0, *STAMPS],
        )
        pop["minute"] = pop.index
        shape = pd.DataFrame(
            [
                {
                    "minute": t,
                    "population": k,
                    "primary": True,
                    "initial_foci": n,
                    "foci": 1,
                    "matched_foci": 1,
                    "matched_fraction": 0.5,
                    "dice": 0.6,
                }
                for t in STAMPS
                for k, n in [("B", 2), ("T", 1), ("GC", 0)]
            ]
        )
        result = assess(pop, shape)
        self.assertEqual(result["bulk_test"], "pass")
        self.assertEqual(result["T_shape"], "pass")
        self.assertEqual(result["multiple_B"], "fail")
        self.assertEqual(result["GC_shape"], "unavailable")
        pop.loc[7200:, "resident"] = 50
        self.assertEqual(assess(pop, shape)["bulk_test"], "fail")
        with self.assertRaises(ValueError):
            assess(pop.iloc[:-1], shape)


if __name__ == "__main__":
    unittest.main()
