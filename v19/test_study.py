"""Transfer, filtering and accounting tests using generated observations only."""

import io
import json
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

import h5py
import numpy as np
from collect import CATALOG, TABULA, inspection, transfer

import study

sys.path.insert(0, str(study.ROOT / "v14"))
from test_import import fixture

from atlas import prepare


class Stream(io.BytesIO):
    def __init__(self, data, status=200, tag='"asset1"', span=None):
        super().__init__(data)
        self.status = status
        self.headers = {"ETag": tag, "Content-Length": str(len(data))}
        if span:
            self.headers["Content-Range"] = span

    def geturl(self):
        return "https://datasets.cellxgene.cziscience.com/example.h5ad"


class Response:
    def __init__(self, stream):
        self.stream = stream

    def open(self, req, timeout):
        self.headers = {k.lower(): v for k, v in req.header_items()}
        return self.stream


class StudyTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.file = self.folder / "raw.part"
        self.url = Stream(b"").geturl()

    def partial(self):
        payload = Stream(b"abc")
        payload.headers["Content-Length"] = "6"
        with self.assertRaises(ConnectionError):
            transfer(self.url, self.file, 6, Response(payload))

    def test_resume(self):
        self.partial()
        source = Response(Stream(b"def", 206, span="bytes 3-5/6"))
        transfer(self.url, self.file, 6, source)
        self.assertEqual(source.headers["range"], "bytes=3-")
        self.assertEqual(source.headers["if-range"], '"asset1"')
        self.assertEqual(self.file.read_bytes(), b"abcdef")

    def test_bad_range_preserves_prefix(self):
        self.partial()
        for tag, span in [('"asset1"', "bytes 2-4/6"), ('"new"', "bytes 3-5/6")]:
            with self.assertRaises(ValueError):
                transfer(
                    self.url, self.file, 6, Response(Stream(b"def", 206, tag, span))
                )
            self.assertEqual(self.file.read_bytes(), b"abc")
        transfer(self.url, self.file, 6, Response(Stream(b"newone", tag='"new"')))
        self.assertEqual(self.file.read_bytes(), b"newone")

    def test_non_hdf5(self):
        self.file.write_text("Access denied")
        with self.assertRaises(ValueError):
            inspection(self.file, "hca")

    def test_tabula_subset_and_identity(self):
        original = self.folder / "original"
        original.mkdir()
        spec = CATALOG["tabula"]
        path = original / (spec["dataset_version_id"] + ".h5ad")
        x = fixture(path)
        with h5py.File(path, "r+") as f:
            obs = f["obs"]
            obs["is_primary_data"][:] = False
            types = ["B cell"] * 20 + ["CD4-positive T cell"] * (len(x) - 20)
            del obs["cell_type"]
            obs["cell_type"] = np.array(types, dtype="S")
            labels = ["unspecified"] * len(x)
            labels[:4] = ["naive B cell"] * 4
            labels[13] = "germinal center B cell"
            labels[14] = "Tfh"
            labels[23] = "Tfh"
            labels[24] = "Tfr"
            obs["free_annotation"] = np.array(labels, dtype="S")
        with self.assertRaises(ValueError):
            prepare(path, self.folder / "local")
        with (
            patch.dict(spec, total_cell_count=str(len(x))),
            patch.dict(
                TABULA,
                assets=[{"filesize": path.stat().st_size}],
                feature_count=x.shape[1],
            ),
        ):
            folder = study.setup("tabula", self.folder)
            self.assertEqual(folder, study.setup("tabula", self.folder))
        audit = json.loads((folder / "audit.json").read_text(encoding="utf-8"))
        self.assertEqual(audit["sourcePrimaryFlag"], {"false": 27})
        self.assertEqual(audit["trajectory"]["B"]["anchors"], 4)
        self.assertEqual(audit["programs"]["GC"]["cells"], 1)
        self.assertEqual(audit["programs"]["Tfh"]["cells"], 1)
        self.assertEqual(audit["programs"]["Tfr"]["cells"], 1)
        self.assertEqual(audit["annotationFields"]["free_annotation"]["discordant"], 1)
        with zipfile.ZipFile(self.folder / "LN-input-tabula.zip") as z:
            self.assertEqual(
                sorted(z.namelist()), ["audit.json", "cohort.json", "source.json"]
            )
            self.assertNotIn(b"test13", z.read("cohort.json"))

    def test_ensembl_index_only(self):
        from atlas import GENES

        lookup = json.loads((study.ROOT / "v14/human-panel.json").read_text())[
            "symbols"
        ]
        self.assertEqual(set(lookup.values()), set(GENES))
        path = self.folder / "ids.h5ad"
        fixture(path)
        with h5py.File(path, "r+") as f:
            var = f["raw/var"]
            identifiers = [i + ".1" for i, name in lookup.items() if name != "P2RY8"][
                :10
            ]
            identifiers += ["ENSG00000182162.11", "ENSG00000292333.1"]
            del var["feature_name"]
            del var["_index"]
            var["_index"] = np.array(identifiers, dtype="S")
        cohort = prepare(path, self.folder / "indexed")
        self.assertEqual(len(cohort["genes"]), 10)
        self.assertNotIn("P2RY8", cohort["genes"])
        self.assertIn("P2RY8", cohort["audit"]["ambiguousMarkers"])

    def test_no_missing_as_success(self):
        tests = ("bulk_test", "B_test", "T_test", "multiple_B", "T_shape", "GC_shape")
        rows = [{"seed": seed, **dict.fromkeys(tests, "pass")} for seed in study.SEEDS]
        rows[1]["multiple_B"] = "fail"
        rows[2]["GC_shape"] = "unavailable"
        out = study.across_seeds(rows)
        self.assertEqual(out["bulk_test"]["pass"], [301, 302, 303])
        self.assertEqual(out["multiple_B"]["fail"], [302])
        self.assertEqual(out["GC_shape"]["result"], "incomplete evidence")
        self.assertEqual(out["GC_shape"]["unavailable"], [303])
        with self.assertRaises(ValueError):
            study.across_seeds([*rows, rows[-1]])

    def test_pinned_source(self):
        self.assertEqual(TABULA["assets"][0]["url"], CATALOG["tabula"]["h5ad_url"])
        self.assertEqual(
            TABULA["cell_count"], int(CATALOG["tabula"]["total_cell_count"])
        )
        self.assertEqual(TABULA["primary_cell_count"], 0)
        self.assertNotIn("germinal center B cell", TABULA["cell_types"])

    def test_resume_only_checked_seeds(self):
        for name in study.OUTPUTS:
            saved = self.folder / name
            saved.write_bytes(b"first")
        metadata = self.folder / "complete.json"
        marker = {"seed": 301, "engine": "engine", "cohort": "cohort", "outputs": {}}
        study.write_json(metadata, marker)
        self.assertFalse(study.complete(self.folder, 301, "cohort", "engine"))
        study.write_json(
            self.folder / "complete.json",
            {
                "seed": 301,
                "engine": "engine",
                "cohort": "cohort",
                "outputs": {name: study.digest(saved) for name in study.OUTPUTS},
            },
        )
        self.assertTrue(study.complete(self.folder, 301, "cohort", "engine"))
        self.assertFalse(study.complete(self.folder, 302, "cohort", "engine"))
        saved.write_bytes(b"changed")
        self.assertFalse(study.complete(self.folder, 301, "cohort", "engine"))


if __name__ == "__main__":
    unittest.main()
