"""Run from the project root with python -m unittest discover -s tests -p circulation_cohort.py."""

import unittest

from v12.cohort import follow, snapshot, summarize

MARKERS = ["Bcl2", "Cd69", "Ccr7", "Cxcr5", "S1pr1", "Mki67", "Irf4", "Ifng"]


def cell(uid, site, visit=1, clone=None):
    return [uid, 0, site, clone or uid, 0, visit, "node", 5 * site] + [0.5] * 8


def run(rows):
    return {
        "cfg": {"F": 301},
        "arm": "pulse",
        "markers": MARKERS,
        "geometry": {"slots": [[0, 0, 0, 10], [3, 4, 0, 20]]},
        "snapshots": [{"minute": 36 * 60, "rows": rows}],
    }


class PairedStudy(unittest.TestCase):
    def test_missing_return_and_daughter(self):
        cohort = {i: cell(i, 0) for i in (1, 2, 3)}
        frame = run([cell(1, 1), cell(2, 1, 2), cell(4, 0, clone=1)])
        data = {a["id"]: a for a in follow(frame, cohort, 36)}
        self.assertEqual(set(data), set(cohort))
        self.assertEqual(data[1]["net_um"], 5)
        self.assertEqual(data[2]["status"], "reentered")
        self.assertIsNone(data[2]["net_um"])
        self.assertEqual(data[3]["status"], "absent")
        self.assertIsNone(data[3]["Cd69"])
        other = {**data, 1: data[3]}
        result = summarize(data, other, cohort, "T", "all", 301, 36)
        self.assertEqual(result["pairedContinuous"], 0)
        self.assertIsNone(result["pulseMedianUm"])
        self.assertIsNone(result["restCd69"])

    def test_duplicate_and_reassigned_identity(self):
        with self.assertRaises(ValueError):
            snapshot(run([cell(1, 0), cell(1, 1)]), 36)
        with self.assertRaises(ValueError):
            list(follow(run([cell(1, 1, clone=3)]), {1: cell(1, 0)}, 36))
