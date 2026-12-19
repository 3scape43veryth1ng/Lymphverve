"""Unit checks for the outcome layer. Run from the repository root with python v16/test_structure.py."""

import unittest

import numpy as np
from analyze import describe, n, regions


class TestRegionalScoring(unittest.TestCase):
    def test_one_to_one(self):
        a = np.array([1, 1, 1, 0, 2, 2, 2])
        b = np.array([1, 1, 1, 1, 1, 1, 1])
        self.assertEqual(describe(a, a)["matched_foci"], 2)
        self.assertEqual(describe(a, b)["matched_foci"], 1)
        self.assertEqual(describe(a, b)["matched_fraction"], 0.5)
        self.assertEqual(describe(a, a)["dice"], 1)
        self.assertEqual(describe(a, np.zeros_like(a))["dice"], 0)

    def test_coincident_counts_are_not_persistence(self):
        a = np.array([1, 1, 0, 0, 2, 2, 0, 0])
        b = np.array([0, 0, 1, 1, 0, 0, 2, 2])
        self.assertEqual(describe(a, b)["foci"], 2)
        self.assertEqual(describe(a, b)["matched_foci"], 0)

    def test_empty_organ_has_no_regions(self):
        masks = list(regions(np.zeros((4, n))))
        self.assertEqual(len(masks), 9)
        self.assertTrue(all(not field.any() for _, field in masks))


if __name__ == "__main__":
    unittest.main()
