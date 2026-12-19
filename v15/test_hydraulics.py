"""Small independent checks of the section flow operator, without study downloads."""

import unittest

import numpy as np
from hydraulics import positive_mean, solve


class FlowTests(unittest.TestCase):
    def setUp(self):
        self.xy = [[-500, -500], [500, -500], [500, 500], [-500, 500], [0, 0]]
        self.edges = [[0, 1], [1, 2], [2, 3], [3, 0], [0, 4], [1, 4], [2, 4], [3, 4]]

    def run_graph(self, edges, amplitude=0.3):
        return solve(
            {"xy": self.xy, "edges": edges},
            np.linspace(0, 1, 5),
            np.ones(5) * 0.2,
            np.ones(5) * 0.6,
            amplitude=amplitude,
        )

    def test_edge_orientation(self):
        a = self.run_graph(self.edges)
        b = self.run_graph([[j, i] for i, j in self.edges])
        for k in ["pressure", "amplitude", "loss"]:
            np.testing.assert_allclose(a[k], b[k], atol=1e-9)
        np.testing.assert_allclose(a["forward"], b["back"], atol=1e-9)
        np.testing.assert_allclose(a["back"], b["forward"], atol=1e-9)

    def test_zero_pulse(self):
        steady = self.run_graph(self.edges, amplitude=0)
        self.assertEqual(sum(steady["amplitude"]), 0)
        self.assertAlmostEqual(steady["audit"]["imbalance"], 0)
        self.assertEqual(steady["audit"]["rimLinks"], 4)
        np.testing.assert_allclose(
            self.run_graph(self.edges)["pressure"], steady["pressure"]
        )

    def test_harmonic_quadrature(self):
        q = np.array([-1.5, -0.1, 0, 0.1, 1.5, 0.2])
        a = np.array([1.0, 1.0, 1.0, 1.0, 1.0, 0])
        t = 2 * np.pi * np.arange(40000) / 40000
        explicit = np.maximum(0, q[:, None] + a[:, None] * np.cos(t)).mean(1)
        np.testing.assert_allclose(positive_mean(q, a), explicit, atol=1e-8)


if __name__ == "__main__":
    unittest.main()
