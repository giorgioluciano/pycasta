import unittest

import numpy as np
from scipy.spatial import Delaunay

from pycasta2.analytic_pockets import region_measures
from pycasta2.analytic_polytope import tetra_volume


def cloud(seed=8, n=45):
    rng = np.random.default_rng(seed)
    pts = rng.uniform(0, 6, size=(n, 3))
    radii = rng.uniform(0.9, 1.8, size=n)
    cells = Delaunay(pts).simplices
    big = [i for i, c in enumerate(cells) if tetra_volume(pts[c]) > 0.4]
    return cells, pts, radii, big


class PocketTests(unittest.TestCase):
    def test_cast_style_matches_vertex_only_monte_carlo(self):
        cells, pts, radii, big = cloud()
        res = region_measures(cells, pts, radii, big[:6], samples=40000, seed=1)
        self.assertLess(abs(res["z_cast_vs_vertex_mc"]), 4.5)
        self.assertAlmostEqual(res["support_volume_A3"], sum(tetra_volume(pts[cells[i]]) for i in big[:6]), places=9)

    def test_outside_atoms_only_reduce_free_volume(self):
        cells, pts, radii, big = cloud()
        res = region_measures(cells, pts, radii, big[:6], samples=40000, seed=2)
        self.assertGreaterEqual(res["intrusion_A3"], 0.0)
        self.assertLessEqual(res["free_all_atoms_mc_A3"], res["free_vertex_mc_A3"] + 1e-9)
        self.assertAlmostEqual(res["free_vertex_mc_A3"] - res["free_all_atoms_mc_A3"], res["intrusion_A3"], places=9)

    def test_bad_input_is_rejected(self):
        cells, pts, radii, big = cloud()
        flat = np.array([[0, 1, 2, 3]])
        line = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0]], float)
        with self.assertRaises(ValueError):
            region_measures(flat, line, np.ones(4), [0], samples=10)
        with self.assertRaises(ValueError):
            region_measures(np.array([[0, 1, 2, 99]]), pts, radii, [0], samples=10)
        with self.assertRaises(ValueError):
            region_measures(cells, pts, radii, big[:1], samples=1)


if __name__ == "__main__":
    unittest.main()
