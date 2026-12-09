import math
import unittest

import numpy as np

from pycasta2.analytic_lining_check import region_lining_mc, tetra_lining_mc, tetra_planes


def solid_angle(a, b, c):
    na, nb, nc = (float(np.linalg.norm(x)) for x in (a, b, c))
    num = abs(float(a @ np.cross(b, c)))
    den = na * nb * nc + float(a @ b) * nc + float(a @ c) * nb + float(b @ c) * na
    return 2.0 * math.atan2(num, den)


class LiningCheckTests(unittest.TestCase):
    def test_ball_inside_tetrahedron_has_full_sphere_area(self):
        from scipy.spatial import cKDTree
        V = np.array([[0.0, 0, 0], [4, 0, 0], [0, 4, 0], [0, 0, 4]])
        xyz = np.vstack([V, V.mean(0)])
        radii = np.array([1e-3, 1e-3, 1e-3, 1e-3, 0.3])
        area, var = tetra_lining_mc(V, xyz, radii, cKDTree(xyz), np.random.default_rng(1), 2000)
        self.assertAlmostEqual(area, 4 * math.pi * 0.09 + 4 * 4 * math.pi * 1e-6 * 0.125, delta=2e-5)

    def test_small_ball_at_a_vertex_gives_solid_angle_times_r_squared(self):
        from scipy.spatial import cKDTree
        rng = np.random.default_rng(3)
        V = rng.normal(size=(4, 3)) * 2.0
        r0 = 0.2
        xyz = V.copy()
        radii = np.array([r0, 1e-4, 1e-4, 1e-4])
        area, var = tetra_lining_mc(V, xyz, radii, cKDTree(xyz), rng, 200000)
        want = solid_angle(V[1] - V[0], V[2] - V[0], V[3] - V[0]) * r0 ** 2
        self.assertLess(abs(area - want), 4.5 * math.sqrt(var) + 1e-6)

    def test_covered_sphere_is_removed(self):
        from scipy.spatial import cKDTree
        V = np.array([[0.0, 0, 0], [4, 0, 0], [0, 4, 0], [0, 0, 4]])
        xyz = np.vstack([V, V.mean(0), V.mean(0)])
        radii = np.array([1e-3, 1e-3, 1e-3, 1e-3, 0.3, 1.0])
        area, var = tetra_lining_mc(V, xyz, radii, cKDTree(xyz), np.random.default_rng(2), 2000)
        d = (4.0 - 3.0) / math.sqrt(3.0)
        want = 4 * math.pi - 2 * math.pi * (1.0 - d)
        self.assertLess(abs(area - want), 4.5 * math.sqrt(var) + 1e-6)

    def test_region_function_and_bad_input(self):
        V = np.array([[0.0, 0, 0], [4, 0, 0], [0, 4, 0], [0, 0, 4]])
        xyz, radii = np.vstack([V, V.mean(0)]), np.array([1e-3] * 4 + [0.3])
        out = region_lining_mc(np.array([[0, 1, 2, 3]]), xyz, radii, [0], samples=2000, seed=1)
        self.assertGreater(out["lining_all_spheres_mc_A2"], 1.0)
        with self.assertRaises(ValueError):
            region_lining_mc(np.array([[0, 1, 2, 9]]), xyz, radii, [0], samples=10)
        with self.assertRaises(ValueError):
            region_lining_mc(np.array([[0, 1, 2, 3]]), xyz, radii, [0], samples=1)
        with self.assertRaises(ValueError):
            tetra_planes(np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0]], float))


if __name__ == "__main__":
    unittest.main()
