import math
import unittest

import numpy as np

from pycasta2.analytic_mouth_ms import (free_edge_length, mouth_ms, triangle_free_area_and_arcs, triangle_planes)


def numeric_arcs(V, r, n=400000):
    tri_area = triangle_planes(V)[1]
    total = 0.0
    for i in range(3):
        th = (np.arange(n) + 0.5) * 2 * math.pi / n
        a, b = V[1] - V[0], V[2] - V[0]
        normal = np.cross(a, b)
        u = (V[1] - V[0]) / np.linalg.norm(V[1] - V[0])
        w = np.cross(normal, u)
        w /= np.linalg.norm(w)
        pts = V[i] + r[i] * (np.cos(th)[:, None] * u + np.sin(th)[:, None] * w)
        mat = np.stack([a, b], axis=1)
        sol = np.linalg.lstsq(mat, (pts - V[0]).T, rcond=None)[0]
        inside = (sol[0] >= 0) & (sol[1] >= 0) & (sol[0] + sol[1] <= 1)
        for j in range(3):
            if j != i:
                inside &= ((pts - V[j]) ** 2).sum(1) > r[j] ** 2
        total += 2 * math.pi * r[i] * inside.mean()
    return total


class MouthMsTests(unittest.TestCase):
    def test_non_overlapping_disks_closed_forms(self):
        V = np.array([[0.0, 0, 0], [4, 0, 0], [0, 3, 0]])
        r = np.array([0.5, 0.6, 0.7])
        ang = [math.acos(float((V[(i + 1) % 3] - V[i]) @ (V[(i + 2) % 3] - V[i])) / (np.linalg.norm(V[(i + 1) % 3] - V[i]) * np.linalg.norm(V[(i + 2) % 3] - V[i]))) for i in range(3)]
        area, arcs = triangle_free_area_and_arcs(V, r)
        self.assertAlmostEqual(area, 6.0 - sum(0.5 * a * ri ** 2 for a, ri in zip(ang, r)), places=10)
        self.assertAlmostEqual(arcs, sum(a * ri for a, ri in zip(ang, r)), places=10)

    def test_overlapping_disks_against_numerical_sampling(self):
        rng = np.random.default_rng(4)
        tested = 0
        while tested < 5:
            V = rng.normal(size=(3, 3)) * 1.5
            r = rng.uniform(0.6, 2.2, size=3)
            tri = triangle_planes(V)[1]
            if tri < 0.8:
                continue
            area, arcs = triangle_free_area_and_arcs(V, r)
            self.assertAlmostEqual(arcs, numeric_arcs(V, r), delta=2e-3 * max(1.0, arcs))
            n = 300000
            p = rng.dirichlet(np.ones(3), n) @ V
            cov = np.zeros(n, bool)
            for vi, ri in zip(V, r):
                cov |= ((p - vi) ** 2).sum(1) <= ri ** 2
            f = (~cov).mean()
            self.assertLess(abs(area - tri * f), 4.5 * tri * math.sqrt(max(f * (1 - f), 1e-12) / n) + 1e-9)
            tested += 1

    def test_mouth_assembles_triangles_and_rim_edges(self):
        rng = np.random.default_rng(9)
        xyz = rng.normal(size=(4, 3)) * 2.0
        rad = np.array([0.8, 1.0, 0.9, 1.1])
        res = mouth_ms([(0, 1, 2), (0, 1, 3)], xyz, rad)
        a1 = triangle_free_area_and_arcs(xyz[[0, 1, 2]], rad[[0, 1, 2]])
        a2 = triangle_free_area_and_arcs(xyz[[0, 1, 3]], rad[[0, 1, 3]])
        self.assertAlmostEqual(res["mouth_area_ms_A2"], a1[0] + a2[0], places=10)
        self.assertAlmostEqual(res["arc_length_A"], a1[1] + a2[1], places=10)
        self.assertEqual(res["rim_edges"], 4)
        rim = free_edge_length(xyz[0], xyz[2], [(xyz[i], rad[i]) for i in (0, 1, 2)]) + free_edge_length(xyz[1], xyz[2], [(xyz[i], rad[i]) for i in (0, 1, 2)]) \
            + free_edge_length(xyz[0], xyz[3], [(xyz[i], rad[i]) for i in (0, 1, 3)]) + free_edge_length(xyz[1], xyz[3], [(xyz[i], rad[i]) for i in (0, 1, 3)])
        self.assertAlmostEqual(res["rim_free_length_A"], rim, places=10)
        self.assertAlmostEqual(res["circumference_ms_A"], res["arc_length_A"] + rim, places=10)

    def test_single_triangle_circumference_is_edges_plus_arcs(self):
        V = np.array([[0.0, 0, 0], [4, 0, 0], [0, 3, 0]])
        r = np.array([0.5, 0.6, 0.7])
        res = mouth_ms([(0, 1, 2)], V, r)
        edges = (4 - 0.5 - 0.6) + (5 - 0.6 - 0.7) + (3 - 0.5 - 0.7)
        arcs = triangle_free_area_and_arcs(V, r)[1]
        self.assertAlmostEqual(res["circumference_ms_A"], edges + arcs, places=10)

    def test_bad_input_is_rejected(self):
        V = np.zeros((3, 3))
        with self.assertRaises(ValueError):
            triangle_free_area_and_arcs(np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0]], float), np.ones(3))
        with self.assertRaises(ValueError):
            triangle_free_area_and_arcs(V, np.array([1.0, 0.0, 1.0]))
        with self.assertRaises(ValueError):
            mouth_ms([(0, 0, 1)], np.zeros((2, 3)), np.ones(2))
        with self.assertRaises(ValueError):
            mouth_ms([(0, 1, 5)], np.zeros((3, 3)), np.ones(3))


if __name__ == "__main__":
    unittest.main()
