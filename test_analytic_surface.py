import itertools
import math
import unittest

import numpy as np
from scipy.spatial import Delaunay

from analytic_surface import (free_edge_length, mouth_measures, region_lining, tetra_vertex_ball_cover_and_lining,
                              triangle_free_area, triangle_planes)
from analytic_polytope import tetra_vertex_ball_cover, tetra_volume


def cloud(seed=8, n=45):
    rng = np.random.default_rng(seed)
    pts = rng.uniform(0, 6, size=(n, 3))
    radii = rng.uniform(0.9, 1.8, size=n)
    cells = Delaunay(pts).simplices
    big = [i for i, c in enumerate(cells) if tetra_volume(pts[c]) > 0.4]
    return cells, pts, radii, big


class SurfaceTests(unittest.TestCase):
    def test_cover_agrees_with_polytope_module(self):
        cells, pts, radii, big = cloud()
        for i in big[:3]:
            V, r = pts[cells[i]], radii[cells[i]]
            cover, lining = tetra_vertex_ball_cover_and_lining(V, r)
            self.assertAlmostEqual(cover, tetra_vertex_ball_cover(V, r), places=9)
            self.assertGreaterEqual(lining, -1e-9)

    def test_triangle_free_area_against_monte_carlo(self):
        rng = np.random.default_rng(1)
        tested = 0
        while tested < 8:
            V = rng.normal(size=(3, 3))
            r = rng.uniform(0.3, 1.2, 3)
            tri = 0.5 * float(np.linalg.norm(np.cross(V[1] - V[0], V[2] - V[0])))
            if tri < 0.15:
                continue
            n = 300000
            p = rng.dirichlet(np.ones(3), n) @ V
            cov = np.zeros(n, bool)
            for vi, ri in zip(V, r):
                cov |= ((p - vi) ** 2).sum(1) <= ri ** 2
            f = (~cov).mean()
            se = tri * math.sqrt(max(f * (1 - f), 1e-12) / n)
            self.assertLess(abs(triangle_free_area(V, r) - tri * f), 4.5 * se + 1e-9)
            tested += 1

    def test_triangle_without_overlap_is_area_minus_sectors(self):
        V = np.array([[0.0, 0, 0], [4, 0, 0], [0, 3, 0]])
        r = np.array([0.5, 0.6, 0.7])
        angles = [math.atan2(3, 4), math.pi / 2, math.atan2(4, 3)]
        angles = [math.acos(float((V[(i + 1) % 3] - V[i]) @ (V[(i + 2) % 3] - V[i])) / (np.linalg.norm(V[(i + 1) % 3] - V[i]) * np.linalg.norm(V[(i + 2) % 3] - V[i]))) for i in range(3)]
        want = 6.0 - sum(0.5 * a * ri ** 2 for a, ri in zip(angles, r))
        self.assertAlmostEqual(triangle_free_area(V, r), want, places=10)

    def test_free_edge_length_against_dense_sampling(self):
        rng = np.random.default_rng(5)
        for _ in range(4):
            p = rng.normal(size=3)
            q = p + rng.normal(size=3) * 1.5
            balls = [(rng.normal(size=3) * 0.7 + p, rng.uniform(0.2, 1.0)) for _ in range(3)]
            s = np.linspace(0, 1, 200001)[:, None]
            pts = p + s * (q - p)
            cov = np.zeros(len(pts), bool)
            for c, rr in balls:
                cov |= ((pts - c) ** 2).sum(1) <= rr ** 2
            self.assertAlmostEqual(free_edge_length(p, q, balls), (~cov).mean() * np.linalg.norm(q - p), delta=2e-5)

    def test_lining_matches_vertex_only_monte_carlo(self):
        cells, pts, radii, big = cloud()
        res = region_lining(cells, pts, radii, big[:6], samples=40000, seed=3)
        self.assertLess(abs(res["z_cast_vs_vertex_mc"]), 4.5)
        self.assertGreaterEqual(res["intrusion_A2"], 0.0)

    def test_mouth_measures_on_boundary_faces(self):
        cells, pts, radii, big = cloud()
        region = big[:5]
        faces = {}
        for i in region:
            for f in itertools.combinations(sorted(cells[i]), 3):
                faces[f] = faces.get(f, 0) + 1
        boundary = [f for f, k in faces.items() if k == 1]
        res = mouth_measures(boundary, pts, radii)
        self.assertEqual(res["triangles"], len(boundary))
        self.assertLessEqual(res["mouth_area_A2"], res["triangle_area_A2"] + 1e-9)
        self.assertGreaterEqual(res["rim_free_length_A"], 0.0)
        for f in boundary[:2]:
            self.assertGreater(triangle_planes(pts[list(f)])[1], 0.0)

    def test_open_patch_has_rim_edges(self):
        cells, pts, radii, big = cloud()
        a, b, c, d = sorted(int(x) for x in cells[big[0]])
        res = mouth_measures([(a, b, c), (a, b, d)], pts, radii)
        self.assertEqual(res["rim_edges"], 4)
        rim = [(a, c), (b, c), (a, d), (b, d)]
        self.assertLessEqual(res["rim_free_length_A"], sum(float(np.linalg.norm(pts[i] - pts[j])) for i, j in rim) + 1e-9)
        self.assertGreaterEqual(res["rim_free_length_A"], 0.0)

    def test_bad_input_is_rejected(self):
        with self.assertRaises(ValueError):
            triangle_free_area(np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0]], float), np.ones(3))
        with self.assertRaises(ValueError):
            triangle_free_area(np.zeros((3, 3)), np.array([1.0, -1.0, 1.0]))
        with self.assertRaises(ValueError):
            free_edge_length([0, 0, 0], [0, 0, 0], [])
        with self.assertRaises(ValueError):
            mouth_measures([(0, 0, 1)], np.zeros((2, 3)), np.ones(2))
        with self.assertRaises(ValueError):
            region_lining(np.array([[0, 1, 2, 99]]), np.zeros((4, 3)), np.ones(4), [0], samples=10)


if __name__ == "__main__":
    unittest.main()
