import math
import unittest

import numpy as np

from pycasta2.analytic_measures import _frame, ball_intersection
from pycasta2.analytic_polytope import (ball_polytope_intersection, tetra_ball_intersection, tetra_free_volume_vertex_balls,
                               tetra_planes, tetra_volume)


def solid_angle(a, b, c):
    na, nb, nc = (float(np.linalg.norm(x)) for x in (a, b, c))
    num = abs(float(a @ np.cross(b, c)))
    den = na * nb * nc + float(a @ b) * nc + float(a @ c) * nb + float(b @ c) * na
    return 2.0 * math.atan2(num, den)


def mc_body(V, c, r, planes, rng, n=200000):
    lo = np.maximum((c - r[:, None]).max(0), V.min(0))
    hi = np.minimum((c + r[:, None]).min(0), V.max(0))
    if (hi <= lo).any():
        return None
    box = float(np.prod(hi - lo))
    p = rng.uniform(lo, hi, size=(n, 3))
    ins = np.ones(n, bool)
    for ci, ri in zip(c, r):
        ins &= ((p - ci) ** 2).sum(1) <= ri ** 2
    for w, b in planes:
        ins &= (p @ w) <= b
    f = ins.mean()
    vol = (box * f, box * math.sqrt(f * (1 - f) / n))
    area = s2 = 0.0
    for i in range(len(r)):
        q = rng.normal(size=(n // 4, 3))
        q = c[i] + r[i] * q / np.linalg.norm(q, axis=1)[:, None]
        m = np.ones(len(q), bool)
        for j in range(len(r)):
            if j != i:
                m &= ((q - c[j]) ** 2).sum(1) <= r[j] ** 2
        for w, b in planes:
            m &= (q @ w) <= b
        fr = m.mean()
        area += 4 * math.pi * r[i] ** 2 * fr
        s2 += (4 * math.pi * r[i] ** 2) ** 2 * fr * (1 - fr) / len(q)
    faces = []
    for k, (w, b) in enumerate(planes):
        u, v = _frame(w)
        x0 = b * w
        R = r.max() + np.linalg.norm(c - x0, axis=1).max()
        st = rng.uniform(-R, R, size=(n // 2, 2))
        pts = x0 + st[:, :1] * u + st[:, 1:] * v
        m = np.ones(len(pts), bool)
        for ci, ri in zip(c, r):
            m &= ((pts - ci) ** 2).sum(1) <= ri ** 2
        for j, (w2, b2) in enumerate(planes):
            if j != k:
                m &= (pts @ w2) <= b2 + 1e-12
        fr = m.mean()
        faces.append(((2 * R) ** 2 * fr, (2 * R) ** 2 * math.sqrt(max(fr * (1 - fr), 1e-12) / len(pts))))
    return vol, (area, math.sqrt(s2)), faces


class PolytopeTests(unittest.TestCase):
    def test_no_planes_matches_ball_intersection(self):
        rng = np.random.default_rng(11)
        c, r = rng.normal(size=(3, 3)), rng.uniform(1.2, 2.0, 3)
        self.assertAlmostEqual(ball_polytope_intersection(c, r, [])["volume"], ball_intersection(c, r)[0], places=10)

    def test_vertex_ball_equals_solid_angle_fraction(self):
        rng = np.random.default_rng(3)
        for _ in range(5):
            V = rng.normal(size=(4, 3))
            r0 = 0.03
            got = tetra_ball_intersection(V, [V[0]], [r0])["volume"]
            om = solid_angle(V[1] - V[0], V[2] - V[0], V[3] - V[0])
            want = om / (4 * math.pi) * 4.0 / 3.0 * math.pi * r0 ** 3
            self.assertAlmostEqual(got, want, delta=1e-8 * want + 1e-13)

    def test_huge_ball_gives_tetrahedron_volume(self):
        rng = np.random.default_rng(4)
        V = rng.normal(size=(4, 3))
        got = tetra_ball_intersection(V, [V.mean(0)], [1e3])
        self.assertAlmostEqual(got["volume"], tetra_volume(V), places=10)
        self.assertAlmostEqual(got["sphere_area"], 0.0, places=8)

    def test_against_monte_carlo(self):
        rng = np.random.default_rng(2027)
        tested = 0
        while tested < 10:
            V = rng.normal(size=(4, 3))
            if tetra_volume(V) < 0.15:
                continue
            k = int(rng.integers(1, 5))
            c = V.mean(0) + rng.normal(scale=0.8, size=(k, 3))
            r = rng.uniform(0.5, 1.8, size=k)
            planes = tetra_planes(V)
            res = ball_polytope_intersection(c, r, planes)
            mc = mc_body(V, c, r, planes, rng)
            if mc is None or res["volume"] <= 1e-6:
                continue
            (mv, sv), (ma, sa), faces = mc
            self.assertLess(abs(res["volume"] - mv), 4.5 * sv + 1e-9)
            self.assertLess(abs(res["sphere_area"] - ma), 4.5 * sa + 1e-9)
            for got, (m, s) in zip(res["plane_areas"], faces):
                self.assertLess(abs(got - m), 4.5 * s + 1e-9)
            tested += 1

    def test_vertex_ball_cover_against_monte_carlo(self):
        rng = np.random.default_rng(77)
        tested = 0
        while tested < 6:
            V = rng.normal(size=(4, 3))
            if tetra_volume(V) < 0.2:
                continue
            r = rng.uniform(0.4, 1.6, size=4)
            free = tetra_free_volume_vertex_balls(V, r)
            n = 300000
            p = rng.dirichlet(np.ones(4), n) @ V
            cov = np.zeros(n, bool)
            for vi, ri in zip(V, r):
                cov |= ((p - vi) ** 2).sum(1) <= ri ** 2
            fr = (~cov).mean()
            vt = tetra_volume(V)
            self.assertLess(abs(free - vt * fr), 4.5 * vt * math.sqrt(max(fr * (1 - fr), 1e-12) / n) + 1e-9)
            tested += 1

    def test_invalid_input_is_rejected(self):
        with self.assertRaises(ValueError):
            ball_polytope_intersection([[0, 0, 0]], [1.0], [([0, 0, 0], 1.0)])
        with self.assertRaises(ValueError):
            ball_polytope_intersection([], [], [])
        with self.assertRaises(ValueError):
            tetra_planes(np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0]], float))
        with self.assertRaises(ValueError):
            tetra_free_volume_vertex_balls(np.zeros((3, 3)), np.ones(3))


if __name__ == "__main__":
    unittest.main()
