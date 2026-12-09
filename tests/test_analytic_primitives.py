import itertools
import math
import unittest

import numpy as np

from pycasta2.analytic_measures import ball_intersection


def lens(R, r, d):
    if d >= R + r:
        return 0.0
    if d <= abs(R - r):
        return 4.0 / 3.0 * math.pi * min(R, r) ** 3
    return math.pi * (R + r - d) ** 2 * (d * d + 2 * d * r - 3 * r * r + 2 * d * R + 6 * r * R - 3 * R * R) / (12 * d)


def mc_intersection(c, r, rng, n=300000):
    lo, hi = (c - r[:, None]).max(axis=0), (c + r[:, None]).min(axis=0)
    box = float(np.prod(hi - lo))
    p = rng.uniform(lo, hi, size=(n, 3))
    inside = np.ones(n, bool)
    for ci, ri in zip(c, r):
        inside &= ((p - ci) ** 2).sum(1) <= ri ** 2
    f = inside.mean()
    vol, svol = box * f, box * math.sqrt(f * (1 - f) / n)
    area = s2 = 0.0
    for i in range(len(r)):
        q = rng.normal(size=(n // 3, 3))
        q = c[i] + r[i] * q / np.linalg.norm(q, axis=1)[:, None]
        ok = np.ones(len(q), bool)
        for j in range(len(r)):
            if j != i:
                ok &= ((q - c[j]) ** 2).sum(1) <= r[j] ** 2
        fr = ok.mean()
        area += 4 * math.pi * r[i] ** 2 * fr
        s2 += (4 * math.pi * r[i] ** 2) ** 2 * fr * (1 - fr) / len(q)
    return vol, svol, area, math.sqrt(s2)


def mc_union(c, r, rng, n=400000):
    lo, hi = (c - r[:, None]).min(axis=0), (c + r[:, None]).max(axis=0)
    box = float(np.prod(hi - lo))
    p = rng.uniform(lo, hi, size=(n, 3))
    inside = np.zeros(n, bool)
    for ci, ri in zip(c, r):
        inside |= ((p - ci) ** 2).sum(1) <= ri ** 2
    f = inside.mean()
    area = s2 = 0.0
    for i in range(len(r)):
        q = rng.normal(size=(n // 4, 3))
        q = c[i] + r[i] * q / np.linalg.norm(q, axis=1)[:, None]
        free = np.ones(len(q), bool)
        for j in range(len(r)):
            if j != i:
                free &= ((q - c[j]) ** 2).sum(1) > r[j] ** 2
        fr = free.mean()
        area += 4 * math.pi * r[i] ** 2 * fr
        s2 += (4 * math.pi * r[i] ** 2) ** 2 * fr * (1 - fr) / len(q)
    return box * f, box * math.sqrt(f * (1 - f) / n), area, math.sqrt(s2)


def union_by_inclusion_exclusion(c, r):
    vol = area = 0.0
    for m in range(1, len(r) + 1):
        for subset in itertools.combinations(range(len(r)), m):
            v, a = ball_intersection(c[list(subset)], r[list(subset)])
            vol += (-1) ** (m + 1) * v
            area += (-1) ** (m + 1) * a
    return vol, area


class BallIntersectionTests(unittest.TestCase):
    def test_lens_closed_form(self):
        for R, r, d in [(1.5, 1.2, 1.0), (2, 1, 2.5), (1, 1, 0.3), (3, 1, 2.2), (1, 1, 1.99)]:
            v, _ = ball_intersection([[0, 0, 0], [d, 0, 0]], [R, r])
            self.assertAlmostEqual(v, lens(R, r, d), delta=1e-10 * max(1.0, lens(R, r, d)))

    def test_trivial_cases(self):
        v, a = ball_intersection([[1, 2, 3]], [1.5])
        self.assertAlmostEqual(v, 4 / 3 * math.pi * 1.5 ** 3, places=12)
        self.assertAlmostEqual(a, 4 * math.pi * 1.5 ** 2, places=12)
        self.assertEqual(ball_intersection([[0, 0, 0], [5, 0, 0]], [1, 1]), (0.0, 0.0))
        v, a = ball_intersection([[0, 0, 0], [0.2, 0, 0], [0, 0.3, 0]], [3, 1, 0.5])
        self.assertAlmostEqual(v, 4 / 3 * math.pi * 0.5 ** 3, places=12)
        self.assertAlmostEqual(a, 4 * math.pi * 0.5 ** 2, places=12)

    def test_translation_and_permutation_invariance(self):
        rng = np.random.default_rng(1)
        c, r = rng.normal(size=(4, 3)), rng.uniform(1, 2, 4)
        base = ball_intersection(c, r)
        moved = ball_intersection(c + np.array([30.0, -12.0, 7.0]), r)
        order = [2, 0, 3, 1]
        perm = ball_intersection(c[order], r[order])
        for other in (moved, perm):
            self.assertAlmostEqual(base[0], other[0], places=9)
            self.assertAlmostEqual(base[1], other[1], places=9)

    def test_against_monte_carlo(self):
        rng = np.random.default_rng(2026)
        tested = 0
        for _ in range(200):
            k = int(rng.integers(3, 7))
            c = rng.normal(scale=rng.choice([0.3, 0.6, 1.0]), size=(k, 3))
            r = rng.uniform(0.8, 3.0, size=k)
            v, a = ball_intersection(c, r)
            if v <= 0:
                continue
            mv, sv, ma, sa = mc_intersection(c, r, rng)
            self.assertLess(abs(v - mv), 4.5 * sv + 1e-9, (k, v, mv, sv))
            self.assertLess(abs(a - ma), 4.5 * sa + 1e-9, (k, a, ma, sa))
            tested += 1
            if tested == 12:
                break
        self.assertEqual(tested, 12)

    def test_union_by_inclusion_exclusion_against_monte_carlo(self):
        rng = np.random.default_rng(99)
        for k in (4, 6):
            c = rng.normal(size=(k, 3))
            r = rng.uniform(0.8, 1.8, size=k)
            v, a = union_by_inclusion_exclusion(c, r)
            mv, sv, ma, sa = mc_union(c, r, rng)
            self.assertLess(abs(v - mv), 4.5 * sv, (k, v, mv, sv))
            self.assertLess(abs(a - ma), 4.5 * sa, (k, a, ma, sa))

    def test_invalid_input_is_rejected(self):
        for c, r in [([[0, 0, 0], [0, 0, 0]], [1, 1]), ([[0, 0, 0]], [0.0]),
                     ([[0, 0, float('nan')]], [1.0]), ([[0, 0, 0]], [-1.0]), ([], [])]:
            with self.assertRaises(ValueError):
                ball_intersection(c, r)


if __name__ == "__main__":
    unittest.main()
