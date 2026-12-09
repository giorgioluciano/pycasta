import itertools
import math
import unittest

import numpy as np
from scipy.spatial import Delaunay

from pycasta2.analytic_geometric import mouth_geometric, region_geometric, tetra_geometric, triangle_geometric
from pycasta2.analytic_polytope import ball_polytope_intersection, tetra_planes, tetra_volume


def exact_alpha_complex(c, r):
    """Alpha complex at alpha = 0 by exact projection onto power-cell faces (small n only)."""
    n = len(r)
    cc = (c ** 2).sum(1) - r ** 2
    K = [set(), set(), set(), set()]
    for m in range(1, min(n, 4) + 1):
        for sig in itertools.combinations(range(n), m):
            i0 = sig[0]
            rows = lambda k: (2 * (c[i0] - c[k]), cc[k] - cc[i0])
            eq = [rows(j) for j in sig[1:]]
            ineq = [rows(k) for k in range(n) if k not in sig]
            p, best = c[i0], math.inf
            for q in range(min(3, len(ineq)) + 1):
                for act in itertools.combinations(range(len(ineq)), q):
                    A = [e[0] for e in eq] + [ineq[a][0] for a in act]
                    b = [-e[1] for e in eq] + [-ineq[a][1] for a in act]
                    if A:
                        M, g = np.array(A), np.array(b)
                        x = p - np.linalg.pinv(M) @ (M @ p - g)
                        if np.abs(M @ x - g).max() > 1e-9:
                            continue
                    else:
                        x = p
                    if all(a @ x + bb >= -1e-9 for a, bb in ineq):
                        best = min(best, float(((x - p) ** 2).sum() - r[i0] ** 2))
            if best <= 1e-9:
                K[m - 1].add(sig)
    return K


def setup(seed=3, n=9):
    rng = np.random.default_rng(seed)
    c = rng.normal(scale=1.3, size=(n, 3))
    r = rng.uniform(0.6, 1.2, size=n)
    cells = Delaunay(c).simplices
    ids = [i for i, cl in enumerate(cells) if tetra_volume(c[cl]) > 0.15]
    return rng, c, r, exact_alpha_complex(c, r), cells, ids


class GeometricTests(unittest.TestCase):
    def test_pruned_sum_equals_full_inclusion_exclusion(self):
        rng, c, r, K, cells, ids = setup()
        for i in ids[:3]:
            V = c[cells[i]]
            planes = tetra_planes(V)
            full = np.zeros(2)
            for d in range(4):
                for s in K[d]:
                    res = ball_polytope_intersection(c[list(s)], r[list(s)], planes)
                    full += (-1) ** d * np.array([res["volume"], res["sphere_area"]])
            out = tetra_geometric(K, c, r, V)
            self.assertAlmostEqual(tetra_volume(V) - out["free_volume"], full[0], places=8)
            self.assertAlmostEqual(out["lining_area"], full[1], places=8)

    def test_region_against_monte_carlo(self):
        rng, c, r, K, cells, ids = setup()
        res = region_geometric(cells, K, c, r, ids, workers=1)
        fv = fvar = lin = lvar = 0.0
        for i in ids:
            V = c[cells[i]]
            vt = tetra_volume(V)
            n = 100000
            p = rng.dirichlet(np.ones(4), n) @ V
            cov = np.zeros(n, bool)
            for ci, ri in zip(c, r):
                cov |= ((p - ci) ** 2).sum(1) <= ri ** 2
            f = 1 - cov.mean()
            fv += vt * f
            fvar += vt ** 2 * f * (1 - f) / n
            planes = tetra_planes(V)
            for k in range(len(r)):
                q = rng.normal(size=(30000, 3))
                q = c[k] + r[k] * q / np.linalg.norm(q, axis=1)[:, None]
                m = np.ones(len(q), bool)
                for w, b in planes:
                    m &= (q @ w) <= b
                for j in range(len(r)):
                    if j != k:
                        m &= ((q - c[j]) ** 2).sum(1) > r[j] ** 2
                fr = m.mean()
                sp = 4 * math.pi * r[k] ** 2
                lin += sp * fr
                lvar += sp ** 2 * fr * (1 - fr) / len(q)
        self.assertLess(abs(res["free_volume_geometric_A3"] - fv), 4.5 * math.sqrt(fvar))
        self.assertLess(abs(res["lining_area_geometric_A2"] - lin), 4.5 * math.sqrt(max(lvar, 1e-12)))

    def test_two_workers_give_the_same_result(self):
        rng, c, r, K, cells, ids = setup()
        one = region_geometric(cells, K, c, r, ids, workers=1)
        two = region_geometric(cells, K, c, r, ids, workers=2)
        for key in one:
            self.assertAlmostEqual(one[key], two[key], places=9)

    def test_triangle_free_area_against_monte_carlo(self):
        rng, c, r, K, cells, ids = setup()
        tested = 0
        while tested < 6:
            V3 = c.mean(0) + rng.normal(scale=1.2, size=(3, 3))
            tg = triangle_geometric(K, c, r, V3)
            n = 200000
            p = rng.dirichlet(np.ones(3), n) @ V3
            cov = np.zeros(n, bool)
            for ci, ri in zip(c, r):
                cov |= ((p - ci) ** 2).sum(1) <= ri ** 2
            f = 1 - cov.mean()
            a = tg["triangle_area"]
            if not 0.03 < f < 0.97 or a < 0.3:
                continue
            self.assertLess(abs(tg["free_area"] - a * f), 4.5 * a * math.sqrt(f * (1 - f) / n))
            tested += 1
        mg = mouth_geometric([tuple(sorted(cells[ids[0]])[:3])], K, c, r, workers=1)
        self.assertEqual(mg["triangles"], 1)

    def test_bad_input_is_rejected(self):
        rng, c, r, K, cells, ids = setup()
        with self.assertRaises(ValueError):
            region_geometric(np.array([[0, 1, 2, 99]]), K, c, r, [0])
        with self.assertRaises(ValueError):
            mouth_geometric([(0, 0, 1)], K, c, r)
        with self.assertRaises(ValueError):
            mouth_geometric([(0, 1, 99)], K, c, r)


if __name__ == "__main__":
    unittest.main()
