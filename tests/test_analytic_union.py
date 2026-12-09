import itertools
import math
import unittest

import numpy as np

from pycasta2.analytic_measures import ball_intersection
from pycasta2.analytic_union import check_export, lens, monte_carlo_union, simplex_term, union_from_simplices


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


def union_by_inclusion_exclusion(c, r):
    vol = area = 0.0
    for m in range(1, len(r) + 1):
        for s in itertools.combinations(range(len(r)), m):
            v, a = ball_intersection(c[list(s)], r[list(s)])
            vol += (-1) ** (m + 1) * v
            area += (-1) ** (m + 1) * a
    return vol, area


class UnionTests(unittest.TestCase):
    def test_lens_fast_path_matches_general_routine(self):
        for ri, rj, d in [(1.5, 1.2, 1.0), (2, 1, 2.5), (1, 1, 0.3), (3, 1, 2.2), (1, 1, 5.0), (1.4, 1.4, 1.0)]:
            c = np.array([[0.0, 0.0, 0.0], [d, 0.0, 0.0]])
            v, a = lens(ri, rj, d)
            gv, ga = ball_intersection(c, [ri, rj])
            self.assertAlmostEqual(v, gv, delta=1e-10 * max(1.0, gv))
            self.assertAlmostEqual(a, ga, delta=1e-10 * max(1.0, ga))
        self.assertEqual(simplex_term(np.zeros((1, 3)), [2.0])[0], 4.0 / 3.0 * math.pi * 8.0)

    def test_alpha_complex_sum_equals_full_inclusion_exclusion(self):
        rng = np.random.default_rng(31)
        for _ in range(4):
            n = int(rng.integers(5, 7))
            c = rng.normal(size=(n, 3))
            r = rng.uniform(0.7, 2.0, size=n)
            K = exact_alpha_complex(c, r)
            for d in range(1, 4):
                for s in K[d]:
                    for face in itertools.combinations(s, d):
                        self.assertIn(face, K[d - 1])
            v, a = union_from_simplices(K, c, r)
            fv, fa = union_by_inclusion_exclusion(c, r)
            self.assertAlmostEqual(v, fv, places=8)
            self.assertAlmostEqual(a, fa, places=8)

    def test_monte_carlo_estimator_matches_analytic_union(self):
        rng = np.random.default_rng(3)
        c = rng.normal(size=(7, 3))
        r = rng.uniform(0.8, 1.8, size=7)
        fv, fa = union_by_inclusion_exclusion(c, r)
        mc = monte_carlo_union(c, r, per_atom=4000, seed=1)
        self.assertLess(abs(fv - mc["volume"]), 4.5 * mc["volume_se"])
        self.assertLess(abs(fa - mc["area"]), 4.5 * mc["area_se"])

    def test_invalid_simplex_and_export_are_rejected(self):
        c = np.zeros((2, 3))
        with self.assertRaises(ValueError):
            union_from_simplices([{(5,)}, set(), set(), set()], c, [1.0, 1.0])
        with self.assertRaises(ValueError):
            union_from_simplices([{(0, 1)}, set(), set(), set()], c, [1.0, 1.0])
        good = {"ok": True, "alpha_all_dimensions_exported": True, "index_space": "input_atoms", "alpha_squared": 0.0}
        man = {"alpha_squared": 0.0, "coordinates": [[0, 0, 0]], "atomic_radii": [1.0]}
        check_export(good, man)
        for bad_g, bad_m in [({**good, "alpha_squared": 1.0}, man), (good, {**man, "alpha_squared": 1.0}),
                             (good, {**man, "alpha_squared": None}), ({**good, "ok": False}, man),
                             ({**good, "index_space": "x"}, man)]:
            with self.assertRaises(ValueError):
                check_export(bad_g, bad_m)


if __name__ == "__main__":
    unittest.main()
