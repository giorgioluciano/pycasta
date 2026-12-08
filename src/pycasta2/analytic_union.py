"""Analytic volume and surface area of a union of atomic balls from an exact alpha-complex export.

Uses the inclusion-exclusion sum over the simplices of the alpha complex at alpha = 0:
    measure = sum over simplices s of (-1)^dim(s) * measure(intersection of the balls of s)
with full (not Voronoi-clipped) ball intersections. It is only valid for alpha_squared == 0 and
for an alpha complex exported by the exact backend. A Monte Carlo estimator is provided as an
independent check. This is not the CAST pocket volume and says nothing about mouths.
"""
import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

from pycasta2.analytic_measures import ball_intersection


def lens(ri, rj, d):
    if d <= 0.0:
        raise ValueError("coincident centres are not supported")
    if d >= ri + rj:
        return 0.0, 0.0
    if d <= abs(ri - rj):
        r = min(ri, rj)
        return 4.0 / 3.0 * math.pi * r ** 3, 4.0 * math.pi * r * r
    xi = (d * d + ri * ri - rj * rj) / (2.0 * d)
    hi, hj = ri - xi, rj - (d - xi)
    vol = math.pi * (hi * hi * (3.0 * ri - hi) + hj * hj * (3.0 * rj - hj)) / 3.0
    return vol, 2.0 * math.pi * (ri * hi + rj * hj)


def simplex_term(centers, radii):
    if len(radii) == 1:
        r = float(radii[0])
        return 4.0 / 3.0 * math.pi * r ** 3, 4.0 * math.pi * r * r
    if len(radii) == 2:
        return lens(float(radii[0]), float(radii[1]), float(np.linalg.norm(centers[0] - centers[1])))
    return ball_intersection(centers, radii)


def union_from_simplices(K, xyz, radii, progress=None):
    """K = four sets of sorted index tuples (vertices, edges, triangles, tetrahedra)."""
    xyz = np.asarray(xyz, float)
    radii = np.asarray(radii, float)
    if len(K) != 4:
        raise ValueError("K must contain four simplex sets")
    vol = area = 0.0
    done = 0
    total = sum(len(s) for s in K)
    for dim, simplices in enumerate(K):
        sign = -1.0 if dim % 2 else 1.0
        for s in sorted(simplices):
            if len(s) != dim + 1 or min(s) < 0 or max(s) >= len(radii):
                raise ValueError("invalid simplex %r" % (s,))
            v, a = simplex_term(xyz[list(s)], radii[list(s)])
            vol += sign * v
            area += sign * a
            done += 1
            if progress and done % 2000 == 0:
                progress(done, total)
    return vol, area


def _coverage(points, owner, xyz, radii, tree, rmax, exclude_owner):
    hits = tree.query_ball_point(points, rmax)
    lengths = np.fromiter((len(h) for h in hits), dtype=int, count=len(points))
    if not lengths.sum():
        return np.zeros(len(points), dtype=int)
    atom = np.concatenate([np.asarray(h, dtype=int) for h in hits if len(h)])
    sample = np.repeat(np.arange(len(points)), lengths)
    inside = np.sum((points[sample] - xyz[atom]) ** 2, axis=1) <= radii[atom] ** 2
    if exclude_owner:
        inside &= atom != owner[sample]
    return np.bincount(sample[inside], minlength=len(points))


def monte_carlo_union(xyz, radii, per_atom=200, seed=0, chunk=100):
    """Unbiased estimators: V = sum V_i E[1/m(x)] over x uniform in ball i; A = sum A_i P(point free)."""
    from scipy.spatial import cKDTree
    xyz = np.asarray(xyz, float)
    radii = np.asarray(radii, float)
    rng = np.random.default_rng(seed)
    tree = cKDTree(xyz)
    rmax = float(radii.max())
    vol = area = vvar = avar = 0.0
    for start in range(0, len(radii), chunk):
        idx = np.arange(start, min(start + chunk, len(radii)))
        d = rng.normal(size=(len(idx), per_atom, 3))
        d /= np.linalg.norm(d, axis=2)[:, :, None]
        rad = radii[idx][:, None, None]
        pv = (xyz[idx][:, None, :] + d * rad * rng.random((len(idx), per_atom, 1)) ** (1.0 / 3.0)).reshape(-1, 3)
        ps = (xyz[idx][:, None, :] + d * rad).reshape(-1, 3)
        own = np.repeat(idx, per_atom)
        w = 1.0 / np.maximum(_coverage(pv, own, xyz, radii, tree, rmax, False), 1)
        free = (_coverage(ps, own, xyz, radii, tree, rmax, True) == 0).astype(float)
        w = w.reshape(len(idx), per_atom)
        free = free.reshape(len(idx), per_atom)
        vi = 4.0 / 3.0 * math.pi * radii[idx] ** 3
        ai = 4.0 * math.pi * radii[idx] ** 2
        vol += float(np.sum(vi * w.mean(axis=1)))
        area += float(np.sum(ai * free.mean(axis=1)))
        vvar += float(np.sum(vi ** 2 * w.var(axis=1, ddof=1) / per_atom))
        avar += float(np.sum(ai ** 2 * free.var(axis=1, ddof=1) / per_atom))
    return {"volume": vol, "volume_se": math.sqrt(vvar), "area": area, "area_se": math.sqrt(avar)}


def check_export(g, m):
    if not g.get("ok") or not g.get("alpha_all_dimensions_exported"):
        raise ValueError("Need a successful all-dimensional exact export")
    if g.get("index_space") != "input_atoms":
        raise ValueError("Input-atom indexing required")
    if g.get("alpha_squared") != 0 or m.get("alpha_squared") != 0:
        raise ValueError("Union measures require alpha_squared == 0 in both complex and manifest")
    if len(m["coordinates"]) != len(m["atomic_radii"]):
        raise ValueError("Manifest coordinates/radii length mismatch")


def load_inputs(complex_path, manifest_path):
    from pycasta2 import cast_alpha
    g = cast_alpha.load(complex_path)
    m = cast_alpha.load(manifest_path)
    check_export(g, m)
    _, K = cast_alpha.alpha_sets(g)
    xyz = np.asarray(m["coordinates"], float)
    radii = np.asarray(m["atomic_radii"], float)
    if not (np.isfinite(xyz).all() and np.isfinite(radii).all() and (radii > 0).all()):
        raise ValueError("Invalid coordinates/radii")
    if max(max(s) for s in K[0] | K[1] | K[2] | K[3]) >= len(radii):
        raise ValueError("Simplex index outside manifest")
    return K, xyz, radii


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("complex")
    ap.add_argument("manifest")
    ap.add_argument("--per-atom", type=int, default=400, help="Monte Carlo samples per atom (0 = skip)")
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--json", help="write the result to this JSON file")
    args = ap.parse_args(argv)
    K, xyz, radii = load_inputs(args.complex, args.manifest)
    t0 = time.time()
    vol, area = union_from_simplices(
        K, xyz, radii, progress=lambda d, t: print("  %d/%d simplices, %.0fs" % (d, t, time.time() - t0), file=sys.stderr))
    result = {"atoms": len(radii), "simplices": [len(s) for s in K], "analytic_volume_A3": vol,
              "analytic_area_A2": area, "analytic_seconds": round(time.time() - t0, 1)}
    if args.per_atom:
        mc = monte_carlo_union(xyz, radii, args.per_atom, args.seed)
        result.update({"mc_volume_A3": mc["volume"], "mc_volume_se": mc["volume_se"],
                       "mc_area_A2": mc["area"], "mc_area_se": mc["area_se"],
                       "z_volume": (vol - mc["volume"]) / mc["volume_se"],
                       "z_area": (area - mc["area"]) / mc["area_se"]})
    print(json.dumps(result, indent=2))
    if args.json:
        Path(args.json).write_text(json.dumps(result, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
