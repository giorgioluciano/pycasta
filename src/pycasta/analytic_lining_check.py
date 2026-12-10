"""Independent Monte Carlo of the all-atom lining area of CAST regions (SA model).

For every tetrahedron of a region it samples the spheres of ALL atoms that can reach the tetrahedron and keeps the
points that lie inside the tetrahedron and outside every other ball. This estimates the boundary area of the union
of all balls inside the region, the quantity computed exactly by analytic_geometric. It uses no alpha complex and no
inclusion-exclusion, so it is an independent check. Radii are used as supplied.
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np


def tetra_planes(V):
    V = np.asarray(V, float)
    if V.shape != (4, 3):
        raise ValueError("a tetrahedron needs four 3D vertices")
    planes = []
    for k in range(4):
        face = [V[j] for j in range(4) if j != k]
        n = np.cross(face[1] - face[0], face[2] - face[0])
        nn = float(np.linalg.norm(n))
        if nn == 0.0:
            raise ValueError("degenerate tetrahedron")
        w = n / nn
        b = float(w @ face[0])
        if float(w @ V[k]) > b:
            w, b = -w, -b
        planes.append((w, b))
    return planes


def _covered_by_others(points, owner, xyz, radii, tree, rmax):
    hits = tree.query_ball_point(points, rmax)
    lengths = np.fromiter((len(h) for h in hits), dtype=int, count=len(points))
    covered = np.zeros(len(points), dtype=bool)
    if lengths.sum():
        atom = np.concatenate([np.asarray(h, dtype=int) for h in hits if len(h)])
        sample = np.repeat(np.arange(len(points)), lengths)
        inside = (np.sum((points[sample] - xyz[atom]) ** 2, axis=1) <= radii[atom] ** 2) & (atom != owner)
        covered[np.unique(sample[inside])] = True
    return covered


def tetra_lining_mc(V, xyz, radii, tree, rng, samples):
    planes = tetra_planes(V)
    centre = V.mean(0)
    reach = float(np.max(np.linalg.norm(V - centre, axis=1)))
    rmax = float(radii.max())
    area = var = 0.0
    for k in tree.query_ball_point(centre, rmax + reach):
        if float(np.linalg.norm(xyz[k] - centre)) > radii[k] + reach:
            continue
        q = rng.normal(size=(samples, 3))
        q = xyz[k] + radii[k] * q / np.linalg.norm(q, axis=1)[:, None]
        keep = np.ones(samples, dtype=bool)
        for w, b in planes:
            keep &= (q @ w) <= b
        if not keep.any():
            continue
        free = int((~_covered_by_others(q[keep], k, xyz, radii, tree, rmax)).sum())
        f = free / samples
        sphere = 4.0 * math.pi * radii[k] ** 2
        area += sphere * f
        var += sphere ** 2 * f * (1.0 - f) / samples
    return area, var


def region_lining_mc(cells, xyz, radii, tetra_ids, samples=4000, seed=0, tree=None):
    from scipy.spatial import cKDTree
    cells = np.asarray(cells, dtype=int)
    xyz, radii = np.asarray(xyz, float), np.asarray(radii, float)
    if samples < 2:
        raise ValueError("samples must be at least 2")
    if len(cells) and (cells.min() < 0 or cells.max() >= len(xyz)):
        raise ValueError("atom index outside the manifest")
    tree = tree or cKDTree(xyz)
    rng = np.random.default_rng(seed)
    area = var = 0.0
    for i in tetra_ids:
        a, v = tetra_lining_mc(xyz[cells[i]], xyz, radii, tree, rng, samples)
        area += a
        var += v
    return {"lining_all_spheres_mc_A2": area, "lining_all_spheres_mc_se": math.sqrt(var)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("complex")
    ap.add_argument("manifest")
    ap.add_argument("results")
    ap.add_argument("--exact-json", help="JSON written by analytic_geometric (to print z-scores)")
    ap.add_argument("--samples", type=int, default=4000, help="points per sphere per tetrahedron")
    ap.add_argument("--seed", type=int, default=2027)
    args = ap.parse_args(argv)
    from scipy.spatial import cKDTree
    load = lambda p: json.loads(Path(p).read_text(encoding="utf-8-sig"))
    g, m, res = load(args.complex), load(args.manifest), load(args.results)
    cells = np.asarray(g["cells_idx"], dtype=int)
    xyz, radii = np.asarray(m["coordinates"], float), np.asarray(m["atomic_radii"], float)
    if not (np.isfinite(xyz).all() and np.isfinite(radii).all() and (radii > 0).all()):
        raise ValueError("Invalid coordinates/radii")
    exact = {}
    if args.exact_json:
        exact = {r["region_id"]: r["lining_area_geometric_A2"] for r in load(args.exact_json)["regions"]}
    tree = cKDTree(xyz)
    for reg in res["regions"]:
        ids = list(reg["tetra_indices"])
        r = region_lining_mc(cells, xyz, radii, ids, args.samples, args.seed + reg["region_id"], tree)
        line = "region %2d %-17s tet=%4d lining all-spheres MC = %9.3f +- %.3f" % (
            reg["region_id"], reg.get("classification"), len(ids), r["lining_all_spheres_mc_A2"], r["lining_all_spheres_mc_se"])
        if reg["region_id"] in exact:
            se = r["lining_all_spheres_mc_se"]
            line += " | exact %9.3f  z=%+.2f" % (exact[reg["region_id"]], (exact[reg["region_id"]] - r["lining_all_spheres_mc_A2"]) / se if se > 0 else 0.0)
        print(line, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
