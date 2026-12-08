"""Exact geometric measures of CAST regions with ALL atoms, from the alpha complex (SA model, alpha = 0).

The inclusion-exclusion identity over the simplices of the alpha complex K holds pointwise,
    1_U(x) = sum over sigma in K of (-1)^dim(sigma) * 1_{B_sigma}(x)     (U = union of all balls),
so for any polytope R:  |U cap R| = sum (-1)^dim |B_sigma cap R|, and the same holds for the sphere area inside R.
Per region this gives the exact free volume |R| - |U cap R|, the exact lining area (boundary of U inside the
tetrahedra) and, for triangles, the exact free area |T| - |U cap T| of the mouth. Simplices whose facets do not meet
the polytope contribute nothing and are skipped. Radii are used as supplied. Not molecular-surface (MS) measures.
"""
import argparse
import itertools
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from pycasta2.analytic_polytope import _plane_area, ball_polytope_intersection, tetra_planes, tetra_volume

_G = {}


def _init(xyz, radii, K):
    from scipy.spatial import cKDTree
    _G["xyz"], _G["radii"], _G["K"] = xyz, radii, K
    _G["tree"] = cKDTree(xyz)
    _G["rmax"] = float(radii.max())


def _candidates(centre, reach, xyz, radii, tree, rmax):
    ids = tree.query_ball_point(centre, rmax + reach)
    return {int(i) for i in ids if float(np.linalg.norm(xyz[i] - centre)) <= radii[i] + reach}


def ie_sum(K, xyz, radii, candidates, evaluate, nvals, tol=1e-12):
    """Sum over simplices of K of (-1)^dim * evaluate(centres, radii); prune simplices with a dead facet."""
    total = np.zeros(nvals)
    prev = set()
    for dim in range(4):
        sign = -1.0 if dim % 2 else 1.0
        cur = set()
        for s in K[dim]:
            if dim == 0:
                if s[0] not in candidates:
                    continue
            elif any(f not in prev for f in itertools.combinations(s, dim)):
                continue
            vals = evaluate(xyz[list(s)], radii[list(s)])
            if vals[0] > tol:
                cur.add(s)
                total += sign * np.asarray(vals, float)
        prev = cur
        if not cur:
            break
    return total


def tetra_geometric(K, xyz, radii, vertices, tree=None):
    from scipy.spatial import cKDTree
    V = np.asarray(vertices, float)
    planes = tetra_planes(V)
    tree = tree or cKDTree(xyz)
    centre = V.mean(0)
    reach = float(np.max(np.linalg.norm(V - centre, axis=1)))
    cand = _candidates(centre, reach, xyz, radii, tree, float(radii.max()))

    def evaluate(c, r):
        res = ball_polytope_intersection(c, r, planes)
        return res["volume"], res["sphere_area"]

    cover, lining = ie_sum(K, xyz, radii, cand, evaluate, 2)
    vt = tetra_volume(V)
    return {"support": vt, "free_volume": vt - cover, "lining_area": lining}


def _triangle_planes(vertices):
    a, b, c = (np.asarray(x, float) for x in vertices)
    n = np.cross(b - a, c - a)
    nn = float(np.linalg.norm(n))
    if nn == 0.0:
        raise ValueError("degenerate triangle")
    w = n / nn
    planes = [(w, float(w @ a))]
    for p, q, o in ((a, b, c), (b, c, a), (c, a, b)):
        m = np.cross(q - p, w)
        m = m / float(np.linalg.norm(m))
        if float(m @ (o - p)) > 0.0:
            m = -m
        planes.append((m, float(m @ p)))
    return planes, 0.5 * nn


def triangle_geometric(K, xyz, radii, vertices, tree=None):
    from scipy.spatial import cKDTree
    V = np.asarray(vertices, float)
    planes, area = _triangle_planes(V)
    tree = tree or cKDTree(xyz)
    centre = V.mean(0)
    reach = float(np.max(np.linalg.norm(V - centre, axis=1)))
    cand = _candidates(centre, reach, xyz, radii, tree, float(radii.max()))
    cover = ie_sum(K, xyz, radii, cand, lambda c, r: (_plane_area(0, c, r, planes),), 1)[0]
    return {"triangle_area": area, "free_area": max(area - cover, 0.0)}


def _tetra_job(args):
    key, atoms = args
    out = tetra_geometric(_G["K"], _G["xyz"], _G["radii"], _G["xyz"][list(atoms)], _G["tree"])
    return key, out


def _triangle_job(args):
    key, atoms = args
    return key, triangle_geometric(_G["K"], _G["xyz"], _G["radii"], _G["xyz"][list(atoms)], _G["tree"])


def run_jobs(func, jobs, xyz, radii, K, workers):
    if workers <= 1 or len(jobs) < 2:
        _init(xyz, radii, K)
        return [func(j) for j in jobs]
    with ProcessPoolExecutor(max_workers=workers, initializer=_init, initargs=(xyz, radii, K)) as pool:
        return list(pool.map(func, jobs, chunksize=max(1, len(jobs) // (workers * 8))))


def region_geometric(cells, K, xyz, radii, tetra_ids, workers=1):
    cells = np.asarray(cells, dtype=int)
    xyz, radii = np.asarray(xyz, float), np.asarray(radii, float)
    if len(cells) and (cells.min() < 0 or cells.max() >= len(xyz)):
        raise ValueError("atom index outside the manifest")
    res = run_jobs(_tetra_job, [(i, tuple(int(a) for a in cells[i])) for i in tetra_ids], xyz, radii, K, workers)
    return {"tetrahedra": len(res), "support_volume_A3": sum(r["support"] for _, r in res),
            "free_volume_geometric_A3": sum(r["free_volume"] for _, r in res),
            "lining_area_geometric_A2": sum(r["lining_area"] for _, r in res)}


def mouth_geometric(triangles, K, xyz, radii, workers=1):
    xyz, radii = np.asarray(xyz, float), np.asarray(radii, float)
    tris = [tuple(int(i) for i in t) for t in triangles]
    if any(len(set(t)) != 3 or min(t) < 0 or max(t) >= len(xyz) for t in tris):
        raise ValueError("invalid mouth triangle")
    res = run_jobs(_triangle_job, [(n, t) for n, t in enumerate(tris)], xyz, radii, K, workers)
    return {"triangles": len(tris), "triangle_area_A2": sum(r["triangle_area"] for _, r in res),
            "mouth_free_area_geometric_A2": sum(r["free_area"] for _, r in res)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("complex")
    ap.add_argument("manifest")
    ap.add_argument("results")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    ap.add_argument("--samples", type=int, default=4000, help="MC check points per tetrahedron (0 = skip)")
    ap.add_argument("--json")
    args = ap.parse_args(argv)
    from pycasta2 import cast_alpha
    from pycasta2.analytic_union import check_export
    load = lambda p: json.loads(Path(p).read_text(encoding="utf-8-sig"))
    g, m, res = cast_alpha.load(args.complex), cast_alpha.load(args.manifest), load(args.results)
    check_export(g, m)
    cells, K = cast_alpha.alpha_sets(g)
    cells = np.asarray(g["cells_idx"], dtype=int)
    xyz, radii = np.asarray(m["coordinates"], float), np.asarray(m["atomic_radii"], float)
    if not (np.isfinite(xyz).all() and np.isfinite(radii).all() and (radii > 0).all()):
        raise ValueError("Invalid coordinates/radii")
    mc = None
    if args.samples:
        from pycasta2.analytic_lining_check import region_lining_mc
        from pycasta2.analytic_pockets import region_measures
        from scipy.spatial import cKDTree
        mc = (region_measures, region_lining_mc, cKDTree(xyz))
    out, t0 = [], time.time()
    for reg in res["regions"]:
        ids = list(reg["tetra_indices"])
        if ids and (min(ids) < 0 or max(ids) >= len(cells)):
            raise ValueError("tetrahedron index outside the complex")
        row = region_geometric(cells, K, xyz, radii, ids, args.workers)
        row.update({"region_id": reg["region_id"], "classification": reg.get("classification"), "mouths": []})
        if mc:
            rm = mc[0](cells, xyz, radii, ids, args.samples, 100 + reg["region_id"], mc[2])
            rl = mc[1](cells, xyz, radii, ids, args.samples, 200 + reg["region_id"], mc[2])
            row.update({"free_volume_all_atoms_mc_A3": rm["free_all_atoms_mc_A3"], "free_volume_all_atoms_mc_se": rm["free_all_atoms_mc_se"],
                        "free_volume_cast_style_A3": rm["free_cast_analytic_A3"],
                        "lining_all_spheres_mc_A2": rl["lining_all_spheres_mc_A2"], "lining_all_spheres_mc_se": rl["lining_all_spheres_mc_se"]})
            row["z_volume"] = (row["free_volume_geometric_A3"] - rm["free_all_atoms_mc_A3"]) / rm["free_all_atoms_mc_se"] if rm["free_all_atoms_mc_se"] > 0 else 0.0
            row["z_lining"] = (row["lining_area_geometric_A2"] - rl["lining_all_spheres_mc_A2"]) / rl["lining_all_spheres_mc_se"] if rl["lining_all_spheres_mc_se"] > 0 else 0.0
        for mo in reg.get("mouths", []):
            row["mouths"].append(mouth_geometric(mo["triangles"], K, xyz, radii, args.workers))
        out.append(row)
        line = "region %2d %-17s tet=%4d support=%8.2f freeVol=%8.3f" % (
            row["region_id"], row["classification"], row["tetrahedra"], row["support_volume_A3"], row["free_volume_geometric_A3"])
        if mc:
            line += " (MC %8.3f+-%.3f z=%+.2f; cast-style %8.3f)" % (
                row["free_volume_all_atoms_mc_A3"], row["free_volume_all_atoms_mc_se"], row["z_volume"], row["free_volume_cast_style_A3"])
        line += " lining=%8.2f" % row["lining_area_geometric_A2"]
        if mc:
            line += " (MC %8.2f+-%.2f z=%+.2f)" % (row["lining_all_spheres_mc_A2"], row["lining_all_spheres_mc_se"], row["z_lining"])
        print(line + " [%.0fs]" % (time.time() - t0), flush=True)
        for k, mo in enumerate(row["mouths"]):
            print("      mouth %d: triangles=%3d triangle_area=%8.3f free_area=%8.3f A^2" % (
                k, mo["triangles"], mo["triangle_area_A2"], mo["mouth_free_area_geometric_A2"]), flush=True)
    if args.json:
        Path(args.json).write_text(json.dumps({"regions": out}, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
