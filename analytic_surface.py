"""Pocket lining area and mouth measures (SA model, CAST-style: only each simplex's own vertex balls count).

Lining area of a tetrahedron T: the area of the boundary of (union of its four vertex balls) inside T, by
inclusion-exclusion over the 15 non-empty subsets of vertex balls with the exact sphere-patch areas of
analytic_polytope. Mouth area: sum over the mouth's triangles of |triangle| minus |triangle cap (union of its three
vertex disks)|. The rim length is the part of each rim edge (edge used by exactly one triangle of the mouth) not
covered by the balls of its triangle; this is an interpretation of the CAST circumference, not a verified definition.
Radii are used exactly as supplied (probe already included). Not molecular-surface (MS) measures.
"""
import argparse
import itertools
import json
import math
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

from analytic_polytope import _plane_area, ball_polytope_intersection, tetra_planes


def tetra_vertex_ball_cover_and_lining(vertices, radii):
    V = np.asarray(vertices, float)
    r = np.asarray(radii, float)
    if V.shape != (4, 3) or r.shape != (4,):
        raise ValueError("four vertices and four radii required")
    planes = tetra_planes(V)
    cover = lining = 0.0
    for m in range(1, 5):
        for subset in itertools.combinations(range(4), m):
            idx = list(subset)
            res = ball_polytope_intersection(V[idx], r[idx], planes)
            cover += (-1) ** (m + 1) * res["volume"]
            lining += (-1) ** (m + 1) * res["sphere_area"]
    return cover, lining


def triangle_planes(vertices):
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


def triangle_free_area(vertices, radii):
    V = np.asarray(vertices, float)
    r = np.asarray(radii, float)
    if V.shape != (3, 3) or r.shape != (3,):
        raise ValueError("three vertices and three radii required")
    if not (np.isfinite(V).all() and np.isfinite(r).all() and (r > 0).all()):
        raise ValueError("non-finite coordinates or non-positive radii")
    planes, area = triangle_planes(V)
    cover = 0.0
    for m in range(1, 4):
        for subset in itertools.combinations(range(3), m):
            idx = list(subset)
            cover += (-1) ** (m + 1) * _plane_area(0, V[idx], r[idx], planes)
    return max(area - cover, 0.0)


def free_edge_length(p, q, balls):
    p, q = np.asarray(p, float), np.asarray(q, float)
    d = float(np.linalg.norm(q - p))
    if d == 0.0:
        raise ValueError("degenerate edge")
    e = (q - p) / d
    spans = []
    for c, rad in balls:
        w = p - np.asarray(c, float)
        b = float(w @ e)
        disc = b * b - (float(w @ w) - rad * rad)
        if disc > 0.0:
            lo, hi = max(-b - math.sqrt(disc), 0.0), min(-b + math.sqrt(disc), d)
            if hi > lo:
                spans.append((lo, hi))
    covered, cur = 0.0, None
    for lo, hi in sorted(spans):
        if cur is None or lo > cur[1]:
            if cur is not None:
                covered += cur[1] - cur[0]
            cur = [lo, hi]
        else:
            cur[1] = max(cur[1], hi)
    if cur is not None:
        covered += cur[1] - cur[0]
    return d - covered


def mouth_measures(triangles, xyz, radii):
    tris = [tuple(int(i) for i in t) for t in triangles]
    if any(len(set(t)) != 3 for t in tris):
        raise ValueError("invalid mouth triangle")
    xyz, radii = np.asarray(xyz, float), np.asarray(radii, float)
    area = sum(triangle_free_area(xyz[list(t)], radii[list(t)]) for t in tris)
    support = sum(triangle_planes(xyz[list(t)])[1] for t in tris)
    uses = Counter(tuple(sorted(e)) for t in tris for e in itertools.combinations(t, 2))
    rim_edges, rim = 0, 0.0
    for t in tris:
        for e in itertools.combinations(sorted(t), 2):
            if uses[e] == 1:
                rim_edges += 1
                rim += free_edge_length(xyz[e[0]], xyz[e[1]], [(xyz[i], radii[i]) for i in t])
    return {"triangles": len(tris), "triangle_area_A2": support, "mouth_area_A2": area,
            "rim_edges": rim_edges, "rim_free_length_A": rim}


def _covered_excluding_owner(points, owner, xyz, radii, tree, rmax):
    hits = tree.query_ball_point(points, rmax)
    lengths = np.fromiter((len(h) for h in hits), dtype=int, count=len(points))
    covered = np.zeros(len(points), dtype=bool)
    if lengths.sum():
        atom = np.concatenate([np.asarray(h, dtype=int) for h in hits if len(h)])
        sample = np.repeat(np.arange(len(points)), lengths)
        inside = (np.sum((points[sample] - xyz[atom]) ** 2, axis=1) <= radii[atom] ** 2) & (atom != owner[sample])
        covered[np.unique(sample[inside])] = True
    return covered


def region_lining(cells, xyz, radii, tetra_ids, samples=4000, seed=0, tree=None):
    from scipy.spatial import cKDTree
    cells = np.asarray(cells, dtype=int)
    xyz, radii = np.asarray(xyz, float), np.asarray(radii, float)
    if samples < 2:
        raise ValueError("samples must be at least 2")
    if len(cells) and (cells.min() < 0 or cells.max() >= len(xyz)):
        raise ValueError("atom index outside the manifest")
    tree = tree or cKDTree(xyz)
    rmax = float(radii.max())
    rng = np.random.default_rng(seed)
    cast = a4 = aa = v4 = va = vd = 0.0
    for i in tetra_ids:
        atoms = cells[i]
        V, r4 = xyz[atoms], radii[atoms]
        planes = tetra_planes(V)
        cast += tetra_vertex_ball_cover_and_lining(V, r4)[1]
        for k in range(4):
            q = rng.normal(size=(samples, 3))
            q = V[k] + r4[k] * q / np.linalg.norm(q, axis=1)[:, None]
            keep = np.ones(samples, dtype=bool)
            for w, b in planes:
                keep &= (q @ w) <= b
            others = [j for j in range(4) if j != k]
            free4 = keep.copy()
            for j in others:
                free4 &= ((q - V[j]) ** 2).sum(1) > r4[j] ** 2
            freea = free4.copy()
            if free4.any():
                owner = np.full(samples, atoms[k])
                freea[free4] = ~_covered_excluding_owner(q[free4], owner[free4], xyz, radii, tree, rmax)
            sphere = 4.0 * math.pi * r4[k] ** 2
            f4, fa = free4.mean(), freea.mean()
            dd = float((free4 & ~freea).mean())
            a4 += sphere * f4
            aa += sphere * fa
            v4 += sphere ** 2 * f4 * (1 - f4) / samples
            va += sphere ** 2 * fa * (1 - fa) / samples
            vd += sphere ** 2 * dd * (1 - dd) / samples
    se4 = math.sqrt(v4)
    return {"tetrahedra": len(tetra_ids), "lining_cast_analytic_A2": cast,
            "lining_vertex_mc_A2": a4, "lining_vertex_mc_se": se4,
            "z_cast_vs_vertex_mc": (cast - a4) / se4 if se4 > 0 else 0.0,
            "lining_all_atoms_mc_A2": aa, "lining_all_atoms_mc_se": math.sqrt(va),
            "intrusion_A2": a4 - aa, "intrusion_se": math.sqrt(vd)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("complex")
    ap.add_argument("manifest")
    ap.add_argument("results")
    ap.add_argument("--samples", type=int, default=4000, help="MC points per vertex sphere of each tetrahedron")
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--json")
    args = ap.parse_args(argv)
    from analytic_union import check_export
    from scipy.spatial import cKDTree
    load = lambda p: json.loads(Path(p).read_text(encoding="utf-8-sig"))
    g, m, res = load(args.complex), load(args.manifest), load(args.results)
    check_export(g, m)
    cells, xyz, radii = np.asarray(g["cells_idx"], dtype=int), np.asarray(m["coordinates"], float), np.asarray(m["atomic_radii"], float)
    if not (np.isfinite(xyz).all() and np.isfinite(radii).all() and (radii > 0).all()):
        raise ValueError("Invalid coordinates/radii")
    tree, out, t0 = cKDTree(xyz), [], time.time()
    for reg in res["regions"]:
        ids = list(reg["tetra_indices"])
        if ids and (min(ids) < 0 or max(ids) >= len(cells)):
            raise ValueError("tetrahedron index outside the complex")
        row = region_lining(cells, xyz, radii, ids, args.samples, args.seed + reg["region_id"], tree)
        row.update({"region_id": reg["region_id"], "classification": reg.get("classification"), "mouths": []})
        for mo in reg.get("mouths", []):
            row["mouths"].append(mouth_measures(mo["triangles"], xyz, radii))
        out.append(row)
        print("region %2d %-17s tet=%4d lining cast=%9.2f vertexMC=%9.2f+-%.2f z=%+.2f all=%9.2f+-%.2f intrusion=%7.2f [%.0fs]" % (
            row["region_id"], row["classification"], row["tetrahedra"], row["lining_cast_analytic_A2"],
            row["lining_vertex_mc_A2"], row["lining_vertex_mc_se"], row["z_cast_vs_vertex_mc"],
            row["lining_all_atoms_mc_A2"], row["lining_all_atoms_mc_se"], row["intrusion_A2"], time.time() - t0), flush=True)
        for k, mo in enumerate(row["mouths"]):
            print("      mouth %d: triangles=%3d triangle_area=%8.3f free_area=%8.3f A^2 rim_edges=%3d rim_free_length=%8.3f A" % (
                k, mo["triangles"], mo["triangle_area_A2"], mo["mouth_area_A2"], mo["rim_edges"], mo["rim_free_length_A"]), flush=True)
    if args.json:
        Path(args.json).write_text(json.dumps({"regions": out, "samples_per_sphere": args.samples}, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
