"""Mouth area and circumference with the bare (vdW) radii, the quantities CASTp lists as MS mouth area/length.

For a mouth made of Delaunay triangles, with disk radius r_i - probe at each vertex:
  area          = sum over triangles of |triangle| - |triangle cap (union of its three vertex disks)|
  circumference = length of the circle arcs that bound the free region inside the triangles
                  + the uncovered parts of the rim edges (edges used by exactly one triangle of the mouth).
Inclusion-exclusion over the 7 non-empty subsets of vertex disks gives exact areas and arc lengths. Only the
triangle's own three atoms count, as in the 2D CAST description. This is an interpretation checked against CASTp
numbers, not a proof of equivalence.
"""
import argparse
import itertools
import json
import math
import sys
from collections import Counter
from pathlib import Path

import numpy as np

_EPS = 1e-12


def _frame(a):
    t = np.array([1.0, 0.0, 0.0]) if abs(a[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = np.cross(t, a)
    u /= np.linalg.norm(u)
    return u, np.cross(a, u)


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


def plane_area_and_arcs(k, c, r, planes):
    """Area of (disks cap half-planes) in plane k and the length of its circle-arc boundary."""
    w, b = planes[k]
    u, v = _frame(w)
    x0 = b * w
    circles, lines = [], []
    for j in range(len(r)):
        h = float(w @ c[j]) - b
        rho2 = r[j] ** 2 - h * h
        if rho2 <= 0.0:
            return 0.0, 0.0
        q = np.array([float((c[j] - x0) @ u), float((c[j] - x0) @ v)])
        if not any(np.linalg.norm(q - q2) < _EPS and abs(math.sqrt(rho2) - rho2_) < _EPS for q2, rho2_ in circles):
            circles.append((q, math.sqrt(rho2)))
    for m, (wm, bm) in enumerate(planes):
        if m == k:
            continue
        al, be, ga = float(wm @ u), float(wm @ v), bm - float(wm @ x0)
        nn = math.hypot(al, be)
        if nn < 1e-12:
            if ga < 0.0:
                return 0.0, 0.0
            continue
        ahat, g = np.array([al, be]) / nn, ga / nn
        if not any(np.linalg.norm(ahat - a2) < _EPS and abs(g - g2) < _EPS for a2, g2 in lines):
            lines.append((ahat, g))
    scale = max([rho for _, rho in circles] + [1.0])
    tol = 1e-12 * scale

    def ok(p, skip_c=None, skip_l=None):
        for ci, (q, rho) in enumerate(circles):
            if ci != skip_c and float((p - q) @ (p - q)) > rho * rho + tol * scale:
                return False
        for li, (ah, g) in enumerate(lines):
            if li != skip_l and float(ah @ p) > g + tol:
                return False
        return True

    area = arc = 0.0
    twopi = 2.0 * math.pi
    for ci, (q, rho) in enumerate(circles):
        cuts = [0.0, twopi]
        for cj, (q2, rho2_) in enumerate(circles):
            if cj == ci:
                continue
            dl = q - q2
            D = float(np.linalg.norm(dl))
            if D < 1e-14:
                continue
            cs = (rho2_ ** 2 - rho ** 2 - D * D) / (2.0 * rho * D)
            if -1.0 < cs < 1.0:
                phi, wd = math.atan2(dl[1], dl[0]), math.acos(cs)
                cuts += [(phi - wd) % twopi, (phi + wd) % twopi]
        for ah, g in lines:
            cs = (g - float(ah @ q)) / rho
            if -1.0 < cs < 1.0:
                phi, wd = math.atan2(ah[1], ah[0]), math.acos(cs)
                cuts += [(phi - wd) % twopi, (phi + wd) % twopi]
        cuts = sorted(cuts)
        for t0, t1 in zip(cuts[:-1], cuts[1:]):
            if t1 - t0 < 1e-13:
                continue
            tm = 0.5 * (t0 + t1)
            if ok(q + rho * np.array([math.cos(tm), math.sin(tm)]), skip_c=ci):
                area += 0.5 * (rho * rho * (t1 - t0) + rho * (q[0] * (math.sin(t1) - math.sin(t0)) - q[1] * (math.cos(t1) - math.cos(t0))))
                arc += rho * (t1 - t0)
    reach = 4.0 * (scale + max(float(np.linalg.norm(q)) for q, _ in circles)) + 1.0
    for li, (ah, g) in enumerate(lines):
        f, d = ah * g, np.array([-ah[1], ah[0]])
        cuts = [-reach - float(np.linalg.norm(f)), reach + float(np.linalg.norm(f))]
        for q, rho in circles:
            e = f - q
            bq = float(d @ e)
            disc = bq * bq - (float(e @ e) - rho * rho)
            if disc > 0.0:
                cuts += [-bq - math.sqrt(disc), -bq + math.sqrt(disc)]
        for lj, (a2, g2) in enumerate(lines):
            if lj == li:
                continue
            den = float(a2 @ d)
            if abs(den) > 1e-12:
                cuts.append((g2 - float(a2 @ f)) / den)
        cuts = sorted(cuts)
        for l0, l1 in zip(cuts[:-1], cuts[1:]):
            if l1 - l0 < 1e-13:
                continue
            if ok(f + 0.5 * (l0 + l1) * d, skip_l=li):
                p0, p1 = f + l0 * d, f + l1 * d
                area += 0.5 * (p0[0] * p1[1] - p1[0] * p0[1])
    return float(max(area, 0.0)), float(arc)


def triangle_free_area_and_arcs(vertices, radii):
    V = np.asarray(vertices, float)
    r = np.asarray(radii, float)
    if V.shape != (3, 3) or r.shape != (3,):
        raise ValueError("three vertices and three radii required")
    if not (np.isfinite(V).all() and np.isfinite(r).all() and (r > 0).all()):
        raise ValueError("non-finite coordinates or non-positive radii")
    planes, area = triangle_planes(V)
    cover = arcs = 0.0
    for m in range(1, 4):
        for subset in itertools.combinations(range(3), m):
            idx = list(subset)
            a, l = plane_area_and_arcs(0, V[idx], r[idx], planes)
            cover += (-1) ** (m + 1) * a
            arcs += (-1) ** (m + 1) * l
    return max(area - cover, 0.0), max(arcs, 0.0)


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


def mouth_ms(triangles, xyz, base_radii):
    tris = [tuple(int(i) for i in t) for t in triangles]
    if any(len(set(t)) != 3 for t in tris):
        raise ValueError("invalid mouth triangle")
    xyz, rad = np.asarray(xyz, float), np.asarray(base_radii, float)
    if tris and (min(min(t) for t in tris) < 0 or max(max(t) for t in tris) >= len(xyz)):
        raise ValueError("triangle index outside the coordinates")
    area = arcs = support = 0.0
    for t in tris:
        a, l = triangle_free_area_and_arcs(xyz[list(t)], rad[list(t)])
        area += a
        arcs += l
        support += triangle_planes(xyz[list(t)])[1]
    uses = Counter(tuple(sorted(e)) for t in tris for e in itertools.combinations(t, 2))
    rim = 0.0
    rim_edges = 0
    for t in tris:
        for e in itertools.combinations(sorted(t), 2):
            if uses[e] == 1:
                rim_edges += 1
                rim += free_edge_length(xyz[e[0]], xyz[e[1]], [(xyz[i], rad[i]) for i in t])
    return {"triangles": len(tris), "triangle_area_A2": support, "mouth_area_ms_A2": area,
            "arc_length_A": arcs, "rim_edges": rim_edges, "rim_free_length_A": rim, "circumference_ms_A": arcs + rim}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("manifest", help="manifest whose atomic_radii already include the probe")
    ap.add_argument("results")
    ap.add_argument("--probe", type=float, required=True)
    ap.add_argument("--json")
    args = ap.parse_args(argv)
    load = lambda p: json.loads(Path(p).read_text(encoding="utf-8-sig"))
    m, res = load(args.manifest), load(args.results)
    xyz, rad = np.asarray(m["coordinates"], float), np.asarray(m["atomic_radii"], float)
    base = rad - args.probe
    if not (np.isfinite(xyz).all() and np.isfinite(rad).all() and (base > 0).all()):
        raise ValueError("Invalid coordinates/radii or probe larger than a radius")
    out = []
    for reg in res["regions"]:
        for k, mo in enumerate(reg.get("mouths", [])):
            row = mouth_ms(mo["triangles"], xyz, base)
            row.update({"region_id": reg["region_id"], "mouth": k})
            out.append(row)
            print("region %2d mouth %d: triangles=%3d triangle_area=%8.3f | MS area=%8.3f circumference=%8.3f (arcs %7.3f + rim %7.3f)" % (
                row["region_id"], k, row["triangles"], row["triangle_area_A2"], row["mouth_area_ms_A2"],
                row["circumference_ms_A"], row["arc_length_A"], row["rim_free_length_A"]), flush=True)
    if args.json:
        Path(args.json).write_text(json.dumps({"mouths": out}, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
