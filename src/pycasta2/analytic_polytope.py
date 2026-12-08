"""Exact volume of the intersection of balls with a convex polytope (research code).

Body = (intersection of balls) cap (intersection of half-spaces w.x <= b with unit w).
V = (1/3) * [ sum over sphere patches (r_i * A_i + c_i . integral n dS) + sum over planes b_k * A_k ].
Sphere patches reuse the cap/arc machinery of analytic_measures (half-spaces become caps). Planar faces are
convex 2D regions bounded by circle arcs and segments, integrated with Green's theorem in closed form.
Degenerate input raises ValueError; tangencies have measure zero and are not special-cased.
"""
import itertools
import math

import numpy as np

from pycasta2.analytic_measures import _EPS, _GL_W, _GL_X, _arcs, _frame, _inside, _pole


def _unit_planes(planes):
    out = []
    for w, b in planes:
        w = np.asarray(w, float)
        n = float(np.linalg.norm(w))
        if w.shape != (3,) or not np.isfinite(n) or n == 0.0 or not np.isfinite(b):
            raise ValueError("invalid plane")
        out.append((w / n, float(b) / n))
    return out


def _add_cap(caps, a, h):
    if any(np.linalg.norm(a - b) < _EPS and abs(h - g) < _EPS for b, g in caps):
        return
    caps.append((a, h))


def _sphere_caps(i, c, r, planes):
    caps = []
    for j in range(len(r)):
        if j == i:
            continue
        d = c[j] - c[i]
        dist = float(np.linalg.norm(d))
        if dist == 0.0:
            raise ValueError("coincident centres are not supported")
        h = (r[i] ** 2 + dist ** 2 - r[j] ** 2) / (2.0 * r[i] * dist)
        if h >= 1.0:
            return None
        if h <= -1.0:
            continue
        _add_cap(caps, d / dist, h)
    for w, b in planes:
        t = (b - float(w @ c[i])) / r[i]
        if t <= -1.0:
            return None
        if t >= 1.0:
            continue
        _add_cap(caps, -w, -t)
    return caps


def _omega_and_vector(caps):
    if caps is None:
        return 0.0, np.zeros(3)
    if not caps:
        return 4.0 * math.pi, np.zeros(3)
    arcs = _arcs(caps)
    if not arcs:
        probe = np.ones(3) / math.sqrt(3.0)
        return (4.0 * math.pi, np.zeros(3)) if _inside(probe, caps) else (0.0, np.zeros(3))
    N = _pole(caps)
    e1, e2 = _frame(N)
    W = np.zeros(3)
    loop = 0.0
    for m, t0, t1 in arcs:
        a, h = caps[m]
        s = math.sqrt(max(0.0, 1.0 - h * h))
        u, v = _frame(a)
        W += 0.5 * (s * s * a * (t1 - t0) - s * h * (u * (math.sin(t1) - math.sin(t0)) + v * (math.cos(t0) - math.cos(t1))))
        panels = max(1, int(math.ceil((t1 - t0) / 0.15)))
        edges = np.linspace(t0, t1, panels + 1)
        for p0, p1 in zip(edges[:-1], edges[1:]):
            th = 0.5 * (p1 - p0) * _GL_X + 0.5 * (p1 + p0)
            wt = 0.5 * (p1 - p0) * _GL_W
            cs, sn = np.cos(th)[:, None], np.sin(th)[:, None]
            n = h * a + s * (cs * u + sn * v)
            dn = s * (-sn * u + cs * v)
            x, y, z = n @ e1, n @ e2, n @ N
            dx, dy = dn @ e1, dn @ e2
            loop += float(np.sum(wt * (1.0 - z) * (x * dy - y * dx) / (x * x + y * y)))
    return loop + (4.0 * math.pi if _inside(-N, caps) else 0.0), W


def _plane_area(k, c, r, planes):
    w, b = planes[k]
    u, v = _frame(w)
    x0 = b * w
    circles, lines = [], []
    for j in range(len(r)):
        h = float(w @ c[j]) - b
        rho2 = r[j] ** 2 - h * h
        if rho2 <= 0.0:
            return 0.0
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
                return 0.0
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

    area = 0.0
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
    return float(max(area, 0.0))


def ball_polytope_intersection(centers, radii, planes):
    """Volume, sphere-patch area and per-plane face areas of (balls) cap (half-spaces w.x <= b)."""
    c = np.asarray(centers, float)
    r = np.asarray(radii, float)
    if c.ndim != 2 or c.shape[1] != 3 or len(c) != len(r) or len(r) == 0:
        raise ValueError("centers must be (n,3) and radii (n,), at least one ball")
    if not (np.isfinite(c).all() and np.isfinite(r).all() and (r > 0).all()):
        raise ValueError("non-finite coordinates or non-positive radii")
    planes = _unit_planes(planes)
    vol = area = 0.0
    for i in range(len(r)):
        omega, W = _omega_and_vector(_sphere_caps(i, c, r, planes))
        vol += (r[i] ** 3 * omega + r[i] ** 2 * float(c[i] @ W)) / 3.0
        area += r[i] ** 2 * omega
    faces = [_plane_area(k, c, r, planes) for k in range(len(planes))]
    vol += sum(planes[k][1] * faces[k] for k in range(len(planes))) / 3.0
    return {"volume": float(vol), "sphere_area": float(area), "plane_areas": [float(a) for a in faces]}


def tetra_planes(vertices):
    V = np.asarray(vertices, float)
    if V.shape != (4, 3):
        raise ValueError("a tetrahedron needs four 3D vertices")
    planes = []
    for k in range(4):
        face = [V[j] for j in range(4) if j != k]
        nvec = np.cross(face[1] - face[0], face[2] - face[0])
        nn = float(np.linalg.norm(nvec))
        if nn == 0.0:
            raise ValueError("degenerate tetrahedron")
        w = nvec / nn
        b = float(w @ face[0])
        if float(w @ V[k]) > b:
            w, b = -w, -b
        planes.append((w, b))
    return planes


def tetra_volume(vertices):
    V = np.asarray(vertices, float)
    return abs(float(np.linalg.det(V[1:] - V[0]))) / 6.0


def tetra_ball_intersection(vertices, centers, radii):
    return ball_polytope_intersection(centers, radii, tetra_planes(vertices))


def tetra_vertex_ball_cover(vertices, radii):
    """Volume of (tetrahedron) cap (union of its four vertex balls), by inclusion-exclusion over 15 subsets.

    This is the per-tetrahedron quantity of the CAST-style formula (only the tetrahedron's own atoms count).
    """
    V = np.asarray(vertices, float)
    r = np.asarray(radii, float)
    if V.shape != (4, 3) or r.shape != (4,):
        raise ValueError("four vertices and four radii required")
    planes = tetra_planes(V)
    total = 0.0
    for m in range(1, 5):
        for subset in itertools.combinations(range(4), m):
            idx = list(subset)
            total += (-1) ** (m + 1) * ball_polytope_intersection(V[idx], r[idx], planes)["volume"]
    return total


def tetra_free_volume_vertex_balls(vertices, radii):
    return tetra_volume(vertices) - tetra_vertex_ball_cover(vertices, radii)
