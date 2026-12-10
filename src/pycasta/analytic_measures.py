"""Exact volume and surface area of the intersection of balls (research code).

Method: V = (1/3) * sum_i integral over the sphere patch P_i of x.n dS, where P_i is the part of
sphere i inside all other balls. Patch boundaries are circular arcs. The vector integral of n is a
closed form (Stokes), the patch area uses the 1-form (1 - cos(phi)) d(lambda) with a pole chosen
away from every boundary arc, integrated with Gauss-Legendre panels (error ~1e-13).
Degenerate input (coincident centres, coincident circles) raises ValueError or is skipped explicitly.
"""
import math
import numpy as np

_GL_X, _GL_W = np.polynomial.legendre.leggauss(12)
_EPS = 1e-12


def _frame(a):
    t = np.array([1.0, 0.0, 0.0]) if abs(a[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = np.cross(t, a)
    u /= np.linalg.norm(u)
    return u, np.cross(a, u)


def _caps(i, c, r):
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
        a = d / dist
        if any(np.linalg.norm(a - b) < _EPS and abs(h - g) < _EPS for b, g in caps):
            continue
        caps.append((a, h))
    return caps


def _inside(n, caps, skip=None):
    return all(float(n @ a) >= h - _EPS for k, (a, h) in enumerate(caps) if k != skip)


def _arcs(caps):
    out = []
    for m, (a, h) in enumerate(caps):
        s = math.sqrt(max(0.0, 1.0 - h * h))
        u, v = _frame(a)
        cuts = [0.0, 2.0 * math.pi]
        dead = False
        for k, (b, g) in enumerate(caps):
            if k == m:
                continue
            P, Q = s * float(u @ b), s * float(v @ b)
            C = g - h * float(a @ b)
            R = math.hypot(P, Q)
            if R < 1e-15:
                dead = dead or (C > 0.0)
                continue
            q = C / R
            if q >= 1.0:
                dead = True
            elif q > -1.0:
                phi, w = math.atan2(Q, P), math.acos(q)
                cuts += [(phi - w) % (2.0 * math.pi), (phi + w) % (2.0 * math.pi)]
        if dead:
            continue
        cuts = sorted(cuts)
        for t0, t1 in zip(cuts[:-1], cuts[1:]):
            if t1 - t0 < 1e-13:
                continue
            tm = 0.5 * (t0 + t1)
            n = h * a + s * (math.cos(tm) * u + math.sin(tm) * v)
            if _inside(n, caps, skip=m):
                out.append((m, t0, t1))
    return out


def _pole(caps):
    rng = np.random.default_rng(7)
    best, best_d = None, -1.0
    for n in rng.normal(size=(400, 3)):
        n /= np.linalg.norm(n)
        d = min(min(abs(math.acos(max(-1, min(1, float(n @ a)))) - math.acos(h)),
                    abs(math.acos(max(-1, min(1, float(-n @ a)))) - math.acos(h))) for a, h in caps)
        if d > best_d:
            best, best_d = n, d
    return best


def _patch(i, c, r):
    """Return (unit-sphere area Omega, vector integral W) of patch P_i; None if empty."""
    caps = _caps(i, c, r)
    if caps is None:
        return 0.0, np.zeros(3)
    if not caps:
        return 4.0 * math.pi, np.zeros(3)
    arcs = _arcs(caps)
    if not arcs:
        probe = np.array([0.5773502691896258, 0.5773502691896258, 0.5773502691896258])
        probe = probe / np.linalg.norm(probe)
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
    omega = loop + (4.0 * math.pi if _inside(-N, caps) else 0.0)
    return omega, W


def ball_intersection(centers, radii):
    """Volume and boundary area of the intersection of balls (exact up to quadrature error)."""
    c = np.asarray(centers, float)
    r = np.asarray(radii, float)
    if c.ndim != 2 or c.shape[1] != 3 or len(c) != len(r) or len(r) == 0:
        raise ValueError("centers must be (n,3) and radii (n,)")
    if not (np.isfinite(c).all() and np.isfinite(r).all() and (r > 0).all()):
        raise ValueError("non-finite coordinates or non-positive radii")
    vol = area = 0.0
    for i in range(len(r)):
        omega, W = _patch(i, c, r)
        vol += (r[i] ** 3 * omega + r[i] ** 2 * float(c[i] @ W)) / 3.0
        area += r[i] ** 2 * omega
    return float(vol), float(area)
