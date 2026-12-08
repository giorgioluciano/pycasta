"""Free volume of CAST regions: CAST-style (own vertex balls only) versus all-atom Monte Carlo.

For every tetrahedron T of a region the CAST-style free volume is |T| - |T cap (union of its four vertex balls)|,
computed exactly by inclusion-exclusion with analytic_polytope. The same sample points give an all-atom estimate
of |T minus union of all balls| (the geometric free volume) and their difference, the volume that atoms outside the
tetrahedron's own vertices cover. This is a measure of the SA-type regions defined by the supplied radii. It is not
the molecular-surface volume, not a CAST-equivalence proof and says nothing about mouths.
"""
import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

from pycasta2.analytic_polytope import tetra_vertex_ball_cover, tetra_volume


def _covered_by_any(points, xyz, radii, tree, rmax):
    hits = tree.query_ball_point(points, rmax)
    lengths = np.fromiter((len(h) for h in hits), dtype=int, count=len(points))
    covered = np.zeros(len(points), dtype=bool)
    if lengths.sum():
        atom = np.concatenate([np.asarray(h, dtype=int) for h in hits if len(h)])
        sample = np.repeat(np.arange(len(points)), lengths)
        inside = np.sum((points[sample] - xyz[atom]) ** 2, axis=1) <= radii[atom] ** 2
        covered[np.unique(sample[inside])] = True
    return covered


def region_measures(cells, xyz, radii, tetra_ids, samples=4000, seed=0, tree=None, progress=None):
    from scipy.spatial import cKDTree
    cells = np.asarray(cells, dtype=int)
    xyz = np.asarray(xyz, float)
    radii = np.asarray(radii, float)
    if samples < 2:
        raise ValueError("samples must be at least 2")
    if len(cells) and (cells.min() < 0 or cells.max() >= len(xyz)):
        raise ValueError("atom index outside the manifest")
    tree = tree or cKDTree(xyz)
    rmax = float(radii.max())
    rng = np.random.default_rng(seed)
    support = cast_free = f4_sum = fa_sum = d_sum = 0.0
    v4 = va = vd = 0.0
    for count, i in enumerate(tetra_ids, 1):
        atoms = cells[i]
        V, r4 = xyz[atoms], radii[atoms]
        vt = tetra_volume(V)
        if not vt > 0.0:
            raise ValueError("zero-volume tetrahedron %d" % i)
        support += vt
        cast_free += vt - tetra_vertex_ball_cover(V, r4)
        p = rng.dirichlet(np.ones(4), samples) @ V
        cov4 = np.zeros(samples, dtype=bool)
        for vi, ri in zip(V, r4):
            cov4 |= ((p - vi) ** 2).sum(1) <= ri ** 2
        cova = _covered_by_any(p, xyz, radii, tree, rmax)
        f4, fa, dd = 1.0 - cov4.mean(), 1.0 - cova.mean(), float((cova & ~cov4).mean())
        f4_sum += vt * f4
        fa_sum += vt * fa
        d_sum += vt * dd
        v4 += vt ** 2 * f4 * (1.0 - f4) / samples
        va += vt ** 2 * fa * (1.0 - fa) / samples
        vd += vt ** 2 * dd * (1.0 - dd) / samples
        if progress and count % 20 == 0:
            progress(count, len(tetra_ids))
    se4, sea, sed = math.sqrt(v4), math.sqrt(va), math.sqrt(vd)
    return {"tetrahedra": len(tetra_ids), "support_volume_A3": support,
            "free_cast_analytic_A3": cast_free,
            "free_vertex_mc_A3": f4_sum, "free_vertex_mc_se": se4,
            "z_cast_vs_vertex_mc": (cast_free - f4_sum) / se4 if se4 > 0 else 0.0,
            "free_all_atoms_mc_A3": fa_sum, "free_all_atoms_mc_se": sea,
            "intrusion_A3": d_sum, "intrusion_se": sed,
            "intrusion_fraction_of_cast_free": d_sum / cast_free if cast_free > 0 else 0.0}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("complex")
    ap.add_argument("manifest")
    ap.add_argument("results")
    ap.add_argument("--samples", type=int, default=4000, help="MC points per tetrahedron")
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--json")
    args = ap.parse_args(argv)
    from pycasta2.analytic_union import check_export
    load = lambda p: json.loads(Path(p).read_text(encoding="utf-8-sig"))
    g, m, res = load(args.complex), load(args.manifest), load(args.results)
    check_export(g, m)
    cells, xyz, radii = np.asarray(g["cells_idx"], dtype=int), np.asarray(m["coordinates"], float), np.asarray(m["atomic_radii"], float)
    if not (np.isfinite(xyz).all() and np.isfinite(radii).all() and (radii > 0).all()):
        raise ValueError("Invalid coordinates/radii")
    from scipy.spatial import cKDTree
    tree = cKDTree(xyz)
    out, t0 = [], time.time()
    for reg in res["regions"]:
        ids = list(reg["tetra_indices"])
        if ids and (min(ids) < 0 or max(ids) >= len(cells)):
            raise ValueError("tetrahedron index outside the complex")
        meas = region_measures(cells, xyz, radii, ids, args.samples, args.seed + reg["region_id"], tree)
        meas.update({"region_id": reg["region_id"], "classification": reg.get("classification"), "n_mouths": reg.get("n_mouths")})
        out.append(meas)
        print("region %2d %-17s mouths=%s tet=%4d support=%9.2f cast=%9.3f vertexMC=%9.3f+-%.3f z=%+.2f all=%9.3f+-%.3f intrusion=%8.3f (%.1f%% of cast) [%.0fs]" % (
            meas["region_id"], meas["classification"], meas["n_mouths"], meas["tetrahedra"], meas["support_volume_A3"],
            meas["free_cast_analytic_A3"], meas["free_vertex_mc_A3"], meas["free_vertex_mc_se"], meas["z_cast_vs_vertex_mc"],
            meas["free_all_atoms_mc_A3"], meas["free_all_atoms_mc_se"], meas["intrusion_A3"],
            100.0 * meas["intrusion_fraction_of_cast_free"], time.time() - t0), flush=True)
    if args.json:
        Path(args.json).write_text(json.dumps({"regions": out, "samples_per_tetrahedron": args.samples}, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
