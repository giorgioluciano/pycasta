"""One JSON report with the analytic measures of every region of a CAST run.

Per region: free volume and lining area (exact, all atoms, SA model, analytic_geometric), and per mouth the exact SA
free area plus the MS-like area and circumference with bare radii (analytic_mouth_ms, APPROXIMATE vs CASTp).
Inputs are the exact complex export, the manifest whose atomic_radii already include the probe, and results.json.
results.json is not modified.
"""
import argparse
import hashlib
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from pycasta2.analytic_geometric import mouth_geometric, region_geometric
from pycasta2.analytic_mouth_ms import mouth_ms

SCHEMA = "analytic-measures-v1"
NOTES = [
    "Free volume and lining area: exact, all atoms, solvent-accessible (SA) model with the supplied radii (probe included).",
    "free_area_sa_exact: |triangle| minus the union of all inflated balls inside the mouth triangles; CASTp SA mouth area is defined differently.",
    "area_ms_approx and circumference_ms_approx: bare radii (r - probe), only the triangle's own three atoms; approximate versus CASTp MS values.",
    "Only alpha = 0 is supported; molecular-surface pocket volume/area are not computed.",
    "Not certified equivalent to the 1998 CAST program or to the CASTp server.",
]


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def report_from_data(cells, K, xyz, radii, probe, regions, meta=None, workers=1):
    cells = np.asarray(cells, dtype=int)
    xyz, radii = np.asarray(xyz, float), np.asarray(radii, float)
    if not (np.isfinite(probe) and probe >= 0.0):
        raise ValueError("probe must be finite and non-negative")
    base = radii - probe
    if not (np.isfinite(radii).all() and (base > 0).all()):
        raise ValueError("invalid radii or probe not smaller than every radius")
    out = []
    for reg in regions:
        ids = list(reg["tetra_indices"])
        row = region_geometric(cells, K, xyz, radii, ids, workers)
        item = {"region_id": reg["region_id"], "classification": reg.get("classification"),
                "tetrahedra": row["tetrahedra"], "support_volume_A3": row["support_volume_A3"],
                "free_volume_A3": row["free_volume_geometric_A3"], "lining_area_A2": row["lining_area_geometric_A2"],
                "mouths": []}
        for k, mo in enumerate(reg.get("mouths", [])):
            sa = mouth_geometric(mo["triangles"], K, xyz, radii, workers)
            ms = mouth_ms(mo["triangles"], xyz, base)
            item["mouths"].append({"mouth": k, "triangles": sa["triangles"], "triangle_area_A2": sa["triangle_area_A2"],
                                   "free_area_sa_exact_A2": sa["mouth_free_area_geometric_A2"],
                                   "area_ms_approx_A2": ms["mouth_area_ms_A2"],
                                   "circumference_ms_approx_A": ms["circumference_ms_A"]})
        item["n_mouths"] = len(item["mouths"])
        out.append(item)
    order = sorted(range(len(out)), key=lambda i: -out[i]["free_volume_A3"])
    for rank, i in enumerate(order, 1):
        out[i]["rank_by_free_volume"] = rank
    report = {"schema": SCHEMA, "probe_radius_A": probe, "n_atoms": int(len(radii)), "n_regions": len(out),
              "regions": out, "notes": NOTES}
    if meta:
        report["provenance"] = meta
    return report


def _load(complex_path, manifest_path):
    from pycasta2 import cast_alpha
    from pycasta2.analytic_union import check_export
    g, m = cast_alpha.load(complex_path), cast_alpha.load(manifest_path)
    check_export(g, m)
    _, K = cast_alpha.alpha_sets(g)
    cells = np.asarray(g["cells_idx"], dtype=int)
    xyz, radii = np.asarray(m["coordinates"], float), np.asarray(m["atomic_radii"], float)
    if not (np.isfinite(xyz).all() and np.isfinite(radii).all() and (radii > 0).all()):
        raise ValueError("Invalid coordinates/radii")
    meta = {"input_sha256": m.get("input_sha256"), "alpha_squared": m.get("alpha_squared"),
            "radius_assignment": m.get("radius_assignment"), "model_note": m.get("model_note")}
    return cells, K, xyz, radii, meta


def build_report(complex_path, manifest_path, results_path, probe, workers=1):
    cells, K, xyz, radii, meta = _load(complex_path, manifest_path)
    res = json.loads(Path(results_path).read_text(encoding="utf-8-sig"))
    regions = res["regions"]
    for reg in regions:
        ids = list(reg["tetra_indices"])
        if ids and (min(ids) < 0 or max(ids) >= len(cells)):
            raise ValueError("tetrahedron index outside the complex")
    meta = dict(meta or {})
    meta.update({"complex_sha256": _sha(complex_path), "manifest_sha256": _sha(manifest_path),
                 "results_sha256": _sha(results_path), "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds")})
    return report_from_data(cells, K, xyz, radii, probe, regions, meta, workers)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("complex")
    ap.add_argument("manifest")
    ap.add_argument("results")
    ap.add_argument("--probe", type=float, required=True, help="probe already included in the manifest radii")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    ap.add_argument("--out", help="default: analytic_measures.json next to results.json")
    args = ap.parse_args(argv)
    report = build_report(args.complex, args.manifest, args.results, args.probe, args.workers)
    out = Path(args.out) if args.out else Path(args.results).with_name("analytic_measures.json")
    out.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print("region  class              tet  free volume A^3  lining A^2  mouths")
    for r in sorted(report["regions"], key=lambda r: r["rank_by_free_volume"]):
        mouths = "; ".join("tri=%d SAfree=%.2f MSarea~%.2f MScirc~%.2f" % (m["triangles"], m["free_area_sa_exact_A2"], m["area_ms_approx_A2"], m["circumference_ms_approx_A"]) for m in r["mouths"])
        print("%6d  %-17s %4d %15.3f %11.2f  %s" % (r["region_id"], r["classification"], r["tetrahedra"], r["free_volume_A3"], r["lining_area_A2"], mouths or "-"))
    print("written:", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
