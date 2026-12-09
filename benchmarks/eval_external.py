"""Score the predictions of another method (P2Rank CSV layout of the COACH420 folder) with the same ligand rule and
DCA metric as batch_pycasta: a ligand is found at rank k if the k-th predicted centre is within the threshold of any of
its atoms. Proteins without a prediction file count as misses."""
import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

from pycasta2 import batch_pycasta as bp


def read_centers(csv_path):
    rows = []
    with open(csv_path, newline="", encoding="utf-8-sig") as fh:
        for raw in csv.DictReader(fh):
            r = {k.strip(): (v or "").strip() for k, v in raw.items() if k}
            rows.append((int(r["rank"]), np.array([float(r["center_x"]), float(r["center_y"]), float(r["center_z"])])))
    rows.sort(key=lambda x: x[0])
    return [c for _, c in rows]


def evaluate(pdb_text, centers, label, threshold=4.0, min_atoms=6):
    out = []
    for lig in bp.parse_ligands(pdb_text, min_atoms):
        dists = [float(np.min(np.linalg.norm(lig["xyz"] - c, axis=1))) for c in centers]
        rank = next((i for i, d in enumerate(dists, 1) if d <= threshold), None)
        out.append({"ligand": lig["name"], "ligand_atoms": len(lig["xyz"]), "n_pockets": len(centers),
                    "min_dca_A": min(dists) if dists else None, "rank_" + label: rank})
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", type=Path, required=True, help="folder with the PDB files (e.g. C:\\data\\coach420)")
    ap.add_argument("--method-dir", default="p2rank", help="sub-folder with <name>.pdb_predictions.csv files")
    ap.add_argument("--label", default="p2rank")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--threshold", type=float, default=4.0)
    ap.add_argument("--min-ligand-atoms", type=int, default=6)
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args(argv)
    pdbs = sorted(args.root.glob("*.pdb"))
    if args.limit:
        pdbs = pdbs[:args.limit]
    if not pdbs:
        ap.error("no PDB files found")
    run_rows, ligand_rows = [], []
    for pdb in pdbs:
        pid = pdb.stem.lower()
        text = pdb.read_text(encoding="utf-8", errors="replace")
        pred = args.root / args.method_dir / (pdb.name + "_predictions.csv")
        status, rows = "ok", None
        try:
            rows = evaluate(text, read_centers(pred), args.label, args.threshold, args.min_ligand_atoms)
        except (OSError, KeyError, ValueError) as exc:
            status = "failed"
        if rows is None:
            rows = [{"ligand": l["name"], "ligand_atoms": len(l["xyz"])} for l in bp.parse_ligands(text, args.min_ligand_atoms)]
        for r in rows:
            r.update(pdb=pid, run_status=status)
            ligand_rows.append(r)
        run_rows.append({"pdb": pid, "status": status, "n_ligands": len(rows)})
    args.out.mkdir(parents=True, exist_ok=True)
    for name, rows in (("method_runs.csv", run_rows), ("method_ligands.csv", ligand_rows)):
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(args.out / name, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
    summary = bp.summarize(ligand_rows, run_rows)
    summary["settings"] = {"label": args.label, "method_dir": args.method_dir, "threshold_A": args.threshold,
                           "min_ligand_atoms": args.min_ligand_atoms}
    (args.out / "method_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
