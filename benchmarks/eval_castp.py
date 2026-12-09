"""Score CASTpFold results (castp_real/<set>/<pdb>/j_*/*.poc, *.pocInfo) with the same ligand rule as eval_external:
a ligand is found at rank k if the k-th pocket is within the threshold of any of its atoms. CASTp gives no pocket
centre, so --mode centroid uses the centroid of the pocket atoms (or of the mouth atoms with --center mouth) and
--mode contact uses the closest pocket atom. Proteins without usable results count as misses."""
import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

from pycasta2 import batch_pycasta as bp

ORDERS = {"id": None, "vol_sa": "Vol_sa", "vol_ms": "Vol_ms", "area_sa": "Area_sa", "area_ms": "Area_ms"}


def find_job(folder):
    infos = sorted(Path(folder).glob("j_*/*.pocInfo"))
    if not infos:
        raise FileNotFoundError("no .pocInfo in " + str(folder))
    return infos[-1]


def read_info(path):
    header, rows = None, {}
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith("POC:"):
            continue
        parts = line[4:].split()
        if header is None:
            header = parts
            continue
        rec = dict(zip(header, parts))
        rows[int(rec["ID"])] = {k: float(v) for k, v in rec.items() if k not in ("Molecule",)}
    if not rows:
        raise ValueError("empty pocInfo " + str(path))
    return rows


def read_atoms(path):
    out = {}
    p = Path(path)
    if not p.is_file():
        return out
    for line in p.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        pid = int(line[66:].split()[0])
        out.setdefault(pid, []).append(xyz)
    return {k: np.asarray(v, float) for k, v in out.items()}


def load_pockets(folder, center):
    info_path = find_job(folder)
    info = read_info(info_path)
    stem = str(info_path)[:-len(".pocInfo")]
    poc = read_atoms(stem + ".poc")
    mouth = read_atoms(stem + ".mouth")
    pockets = []
    for pid in sorted(info):
        atoms = poc.get(pid)
        if atoms is None or not len(atoms):
            continue
        ref = mouth.get(pid, atoms) if center == "mouth" else atoms
        pockets.append({"id": pid, "atoms": atoms, "center": ref.mean(axis=0), **{k: info[pid][k] for k in info[pid]}})
    if not pockets:
        raise ValueError("no pockets with atoms in " + str(folder))
    return pockets


def order_for(pockets, name):
    idx = list(range(len(pockets)))
    if ORDERS[name] is None:
        return sorted(idx, key=lambda i: pockets[i]["id"])
    return sorted(idx, key=lambda i: (-pockets[i][ORDERS[name]], pockets[i]["id"]))


def evaluate(pdb_text, pockets, label, mode, threshold, min_atoms):
    orders = {n: order_for(pockets, n) for n in ORDERS}
    out = []
    for lig in bp.parse_ligands(pdb_text, min_atoms):
        if mode == "centroid":
            dists = [float(np.min(np.linalg.norm(lig["xyz"] - p["center"], axis=1))) for p in pockets]
        else:
            dists = [float(np.min(np.linalg.norm(lig["xyz"][:, None, :] - p["atoms"][None, :, :], axis=2))) for p in pockets]
        row = {"ligand": lig["name"], "ligand_atoms": len(lig["xyz"]), "n_pockets": len(pockets),
               "min_dca_A": min(dists) if dists else None}
        for name, order in orders.items():
            row["rank_%s_%s" % (label, name)] = bp.dca_rank(order, dists, threshold)
        out.append(row)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", type=Path, required=True, help="folder with the PDB files (e.g. C:\\data\\coach420)")
    ap.add_argument("--castp-dir", type=Path, required=True, help="e.g. C:\\data\\castp_real\\coach420_prot")
    ap.add_argument("--label", default="castp")
    ap.add_argument("--mode", choices=("centroid", "contact"), default="centroid")
    ap.add_argument("--center", choices=("atoms", "mouth"), default="atoms")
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
        status, rows = "ok", None
        try:
            pockets = load_pockets(args.castp_dir / pdb.stem, args.center)
            rows = evaluate(text, pockets, args.label, args.mode, args.threshold, args.min_ligand_atoms)
        except (OSError, KeyError, ValueError) as exc:
            status = "failed"
            print("FAILED", pdb.stem, exc, file=sys.stderr)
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
    summary["settings"] = {"label": args.label, "castp_dir": str(args.castp_dir), "mode": args.mode, "center": args.center,
                           "threshold_A": args.threshold, "min_ligand_atoms": args.min_ligand_atoms}
    (args.out / "method_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
