"""Export per-region features and region-ligand distances from finished batch runs (read-only)."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

from pycasta2.batch_pycasta import parse_ligands, region_stats

SALT = "pycasta-split-v1"


def split_of(pdb_id, salt=SALT):
    h = hashlib.sha256((salt + pdb_id.lower()).encode()).digest()
    return "dev" if h[0] % 2 == 0 else "test"


def scalar_fields(region):
    return {k: v for k, v in region.items() if isinstance(v, (int, float, str, bool)) or v is None}


def export_one(pdb, status, pdb_text, min_atoms):
    cells = np.asarray(json.loads(Path(status["complex"]).read_text(encoding="utf-8-sig"))["cells_idx"], int)
    xyz = np.asarray(json.loads(Path(status["manifest"]).read_text(encoding="utf-8-sig"))["coordinates"], float)
    regions = [r for r in json.loads(Path(status["results"]).read_text(encoding="utf-8-sig"))["regions"]
               if len(r.get("tetra_indices", [])) > 0]
    ligands = parse_ligands(pdb_text, min_atoms)
    reg_rows, dca_rows = [], []
    for r in regions:
        center, vol = region_stats(cells, xyz, r)
        tet = cells[np.asarray(r["tetra_indices"], int)]
        row = scalar_fields(r)
        row.update(pdb=pdb, split=split_of(pdb), n_tetra=int(len(tet)), n_lining_atoms=int(np.unique(tet).size),
                   tetvol=vol, center_x=float(center[0]), center_y=float(center[1]), center_z=float(center[2]))
        reg_rows.append(row)
        for lig in ligands:
            d = float(np.min(np.linalg.norm(lig["xyz"] - center, axis=1)))
            dca_rows.append({"pdb": pdb, "region_id": r["region_id"], "ligand": lig["name"],
                             "ligand_atoms": int(len(lig["xyz"])), "dca_A": d})
    return reg_rows, dca_rows


def write_csv(path, rows, first):
    names = list(first)
    for row in rows:
        for k in row:
            if k not in names:
                names.append(k)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=names, restval="")
        w.writeheader()
        w.writerows(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--batch-dir", required=True)
    ap.add_argument("--pdb-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-ligand-atoms", type=int, default=6)
    args = ap.parse_args(argv)
    pdbs = {p.stem.lower(): p for p in Path(args.pdb_dir).glob("*.pdb")}
    reg_all, dca_all, skipped, done = [], [], [], []
    for sp in sorted(Path(args.batch_dir).glob("*/batch_status.json")):
        status = json.loads(sp.read_text(encoding="utf-8"))
        pdb = status["pdb"]
        if status.get("status") != "ok" or pdb not in pdbs:
            skipped.append(pdb)
            continue
        text = pdbs[pdb].read_text(encoding="utf-8", errors="replace")
        r, d = export_one(pdb, status, text, args.min_ligand_atoms)
        reg_all += r
        dca_all += d
        done.append(pdb)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    write_csv(out / "batch_regions.csv", reg_all, ["pdb", "split", "region_id"])
    write_csv(out / "batch_region_dca.csv", dca_all, ["pdb", "region_id", "ligand", "ligand_atoms", "dca_A"])
    print(json.dumps({"proteins_exported": len(done), "skipped": skipped, "regions": len(reg_all),
                      "region_ligand_pairs": len(dca_all),
                      "dev_proteins": sum(split_of(p) == "dev" for p in done),
                      "test_proteins": sum(split_of(p) == "test" for p in done)}, indent=2))


if __name__ == "__main__":
    main()
