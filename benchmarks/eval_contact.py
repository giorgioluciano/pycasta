import csv
import json
import sys
from pathlib import Path

import numpy as np

from pycasta2 import batch_pycasta as bp

out_dir, pdb_dir = Path(sys.argv[1]), Path(sys.argv[2])
thr = float(sys.argv[3]) if len(sys.argv) > 3 else 4.0


def mind(a, b):
    return float(np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2).min())


rows = []
for d in sorted(p for p in out_dir.iterdir() if (p / "batch_status.json").is_file()):
    pid = d.name
    pdb = pdb_dir / (pid + ".pdb")
    st = json.loads((d / "batch_status.json").read_text(encoding="utf-8"))
    cells = np.asarray(json.loads(Path(st["complex"]).read_text(encoding="utf-8-sig"))["cells_idx"], int)
    xyz = np.asarray(json.loads(Path(st["manifest"]).read_text(encoding="utf-8-sig"))["coordinates"], float)
    regions = [r for r in json.loads(Path(st["results"]).read_text(encoding="utf-8-sig"))["regions"]
               if r.get("tetra_indices")]
    info = []
    for r in regions:
        center, vol = bp.region_stats(cells, xyz, r)
        atoms = np.unique(cells[np.asarray(r["tetra_indices"], int)])
        info.append((center, vol, xyz[atoms]))
    idx = list(range(len(info)))
    orders = {"support": idx, "tetvol": sorted(idx, key=lambda i: -info[i][1])}
    for lig in bp.parse_ligands(pdb.read_text(encoding="utf-8", errors="replace")):
        dc = [float(np.linalg.norm(lig["xyz"] - c, axis=1).min()) for c, _, _ in info]
        dk = [mind(a, lig["xyz"]) for _, _, a in info]
        row = {"pdb": pid, "ligand": lig["name"], "ligand_atoms": len(lig["xyz"]), "n_regions": len(info)}
        for name, order in orders.items():
            row["dca_" + name] = bp.dca_rank(order, dc, thr)
            row["contact_" + name] = bp.dca_rank(order, dk, thr)
        rows.append(row)

keys = list(rows[0].keys())
with open(out_dir / "contact_eval.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=keys)
    w.writeheader()
    w.writerows(rows)

n = len(rows)
print("ligands:", n, "threshold:", thr)
for k in keys[4:]:
    hits = [r[k] for r in rows]
    print("%-16s" % k, "  ".join("top-%d %d/%d (%.1f%%)" % (t, sum(1 for h in hits if h and h <= t), n,
          100.0 * sum(1 for h in hits if h and h <= t) / n) for t in (1, 3, 5)))
print("\nstrutture dove cambia il rango support (dca -> contatto):")
for r in rows:
    if r["dca_support"] != r["contact_support"]:
        print(r["pdb"], r["dca_support"], "->", r["contact_support"])