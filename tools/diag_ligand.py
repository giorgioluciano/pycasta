"""Diagnostic: which regions sit around each ligand (diagnostic tool)."""
import json
import sys
from pathlib import Path

import numpy as np

from pycasta2 import batch_pycasta as bp

out_dir, pid, pdb = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
st = json.loads((out_dir / pid / "batch_status.json").read_text(encoding="utf-8"))
cells = np.asarray(json.loads(Path(st["complex"]).read_text(encoding="utf-8-sig"))["cells_idx"], int)
xyz = np.asarray(json.loads(Path(st["manifest"]).read_text(encoding="utf-8-sig"))["coordinates"], float)
regions = json.loads(Path(st["results"]).read_text(encoding="utf-8-sig"))["regions"]
meas_path = Path(st["results"]).with_name("analytic_measures.json")
fv = {r["region_id"]: r for r in json.loads(meas_path.read_text(encoding="utf-8"))["regions"]} if meas_path.is_file() else {}
for lig in bp.parse_ligands(pdb.read_text(encoding="utf-8", errors="replace")):
    print("\n%s (%d atoms)" % (lig["name"], len(lig["xyz"])))
    print("region class      tet  freeVol rankFV  dCenter  atoms<=4.5A/regionAtoms")
    rows = []
    for r in regions:
        ids = r.get("tetra_indices", [])
        if not ids:
            continue
        center, _ = bp.region_stats(cells, xyz, r)
        atoms = np.unique(cells[ids])
        d = np.linalg.norm(xyz[atoms][:, None, :] - lig["xyz"][None, :, :], axis=2).min(axis=1)
        m = fv.get(r["region_id"], {})
        rows.append((r["region_id"], str(r.get("classification")), len(ids), m.get("free_volume_A3", float("nan")),
                     m.get("rank_by_free_volume", -1), float(np.linalg.norm(lig["xyz"] - center, axis=1).min()),
                     int((d <= 4.5).sum()), len(atoms)))
    rows.sort(key=lambda x: -x[6])
    for x in rows[:8]:
        print("%6d %-9s %4d %8.2f %6d %8.2f  %5d/%d" % x)
