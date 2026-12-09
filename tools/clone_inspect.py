import sys, json
from pathlib import Path
import numpy as np
from pycasta2 import batch_pycasta as bp

out_dir, pdb_dir = Path(sys.argv[1]), Path(sys.argv[2])
for pid in sys.argv[3:]:
    d = out_dir / pid
    st = json.loads((d / "batch_status.json").read_text(encoding="utf-8"))
    cells = np.asarray(json.loads(Path(st["complex"]).read_text(encoding="utf-8-sig"))["cells_idx"], int)
    xyz = np.asarray(json.loads(Path(st["manifest"]).read_text(encoding="utf-8-sig"))["coordinates"], float)
    regions = [r for r in json.loads(Path(st["results"]).read_text(encoding="utf-8-sig"))["regions"]
               if r.get("tetra_indices")]
    lig = bp.parse_ligands((pdb_dir / (pid + ".pdb")).read_text(encoding="utf-8", errors="replace"))[0]["xyz"]
    info = []
    for i, r in enumerate(regions, 1):
        center, vol = bp.region_stats(cells, xyz, r)
        atoms = np.unique(cells[np.asarray(r["tetra_indices"], int)])
        dm = np.linalg.norm(xyz[atoms][:, None, :] - lig[None, :, :], axis=2)
        info.append([i, vol, len(atoms), float(dm.min()), int((dm.min(axis=0) <= 4.0).sum())])
    order = sorted(range(len(info)), key=lambda k: -info[k][1])
    for rk, k in enumerate(order, 1):
        info[k].append(rk)
    print("==", pid, "ligand atoms:", len(lig), "regions:", len(info))
    print("support_id  vol_rank  n_atoms  tetvol  min_dist  lig_atoms<=4A")
    for row in sorted(info, key=lambda r: r[5]):
        if row[5] <= 8 or row[4] > 0:
            print("%10d  %8d  %7d  %6.1f  %8.2f  %13d" % (row[0], row[5], row[2], row[1], row[3], row[4]))
