import csv, json, sys, time
from pathlib import Path
import numpy as np
from pycasta2 import batch_pycasta as bp
from pycasta2.analytic_polytope import tetra_vertex_ball_cover, tetra_volume

out_dir, pdb_dir, out_csv = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
only = set(sys.argv[4:])
thr = 4.0
load = lambda p: json.loads(Path(p).read_text(encoding="utf-8-sig"))


def mind(a, b):
    return float(np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2).min())


rows, t0 = [], time.time()
for d in sorted(p for p in out_dir.iterdir() if (p / "batch_status.json").is_file()):
    pid = d.name
    if only and pid not in only:
        continue
    st = load(d / "batch_status.json")
    cells = np.asarray(load(st["complex"])["cells_idx"], int)
    man = load(st["manifest"])
    xyz = np.asarray(man["coordinates"], float)
    radii = np.asarray(man["atomic_radii"], float)
    regions = [r for r in load(st["results"])["regions"] if r.get("tetra_indices")]
    info = []
    for r in regions:
        center, vol = bp.region_stats(cells, xyz, r)
        ids = [int(i) for i in r["tetra_indices"]]
        cf = sum(tetra_volume(xyz[cells[i]]) - tetra_vertex_ball_cover(xyz[cells[i]], radii[cells[i]]) for i in ids)
        info.append((center, vol, cf, xyz[np.unique(cells[ids])]))
    idx = list(range(len(info)))
    orders = {"support": idx,
              "tetvol": sorted(idx, key=lambda i: -info[i][1]),
              "analytic": sorted(idx, key=lambda i: -info[i][2])}
    lig = bp.parse_ligands((pdb_dir / (pid + ".pdb")).read_text(encoding="utf-8", errors="replace"))[0]
    dc = [float(np.linalg.norm(lig["xyz"] - c, axis=1).min()) for c, _, _, _ in info]
    dk = [mind(a, lig["xyz"]) for _, _, _, a in info]
    row = {"pdb": pid, "ligand": lig["name"], "ligand_atoms": len(lig["xyz"]), "n_regions": len(info)}
    for name, order in orders.items():
        row["dca_" + name] = bp.dca_rank(order, dc, thr)
        row["contact_" + name] = bp.dca_rank(order, dk, thr)
    rows.append(row)
    print(pid, "regions", len(info), "contact support/tetvol/analytic:",
          row["contact_support"], row["contact_tetvol"], row["contact_analytic"], "[%.0fs]" % (time.time() - t0), flush=True)
    if 0 < len(only) <= 4:
        print("  analytic_rank  support_id  n_atoms  cast_free  min_dist")
        for rk, k in enumerate(orders["analytic"][:8], 1):
            print("  %13d  %10d  %7d  %9.1f  %8.2f" % (rk, k + 1, len(info[k][3]), info[k][2], dk[k]))

keys = list(rows[0].keys())
with open(out_csv, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=keys)
    w.writeheader()
    w.writerows(rows)
n = len(rows)
for k in keys[4:]:
    hits = [r[k] for r in rows]
    print("%-18s" % k, "  ".join("top-%d %d/%d (%.1f%%)" % (t, sum(1 for h in hits if h and h <= t), n,
          100.0 * sum(1 for h in hits if h and h <= t) / n) for t in (1, 3, 5)))
