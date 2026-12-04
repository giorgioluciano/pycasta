
"""Compare pocket/cavity regions across runs of the same PDB by the atoms that line them.

Atom indices are the input-atom indices (stable across radius models), so regions can be matched
by Jaccard overlap of their atom sets even when the triangulations differ.
"""
import argparse, json, sys
from pathlib import Path


def load_run(folder):
    folder = Path(folder)
    cx = folder / "cast_complex_all_dims.json"
    res = sorted(folder.glob("alpha_results/*/results.json"))
    if not cx.is_file() or not res:
        raise SystemExit("run incompleta: " + str(folder))
    g = json.loads(cx.read_text(encoding="utf-8-sig"))
    r = json.loads(res[-1].read_text(encoding="utf-8-sig"))
    cells = g["cells_idx"]
    regions = []
    for reg in r["regions"]:
        atoms = set()
        for t in reg["tetra_indices"]:
            atoms.update(cells[t])
        regions.append({"id": reg["region_id"], "cls": reg["classification"], "tetra": len(reg["tetra_indices"]),
                        "mouths": reg["n_mouths"], "atoms": atoms,
                        "support": reg.get("tetrahedral_support_volume_A3"),
                        "mc": reg.get("free_volume_mc_A3")})
    return regions


def jaccard(a, b):
    return len(a & b) / len(a | b) if (a or b) else 1.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", nargs="+", required=True)
    ap.add_argument("--labels", nargs="+")
    ap.add_argument("--min-tetra", type=int, default=1)
    a = ap.parse_args()
    labels = a.labels or [Path(x).name for x in a.runs]
    if len(labels) != len(a.runs):
        raise SystemExit("--labels deve avere tanti elementi quanti --runs")
    runs = [[r for r in load_run(f) if r["tetra"] >= a.min_tetra] for f in a.runs]
    for lab, regs in zip(labels, runs):
        print("== %s: %d regioni (min %d tetraedri)" % (lab, len(regs), a.min_tetra))
        for r in sorted(regs, key=lambda r: -r["tetra"]):
            mc = "" if r["mc"] is None else " mc=%.3f" % r["mc"]
            print("   id=%-3d %-16s tetra=%-3d atomi=%-3d bocche=%d%s" % (r["id"], r["cls"], r["tetra"], len(r["atoms"]), r["mouths"], mc))
    base_lab, base = labels[0], runs[0]
    for lab, regs in zip(labels[1:], runs[1:]):
        print("== corrispondenze %s -> %s (Jaccard sugli atomi)" % (base_lab, lab))
        for r in sorted(base, key=lambda r: -r["tetra"]):
            best = max(regs, key=lambda s: jaccard(r["atoms"], s["atoms"]), default=None)
            if best is None:
                print("   %s id=%d: nessuna regione" % (base_lab, r["id"]))
                continue
            j = jaccard(r["atoms"], best["atoms"])
            print("   %s id=%-3d (%s, %d tetra) -> %s id=%-3d (%s, %d tetra) J=%.2f" % (
                base_lab, r["id"], r["cls"], r["tetra"], lab, best["id"], best["cls"], best["tetra"], j))
    return 0


if __name__ == "__main__":
    sys.exit(main())
