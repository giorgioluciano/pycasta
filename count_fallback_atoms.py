r"""Count atoms that receive the per-element default radius (not in the ProtOr residue/atom map) in a set of PDB files.
Usage:  python count_fallback_atoms.py --pdb-dir C:\data\coach420 --map nucprot_protor_map.csv [--list codes.txt] [--out fallback.csv]
Rules mirror castp_protor: ATOM records only, first alt-loc, hydrogens skipped, first MODEL only. Reports per structure and per (residue, atom)."""
import argparse, csv
from collections import Counter
from pathlib import Path


def atoms(path):
    seen_model = False
    for line in Path(path).read_text(errors="ignore").splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith("ATOM"):
            continue
        alt = line[16:17]
        if alt not in (" ", "A", "1"):
            continue
        name, res = line[12:16].strip(), line[17:20].strip()
        elem = (line[76:78].strip() or name.lstrip("0123456789")[:1]).upper()
        if elem in ("H", "D"):
            continue
        yield res, name, elem


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb-dir", required=True); ap.add_argument("--map", required=True)
    ap.add_argument("--list"); ap.add_argument("--out", default="fallback_atoms.csv")
    a = ap.parse_args()
    known = {(r["residue"], r["atom"]) for r in csv.DictReader(open(a.map, encoding="utf-8")) if r["group"] == "protein"}
    files = sorted(Path(a.pdb_dir).glob("*.pdb"))
    if a.list:
        want = {x.strip().lower() for x in open(a.list) if x.strip()}
        files = [f for f in files if f.stem.lower() in want]
    per, kinds, total = [], Counter(), 0
    for f in files:
        n = fb = 0
        for res, name, elem in atoms(f):
            n += 1; total += 1
            if (res, name) not in known and (res, name.replace("OXT", "O")) not in known:
                fb += 1; kinds[(res, name, elem)] += 1
        per.append((f.stem, n, fb))
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["pdb", "atoms", "fallback_atoms"]); w.writerows(per)
    fbt = sum(p[2] for p in per)
    print("structures: %d, atoms: %d, per-element fallback: %d (%.3f%%)" % (len(per), total, fbt, 100.0 * fbt / max(total, 1)))
    print("structures with fallback atoms:", sum(1 for p in per if p[2]))
    for (res, name, elem), c in kinds.most_common(15):
        print("  %-4s %-4s %s %d" % (res, name, elem, c))


if __name__ == "__main__":
    main()
