"""Compare castp_radii.protor_radius with the ProtOr/NucProt (Gerstein lab) residue/atom map.
Run from C:\github\pycasta:  python compare_protor_nucprot.py nucprot_protor_map.csv
Reports pairs where the radii differ; does not modify anything."""
import csv, sys
from pycasta2.castp_radii import protor_radius

path = sys.argv[1] if len(sys.argv) > 1 else "nucprot_protor_map.csv"
rows = [r for r in csv.DictReader(open(path, newline="", encoding="utf-8")) if r["group"] == "protein"]
bad, err, ok = [], [], 0
for r in rows:
    elem = r["atom"].lstrip("0123456789")[:1].upper()
    try:
        v = protor_radius(r["residue"], r["atom"], elem)
    except Exception as e:
        err.append((r["residue"], r["atom"], r["type"], r["radius_A"], type(e).__name__ + ": " + str(e)[:60]))
        continue
    if abs(float(v) - float(r["radius_A"])) > 1e-6:
        bad.append((r["residue"], r["atom"], r["type"], r["radius_A"], v))
    else:
        ok += 1
print("pairs checked:", len(rows), "equal:", ok, "different:", len(bad), "errors:", len(err))
for b in bad: print("DIFF", *b)
for e in err: print("ERR ", *e)
