import csv, sys

cl = {r["pdb"]: r for r in csv.DictReader(open(sys.argv[1]))}
ca = {r["pdb"]: r for r in csv.DictReader(open(sys.argv[2]))}
common = sorted(set(cl) & set(ca))


def rk(v):
    return int(v) if v not in ("", None, "None") else None


cols = {"contatto": ("contact_support", "rank_atom_contact"), "centroide": ("dca_support", "rank_centroid"), "contatto-vol": ("contact_tetvol", "rank_atom_contact"), "centroide-vol": ("dca_tetvol", "rank_centroid"), "contatto-an": ("contact_analytic", "rank_atom_contact"), "centroide-an": ("dca_analytic", "rank_centroid")}
print("common structures:", len(common))
for name, (a, b) in cols.items():
    for label, d, col in (("clone", cl, a), ("CASTp", ca, b)):
        r = [rk(d[p][col]) for p in common]
        print("%-9s %-6s" % (name, label), "  ".join(
            "top-%d %d/%d (%.1f%%)" % (k, sum(1 for x in r if x and x <= k), len(r),
                                       100.0 * sum(1 for x in r if x and x <= k) / len(r)) for k in (1, 3, 5)))
print("\npdb clone castp  (rango col contatto, solo differenze)")
for p in common:
    x, y = rk(cl[p]["contact_support"]), rk(ca[p]["rank_atom_contact"])
    if x != y:
        print(p, x, y)
