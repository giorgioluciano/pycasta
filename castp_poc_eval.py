import sys
from collections import defaultdict
import numpy as np

def xyz(l):
    return (float(l[30:38]), float(l[38:46]), float(l[46:54]))

poc = defaultdict(dict)
for l in open(sys.argv[1]):
    if l.startswith("ATOM"):
        t = l.split()
        poc[int(t[-2])][(l[6:11], l[12:16], l[22:26])] = xyz(l)

lig = np.array([xyz(l) for l in open(sys.argv[2])
                if l.startswith("HETATM") and l[17:20] == "LIG"])
print("ligand atoms:", len(lig), " pockets:", len(poc))

rows = []
for pid, atoms in sorted(poc.items()):
    P = np.array(list(atoms.values()))
    d = np.linalg.norm(P[:, None, :] - lig[None, :, :], axis=2)
    cen = P.mean(axis=0)
    rows.append((pid, len(P), d.min(), int((d.min(axis=0) <= 4.0).sum()),
                 np.linalg.norm(lig - cen, axis=1).min()))

print("id  n_atoms  min_dist  lig_atoms<=4A  centroid_dist")
for r in rows:
    print("%2d  %7d  %8.2f  %13d  %13.2f" % r)

by_id = [r for r in rows if r[2] <= 4.0]
print("first hit by CASTp id:", by_id[0][0] if by_id else None)
by_size = sorted(rows, key=lambda r: -r[1])
hit = [i + 1 for i, r in enumerate(by_size) if r[2] <= 4.0]
print("first hit by atom count rank:", hit[0] if hit else None)
