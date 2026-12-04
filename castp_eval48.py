import sys, csv, hashlib
from pathlib import Path
from collections import defaultdict
import numpy as np

def xyz(l):
    return (float(l[30:38]), float(l[38:46]), float(l[46:54]))

def key(p):
    c = "".join(l[30:54] for l in open(p) if l.startswith("ATOM"))
    return hashlib.md5(c.encode()).hexdigest()

rec_dir, lig_dir, res_dir, out_csv = sys.argv[1:5]
recs = {key(p): p.name.replace("_receptor.pdb", "") for p in Path(rec_dir).glob("*_receptor.pdb")}
rows, seen = [], set()
for poc in sorted(Path(res_dir).rglob("*.poc")):
    pdb = poc.with_suffix(".pdb")
    if not pdb.exists():
        print("no pdb next to", poc); continue
    code = recs.get(key(pdb))
    if code is None:
        print("unmatched", poc); continue
    if code in seen:
        print("duplicate", code, poc); continue
    seen.add(code)
    lig = np.array([xyz(l) for l in open(Path(lig_dir) / (code + ".pdb"))
                    if l.startswith("HETATM") and l[17:20] == "LIG"])
    pk = defaultdict(dict)
    for l in open(poc):
        if l.startswith("ATOM"):
            pk[int(l.split()[-2])][(l[6:11], l[12:16], l[22:26])] = xyz(l)
    res = []
    for pid in sorted(pk):
        P = np.array(list(pk[pid].values()))
        d = np.linalg.norm(P[:, None, :] - lig[None, :, :], axis=2).min()
        c = np.linalg.norm(lig - P.mean(axis=0), axis=1).min()
        res.append((pid, d, c))
    def first(i):
        for n, r in enumerate(res, 1):
            if r[i] <= 4.0:
                return n
        return ""
    vols = []
    info = poc.with_suffix(".pocInfo")
    if info.exists():
        for l in open(info):
            t = l.split()
            if t and t[0] == "POC:" and t[2] != "ID":
                vols.append(float(t[6]))
    ordered = all(vols[i] >= vols[i + 1] - 1e-9 for i in range(len(vols) - 1))
    rows.append(dict(pdb=code, n_pockets=len(res), ligand_atoms=len(lig),
                     rank_atom_contact=first(1), rank_centroid=first(2),
                     min_dist_best=round(min(r[1] for r in res), 2), id_follows_volume=ordered))

with open(out_csv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

n = len(rows)
print("matched structures:", n, "of", len(recs))
print("missing:", sorted(set(recs.values()) - seen))
for name in ("rank_atom_contact", "rank_centroid"):
    for k in (1, 3, 5):
        ok = sum(1 for r in rows if r[name] != "" and r[name] <= k)
        print("%-18s top-%d: %d/%d = %.1f%%" % (name, k, ok, n, 100.0 * ok / n))
print("IDs not ordered by volume:", [r["pdb"] for r in rows if not r["id_follows_volume"]])
