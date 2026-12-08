import sys, hashlib
from pathlib import Path
from collections import defaultdict
import numpy as np

def xyz(l):
    return (float(l[30:38]), float(l[38:46]), float(l[46:54]))

def key(p):
    c = "".join(l[30:54] for l in open(p) if l.startswith("ATOM"))
    return hashlib.md5(c.encode()).hexdigest()

rec_dir, lig_dir, res_dir = sys.argv[1:4]
codes = sys.argv[4:]
recs = {key(p): p.name.replace("_receptor.pdb", "") for p in Path(rec_dir).glob("*_receptor.pdb")}
done = set()
for poc in sorted(Path(res_dir).rglob("*.poc")):
    pdb = poc.with_suffix(".pdb")
    code = recs.get(key(pdb)) if pdb.exists() else None
    if code not in codes or code in done:
        continue
    done.add(code)
    lig = np.array([xyz(l) for l in open(Path(lig_dir) / (code + ".pdb"))
                    if l.startswith("HETATM") and l[17:20] == "LIG"])
    pk = defaultdict(dict)
    for l in open(poc):
        if l.startswith("ATOM"):
            pk[int(l.split()[-2])][(l[6:11], l[12:16], l[22:26])] = xyz(l)
    info = {}
    f = poc.with_suffix(".pocInfo")
    if f.exists():
        for l in open(f):
            t = l.split()
            if t and t[0] == "POC:" and t[2] != "ID":
                info[int(t[2])] = (t[5], t[6])
    print("==", code, "ligand atoms:", len(lig))
    print("id  n_atoms  area  volume  min_dist  lig_atoms<=4A")
    for pid in sorted(pk):
        P = np.array(list(pk[pid].values()))
        d = np.linalg.norm(P[:, None, :] - lig[None, :, :], axis=2)
        a, v = info.get(pid, ("?", "?"))
        print("%2d  %7d  %s  %s  %8.2f  %13d" % (pid, len(P), a, v, d.min(), int((d.min(axis=0) <= 4.0).sum())))
