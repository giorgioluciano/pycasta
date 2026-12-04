import csv
from pathlib import Path
from itertools import permutations
import numpy as np

ROOT = Path(r"C:\data\huang48")
BOUND = ROOT / "bound_prep"
UNB = ROOT / "unbound"
DST = ROOT / "unbound_prep"
WATER = {"HOH", "WAT", "DOD"}
AA = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
      "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
      "TYR": "Y", "VAL": "V"}


def parse(path):
    atoms = []
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM", "HETATM")) or len(line) < 54:
            continue
        line = line.ljust(80)
        name = line[12:16].strip()
        el = line[76:78].strip() or name.lstrip("0123456789")[:1]
        res = line[17:20].strip()
        if line[16] not in (" ", "A") or el.upper() in ("H", "D") or res in WATER:
            continue
        atoms.append({"rec": line[:6].strip(), "line": line.rstrip(), "res": res, "name": name, "chain": line[21],
                      "rid": line[22:27], "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])})
    return atoms


def chain_cas(atoms):
    out = {}
    for a in atoms:
        if a["rec"] != "ATOM" or a["name"] != "CA" or a["res"] not in AA:
            continue
        lst = out.setdefault(a["chain"], [])
        if not lst or lst[-1][0] != a["rid"]:
            lst.append((a["rid"], AA[a["res"]], a["xyz"]))
    return out


def align(a, b):
    n, m = len(a), len(b)
    H = [[0] * (m + 1) for _ in range(n + 1)]
    T = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            d = H[i - 1][j - 1] + (2 if a[i - 1] == b[j - 1] else -1)
            u = H[i - 1][j] - 2
            l = H[i][j - 1] - 2
            best = max(d, u, l)
            H[i][j] = best
            T[i][j] = 0 if best == d else (1 if best == u else 2)
    cells = [(H[n][j], n, j) for j in range(m + 1)] + [(H[i][m], i, m) for i in range(n + 1)]
    _, i, j = max(cells)
    pairs = []
    while i > 0 and j > 0:
        t = T[i][j]
        if t == 0:
            pairs.append((i - 1, j - 1))
            i, j = i - 1, j - 1
        elif t == 1:
            i -= 1
        else:
            j -= 1
    return pairs[::-1]


def kabsch(P, Q):
    cp, cq = P.mean(axis=0), Q.mean(axis=0)
    U, _, Vt = np.linalg.svd((P - cp).T @ (Q - cq))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    return Vt.T @ np.diag([1, 1, d]) @ U.T, cp, cq


def fit(P, Q):
    mask = np.ones(len(P), bool)
    for _ in range(5):
        R, cp, cq = kabsch(P[mask], Q[mask])
        d = np.linalg.norm((P - cp) @ R.T + cq - Q, axis=1)
        new = d < 3.0
        if new.sum() < 10 or (new == mask).all():
            break
        mask = new
    R, cp, cq = kabsch(P[mask], Q[mask])
    d = np.linalg.norm((P - cp) @ R.T + cq - Q, axis=1)
    good = d < 3.0
    rmsd = float(np.sqrt((d[good] ** 2).mean())) if good.any() else 99.0
    return {"R": R, "cp": cp, "cq": cq, "pairs": len(P), "inliers": int(good.sum()), "rmsd": rmsd}


def superpose(bca, uca):
    cache = {}
    for bc, bl in bca.items():
        bs = "".join(x[1] for x in bl)
        for uc, ul in uca.items():
            us = "".join(x[1] for x in ul)
            pr = [(i, j) for i, j in align(bs, us) if bs[i] == us[j]]
            cache[(bc, uc)] = (pr, min(len(bs), len(us)))

    def build(assign):
        P, Q, used = [], [], {}
        for bc, uc in assign.items():
            pr, mn = cache[(bc, uc)]
            if len(pr) < max(10, 0.3 * mn):
                continue
            used[bc] = uc
            P += [bca[bc][i][2] for i, _ in pr]
            Q += [uca[uc][j][2] for _, j in pr]
        if len(P) < 10:
            return None
        r = fit(np.array(P), np.array(Q))
        r["chains"] = used
        return r

    cands = sorted(((len(v[0]), k) for k, v in cache.items()), reverse=True)
    greedy, ub, uu = {}, set(), set()
    for n, (bc, uc) in cands:
        if bc not in ub and uc not in uu:
            greedy[bc] = uc
            ub.add(bc)
            uu.add(uc)
    best = build(greedy)
    if best and best["rmsd"] <= 3.0 and best["inliers"] >= 30:
        return best
    bcs = list(bca)
    for perm in permutations(list(uca), min(len(bcs), len(uca))):
        r = build(dict(zip(bcs, perm)))
        if r and (best is None or (r["inliers"], -r["rmsd"]) > (best["inliers"], -best["rmsd"])):
            best = r
    return best
    

def main():
    DST.mkdir(exist_ok=True)
    manifest, ok, seen = [], [], {}
    for rec in csv.DictReader(open(ROOT / "pairs.csv")):
        b, u = rec["bound"], rec["unbound"]
        row = {"bound": b, "unbound": u, "status": "ok"}
        try:
            if not (BOUND / (b + ".pdb")).is_file() or not (UNB / (u + ".pdb")).is_file():
                raise RuntimeError("missing_file")
            if u in seen:
                raise RuntimeError("duplicate_unbound_with_" + seen[u])
            ba, ua = parse(BOUND / (b + ".pdb")), parse(UNB / (u + ".pdb"))
            ua = [a for a in ua if a["rec"] == "ATOM"]
            sp = superpose(chain_cas([a for a in ba if a["rec"] == "ATOM"]), chain_cas(ua))
            if sp is None:
                raise RuntimeError("no_alignment")
            if sp["rmsd"] > 3.0 or sp["inliers"] < 30:
                raise RuntimeError("check_alignment")
            keep = set(sp["chains"].values())
            rec_lines = [(a["line"][:16] + " " + a["line"][17:]).rstrip() for a in ua if a["chain"] in keep]
            lig_lines = []
            for a in ba:
                if a["rec"] == "HETATM":
                    x = (a["xyz"] - sp["cp"]) @ sp["R"].T + sp["cq"]
                    lig_lines.append(a["line"][:30] + "%8.3f%8.3f%8.3f" % tuple(x) + a["line"][54:])
            (DST / (u + ".pdb")).write_text("\n".join(rec_lines + ["TER"] + lig_lines + ["END"]) + "\n")
            seen[u] = b
            ok.append(u)
            row.update(pairs=sp["pairs"], inliers=sp["inliers"], rmsd=round(sp["rmsd"], 2),
                       chains=",".join("%s>%s" % kv for kv in sp["chains"].items()), lig_atoms=len(lig_lines),
                       receptor_atoms=len(rec_lines))
      
        except Exception as e:
            row["status"] = str(e)
        manifest.append(row)
        print(row)
    (DST / "list.txt").write_text("\n".join(ok) + "\n")
    keys = ["bound", "unbound", "status", "pairs", "inliers", "rmsd", "chains", "lig_atoms", "receptor_atoms"]
    with open(DST / "prep_manifest.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(manifest)


if __name__ == "__main__":
    main()