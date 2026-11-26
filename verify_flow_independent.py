
"""Independent exact re-check of flow, outside ancestors, alpha membership and pocket components.

Uses only coordinates and radii from the manifest plus the combinatorics of the exported complex
(cells_idx, neighbors). Arithmetic is exact (fractions.Fraction on the binary doubles).
"""
import argparse, hashlib, json, sys
from collections import deque
from fractions import Fraction
from pathlib import Path


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def orient(a, b, c, d):
    return det3([sub(b, a), sub(c, a), sub(d, a)])


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def orthocenter(pts, w):
    a = pts[0]
    rows, rhs = [], []
    for j in (1, 2, 3):
        b = pts[j]
        rows.append([2 * (b[k] - a[k]) for k in range(3)])
        rhs.append((dot(b, b) - w[j]) - (dot(a, a) - w[0]))
    d = det3(rows)
    if d == 0:
        return None
    sol = []
    for c in range(3):
        m = [list(r) for r in rows]
        for r in range(3):
            m[r][c] = rhs[r]
        sol.append(det3(m) / d)
    return tuple(sol)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--complex", required=True)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--out")
    a = ap.parse_args()
    g = json.loads(Path(a.complex).read_text(encoding="utf-8-sig"))
    m = json.loads(Path(a.manifest).read_text(encoding="utf-8-sig"))
    P = [tuple(Fraction(float(c)) for c in row) for row in m["coordinates"]]
    W = [Fraction(float(r)) ** 2 for r in m["atomic_radii"]]
    cells, nbr, ext = g["cells_idx"], g["neighbors"], g["exterior"]
    n = len(cells)
    alpha = Fraction(float(g.get("alpha_squared", 0.0)))
    succ, zero_faces, power = [], [], []
    for i, cell in enumerate(cells):
        pts = [P[v] for v in cell]
        w = [W[v] for v in cell]
        z = orthocenter(pts, w)
        if z is None:
            raise SystemExit("tetraedro %d degenere (coplanare)" % i)
        power.append(dot(sub(z, pts[0]), sub(z, pts[0])) - w[0])
        targets = set()
        for k in range(4):
            face = [pts[x] for x in range(4) if x != k]
            sv = orient(face[0], face[1], face[2], pts[k])
            sz = orient(face[0], face[1], face[2], z)
            if sz == 0:
                zero_faces.append((i, k))
            elif sv * sz < 0:
                j = nbr[i][k]
                targets.add(ext if j in (-1, ext) else j)
        succ.append(targets)
    succ.append(set())

    problems = {"successors": [], "alpha_tetra": [], "outside": None, "components": None, "eligible": None}
    exported = g["successors"]
    for i in range(n + 1):
        if set(exported[i]) != succ[i]:
            problems["successors"].append({"tetra": i, "exact": sorted(succ[i]), "exported": sorted(exported[i])})
    ties = [i for i in range(n) if power[i] == alpha]
    for i in range(n):
        inside = power[i] <= alpha
        if bool(g["tetra_in_alpha"][i]) != inside and i not in ties:
            problems["alpha_tetra"].append({"tetra": i, "exact_in_alpha": inside, "exported": bool(g["tetra_in_alpha"][i])})

    reverse = [[] for _ in range(n + 1)]
    for i in range(n + 1):
        for j in succ[i]:
            reverse[j].append(i)
    reached, queue = {ext}, deque([ext])
    while queue:
        for i in reverse[queue.popleft()]:
            if i not in reached:
                reached.add(i)
                queue.append(i)
    outside = reached - {ext}
    if outside != set(g["outside_ancestors"]):
        problems["outside"] = {"exact": len(outside), "exported": len(g["outside_ancestors"]),
                               "only_exact": sorted(outside - set(g["outside_ancestors"]))[:20],
                               "only_exported": sorted(set(g["outside_ancestors"]) - outside)[:20]}
    in_alpha = [power[i] <= alpha for i in range(n)]
    eligible = {i for i in range(n) if i not in outside and not in_alpha[i]}
    if "eligible_tetrahedra" in g and g["eligible_tetrahedra"] != len(eligible):
        problems["eligible"] = {"exact": len(eligible), "exported": g["eligible_tetrahedra"]}
    if "pocket_tetra_components" in g and "face_in_alpha" in g:
        left, comps = set(eligible), []
        while left:
            seed = min(left)
            left.remove(seed)
            stack, part = [seed], []
            while stack:
                i = stack.pop()
                part.append(i)
                for k in range(4):
                    j = nbr[i][k]
                    if j in (-1, ext) or j not in left or g["face_in_alpha"][i][k]:
                        continue
                    left.remove(j)
                    stack.append(j)
            comps.append(frozenset(part))
        if set(comps) != {frozenset(x) for x in g["pocket_tetra_components"]}:
            problems["components"] = {"exact": len(comps), "exported": len(g["pocket_tetra_components"])}

    summary = {"tetrahedra": n, "zero_face_predicates": len(zero_faces), "alpha_ties": len(ties),
               "successor_mismatches": len(problems["successors"]),
               "alpha_tetra_mismatches": len(problems["alpha_tetra"]),
               "outside_mismatch": problems["outside"] is not None,
               "eligible_mismatch": problems["eligible"] is not None,
               "components_mismatch": problems["components"] is not None,
               "exact_outside": len(outside), "exact_eligible": len(eligible)}
    print(json.dumps(summary, indent=2))
    for p in problems["successors"][:10]:
        print("SUCC", p)
    for p in problems["alpha_tetra"][:10]:
        print("ALPHA", p)
    for key in ("outside", "eligible", "components"):
        if problems[key]:
            print(key.upper(), problems[key])
    if a.out:
        rep = {"complex_sha256": sha256(a.complex), "manifest_sha256": sha256(a.manifest), "summary": summary,
               "problems": problems, "zero_faces": zero_faces[:50], "ties": ties[:50]}
        with open(a.out, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(json.dumps(rep, indent=2) + "\n")
    bad = (summary["successor_mismatches"] or summary["alpha_tetra_mismatches"] or summary["outside_mismatch"]
           or summary["eligible_mismatch"] or summary["components_mismatch"])
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
