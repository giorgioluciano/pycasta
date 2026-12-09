import csv
from pathlib import Path

ROOT = Path(r"C:\data\huang48")
SRC = ROOT / "bound"
DST = ROOT / "bound_prep"
CONTACT = 4.0
OVERRIDE = {"1ida": ["0PO"], "2tmn": ["0FA"]}
ONE_RESIDUE = {"4phv": 100}
WATER = {"HOH", "WAT", "DOD"}


def parse(path):
    atoms = []
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM", "HETATM")) or len(line) < 54:
            continue
        line = line.ljust(80)
        if line[16] not in (" ", "A"):
            continue
        el = line[76:78].strip()
        res = line[17:20].strip()
        if el in ("H", "D") or res in WATER:
            continue
        atoms.append({"rec": line[:6].strip(), "line": line, "res": res, "chain": line[21],
                      "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54]))})
    return atoms


def pick_ligand(atoms, codes, chain_lig):
    if chain_lig:
        return [a for a in atoms if a["chain"] == chain_lig]
    hits = [a for a in atoms if a["rec"] == "HETATM" and a["res"] in codes]
    if not hits:
        return []
    ch = sorted({a["chain"] for a in hits})[0]
    return [a for a in hits if a["chain"] == ch]


def contact_chains(prot, lig):
    close = set()
    for a in prot:
        if a["chain"] in close:
            continue
        ax, ay, az = a["xyz"]
        for b in lig:
            bx, by, bz = b["xyz"]
            if (ax - bx) ** 2 + (ay - by) ** 2 + (az - bz) ** 2 <= CONTACT ** 2:
                close.add(a["chain"])
                break
    return close


def lig_line(a):
    l = a["line"]
    return ("HETATM" + l[6:16] + " " + "LIG" + " " + "Z" + "   1" + " " + l[27:]).rstrip()


def main():
    DST.mkdir(exist_ok=True)
    manifest, codes_ok = [], []
    for rec in csv.DictReader(open(ROOT / "pairs.csv")):
        code, spec = rec["bound"], rec["ligand"]
        atoms = parse(SRC / (code + ".pdb"))
        chain_lig = spec[5:] if spec.startswith("chain") else None
        codes = OVERRIDE.get(code, [] if chain_lig else spec.split("/"))
        lig = pick_ligand(atoms, codes, chain_lig)
        if code in ONE_RESIDUE:
            lig = [a for a in lig if int(a["line"][22:26]) == ONE_RESIDUE[code]]
        if not lig:
            manifest.append({"code": code, "spec": spec, "status": "no_ligand"})
            continue
        ligset = {id(a) for a in lig}
        prot = [a for a in atoms if a["rec"] == "ATOM" and id(a) not in ligset]
        chains = contact_chains(prot, lig)
        rec_lines = [(a["line"][:16] + " " + a["line"][17:]).rstrip()
                     for a in prot if a["chain"] in chains]
        text = "\n".join(rec_lines + ["TER"] + [lig_line(a) for a in lig] + ["END"]) + "\n"
        (DST / (code + ".pdb")).write_text(text)
        codes_ok.append(code)
        manifest.append({"code": code, "spec": spec, "status": "ok",
                         "lig_chain": lig[0]["chain"], "lig_atoms": len(lig),
                         "receptor_chains": "".join(sorted(chains)),
                         "receptor_atoms": len(rec_lines)})
    (DST / "list.txt").write_text("\n".join(codes_ok) + "\n")
    keys = ["code", "spec", "status", "lig_chain", "lig_atoms", "receptor_chains", "receptor_atoms"]
    with open(DST / "prep_manifest.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(manifest)
    for m in manifest:
        print(m)


if __name__ == "__main__":
    main()
