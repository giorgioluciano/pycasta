"""ProtOr (Tsai et al. 1999) radii as listed by the CASTpFold server, plus a solvent probe, for use with the ProtOr radius model.

Types follow the CASTpFold table: C3H0 1.61, C3H1 1.76, C4Hn 1.88, all N 1.64, O1H0 1.42, O2H1 1.46, S 1.77, other
atoms C 1.88 / N 1.64 / O 1.42 / S 1.77. Hydrogens are ignored (implicit in the groups). The atom-type assignment per
residue and atom name is written from standard amino-acid chemistry (sp2 carbons and hydroxyl oxygens are listed
explicitly, everything else falls back on the element default); it is not copied from the CASTp source code.
Only ATOM records with the first alternate location are used, and their coordinates must match the manifest.
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

ELEMENT_DEFAULT = {"C": 1.88, "N": 1.64, "O": 1.42, "S": 1.77}
P_RADIUS = 1.82  # NucProt atom-defs P4H0u; only used when allow_p=True

C_SP2_NO_H = {  # C3H0, 1.61
    ("*", "C"), ("ARG", "CZ"), ("ASN", "CG"), ("ASP", "CG"), ("GLN", "CD"), ("GLU", "CD"), ("HIS", "CG"),
    ("PHE", "CG"), ("TRP", "CG"), ("TRP", "CD2"), ("TRP", "CE2"), ("TYR", "CG"), ("TYR", "CZ"),
}
C_SP2_ONE_H = {  # C3H1, 1.76
    ("HIS", "CD2"), ("HIS", "CE1"), ("PHE", "CD1"), ("PHE", "CD2"), ("PHE", "CE1"), ("PHE", "CE2"), ("PHE", "CZ"),
    ("TRP", "CD1"), ("TRP", "CE3"), ("TRP", "CZ2"), ("TRP", "CZ3"), ("TRP", "CH2"),
    ("TYR", "CD1"), ("TYR", "CD2"), ("TYR", "CE1"), ("TYR", "CE2"),
}
O_HYDROXYL = {("SER", "OG"), ("THR", "OG1"), ("TYR", "OH")}  # O2H1, 1.46


def protor_radius(resname, atomname, element, allow_p=False):
    element = element.strip().upper()
    if element == "P" and allow_p:
        return P_RADIUS
    if element not in ELEMENT_DEFAULT:
        raise ValueError("unsupported element %r" % element)
    key, generic = (resname.strip(), atomname.strip()), ("*", atomname.strip())
    if element == "C":
        if key in C_SP2_NO_H or generic in C_SP2_NO_H:
            return 1.61
        if key in C_SP2_ONE_H:
            return 1.76
    if element == "O" and key in O_HYDROXYL:
        return 1.46
    return ELEMENT_DEFAULT[element]


def parse_atoms(pdb_text):
    atoms, seen = [], set()
    for line in pdb_text.splitlines():
        if not line.startswith("ATOM"):
            continue
        element = line[76:78].strip().upper() if len(line) >= 78 else ""
        name = line[12:16].strip()
        if not element:
            element = name.lstrip("0123456789")[:1].upper()
        if element in ("H", "D"):
            continue
        altloc = line[16]
        ident = (line[21], line[22:27], name)
        if altloc not in (" ", "A") or ident in seen:
            continue
        seen.add(ident)
        atoms.append((line[17:20].strip(), name, element, (float(line[30:38]), float(line[38:46]), float(line[46:54]))))
    return atoms


def build_radii(pdb_path, manifest_path, probe, out_path, manifest_out=None):
    pdb_bytes = Path(pdb_path).read_bytes()
    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8-sig"))
    digest = hashlib.sha256(pdb_bytes).hexdigest()
    if manifest.get("input_sha256") != digest:
        raise ValueError("PDB hash does not match the manifest input_sha256")
    if not probe >= 0:
        raise ValueError("probe must be >= 0")
    atoms = parse_atoms(pdb_bytes.decode("utf-8", errors="replace"))
    coords = manifest["coordinates"]
    if len(atoms) != len(coords):
        raise ValueError("PDB has %d usable ATOM records, manifest has %d atoms" % (len(atoms), len(coords)))
    for i, (a, c) in enumerate(zip(atoms, coords)):
        if max(abs(a[3][k] - c[k]) for k in range(3)) > 1e-3:
            raise ValueError("coordinate mismatch at atom %d (%s %s)" % (i, a[0], a[1]))
    base = [protor_radius(a[0], a[1], a[2]) for a in atoms]
    payload = {"atomic_radii": [round(b + probe, 6) for b in base], "input_sha256": digest, "coordinates": coords,
               "source": "ProtOr radii (Tsai et al. 1999) as tabulated by CASTpFold, element fallback for other atoms, plus %.2f A probe; "
                         "hydrogens ignored; atom types assigned from residue/atom names; not certified equivalent to CASTp" % probe}
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload), encoding="utf-8")
    if manifest_out:
        derived = dict(manifest)
        derived["atomic_radii"] = payload["atomic_radii"]
        derived["alpha_squared"] = manifest.get("alpha_squared", 0.0)
        derived["radius_assignment"] = payload["source"]
        derived["derived_from_manifest"] = str(manifest_path)
        mo = Path(manifest_out)
        mo.parent.mkdir(parents=True, exist_ok=True)
        mo.write_text(json.dumps(derived), encoding="utf-8")
    counts = {}
    for b in base:
        counts[b] = counts.get(b, 0) + 1
    return {"atoms": len(base), "radii_histogram": dict(sorted(counts.items())), "out": str(out)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--pdb", required=True)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--probe", type=float, default=1.4)
    ap.add_argument("--out", required=True, help="radii JSON for `--radius-model explicit --radii-file`")
    ap.add_argument("--manifest-out", help="copy of the manifest with the new radii, for the analytic_* scripts")
    args = ap.parse_args(argv)
    info = build_radii(args.pdb, args.manifest, args.probe, args.out, args.manifest_out)
    print(json.dumps(info, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
