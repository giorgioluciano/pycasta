"""Write a pipeline-friendly copy of a PDB text: first model only, one conformation per atom, no hydrogens.

Only ATOM/HETATM/TER lines are kept. For atoms with alternate locations the first conformation found is kept and the
alt_loc column is blanked; insertion codes are blanked too (the radius model only needs residue and atom names).
"""


def _element(line):
    el = line[76:78].strip() if len(line) >= 78 else ""
    return (el or line[12:16].strip().lstrip("0123456789")[:1]).upper()


def clean_pdb_text(text):
    out, seen = [], set()
    for line in text.splitlines():
        if line.startswith("ENDMDL"):
            break
        if line.startswith("TER"):
            out.append(line.rstrip())
            continue
        if not (line.startswith("ATOM") or line.startswith("HETATM")) or len(line) < 54:
            continue
        if _element(line) in ("H", "D"):
            continue
        key = (line[:6].strip(), line[12:16], line[17:20], line[21], line[22:26], line[26])
        alt = line[16]
        if alt != " ":
            if key in seen:
                continue
        seen.add(key)
        out.append(line[:16] + " " + line[17:26] + " " + line[27:].rstrip())
    out.append("END")
    return "\n".join(out) + "\n"
