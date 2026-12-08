"""Adds the radius model castp_protor_se_p (castp_protor_se + P = 1.82 A, NucProt P4H0u).
Run from the pycasta folder:  python patch_castp_protor_se_p.py
All-or-nothing per file; writes <file>.bak first; aborts if a pattern is not found exactly once."""
import sys
from pathlib import Path

EDITS = {
"castp_radii.py": [
 ('ELEMENT_DEFAULT = {"C": 1.88, "N": 1.64, "O": 1.42, "S": 1.77}\n',
  'ELEMENT_DEFAULT = {"C": 1.88, "N": 1.64, "O": 1.42, "S": 1.77}\nP_RADIUS = 1.82  # NucProt atom-defs P4H0u; only used when allow_p=True\n'),
 ('def protor_radius(resname, atomname, element):\n    element = element.strip().upper()\n    if element not in ELEMENT_DEFAULT:\n',
  'def protor_radius(resname, atomname, element, allow_p=False):\n    element = element.strip().upper()\n    if element == "P" and allow_p:\n        return P_RADIUS\n    if element not in ELEMENT_DEFAULT:\n'),
],
"radius_models.py": [
 ("'explicit', 'castp_protor', 'castp_protor_se')", "'explicit', 'castp_protor', 'castp_protor_se', 'castp_protor_se_p')"),
 ("elif model in ('castp_protor', 'castp_protor_se'):", "elif model in ('castp_protor', 'castp_protor_se', 'castp_protor_se_p'):"),
 ("if model == 'castp_protor_se' and element == 'SE'", "if model in ('castp_protor_se', 'castp_protor_se_p') and element == 'SE'"),
 ("radius = protor_radius(str(row['residue_name']), name, element)", "radius = protor_radius(str(row['residue_name']), name, element, allow_p=(model == 'castp_protor_se_p'))"),
 ("('; SE atom of MET treated as S' if model == 'castp_protor_se' else '')", "('; SE atom of MET treated as S' if model != 'castp_protor' else '') + ('; P atoms 1.82 A (NucProt P4H0u)' if model == 'castp_protor_se_p' else '')"),
 ("limitations='Hydrogens rejected, only C/N/O/S supported, alt_loc/insertion rejected, ATOM records only')", "limitations='Hydrogens rejected, only C/N/O/S supported' + (' plus P' if model == 'castp_protor_se_p' else '') + ', alt_loc/insertion rejected, ATOM records only')"),
],
}

def load(p):
    raw = p.read_bytes()
    crlf = b"\r\n" in raw
    return raw.decode("utf-8").replace("\r\n", "\n"), crlf

new = {}
for name, edits in EDITS.items():
    p = Path(name)
    if not p.exists():
        sys.exit("missing " + name)
    text, crlf = load(p)
    if "castp_protor_se_p" in text or "allow_p" in text:
        sys.exit(name + " already patched")
    for old, rep in edits:
        if text.count(old) != 1:
            sys.exit("%s: pattern found %d times (expected 1):\n%s" % (name, text.count(old), old))
        text = text.replace(old, rep)
    new[p] = text.replace("\n", "\r\n") if crlf else text
for p, text in new.items():
    Path(str(p) + ".bak").write_bytes(p.read_bytes())
    p.write_bytes(text.encode("utf-8"))
    print("patched", p)
print("\nFiles that still mention castp_protor_se (check they accept the new name):")
for q in sorted(Path(".").glob("*.py")):
    if q.name != Path(__file__).name and "castp_protor_se" in q.read_text(encoding="utf-8", errors="ignore") and "castp_protor_se_p" not in q.read_text(encoding="utf-8", errors="ignore"):
        print(" ", q.name)
