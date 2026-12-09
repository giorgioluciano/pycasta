
import argparse, hashlib, json, re, sys
from pathlib import Path

ASSIGN = re.compile(r"atom->rad\[flag\]\s*=\s*radius\[flag\]\[(\w+)\]\s*;")
RES_HDR = re.compile(r'else\s+if\s*\(\s*((?:EQUAL\(atom->resName,\s*"[^"]+"\)\s*(?:\|\|\s*)?)+)\)\s*\{')
BRANCH = re.compile(r'(?:else\s+)?if\s*\((.*?)\)\s*atom->rad\[flag\]\s*=\s*radius\[flag\]\[(\w+)\]\s*;', re.S)
ATOMNAME = re.compile(r'EQUAL\(atomName,\s*"([^"]*)"\)')


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def parse_radii(text, rad_type="RICH_RAD"):
    m = re.search(r"\(radType\s*==\s*%s\)\s*\{(.*?)\}" % rad_type, text, re.S)
    if not m:
        raise SystemExit("blocco %s non trovato" % rad_type)
    return {k: float(v) for k, v in re.findall(r"radius\[VAN\]\[(\w+)\]\s*=\s*([0-9.]+)\s*;", m.group(1))}


def parse_radasn(text):
    s = text.index("void radasn(")
    e = text.index("/* radasn */", s)
    body = text[s:e]
    hdrs = list(RES_HDR.finditer(body))
    head = body[: hdrs[0].start()]
    backbone = {}
    for m in re.finditer(r'EQUAL\(atomName,\s*"(\w+)"\s*\)\s*\)\s*\{(.*?)\}', head, re.S):
        types = ASSIGN.findall(m.group(2))
        if len(types) == 2:
            backbone[m.group(1)] = {"DEU": types[0], "*": types[1]}
        elif len(types) == 1:
            backbone[m.group(1)] = {"*": types[0]}
    residues = {}
    for i, h in enumerate(hdrs):
        end = hdrs[i + 1].start() if i + 1 < len(hdrs) else len(body)
        block = body[h.end():end].split("else ret = -2")[0]
        names = re.findall(r'"([^"]+)"', h.group(1))
        rules = {}
        for cond, typ in BRANCH.findall(block):
            for a in ATOMNAME.findall(cond):
                rules[a] = typ
        if not rules:
            t = ASSIGN.findall(block)
            if t:
                rules["*"] = t[0]
        for n in names:
            residues[n] = dict(rules)
    mo = re.search(r'EQUAL\(atomName,\s*"OT"\)', body)
    seg = body[mo.start():] if mo else ""
    term = {"atoms": ATOMNAME.findall(seg), "type": (ASSIGN.findall(seg) or [None])[0]}
    return backbone, residues, term


def parse_alias(text):
    s = text.index("read_one_pdb(")
    seg = text[s: s + 6000]
    return dict(re.findall(r'strcmp\(atom->atomName,\s*"(\w+)"\)\s*==\s*0\)\s*strcpy\(atom->atomName,\s*"(\w+)"\)', seg))


def vadar_expected(res, raw, backbone, res_src, term, alias):
    toks = raw.split()
    name = toks[0][:3] if toks else ""
    name = alias.get(name, name)
    if name in term["atoms"]:
        return term["type"]
    if name in backbone:
        b = backbone[name]
        return b.get(res, b["*"])
    rules = res_src.get(res)
    if rules is None:
        return None
    if "*" in rules:
        return rules["*"]
    return rules.get(name)


def model_check(model_dir, data, backbone, res_src, term, alias):
    sys.path.insert(0, str(model_dir))
    from pycasta2 import vadar15_richards as model
    cases = set()
    residues = list(res_src) + ["XYZ"]
    for r, rules in res_src.items():
        for atom in rules:
            cases.add((r, "ZN" if atom == "*" else atom))
    for r in residues:
        for atom in list(backbone) + term["atoms"] + list(alias) + ["XX9"]:
            cases.add((r, atom))
    findings = []
    for res, raw in sorted(cases):
        exp = vadar_expected(res, raw, backbone, res_src, term, alias)
        try:
            got = model.atom_type(res, raw, data)[1]
        except ValueError:
            got = None
        if exp == got or (got is None and (len(raw) > 3 or " " in raw)):
            continue
        if got is not None and (len(raw) > 3 or " " in raw):
            kind = "NON_RAGGIUNGIBILE_ACCETTATA_DA_PYTHON"
        elif exp is None:
            kind = "PYTHON_ACCETTA_VADAR_RIFIUTA"
        elif got is None:
            kind = "PYTHON_RIFIUTA_VADAR_ACCETTA"
        else:
            kind = "TIPO_DIVERSO"
        findings.append((kind, res, raw, exp, got))
    return len(cases), findings


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", required=True)
    ap.add_argument("--json", default="vadar15_richards_data.json")
    ap.add_argument("--archive")
    ap.add_argument("--write-provenance")
    ap.add_argument("--model-dir", help="cartella con vadar15_richards.py: confronta anche atom_type() con il sorgente")
    a = ap.parse_args()
    src = Path(a.src)
    tables, calc, util = src / "area" / "tables.c", src / "area" / "calc.c", src / "libc" / "util.c"
    radii_src = parse_radii(tables.read_text(errors="replace"))
    backbone, res_src, term = parse_radasn(calc.read_text(errors="replace"))
    alias_src = parse_alias(util.read_text(errors="replace"))
    data = json.loads(Path(a.json).read_text(encoding="utf-8"))
    problems = []
    notes = []

    jr = {k: float(v) for k, v in data["radii"].items()}
    for k in sorted(set(radii_src) | set(jr)):
        if radii_src.get(k) != jr.get(k):
            problems.append("RAGGIO %s: sorgente=%s json=%s" % (k, radii_src.get(k), jr.get(k)))
    if data["aliases"] != alias_src:
        problems.append("ALIAS: sorgente=%s json=%s" % (alias_src, data["aliases"]))

    jres = data["residue_atom_types"]
    for r in sorted(set(res_src) | set(jres)):
        s_rules = {k: v for k, v in res_src.get(r, {}).items() if k != "*"}
        if r not in jres:
            if "*" in res_src.get(r, {}):
                notes.append("RESIDUO %s: regola jolly %s, non nel json (da gestire nel codice)" % (r, res_src[r]["*"]))
            else:
                problems.append("RESIDUO %s assente nel json (%d atomi)" % (r, len(s_rules)))
            continue
        if r not in res_src:
            problems.append("RESIDUO %s presente solo nel json" % r)
            continue
        j_rules = {}
        for atom, v in jres[r].items():
            if isinstance(v, str):
                j_rules[atom] = v
            else:
                cand = [t for t, x in radii_src.items() if x == float(v)]
                j_rules[atom] = "radius=%s" % v if len(cand) != 1 else cand[0]
        for atom in sorted(set(s_rules) | set(j_rules)):
            if s_rules.get(atom) != j_rules.get(atom):
                problems.append("ATOMO %s/%s: sorgente=%s json=%s" % (r, atom, s_rules.get(atom), j_rules.get(atom)))

    unreachable = []
    for r, rules in sorted(res_src.items()):
        for atom in rules:
            if atom == "*":
                continue
            why = []
            if len(atom) > 3:
                why.append("piu di 3 caratteri (sscanf %3s)")
            if " " in atom:
                why.append("contiene spazio")
            if atom in alias_src:
                why.append("riscritto da alias in %s" % alias_src[atom])
            if why:
                unreachable.append((r, atom, "; ".join(why)))

    print("Raggi nel sorgente (RICH_RAD):", len(radii_src))
    print("Backbone:", backbone)
    print("Terminali:", term)
    print("Alias sorgente:", alias_src)
    print("Residui nel sorgente:", len(res_src), "- nel json:", len(jres))
    print("Regole non raggiungibili da read_one_pdb:", len(unreachable))
    for u in unreachable:
        print("  %s %s: %s" % u)
    model_findings = []
    if a.model_dir:
        n_cases, model_findings = model_check(a.model_dir, data, backbone, res_src, term, alias_src)
        print("Controllo modello Python: %d casi, %d divergenze" % (n_cases, len(model_findings)))
        for f in model_findings:
            print("   %s %s/%s: vadar=%s python=%s" % f)
    for n in notes:
        print("NOTA:", n)
    print("DIFFERENZE:", len(problems))
    for p in problems:
        print("  ", p)

    if a.write_provenance:
        prov = {
            "archive_sha256": sha256(a.archive) if a.archive else None,
            "source_files_sha256": {"area/tables.c": sha256(tables), "area/calc.c": sha256(calc), "libc/util.c": sha256(util)},
            "package_version_in_configure": "1.5",
            "verified_radii": len(radii_src),
            "differences": problems,
            "notes": notes,
            "model_check": [list(f) for f in model_findings] if a.model_dir else None,
            "unreachable_rules": [list(u) for u in unreachable],
            "note": "Source-level check only; not a validation against CAST 1998.",
        }
        with open(a.write_provenance, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(json.dumps(prov, indent=2) + "\n")
    return 1 if (problems or model_findings) else 0


if __name__ == "__main__":
    sys.exit(main())
