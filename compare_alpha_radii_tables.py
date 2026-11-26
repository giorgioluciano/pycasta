
import argparse, hashlib, json, re, sys
from pathlib import Path

ROW = re.compile(r'\{\s*"([^"]+)"\s*,\s*"([^"]+)"\s*,\s*([0-9.]+)\s*\}')


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def parse_pdb2wa_h(path):
    text = Path(path).read_text(errors="replace")
    m = re.search(r"DEFAULT_RADIUS\s+([0-9.]+)", text)
    default = float(m.group(1)) if m else None
    table = {}
    dup = []
    for atom, res, val in ROW.findall(text):
        key = (atom, res)
        if key in table and table[key] != float(val):
            dup.append((key, table[key], float(val)))
        table[key] = float(val)
    return table, default, dup


def parse_param_dat(path):
    rows = []
    for i, line in enumerate(Path(path).read_text(errors="replace").splitlines(), 1):
        body = line.split("#", 1)[0].strip()
        if not body:
            continue
        tok = body.split()
        if tok[0] == "resi":
            continue
        try:
            radi = float(tok[5])
        except (IndexError, ValueError):
            continue
        rows.append((i, tok[0], tok[1], radi))
    return rows


def lookup(table, default, atom, res):
    if (atom, res) in table:
        return table[(atom, res)], "exact"
    if (atom, "*") in table:
        return table[(atom, "*")], "wildcard"
    return default, "default"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb2wa-h", required=True)
    ap.add_argument("--param-dat", required=True)
    ap.add_argument("--out")
    a = ap.parse_args()
    table, default, dup = parse_pdb2wa_h(a.pdb2wa_h)
    rows = parse_param_dat(a.param_dat)
    stats = {"equal": 0, "different": 0, "default": 0}
    heavy_diff, h_diff, missing = [], [], []
    for line_no, res, atom, radi in rows:
        val, how = lookup(table, default, atom, res)
        is_h = atom.startswith("H") and res != "HEM"
        if how == "default":
            stats["default"] += 1
            missing.append((res, atom, radi))
        elif abs(val - radi) < 1e-9:
            stats["equal"] += 1
        else:
            stats["different"] += 1
            (h_diff if is_h else heavy_diff).append((res, atom, radi, val, how))
    print("pdb2wa.h: %d voci, DEFAULT_RADIUS=%s, duplicati ambigui=%d" % (len(table), default, len(dup)))
    print("param.dat: %d righe di atomi" % len(rows))
    print("Uguali: %(equal)d  Diverse: %(different)d  Non in pdb2wa.h (default): %(default)d" % stats)
    print("Diverse atomi pesanti:", len(heavy_diff), "- idrogeni:", len(h_diff))
    for r in heavy_diff[:60]:
        print("  %s/%s: param.dat=%.4f pdb2wa.h=%.4f (%s)" % r)
    print("Idrogeni diversi (primi 10):")
    for r in h_diff[:10]:
        print("  %s/%s: param.dat=%.4f pdb2wa.h=%.4f (%s)" % r)
    heavy_missing = [m for m in missing if not m[1].startswith("H")]
    print("Non in pdb2wa.h: atomi pesanti %d, idrogeni %d" % (len(heavy_missing), len(missing) - len(heavy_missing)))
    for m in heavy_missing[:40]:
        print("  %s/%s: param.dat=%.4f" % m)
    if a.out:
        rep = {"pdb2wa_h_sha256": sha256(a.pdb2wa_h), "param_dat_sha256": sha256(a.param_dat),
               "stats": stats, "heavy_different": heavy_diff, "hydrogen_different": h_diff, "missing": missing}
        with open(a.out, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(json.dumps(rep, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
