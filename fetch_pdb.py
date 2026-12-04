"""Download PDB entries (legacy .pdb format) from RCSB into a folder. Cached, with retries."""
import argparse
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

URL = "https://files.rcsb.org/download/{}.pdb"
CODE = re.compile(r"[0-9][a-z0-9]{3}")


def fetch(code, outdir, retries=3, opener=urllib.request.urlopen, pause=2.0):
    code = code.strip().lower()
    if not CODE.fullmatch(code):
        raise ValueError("not a 4-character PDB code: %r" % code)
    dest = Path(outdir) / (code + ".pdb")
    if dest.is_file() and dest.stat().st_size > 0:
        return "cached"
    last = None
    for attempt in range(retries):
        try:
            with opener(URL.format(code), timeout=60) as response:
                data = response.read()
            if b"ATOM" not in data:
                raise ValueError("no ATOM records in the downloaded file")
            tmp = dest.with_suffix(".tmp")
            tmp.write_bytes(data)
            tmp.replace(dest)
            return "downloaded"
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                raise FileNotFoundError("%s: no legacy PDB file (very large entries exist only as mmCIF)" % code)
            last = exc
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last = exc
        time.sleep(pause * (attempt + 1))
    raise RuntimeError("%s: download failed (%s)" % (code, last))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("codes", nargs="*", help="PDB codes, e.g. 1fkf 1hsg")
    ap.add_argument("--list", type=Path, help="text file with one code per line (# comments allowed)")
    ap.add_argument("--out", type=Path, default=Path("data/pdb_downloads"))
    args = ap.parse_args(argv)
    codes = list(args.codes)
    if args.list:
        for line in args.list.read_text(encoding="utf-8-sig").splitlines():
            line = line.split("#", 1)[0].strip()
            codes.extend(line.replace(",", " ").split())
    if not codes:
        ap.error("give at least one PDB code")
    args.out.mkdir(parents=True, exist_ok=True)
    failed = 0
    for code in dict.fromkeys(c.lower() for c in codes):
        try:
            print("%s: %s" % (code, fetch(code, args.out)), flush=True)
        except (ValueError, FileNotFoundError, RuntimeError) as exc:
            failed += 1
            print("ERROR", exc, flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
