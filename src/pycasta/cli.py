"""Command line entry point: pycasta run | batch | measures."""
import sys

USAGE = """usage: pycasta COMMAND [options]

commands:
  run       analyze one PDB file         (pycasta run FILE.pdb --out DIR)
  batch     analyze a directory of PDBs  (pycasta batch --pdb-dir DIR --out DIR)
  measures  exact measures for a finished run (slow, optional)

Use: pycasta COMMAND --help for the options of each command.
The exact backend (pocketlab, CGAL) must be installed separately.
"""


def _need_backend():
    import importlib.util
    if importlib.util.find_spec("pocketlab") is None:
        print("pycasta: the exact backend 'pocketlab' is not installed.\n"
              "Get it from https://github.com/giorgioluciano/pocketlab (GPL-3.0-or-later; "
              "needs CGAL to build).", file=sys.stderr)
        return False
    return True


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help"):
        print(USAGE)
        return 0 if argv else 2
    cmd, rest = argv[0], argv[1:]
    if cmd == "--version":
        from importlib.metadata import version
        print(version("pycasta"))
        return 0
    if cmd in ("run", "batch") and not _need_backend():
        return 2
    if cmd == "run":
        from pycasta import run_cast_pdb
        sys.argv = ["pycasta run"] + rest
        return run_cast_pdb.main() or 0
    if cmd == "batch":
        from pycasta import batch_pycasta
        return batch_pycasta.main(rest) or 0
    if cmd == "measures":
        from pycasta import analytic_report
        return analytic_report.main(rest) or 0
    print("unknown command: %s\n\n%s" % (cmd, USAGE), file=sys.stderr)
    return 2