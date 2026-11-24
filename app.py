"""Unified entry point for the existing CAST research runners."""

import argparse
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent

RUNNERS = {
    "pdb": "run_cast_pdb.py",
    "radii": "run_cast_radii_ab.py",
    "frozen": "launch.py",
}


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)

    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog=(
            "Use: app.py COMMAND --help for runner-specific options. "
            "Scientific parameters are passed unchanged to the selected runner."
        ),
    )
    parser.add_argument(
        "command",
        choices=RUNNERS,
        help="pdb: new PDB run; radii: explicit radii; frozen: existing export",
    )

    if not argv:
        parser.print_help()
        return 2

    args = parser.parse_args(argv[:1])
    runner = ROOT / RUNNERS[args.command]

    if not runner.is_file():
        parser.error(f"Runner not found: {runner}")

    command = [sys.executable, str(runner), *argv[1:]]

    try:
        return subprocess.call(command)
    except KeyboardInterrupt:
        print("\nInterrupted by user.", file=sys.stderr)
        return 130
    except OSError as exc:
        print(f"Cannot start runner: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())