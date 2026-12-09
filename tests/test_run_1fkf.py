import json
from pathlib import Path

import pytest

from pycasta2.cli import main

pytest.importorskip("pocketlab")
DATA = Path(__file__).parent / "data"


def test_version(capsys):
    assert main(["--version"]) == 0
    assert capsys.readouterr().out.strip()


def test_run_1fkf_regions(tmp_path):
    rc = main(["run", str(DATA / "1fkf.pdb"), "--out", str(tmp_path),
               "--radius-model", "castp_protor_se_p", "--probe-radius", "1.4",
               "--alpha-squared", "0", "--samples", "0"])
    assert rc == 0
    results = next(tmp_path.rglob("results.json"))
    regions = json.loads(results.read_text(encoding="utf-8-sig"))["regions"]
    got = [[r["region_id"], r.get("classification"), len(r.get("tetra_indices", []))] for r in regions]
    assert got == json.loads((DATA / "1fkf_regions.json").read_text(encoding="utf-8"))