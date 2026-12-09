import io
import json
import subprocess
import tempfile
import unittest
import urllib.error
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from pycasta2 import batch_pycasta as bp
from pycasta2 import fetch_pdb as fp


def het(serial, name, res, chain, seq, x, y, z, el):
    return "HETATM%5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s" % (serial, name, res, chain, seq, x, y, z, el)


LIG = [het(i, "C%d" % i, "BEN", "A", 301, i * 1.4, 0.0, 0.0, "C") for i in range(1, 8)]
PDB = "\n".join(LIG + [het(20, "O", "HOH", "A", 400, 50, 50, 50, "O"), het(21, "CA", "CA", "A", 401, 60, 60, 60, "CA"),
                       het(22, "N", "MSE", "A", 5, 1, 1, 1, "N")] + ["END"])


def write_run(pdir, centers_x):
    run = Path(pdir) / "cast_pdb_x" / "alpha_results" / "r"
    run.mkdir(parents=True, exist_ok=True)
    coords = []
    cells = []
    regions = []
    for k, cx in enumerate(centers_x):
        base = len(coords)
        coords += [[cx, 0, 0], [cx + 1, 0, 0], [cx, 1, 0], [cx, 0, 1 + k]]
        cells.append([base, base + 1, base + 2, base + 3])
        regions.append({"region_id": k, "classification": "pocket", "tetra_indices": [k]})
    top = Path(pdir) / "cast_pdb_x"
    (top / "cast_complex_all_dims.json").write_text(json.dumps({"cells_idx": cells}))
    (top / "manifest.json").write_text(json.dumps({"coordinates": coords}))
    (run / "results.json").write_text(json.dumps({"regions": regions}))
    return top / "cast_complex_all_dims.json", top / "manifest.json", run / "results.json"


class LigandAndRankingTests(unittest.TestCase):
    def test_parse_ligands_filters(self):
        ligs = bp.parse_ligands(PDB)
        self.assertEqual([l["name"] for l in ligs], ["BEN_A301"])
        self.assertEqual(len(ligs[0]["xyz"]), 7)
        self.assertEqual(bp.parse_ligands(PDB, min_atoms=8), [])

    def test_region_stats_volume_and_center(self):
        xyz = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1.0]])
        center, vol = bp.region_stats([[0, 1, 2, 3]], xyz, {"tetra_indices": [0]})
        self.assertAlmostEqual(vol, 1 / 6)
        np.testing.assert_allclose(center, [0.25, 0.25, 0.25])

    def test_evaluate_run_ranks(self):
        with tempfile.TemporaryDirectory() as tmp:
            cx, mf, rs = write_run(tmp, [40.0, 5.0])
            ev = bp.evaluate_run(PDB, cx, mf, rs, threshold=4.0)
            row = ev["ligands"][0]
            self.assertEqual(ev["n_regions"], 2)
            self.assertEqual(row["rank_support"], 2)
            self.assertEqual(row["rank_tetvol"], 1)
            self.assertNotIn("rank_freevol", row)
            (rs.parent / "analytic_measures.json").write_text(json.dumps({"regions": [
                {"region_id": 0, "free_volume_A3": 9.0}, {"region_id": 1, "free_volume_A3": 1.0}]}))
            row = bp.evaluate_run(PDB, cx, mf, rs)["ligands"][0]
            self.assertEqual(row["rank_freevol"], 2)

    def test_dca_rank_none_when_far(self):
        self.assertIsNone(bp.dca_rank([0, 1], [10.0, 9.0], 4.0))
        self.assertEqual(bp.dca_rank([1, 0], [10.0, 3.9], 4.0), 1)

    def test_summarize_counts_failed_runs_as_misses(self):
        ligs = [{"run_status": "ok", "rank_support": 1}, {"run_status": "ok", "rank_support": 4},
                {"run_status": "failed"}]
        s = bp.summarize(ligs, [{"status": "ok"}, {"status": "failed"}])
        e = s["rankings"]["support"]
        self.assertAlmostEqual(e["top1_ok_runs"], 0.5)
        self.assertAlmostEqual(e["top1_all_ligands"], 1 / 3)
        self.assertAlmostEqual(e["top5_all_ligands"], 2 / 3)
        self.assertEqual(s["proteins_ok"], 1)


class RunOneTests(unittest.TestCase):
    OPTS = {"python": "py", "radius_model": "castp_protor", "probe": 1.4, "measures": "none", "timeout": 5, "workers": 1}

    def test_success_resume_and_force(self):
        calls = []

        def runner(cmd, **kw):
            calls.append(cmd)
            if "pycasta2.run_cast_pdb" in cmd:
                write_run(Path(cmd[cmd.index("--out") + 1]), [5.0])
            return SimpleNamespace(returncode=0, stdout="", stderr="")

        with tempfile.TemporaryDirectory() as tmp:
            pdb = Path(tmp) / "1ABC.pdb"
            pdb.write_text(PDB)
            st = bp.run_one(pdb, Path(tmp) / "out", self.OPTS, runner)
            self.assertEqual(st["status"], "ok")
            self.assertTrue(Path(st["results"]).is_file())
            self.assertIn("--probe-radius", calls[0])
            self.assertEqual(calls[0][calls[0].index("--radius-model") + 1], "castp_protor")
            bp.run_one(pdb, Path(tmp) / "out", self.OPTS, runner)
            self.assertEqual(len(calls), 1)
            bp.run_one(pdb, Path(tmp) / "out", dict(self.OPTS, force=True), runner)
            self.assertEqual(len(calls), 2)

    def test_failure_and_timeout(self):
        def bad(cmd, **kw):
            return SimpleNamespace(returncode=2, stdout="", stderr="boom")

        def slow(cmd, **kw):
            raise subprocess.TimeoutExpired(cmd, 5)

        with tempfile.TemporaryDirectory() as tmp:
            pdb = Path(tmp) / "2xyz.pdb"
            pdb.write_text(PDB)
            st = bp.run_one(pdb, Path(tmp) / "o1", self.OPTS, bad)
            self.assertEqual(st["status"], "failed")
            self.assertIn("boom", st["error"])
            self.assertEqual(bp.run_one(pdb, Path(tmp) / "o2", self.OPTS, slow)["status"], "timeout")

    def test_measures_failure_is_recorded_not_fatal(self):
        def runner(cmd, **kw):
            if "pycasta2.run_cast_pdb" in cmd:
                write_run(Path(cmd[cmd.index("--out") + 1]), [5.0])
                return SimpleNamespace(returncode=0, stdout="", stderr="")
            return SimpleNamespace(returncode=1, stdout="", stderr="measure error")

        with tempfile.TemporaryDirectory() as tmp:
            pdb = Path(tmp) / "3abc.pdb"
            pdb.write_text(PDB)
            st = bp.run_one(pdb, Path(tmp) / "out", dict(self.OPTS, measures="all"), runner)
            self.assertEqual(st["status"], "ok")
            self.assertIn("measure error", st["measures_error"])


class FetchTests(unittest.TestCase):
    def test_download_cache_and_errors(self):
        class Resp(io.BytesIO):
            def __enter__(self):
                return self

            def __exit__(self, *a):
                return False

        urls = []

        def ok(url, timeout=0):
            urls.append(url)
            return Resp(b"ATOM  1\n")

        def missing(url, timeout=0):
            raise urllib.error.HTTPError(url, 404, "nf", {}, None)

        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(fp.fetch("1FKF", tmp, opener=ok), "downloaded")
            self.assertEqual(fp.fetch("1fkf", tmp, opener=ok), "cached")
            self.assertEqual(urls, ["https://files.rcsb.org/download/1fkf.pdb"])
            with self.assertRaises(FileNotFoundError):
                fp.fetch("9zzz", tmp, opener=missing)
            with self.assertRaises(ValueError):
                fp.fetch("abc", tmp, opener=ok)
            with self.assertRaises(ValueError):
                fp.fetch("1abc", tmp, opener=lambda u, timeout=0: Resp(b"HEADER only"), retries=1)


if __name__ == "__main__":
    unittest.main()
