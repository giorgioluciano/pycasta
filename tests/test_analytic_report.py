import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

from pycasta2 import analytic_report as ar


def fake_region(cells, K, xyz, radii, ids, workers=1):
    return {"tetrahedra": len(ids), "support_volume_A3": 10.0 * len(ids), "free_volume_geometric_A3": 1.0 * len(ids),
            "lining_area_geometric_A2": 2.0 * len(ids)}


def fake_mouth_sa(triangles, K, xyz, radii, workers=1):
    return {"triangles": len(triangles), "triangle_area_A2": 5.0 * len(triangles), "mouth_free_area_geometric_A2": 0.5 * len(triangles)}


def fake_mouth_ms(triangles, xyz, base):
    assert (np.asarray(base) > 0).all()
    return {"mouth_area_ms_A2": 3.0 * len(triangles), "circumference_ms_A": 7.0 * len(triangles)}


REGIONS = [
    {"region_id": 0, "classification": "cavity", "tetra_indices": [0], "mouths": []},
    {"region_id": 1, "classification": "pocket", "tetra_indices": [0, 1, 2], "mouths": [{"triangles": [[0, 1, 2], [0, 1, 3]]}]},
]


class ReportTests(unittest.TestCase):
    def build(self, probe=1.4):
        xyz = np.zeros((4, 3))
        radii = np.array([3.0, 3.1, 3.2, 3.3])
        with mock.patch.object(ar, "region_geometric", fake_region), mock.patch.object(ar, "mouth_geometric", fake_mouth_sa), \
                mock.patch.object(ar, "mouth_ms", fake_mouth_ms):
            return ar.report_from_data(np.zeros((3, 4), dtype=int), [set()] * 4, xyz, radii, probe, REGIONS, {"input_sha256": "x"})

    def test_structure_ranks_and_json(self):
        rep = self.build()
        json.dumps(rep)
        self.assertEqual(rep["schema"], "analytic-measures-v1")
        self.assertEqual(rep["n_regions"], 2)
        self.assertEqual([r["rank_by_free_volume"] for r in rep["regions"]], [2, 1])
        big = rep["regions"][1]
        self.assertEqual(big["free_volume_A3"], 3.0)
        self.assertEqual(big["n_mouths"], 1)
        self.assertEqual(big["mouths"][0]["triangles"], 2)
        self.assertEqual(big["mouths"][0]["area_ms_approx_A2"], 6.0)
        self.assertEqual(rep["provenance"]["input_sha256"], "x")
        self.assertTrue(rep["notes"])

    def test_invalid_probe_is_rejected(self):
        for probe in (-0.1, float("nan"), 3.0):
            with self.assertRaises(ValueError):
                self.build(probe)

    def test_build_report_checks_indices_and_records_hashes(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            for name, text in (("c.json", "{}"), ("m.json", "{}")):
                (tmp / name).write_text(text, encoding="utf-8")
            good = {"regions": REGIONS}
            (tmp / "r.json").write_text(json.dumps(good), encoding="utf-8")
            loaded = (np.zeros((3, 4), dtype=int), [set()] * 4, np.zeros((4, 3)), np.array([3.0, 3.1, 3.2, 3.3]), {"input_sha256": "abc"})
            with mock.patch.object(ar, "_load", return_value=loaded), mock.patch.object(ar, "region_geometric", fake_region), \
                    mock.patch.object(ar, "mouth_geometric", fake_mouth_sa), mock.patch.object(ar, "mouth_ms", fake_mouth_ms):
                rep = ar.build_report(tmp / "c.json", tmp / "m.json", tmp / "r.json", 1.4)
                for key in ("complex_sha256", "manifest_sha256", "results_sha256", "created_utc"):
                    self.assertIn(key, rep["provenance"])
                self.assertEqual(rep["provenance"]["input_sha256"], "abc")
                bad = {"regions": [{"region_id": 0, "classification": "pocket", "tetra_indices": [9], "mouths": []}]}
                (tmp / "r.json").write_text(json.dumps(bad), encoding="utf-8")
                with self.assertRaises(ValueError):
                    ar.build_report(tmp / "c.json", tmp / "m.json", tmp / "r.json", 1.4)

    def test_empty_run(self):
        with mock.patch.object(ar, "region_geometric", fake_region):
            rep = ar.report_from_data(np.zeros((0, 4), dtype=int), [set()] * 4, np.zeros((4, 3)), np.ones(4) * 3.0, 1.4, [])
        self.assertEqual(rep["regions"], [])


if __name__ == "__main__":
    unittest.main()
