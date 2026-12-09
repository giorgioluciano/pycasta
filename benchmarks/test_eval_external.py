import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

import eval_external as ee


def het(serial, name, res, chain, seq, x, y, z, el):
    return "HETATM%5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s" % (serial, name, res, chain, seq, x, y, z, el)


PDB = "\n".join([het(i, "C%d" % i, "LIG", "A", 301, i * 1.4, 0.0, 0.0, "C") for i in range(1, 8)] + ["END"])
HEADER = "name,rank,score,connolly_points,surf_atoms,center_x,center_y,center_z,residue_ids,surf_atom_ids\n"


def pred(path, centers):
    lines = [HEADER]
    for i, c in enumerate(centers, 1):
        lines.append("pocket%d,%d,1.0,10,10,%s,%s,%s,1 2,3 4\n" % (i, i, c[0], c[1], c[2]))
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text("".join(lines), encoding="utf-8")


class ExternalTests(unittest.TestCase):
    def test_read_centers_sorted_by_rank(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "a.csv"
            p.write_text(HEADER + "pocket2,2,1,1,1,20,0,0,1,1\npocket1,1,2,1,1,5,0,0,1,1\n", encoding="utf-8")
            c = ee.read_centers(p)
            self.assertEqual([x[0] for x in c], [5.0, 20.0])

    def test_evaluate_ranks(self):
        rows = ee.evaluate(PDB, [np.array([50.0, 0, 0]), np.array([5.0, 1.0, 0.0])], "p2rank")
        self.assertEqual(rows[0]["rank_p2rank"], 2)
        far = ee.evaluate(PDB, [np.array([50.0, 0, 0])], "p2rank")
        self.assertIsNone(far[0]["rank_p2rank"])

    def test_main_counts_missing_predictions_as_misses(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "data"
            root.mkdir()
            (root / "aaaaA.pdb").write_text(PDB, encoding="utf-8")
            (root / "bbbbB.pdb").write_text(PDB, encoding="utf-8")
            pred(root / "p2rank" / "aaaaA.pdb_predictions.csv", [(5.0, 1.0, 0.0)])
            out = Path(tmp) / "out"
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(ee.main(["--root", str(root), "--out", str(out)]), 0)
            s = json.loads((out / "method_summary.json").read_text())
            self.assertEqual(s["proteins_attempted"], 2)
            self.assertEqual(s["proteins_ok"], 1)
            self.assertEqual(s["ligands_total"], 2)
            self.assertEqual(s["rankings"]["p2rank"]["top1_ok_runs"], 1.0)
            self.assertEqual(s["rankings"]["p2rank"]["top1_all_ligands"], 0.5)


if __name__ == "__main__":
    unittest.main()
