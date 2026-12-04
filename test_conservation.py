import gzip
import tempfile
import unittest
from pathlib import Path

import numpy as np

from conservation import pdb_residues, query_row, read_hom, residue_scores


def atom(i, name, res, chain, num):
    return "ATOM  %5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f" % (i, name, res, chain, num, 0.0, 0.0, 0.0)


PDB = "\n".join([atom(1, "N", "MET", "A", 1), atom(2, "CA", "MET", "A", 1), atom(3, "CA", "LYS", "A", 2),
                 atom(4, "CA", "VAL", "A", 3)])
HOM = "# header\n# col score column\n\n0\t1.0\tMM\n1\t-1000.0\tK-\n2\t0.5\tVV\n"


class ConservationTests(unittest.TestCase):
    def test_pdb_residues(self):
        seq, atom_res = pdb_residues(PDB)
        self.assertEqual(seq, "MKV")
        self.assertEqual(atom_res.tolist(), [0, 0, 1, 2])

    def test_query_row_and_scores(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "x.hom.gz"
            with gzip.open(p, "wt") as f:
                f.write(HOM)
            scores, cols = read_hom(p)
        self.assertEqual(query_row(cols, "MKV"), 0)
        self.assertIsNone(query_row(cols, "AAA"))
        s = residue_scores(scores, cols, 0)
        self.assertEqual(s[0], 1.0)
        self.assertTrue(np.isnan(s[1]))
        self.assertEqual(s[2], 0.5)


if __name__ == "__main__":
    unittest.main()
