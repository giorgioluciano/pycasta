import unittest
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

from pycasta2.radius_models import ALIASES, MODELS, assign

COLS = ["residue_name", "atom_name", "element_symbol", "x_coord", "y_coord", "z_coord", "alt_loc", "insertion"]


def make(rows):
    df = pd.DataFrame(rows, columns=COLS)
    coords = df[["x_coord", "y_coord", "z_coord"]].to_numpy().tolist()
    return SimpleNamespace(df={"ATOM": df}), coords


ROWS = [
    ("ALA", "N", "N", 1.0, 0.0, 0.0, "", ""), ("ALA", "CA", "C", 2.0, 0.0, 0.0, "", ""),
    ("ALA", "C", "C", 3.0, 0.0, 0.0, "", ""), ("ALA", "O", "O", 4.0, 0.0, 0.0, "", ""),
    ("TYR", "OH", "O", 5.0, 0.0, 0.0, "", ""), ("TYR", "CE1", "C", 6.0, 0.0, 0.0, "", ""),
    ("CYS", "SG", "S", 7.0, 0.0, 0.0, "", ""),
]


class CastpProtorModelTests(unittest.TestCase):
    def test_model_is_registered_and_default_unchanged(self):
        self.assertIn("castp_protor", MODELS)
        self.assertEqual(ALIASES["legacy_element"], "pycasta_universal")

    def test_radii_with_probe(self):
        ppdb, coords = make(ROWS)
        eff, meta = assign("castp_protor", ppdb, coords, "x.pdb", [], probe=1.4)
        self.assertEqual(eff, [3.04, 3.28, 3.01, 2.82, 2.86, 3.16, 3.17])
        self.assertEqual(meta["base_atomic_radii"], [1.64, 1.88, 1.61, 1.42, 1.46, 1.76, 1.77])
        self.assertEqual(meta["model"], "castp_protor")

    def test_rejections(self):
        ppdb, coords = make(ROWS + [("ALA", "H", "H", 8.0, 0.0, 0.0, "", "")])
        with self.assertRaises(ValueError):
            assign("castp_protor", ppdb, coords, "x.pdb", [], probe=1.4)
        ppdb, coords = make(ROWS[:-1] + [("CYS", "SG", "S", 7.0, 0.0, 0.0, "A", "")])
        with self.assertRaises(ValueError):
            assign("castp_protor", ppdb, coords, "x.pdb", [], probe=1.4)
        ppdb, coords = make(ROWS[:-1] + [("HEM", "FE", "FE", 7.0, 0.0, 0.0, "", "")])
        with self.assertRaises(ValueError):
            assign("castp_protor", ppdb, coords, "x.pdb", [], probe=1.4)
        ppdb, coords = make(ROWS)
        with self.assertRaises(ValueError):
            assign("castp_protor", ppdb, coords, "x.pdb", [], probe=-1.0)

    def test_matches_castp_radii_on_reference_pdb(self):
        pdb = Path(__file__).resolve().parent / "data" / "reference" / "1fkf_baseline" / "1fkf.pdb"
        try:
            from pycasta.utils.preprocessing_utils import load_and_separate_pdb
        except ImportError:
            self.skipTest("pycasta not importable")
        if not pdb.is_file():
            self.skipTest("reference PDB missing")
        import numpy as np
        from pycasta2.castp_radii import parse_atoms, protor_radius
        coord, _, _, ppdb = load_and_separate_pdb(str(pdb))
        coords = np.asarray(coord, dtype=float).tolist()
        eff, meta = assign("castp_protor", ppdb, coords, pdb, [], probe=1.4)
        want = [round(protor_radius(r, n, e) + 1.4, 6) for r, n, e, _ in parse_atoms(pdb.read_text(encoding="utf-8", errors="replace"))]
        self.assertEqual(len(eff), len(want))
        self.assertLess(max(abs(a - b) for a, b in zip(eff, want)), 1e-6)


if __name__ == "__main__":
    unittest.main()
