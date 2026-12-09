import unittest

from pycasta2.radius_models import MODELS, assign
from test_radius_castp_protor import ROWS, make

SE_ROWS = [
    ("MET", "N", "N", 1.0, 0.0, 0.0, "", ""),
    ("MET", "SE", "SE", 2.0, 0.0, 0.0, "", ""),
    ("MET", "CE", "C", 3.0, 0.0, 0.0, "", ""),
]


class CastpProtorSeTests(unittest.TestCase):
    def test_registered_and_base_model_kept(self):
        self.assertIn("castp_protor_se", MODELS)
        self.assertIn("castp_protor", MODELS)

    def test_base_model_still_rejects_selenium(self):
        ppdb, coords = make(SE_ROWS)
        with self.assertRaises(ValueError) as ctx:
            assign("castp_protor", ppdb, coords, "x.pdb", [], probe=1.4)
        self.assertIn("unsupported element", str(ctx.exception))

    def test_se_in_met_uses_sulfur_radius(self):
        ppdb, coords = make(SE_ROWS)
        eff, meta = assign("castp_protor_se", ppdb, coords, "x.pdb", [], probe=1.4)
        self.assertEqual(meta["base_atomic_radii"], [1.64, 1.77, 1.88])
        self.assertEqual(meta["model"], "castp_protor_se")
        self.assertAlmostEqual(eff[1], 3.17)
        self.assertEqual(meta["assignments"][1]["normalized_from"], "SE")
        self.assertIsNone(meta["assignments"][0]["normalized_from"])

    def test_selenium_outside_met_is_rejected(self):
        rows = [SE_ROWS[0], ("SEC", "SE", "SE", 2.0, 0.0, 0.0, "", ""), SE_ROWS[2]]
        ppdb, coords = make(rows)
        with self.assertRaises(ValueError) as ctx:
            assign("castp_protor_se", ppdb, coords, "x.pdb", [], probe=1.4)
        self.assertIn("unsupported element", str(ctx.exception))

    def test_other_atoms_identical_between_models(self):
        ppdb, coords = make(ROWS)
        a, _ = assign("castp_protor", ppdb, coords, "x.pdb", [], probe=1.4)
        b, _ = assign("castp_protor_se", ppdb, coords, "x.pdb", [], probe=1.4)
        self.assertEqual(a, b)


if __name__ == "__main__":
    unittest.main()
