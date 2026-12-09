import unittest
from pycasta2.castp_radii import protor_radius, P_RADIUS
from pycasta2.radius_models import MODELS


class ProtorSeP(unittest.TestCase):
    def test_registered(self):
        self.assertIn("castp_protor_se_p", MODELS)
        self.assertIn("castp_protor_se", MODELS)

    def test_p_requires_flag(self):
        with self.assertRaises(ValueError):
            protor_radius("THR", "P", "P")
        self.assertEqual(protor_radius("THR", "P", "P", allow_p=True), P_RADIUS)
        self.assertEqual(P_RADIUS, 1.82)

    def test_phosphate_oxygens_unchanged(self):
        for atom in ("O1P", "O2P", "O3P"):
            self.assertEqual(protor_radius("SER", atom, "O", allow_p=True), 1.42)

    def test_standard_atoms_unchanged(self):
        for args, r in ((("ALA", "C", "C"), 1.61), (("PHE", "CD2", "C"), 1.76), (("LYS", "CE", "C"), 1.88),
                        (("SER", "OG", "O"), 1.46), (("CYS", "SG", "S"), 1.77), (("PRO", "N", "N"), 1.64)):
            self.assertEqual(protor_radius(*args), r)
            self.assertEqual(protor_radius(*args, allow_p=True), r)

    def test_se_still_unsupported_here(self):
        with self.assertRaises(ValueError):
            protor_radius("MET", "SE", "SE", allow_p=True)


if __name__ == "__main__":
    unittest.main()
