import unittest

import numpy as np

from build_features import atom_flags, region_features

ASSIGN = [
    {"index": 0, "residue_name": "LEU", "atom_name": "CA", "element": "C"},
    {"index": 1, "residue_name": "LEU", "atom_name": "CB", "element": "C"},
    {"index": 2, "residue_name": "SER", "atom_name": "N", "element": "N"},
    {"index": 3, "residue_name": "ASP", "atom_name": "OD1", "element": "O"},
]


class FeatureTests(unittest.TestCase):
    def test_composition_and_shape(self):
        xyz = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
        cells = np.array([[0, 1, 2, 3]])
        row = region_features(cells, xyz, atom_flags(ASSIGN), {"region_id": 7, "tetra_indices": [0]}, xyz.mean(axis=0), 1.0)
        self.assertEqual(row["region_id"], 7)
        self.assertAlmostEqual(row["frac_C"], 0.5)
        self.assertAlmostEqual(row["frac_N"], 0.25)
        self.assertAlmostEqual(row["frac_O"], 0.25)
        self.assertAlmostEqual(row["frac_S"], 0.0)
        self.assertAlmostEqual(row["frac_hydrophobic"], 0.5)
        self.assertAlmostEqual(row["frac_charged"], 0.25)
        self.assertAlmostEqual(row["frac_polar"], 0.25)
        self.assertAlmostEqual(row["frac_aromatic"], 0.0)
        self.assertAlmostEqual(row["frac_backbone"], 0.5)
        self.assertGreater(row["extent"], 0.0)


if __name__ == "__main__":
    unittest.main()
