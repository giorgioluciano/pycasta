import unittest

import numpy as np

from build_cons_features import region_cons

CELLS = np.array([[0, 1, 2, 3], [2, 2, 2, 2]])
ATOM_RES = np.array([0, 0, 1, 2])
RES_SCORE = np.array([1.0, np.nan, 0.5])


class ConsFeatureTests(unittest.TestCase):
    def test_mean_max_top3_rel(self):
        row = region_cons(CELLS, {"region_id": 3, "tetra_indices": [0]}, ATOM_RES, RES_SCORE, 0.7)
        self.assertEqual(row["region_id"], 3)
        self.assertAlmostEqual(row["cons_mean"], 0.75)
        self.assertAlmostEqual(row["cons_max"], 1.0)
        self.assertAlmostEqual(row["cons_top3"], 0.75)
        self.assertAlmostEqual(row["cons_rel"], 0.05)

    def test_region_without_scored_residue_is_nan(self):
        row = region_cons(CELLS, {"region_id": 4, "tetra_indices": [1]}, ATOM_RES, RES_SCORE, 0.7)
        self.assertTrue(np.isnan(row["cons_mean"]))


if __name__ == "__main__":
    unittest.main()
