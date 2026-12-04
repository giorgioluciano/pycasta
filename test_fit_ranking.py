import unittest

import pandas as pd

from fit_ranking import add_features, ranks_from_scores

REG = pd.DataFrame({"pdb": ["a"] * 3, "region_id": [0, 1, 2], "tetvol": [100.0, 50.0, 10.0],
                    "n_lining_atoms": [10, 5, 2], "classification": ["pocket", "cavity", "pocket"]})
DCA = pd.DataFrame({"pdb": ["a"] * 3, "region_id": [0, 1, 2], "ligand": ["L"] * 3, "dca_A": [9.0, 9.0, 2.0]})


class FitTests(unittest.TestCase):
    def test_scores_define_rank(self):
        self.assertEqual(int(ranks_from_scores(REG, [0.1, 0.2, 0.9], DCA, 4.0)["rank"].iloc[0]), 1)
        self.assertEqual(int(ranks_from_scores(REG, [0.9, 0.2, 0.1], DCA, 4.0)["rank"].iloc[0]), 3)

    def test_relative_volume_and_rank_fraction(self):
        d = add_features(REG)
        self.assertAlmostEqual(d["tetvol_rel"].iloc[1], 0.5)
        self.assertEqual(list(d["vol_rank_frac"].round(4)), [0.3333, 0.6667, 1.0])


if __name__ == "__main__":
    unittest.main()
