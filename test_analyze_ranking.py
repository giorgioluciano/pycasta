import unittest

import pandas as pd

from analyze_ranking import RULES, ranks_for

REG = pd.DataFrame({"pdb": ["a"] * 3, "region_id": [0, 1, 2], "classification": ["cavity", "pocket", "pocket"],
                    "tetvol": [100.0, 50.0, 10.0], "n_lining_atoms": [5, 4, 3]})
DCA = pd.DataFrame({"pdb": ["a"] * 6, "region_id": [0, 1, 2, 0, 1, 2], "ligand": ["L1"] * 3 + ["L2"] * 3,
                    "dca_A": [10.0, 3.0, 9.0, 2.0, 10.0, 9.0]})


def run(name):
    f, key = RULES[name]
    out = ranks_for(f, key, REG, DCA, 4.0)
    return dict(zip(out["ligand"], out["rank"]))


class RankingTests(unittest.TestCase):
    def test_all_classes_cavity_first(self):
        self.assertEqual(run("tetvol_all"), {"L1": 2, "L2": 1})

    def test_noncavity_promotes_pocket_and_drops_cavity_only_ligand(self):
        self.assertEqual(run("tetvol_noncavity"), {"L1": 1})


if __name__ == "__main__":
    unittest.main()
