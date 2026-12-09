import unittest
from types import SimpleNamespace
from unittest import mock

import pandas as pd

from pycasta2 import radius_models as rm


def make(elements):
    rows = [dict(x_coord=float(i), y_coord=0., z_coord=0., chain_id='A', residue_number=1,
                 residue_name='GLY', atom_name='X', element_symbol=e) for i, e in enumerate(elements)]
    df = pd.DataFrame(rows)
    return SimpleNamespace(df={'ATOM': df}), df[['x_coord', 'y_coord', 'z_coord']].to_numpy().tolist()


class ElementReport(unittest.TestCase):
    def test_counts_and_defaulted_elements(self):
        ppdb, coords = make(['C', 'C', 'ZN', '', 'S'])
        legacy = [1.7, 1.7, 1.5, 1.5, 1.8]
        with mock.patch.object(rm, '_legacy_table', return_value=({'C': 1.7, 'S': 1.8}, 1.5)):
            values, meta = rm.assign('pycasta_universal', ppdb, coords, 'unused', legacy)
        rep = meta['element_report']
        self.assertEqual(rep['element_counts'], {'': 1, 'C': 2, 'S': 1, 'ZN': 1})
        self.assertEqual(rep['defaulted_atoms'], 2)
        self.assertEqual(rep['defaulted_elements'], {'': 1, 'ZN': 1})
        self.assertEqual(rep['empty_element_atoms'], 1)
        self.assertEqual(values, legacy)

    def test_no_default_atoms(self):
        ppdb, coords = make(['C', 'N'])
        with mock.patch.object(rm, '_legacy_table', return_value=({'C': 1.7, 'N': 1.55}, 1.5)):
            _, meta = rm.assign('legacy_element', ppdb, coords, 'unused', [1.7, 1.55])
        self.assertEqual(meta['element_report']['defaulted_atoms'], 0)

    def test_report_absent_without_table(self):
        ppdb, coords = make(['C'])
        with mock.patch.object(rm, '_legacy_table', return_value=(None, None)):
            values, meta = rm.assign('pycasta_universal', ppdb, coords, 'unused', [1.7])
        self.assertIsNone(meta['element_report'])
        self.assertEqual(values, [1.7])


if __name__ == '__main__':
    unittest.main()