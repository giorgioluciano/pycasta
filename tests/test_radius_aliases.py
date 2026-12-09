import unittest
from types import SimpleNamespace

import pandas as pd

from pycasta2.radius_models import ALIASES, MODELS, assign


class PycastaUniversalAlias(unittest.TestCase):
    def setUp(self):
        rows = [dict(x_coord=float(i), y_coord=0., z_coord=0., chain_id='A', residue_number=1,
                     residue_name='GLY', atom_name='N') for i in range(4)]
        df = pd.DataFrame(rows)
        self.ppdb = SimpleNamespace(df={'ATOM': df})
        self.coords = df[['x_coord', 'y_coord', 'z_coord']].to_numpy().tolist()

    def test_ids(self):
        self.assertIn('pycasta_universal', MODELS)
        self.assertNotIn('legacy_element', MODELS)
        self.assertEqual(ALIASES, {'legacy_element': 'pycasta_universal'})

    def test_alias_gives_identical_radii(self):
        old, meta_old = assign('legacy_element', self.ppdb, self.coords, 'unused', [1.7] * 4)
        new, meta_new = assign('pycasta_universal', self.ppdb, self.coords, 'unused', [1.7] * 4)
        self.assertEqual(old, new)
        self.assertEqual(meta_old['model'], 'pycasta_universal')
        self.assertEqual(meta_old['requested_model'], 'legacy_element')
        self.assertEqual(meta_new['requested_model'], 'pycasta_universal')
        self.assertEqual(meta_old['status'], meta_new['status'])

    def test_probe_is_added_once_for_both_ids(self):
        for name in ('legacy_element', 'pycasta_universal'):
            values, meta = assign(name, self.ppdb, self.coords, 'unused', [1.7] * 4, probe=1.4)
            self.assertEqual(values, [round(1.7 + 1.4, 8)] * 4)
            self.assertEqual(meta['base_atomic_radii'], [1.7] * 4)
            self.assertEqual(meta['probe_radius'], 1.4)

    def test_zero_probe_leaves_radii_unchanged(self):
        values, _ = assign('pycasta_universal', self.ppdb, self.coords, 'unused', [1.7] * 4, probe=0.0)
        self.assertEqual(values, [1.7] * 4)


if __name__ == '__main__':
    unittest.main()