
import unittest
from pathlib import Path

from pycasta2 import radius_models as rm

PARAM = rm.DEFAULT_PARAM


def independent_parse(path):
    rows = {}
    for raw in Path(path).read_text(encoding='utf-8-sig').splitlines():
        body = raw.split('#', 1)[0].split()
        if not body or body[0] == 'resi':
            continue
        rows.setdefault((body[0], body[1]), set()).add(float(body[5]))
    return rows


@unittest.skipUnless(Path(PARAM).exists(), 'Alpha Shapes 4.1 param.dat not available locally')
class Alpha41ParamTable(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.table, cls.duplicates = rm.load_param(PARAM)

    def test_table_equals_independent_parse(self):
        ref = independent_parse(PARAM)
        self.assertEqual(set(ref), set(self.table))
        for key, radii in ref.items():
            self.assertEqual(len(radii), 1, key)
            self.assertEqual(self.table[key], next(iter(radii)), key)

    def test_documented_values(self):
        for key, value in ((('ALA', 'N'), 1.625), (('ALA', 'O'), 1.48), (('ARG', 'CB'), 1.952),
                           (('ARG', 'NE'), 1.625), (('ARG', 'CZ'), 1.125), (('ASN', 'CG'), 1.875)):
            self.assertAlmostEqual(self.table[key], value, places=9, msg=str(key))

    def test_every_row_is_returned_by_lookup(self):
        records = [dict(residue_name=r, atom_name=a) for (r, a) in sorted(self.table)
                   if self.table[(r, a)] > 0]
        values, _ = rm.lookup_records(records, self.table)
        self.assertEqual(values, [self.table[(r['residue_name'], r['atom_name'])] for r in records])

    def test_unknown_atoms_have_no_pdb2alf_style_fallback(self):
        for res, atom in (('ALA', 'XX9'), ('ALA', 'HZZ')):
            with self.assertRaises(ValueError) as ctx:
                rm.lookup_records([dict(residue_name=res, atom_name=atom)], self.table)
            self.assertIn('no fallback', str(ctx.exception))


if __name__ == '__main__':
    unittest.main()
