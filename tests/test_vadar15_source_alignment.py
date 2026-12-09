import unittest
from pycasta2 import vadar15_richards as v


class VadarSourceAlignment(unittest.TestCase):
    def test_alias_applied_before_rules(self):
        self.assertEqual(v.atom_type('GLN', 'AE1'), ('OE1', 'O1'))
        self.assertEqual(v.atom_type('GLN', 'AE2'), ('NE2', 'N3HH'))
        self.assertEqual(v.atom_type('ASN', 'AD1'), ('OD1', 'O1'))
        self.assertEqual(v.atom_type('ASN', 'AD2'), ('ND2', 'N3HH'))

    def test_terminal_oxygens_any_residue(self):
        for name in ('OT', 'OXT', 'OT1', 'OT2'):
            self.assertEqual(v.atom_type('HOH', name), (name, 'O1O2H'))

    def test_backbone_and_deu(self):
        self.assertEqual(v.atom_type('ALA', 'CA'), ('CA', 'C4H'))
        self.assertEqual(v.atom_type('DEU', 'CA'), ('CA', 'C4D'))
        self.assertEqual(v.atom_type('GLY', 'C'), ('C', 'C3'))
        self.assertEqual(v.atom_type('GLY', 'O'), ('O', 'O1'))
        self.assertEqual(v.atom_type('GLY', 'N'), ('N', 'N3H'))

    def test_zn_wildcard(self):
        self.assertEqual(v.atom_type('ZN', 'ZN'), ('ZN', 'Z2ION'))

    def test_trp_cb_anomaly_reproduced(self):
        self.assertEqual(v.atom_type('TRP', 'CB'), ('CB', 'N3H'))

    def test_names_vadar_cannot_read_are_rejected(self):
        for res, name in (('ARG', 'NEH1'), ('ASN', 'NOD1'), ('GLN', 'NOE1'), ('TRP', 'CEH2'), ('HEM', 'N A')):
            with self.assertRaises(ValueError):
                v.atom_type(res, name)


if __name__ == '__main__':
    unittest.main()