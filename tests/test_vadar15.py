import unittest
from pycasta2.vadar15_richards import atom_type,assign_records,load_data
class Tests(unittest.TestCase):
    def radius(self,res,atom):return assign_records([dict(residue_name=res,atom_name=atom)])[0][0]
    def test_tables_not_mod(self):
        d=load_data()['radii'];self.assertEqual(d['C3H'],1.85);self.assertEqual(d['C4'],0);self.assertEqual(d['FE'],1.7)
    def test_alias(self):self.assertEqual(self.radius('ASN','AD1'),1.4);self.assertEqual(self.radius('GLN','AE2'),1.8)
    def test_trp(self):self.assertEqual(self.radius('TRP','CB'),1.7)
    def test_aromatic(self):self.assertEqual(self.radius('PHE','CD1'),1.85)
    def test_terminal(self):self.assertEqual(self.radius('UNK','OXT'),1.5)
    def test_global_precedence(self):self.assertEqual(self.radius('HEM','CA'),2);self.assertEqual(self.radius('UNK','N'),1.7)
    def test_deu(self):self.assertEqual(self.radius('DEU','CA'),1.99)
    def test_unknown(self):
        with self.assertRaises(ValueError):self.radius('UNK','XX')
    def test_hydrogen(self):
        with self.assertRaises(ValueError):self.radius('ALA','H')
    def test_mse_no_invented_se(self):
        self.assertEqual(self.radius('MSE','SD'),1.85)
        with self.assertRaises(ValueError):self.radius('MSE','SE')
if __name__=='__main__':unittest.main()
