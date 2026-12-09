import unittest

from pycasta2.pdb_clean import clean_pdb_text


def line(rec, serial, name, alt, res, chain, seq, icode, x, el):
    return "%-6s%5d %-4s%s%3s %s%4d%s   %8.3f%8.3f%8.3f  1.00  0.00          %2s" % (rec, serial, name, alt, res, chain, seq, icode, x, 0.0, 0.0, el)


TEXT = "\n".join([
    "HEADER something",
    "MODEL        1",
    line("ATOM", 1, " CA ", "A", "ALA", "A", 1, " ", 1.0, "C"),
    line("ATOM", 2, " CA ", "B", "ALA", "A", 1, " ", 1.5, "C"),
    line("ATOM", 3, " N  ", " ", "ALA", "A", 1, " ", 2.0, "N"),
    line("ATOM", 4, " H  ", " ", "ALA", "A", 1, " ", 3.0, "H"),
    line("ATOM", 5, " CA ", " ", "GLY", "A", 2, "A", 4.0, "C"),
    "TER",
    line("HETATM", 6, " C1 ", " ", "BNZ", "A", 400, " ", 5.0, "C"),
    "ANISOU    1  CA  ALA A   1",
    "ENDMDL",
    "MODEL        2",
    line("ATOM", 7, " CA ", " ", "ALA", "A", 1, " ", 9.0, "C"),
    "ENDMDL",
])


class CleanTests(unittest.TestCase):
    def test_clean(self):
        out = clean_pdb_text(TEXT).splitlines()
        atoms = [l for l in out if l.startswith(("ATOM", "HETATM"))]
        self.assertEqual(len(atoms), 4)
        self.assertTrue(all(l[16] == " " and l[26] == " " for l in atoms))
        self.assertEqual(float(atoms[0][30:38]), 1.0)
        self.assertFalse(any(" H " in l[12:16] + " " for l in atoms))
        self.assertNotIn("HEADER something", out)
        self.assertNotIn("MODEL        2", out)
        self.assertFalse(any("ANISOU" in l for l in out))
        self.assertEqual(out[-1], "END")
        self.assertIn("TER", out)

    def test_idempotent(self):
        once = clean_pdb_text(TEXT)
        self.assertEqual(clean_pdb_text(once), once)


if __name__ == "__main__":
    unittest.main()
