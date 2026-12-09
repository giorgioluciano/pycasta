import tempfile
import unittest
from pathlib import Path

import prep_huang48 as prep


def rec(kind, serial, name, res, chain, resseq, xyz, el, alt=" "):
    return "%-6s%5d %-4s%s%3s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s" % (
        kind, serial, name, alt, res, chain, resseq, xyz[0], xyz[1], xyz[2], el)


class PrepTests(unittest.TestCase):
    def write(self, lines):
        path = Path(tempfile.mkdtemp()) / "x.pdb"
        path.write_text("\n".join(lines) + "\n")
        return path

    def test_parse_drops_water_hydrogen_and_second_altloc(self):
        atoms = prep.parse(self.write([
            rec("ATOM", 1, "CA", "ALA", "A", 1, (0, 0, 0), "C"),
            rec("ATOM", 2, "CB", "ALA", "A", 1, (1, 0, 0), "C", alt="B"),
            rec("ATOM", 3, "H", "ALA", "A", 1, (2, 0, 0), "H"),
            rec("HETATM", 4, "O", "HOH", "A", 2, (3, 0, 0), "O"),
            rec("HETATM", 5, "C1", "LIG", "A", 3, (4, 0, 0), "C"),
        ]))
        self.assertEqual([a["res"] for a in atoms], ["ALA", "LIG"])

    def test_chain_ligand_includes_atom_and_hetatm(self):
        atoms = prep.parse(self.write([
            rec("ATOM", 1, "N", "ALA", "E", 1, (0, 0, 0), "N"),
            rec("ATOM", 2, "N", "PRO", "I", 1, (5, 0, 0), "N"),
            rec("HETATM", 3, "C1", "IVA", "I", 2, (6, 0, 0), "C"),
        ]))
        self.assertEqual(len(prep.pick_ligand(atoms, [], "I")), 2)

    def test_first_chain_copy_only(self):
        atoms = prep.parse(self.write([
            rec("HETATM", 1, "C1", "XYZ", "B", 1, (0, 0, 0), "C"),
            rec("HETATM", 2, "C1", "XYZ", "A", 1, (9, 0, 0), "C"),
        ]))
        lig = prep.pick_ligand(atoms, ["XYZ"], None)
        self.assertEqual({a["chain"] for a in lig}, {"A"})

    def test_contact_chains(self):
        atoms = prep.parse(self.write([
            rec("ATOM", 1, "N", "ALA", "A", 1, (0, 0, 0), "N"),
            rec("ATOM", 2, "N", "ALA", "B", 1, (50, 0, 0), "N"),
            rec("HETATM", 3, "C1", "XYZ", "A", 2, (2, 0, 0), "C"),
        ]))
        lig = [a for a in atoms if a["rec"] == "HETATM"]
        prot = [a for a in atoms if a["rec"] == "ATOM"]
        self.assertEqual(prep.contact_chains(prot, lig), {"A"})

    def test_lig_line_is_single_group(self):
        atoms = prep.parse(self.write([rec("HETATM", 7, "C1", "XYZ", "B", 12, (1.5, 2.5, 3.5), "C")]))
        line = prep.lig_line(atoms[0])
        self.assertEqual((line[:6], line[17:20], line[21], line[22:26].strip()), ("HETATM", "LIG", "Z", "1"))
        self.assertAlmostEqual(float(line[30:38]), 1.5)
        self.assertAlmostEqual(float(line[46:54]), 3.5)


if __name__ == "__main__":
    unittest.main()
