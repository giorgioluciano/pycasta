import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from pycasta2.castp_radii import build_radii, parse_atoms, protor_radius

PDB = (
    "ATOM      1  N   ALA A   1      10.000  10.000  10.000  1.00  0.00           N  \n"
    "ATOM      2  CA  ALA A   1      11.000  10.000  10.000  1.00  0.00           C  \n"
    "ATOM      3  C   ALA A   1      11.500  11.300  10.000  1.00  0.00           C  \n"
    "ATOM      4  O   ALA A   1      11.000  12.300  10.000  1.00  0.00           O  \n"
    "ATOM      5  CB  ALA A   1      11.600   9.000  10.900  1.00  0.00           C  \n"
    "ATOM      6  H   ALA A   1      10.000  10.900  10.000  1.00  0.00           H  \n"
    "ATOM      7  OH  TYR A   2      14.000  14.000  14.000  1.00  0.00           O  \n"
    "ATOM      8  CZ  TYR A   2      15.000  14.000  14.000  1.00  0.00           C  \n"
    "ATOM      9  CE1 TYR A   2      16.000  14.000  14.000  1.00  0.00           C  \n"
    "HETATM   10  C1  FK5 A 200      20.000  20.000  20.000  1.00  0.00           C  \n"
)


class CastpRadiiTests(unittest.TestCase):
    def test_table_values(self):
        for res, name, el, want in [
            ("ALA", "N", "N", 1.64), ("ALA", "CA", "C", 1.88), ("ALA", "C", "C", 1.61), ("ALA", "O", "O", 1.42),
            ("ALA", "CB", "C", 1.88), ("GLY", "CA", "C", 1.88), ("SER", "OG", "O", 1.46), ("TYR", "OH", "O", 1.46),
            ("TYR", "CZ", "C", 1.61), ("TYR", "CE1", "C", 1.76), ("PHE", "CG", "C", 1.61), ("PHE", "CD1", "C", 1.76),
            ("ASP", "OD1", "O", 1.42), ("ASP", "CG", "C", 1.61), ("ARG", "CZ", "C", 1.61), ("ARG", "NH1", "N", 1.64),
            ("CYS", "SG", "S", 1.77), ("MET", "SD", "S", 1.77), ("TRP", "CD2", "C", 1.61), ("TRP", "CH2", "C", 1.76),
            ("HIS", "CE1", "C", 1.76), ("HIS", "CG", "C", 1.61), ("XXX", "C7", "C", 1.88), ("XXX", "O3", "O", 1.42),
        ]:
            with self.subTest(res=res, name=name):
                self.assertEqual(protor_radius(res, name, el), want)
        with self.assertRaises(ValueError):
            protor_radius("ALA", "ZN", "ZN")

    def test_parser_skips_hydrogens_and_hetatm(self):
        atoms = parse_atoms(PDB)
        self.assertEqual([a[1] for a in atoms], ["N", "CA", "C", "O", "CB", "OH", "CZ", "CE1"])

    def test_build_radii_roundtrip_and_checks(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            pdb = tmp / "x.pdb"
            pdb.write_text(PDB, encoding="utf-8")
            digest = hashlib.sha256(pdb.read_bytes()).hexdigest()
            coords = [[a[3][0], a[3][1], a[3][2]] for a in parse_atoms(PDB)]
            man = tmp / "m.json"
            man.write_text(json.dumps({"input_sha256": digest, "coordinates": coords}), encoding="utf-8")
            out = tmp / "sub" / "r.json"
            mout = tmp / "dm" / "manifest.json"
            info = build_radii(pdb, man, 1.4, out, mout)
            data = json.loads(out.read_text(encoding="utf-8"))
            derived = json.loads(mout.read_text(encoding="utf-8"))
            self.assertEqual(derived["atomic_radii"], data["atomic_radii"])
            self.assertEqual(derived["alpha_squared"], 0.0)
            self.assertEqual(derived["coordinates"], coords)
            self.assertEqual(info["atoms"], 8)
            self.assertEqual(data["atomic_radii"], [3.04, 3.28, 3.01, 2.82, 3.28, 2.86, 3.01, 3.16])
            self.assertEqual(data["input_sha256"], digest)
            bad = tmp / "bad.json"
            bad.write_text(json.dumps({"input_sha256": "0" * 64, "coordinates": coords}), encoding="utf-8")
            with self.assertRaises(ValueError):
                build_radii(pdb, bad, 1.4, tmp / "r2.json")
            shifted = [list(c) for c in coords]
            shifted[3][0] += 0.1
            man.write_text(json.dumps({"input_sha256": digest, "coordinates": shifted}), encoding="utf-8")
            with self.assertRaises(ValueError):
                build_radii(pdb, man, 1.4, tmp / "r3.json")
            man.write_text(json.dumps({"input_sha256": digest, "coordinates": coords[:-1]}), encoding="utf-8")
            with self.assertRaises(ValueError):
                build_radii(pdb, man, 1.4, tmp / "r4.json")
            with self.assertRaises(ValueError):
                build_radii(pdb, man, -1.0, tmp / "r5.json")


if __name__ == "__main__":
    unittest.main()
