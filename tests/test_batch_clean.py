import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from pycasta2 import batch_pycasta as bp
import test_batch_tools as tb


def atom(serial, name, alt, x):
    return "ATOM  %5d %-4s%s%3s %s%4d %s  %8.3f%8.3f%8.3f  1.00  0.00           C" % (serial, name, alt, "ALA", "A", 1, " ", x, 0.0, 0.0)


class CleanOptionTests(unittest.TestCase):
    def test_clean_copy_is_used_and_original_untouched(self):
        seen = {}

        def runner(cmd, **kw):
            path = Path(cmd[cmd.index("pycasta2.run_cast_pdb") + 1])
            seen["path"] = path
            seen["text"] = path.read_text(encoding="utf-8")
            tb.write_run(Path(cmd[cmd.index("--out") + 1]), [5.0])
            return SimpleNamespace(returncode=0, stdout="", stderr="")

        original = "\n".join([atom(1, " CA ", "A", 1.0), atom(2, " CA ", "B", 2.0), tb.PDB]) + "\n"
        with tempfile.TemporaryDirectory() as tmp:
            pdb = Path(tmp) / "1AKE.pdb"
            pdb.write_text(original, encoding="utf-8")
            opts = dict(tb.RunOneTests.OPTS, clean=True)
            st = bp.run_one(pdb, Path(tmp) / "out", opts, runner)
            self.assertEqual(st["status"], "ok")
            self.assertTrue(st["stamp"]["clean"])
            self.assertTrue(seen["path"].name.endswith("_clean.pdb"))
            atoms = [l for l in seen["text"].splitlines() if l.startswith("ATOM")]
            self.assertEqual(len(atoms), 1)
            self.assertEqual(atoms[0][16], " ")
            self.assertEqual(pdb.read_text(encoding="utf-8"), original)

    def test_hed_is_not_a_ligand(self):
        self.assertIn("HED", bp.ADDITIVES)


if __name__ == "__main__":
    unittest.main()
