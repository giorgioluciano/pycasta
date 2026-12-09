import json
import tempfile
import unittest

from pycasta2 import batch_pycasta as bp
import test_batch_tools as tb


class ClassFilterTests(unittest.TestCase):
    def test_connectors_are_scored_by_default(self):
        with tempfile.TemporaryDirectory() as tmp:
            cx, mf, rs = tb.write_run(tmp, [40.0, 5.0])
            data = json.loads(rs.read_text())
            data["regions"][1]["classification"] = "multiple_connector"
            rs.write_text(json.dumps(data))
            default = bp.evaluate_run(tb.PDB, cx, mf, rs)
            self.assertEqual(default["n_regions"], 2)
            self.assertEqual(default["ligands"][0]["rank_tetvol"], 1)
            only = bp.evaluate_run(tb.PDB, cx, mf, rs, classes=("pocket", "cavity"))
            self.assertEqual(only["n_regions"], 1)
            self.assertIsNone(only["ligands"][0]["rank_tetvol"])


if __name__ == "__main__":
    unittest.main()
