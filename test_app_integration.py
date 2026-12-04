"""Integration regression for the frozen 1FKF Richards +1.4 model."""

import hashlib
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT / "data" / "reference" / "1fkf_baseline"

EXPECTED_COMPLEX_SHA256 = (
    "a61e107f6fe64dd571e241f0373abf5742118f518d23d9cdf2f169c863774123"
)

EXPECTED_RADII_SHA256 = (
    "e51bdda282a1280497ecb78a663776ab451f757731d16f23d9fe703ec6c72a43"
)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class AppIntegrationTests(unittest.TestCase):
    def test_richards_plus_1p4_reference(self):
        manifest = REFERENCE / "manifest.json"
        radii = REFERENCE / "radii_richards_vadar14_plus1p4.json"

        self.assertTrue(
            manifest.is_file(),
            f"Missing reference: {manifest}",
        )
        self.assertTrue(
            radii.is_file(),
            f"Missing reference: {radii}",
        )
        self.assertEqual(
            sha256(radii),
            EXPECTED_RADII_SHA256,
            "Reference radii file differs from the verified original.",
        )

        with tempfile.TemporaryDirectory(
            prefix="pycasta_regression_"
        ) as tmp:
            output = Path(tmp)

            completed = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "app.py"),
                    "radii",
                    str(manifest),
                    "--radii-file",
                    str(radii),
                    "--samples",
                    "0",
                    "--out",
                    str(output),
                ],
                cwd=ROOT,
                capture_output=True,
                text=True,
                errors="replace",
                timeout=300,
            )

            diagnostics = (
                f"STDOUT:\n{completed.stdout}\n"
                f"STDERR:\n{completed.stderr}"
            )

            self.assertEqual(
                completed.returncode,
                0,
                diagnostics,
            )

            complexes = list(
                output.rglob("cast_complex_all_dims.json")
            )
            self.assertEqual(
                len(complexes),
                1,
                diagnostics,
            )
            self.assertEqual(
                sha256(complexes[0]),
                EXPECTED_COMPLEX_SHA256,
                "Complex differs from the documented reference.",
            )

            results = list(output.rglob("results.json"))
            self.assertEqual(
                len(results),
                1,
                diagnostics,
            )

            result = json.loads(
                results[0].read_text(encoding="utf-8-sig")
            )

            self.assertEqual(
                result["status"],
                "research_alpha",
            )

            regions = result["regions"]
            self.assertIsInstance(regions, list)
            self.assertEqual(len(regions), 5)

            total_mouths = 0

            for region in regions:
                with self.subTest(
                    region_id=region["region_id"]
                ):
                    self.assertIsInstance(
                        region["mouths"],
                        list,
                    )
                    self.assertEqual(
                        region["n_mouths"],
                        len(region["mouths"]),
                    )
                    total_mouths += len(region["mouths"])

            self.assertEqual(total_mouths, 4)


if __name__ == "__main__":
    unittest.main()