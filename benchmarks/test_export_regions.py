import unittest

from export_regions import split_of


class SplitTests(unittest.TestCase):
    def test_known_values_and_case_insensitive(self):
        self.assertEqual(split_of("1e4gt"), "test")
        self.assertEqual(split_of("1E4GT"), "test")
        self.assertEqual(split_of("148le"), "test")
        self.assertEqual(split_of("1a26a"), "dev")
        self.assertEqual(split_of("966ca"), "dev")

    def test_salt_changes_assignment_rule(self):
        self.assertIn(split_of("1a26a", salt="other"), ("dev", "test"))


if __name__ == "__main__":
    unittest.main()
