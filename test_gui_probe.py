import unittest
from types import SimpleNamespace

try:
    import desktop_app
except ImportError:  # tkinter not available
    desktop_app = None


@unittest.skipIf(desktop_app is None, 'tkinter not available')
class ProbeField(unittest.TestCase):
    def read(self, text):
        fake = SimpleNamespace(probe=SimpleNamespace(get=lambda: text))
        return desktop_app.CastWindow.read_probe(fake)

    def test_valid_values(self):
        self.assertEqual(self.read('0'), 0.0)
        self.assertEqual(self.read('1.4'), 1.4)
        self.assertEqual(self.read(' 1,4 '), 1.4)

    def test_invalid_values(self):
        for text in ('', 'abc', '-1', 'nan', 'inf', '1.4.2'):
            with self.subTest(text=text):
                with self.assertRaises(ValueError):
                    self.read(text)


if __name__ == '__main__':
    unittest.main()