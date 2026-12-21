import os
import shutil
import tempfile
import unittest

import capture_gate


def row(mean, std, black=0.05, white=0.02, magenta=0.0):
    return {"mean": mean, "std": std, "black": black, "white": white, "magenta": magenta}


class Gate(unittest.TestCase):
    def test_pass(self):
        self.assertEqual(
            capture_gate.capture_gate([row(60, 30), row(60, 30), row(60, 30)], [5.0, 3.0, 8.0]),
            [])

    def test_all_black(self):
        failures = capture_gate.capture_gate(
            [row(2.0, 3.0, black=0.5, white=0.0)] * 3, [])
        self.assertEqual(len(failures), 1)
        self.assertIn("all-black", failures[0])

    def test_blank_set(self):
        failures = capture_gate.capture_gate(
            [row(40.0, 0.5, black=0.0, white=0.0)] * 3, [])
        self.assertEqual(len(failures), 1)
        self.assertIn("blank", failures[0])

    def test_saturated_magenta(self):
        failures = capture_gate.capture_gate(
            [row(60, 30, magenta=0.9), row(60, 30), row(60, 30)], [5.0, 3.0])
        self.assertEqual(len(failures), 1)
        self.assertIn("saturated", failures[0])
        self.assertIn("magenta", failures[0])

    def test_frozen(self):
        failures = capture_gate.capture_gate(
            [row(60, 30), row(60, 30), row(60, 30)], [0.0, 0.01, 0.0])
        self.assertEqual(len(failures), 1)
        self.assertIn("frozen", failures[0])

    def test_night_not_gated(self):
        self.assertEqual(
            capture_gate.capture_gate(
                [row(60, 30), row(60, 30), row(10, 30)], [5.0, 3.0]),
            [])


class Baseline(unittest.TestCase):
    def test_find_baseline(self):
        root = tempfile.mkdtemp()
        try:
            for day in ("2026-01-01", "2026-01-02"):
                os.makedirs(os.path.join(root, day, "name"))
            self.assertTrue(
                capture_gate.find_baseline(root, "2026-01-02", "name").endswith(
                    "2026-01-01" + os.sep + "name"))
            self.assertIsNone(capture_gate.find_baseline(root, "2026-01-01", "name"))
        finally:
            shutil.rmtree(root)

    def test_changed_fraction(self):
        try:
            from PIL import Image
        except ImportError:
            self.skipTest("PIL not installed")
        root = tempfile.mkdtemp()
        try:
            a, b = os.path.join(root, "a"), os.path.join(root, "b")
            os.makedirs(a)
            os.makedirs(b)
            Image.new("RGB", (8, 8), (128, 128, 128)).save(os.path.join(a, "frame_0001.png"))
            Image.new("RGB", (8, 8), (128, 128, 128)).save(os.path.join(b, "frame_0001.png"))
            self.assertEqual(capture_gate.changed_fraction(a, b), 0.0)
            Image.new("RGB", (8, 8), (0, 0, 0)).save(os.path.join(a, "frame_0001.png"))
            Image.new("RGB", (8, 8), (255, 255, 255)).save(os.path.join(b, "frame_0001.png"))
            self.assertEqual(capture_gate.changed_fraction(a, b), 1.0)
        finally:
            shutil.rmtree(root)


if __name__ == "__main__":
    unittest.main()
