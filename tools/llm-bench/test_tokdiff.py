import json
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tokdiff


def enc_cp(s):
    return list(s)


def enc_mod(s):
    return [9, 9] if s == "cd" else list(s)


class TestTokDiff(unittest.TestCase):
    def test_match_fraction_and_first_diff(self):
        report = tokdiff.compare(["ab", "cd", "ef"], enc_cp, enc_mod)
        self.assertEqual(report["total"], 3)
        self.assertEqual(report["matched"], 2)
        self.assertAlmostEqual(report["match_fraction"], 2 / 3)
        first_diff = report["first_diff"]
        self.assertEqual(first_diff["index"], 1)
        self.assertEqual(first_diff["string"], "cd")
        self.assertEqual(first_diff["ids_a"], list("cd"))
        self.assertEqual(first_diff["ids_b"], [9, 9])
        self.assertEqual(first_diff["first_diff_pos"], 0)

    def test_all_match(self):
        report = tokdiff.compare(["ab", "cd"], enc_cp, enc_cp)
        self.assertEqual(report["matched"], report["total"])
        self.assertEqual(report["match_fraction"], 1.0)
        self.assertIsNone(report["first_diff"])

    def test_empty(self):
        report = tokdiff.compare([], enc_cp, enc_cp)
        self.assertEqual(report["total"], 0)
        self.assertEqual(report["match_fraction"], 1.0)
        self.assertIsNone(report["first_diff"])

    def test_load_strings_roundtrip(self):
        with tempfile.NamedTemporaryFile("w", encoding="utf-8", delete=False) as f:
            path = f.name
            f.write(json.dumps("a\nb") + "\n")
            f.write(json.dumps("plain") + "\n")
        try:
            self.assertEqual(tokdiff.load_strings(path), ["a\nb", "plain"])
        finally:
            os.unlink(path)

    def test_gguf_says_unsupported(self):
        with self.assertRaises(SystemExit) as ctx:
            tokdiff.load_tokenizer("/nonexistent/x.gguf")
        self.assertIn("tokenizer.json", str(ctx.exception))

    def test_missing_file_names_path_and_server(self):
        with self.assertRaises(SystemExit) as ctx:
            tokdiff.load_tokenizer("/nonexistent/tokenizer.json")
        message = str(ctx.exception)
        self.assertIn("/nonexistent/tokenizer.json", message)
        self.assertIn("deweyserver", message)


if __name__ == "__main__":
    unittest.main()
