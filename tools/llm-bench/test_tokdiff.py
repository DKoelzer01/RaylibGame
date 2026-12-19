import json
import os
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tokdiff


def enc_cp(s):
    return list(s)


def enc_mod(s):
    return [9, 9] if s == "cd" else list(s)


def write_fake_llmrun(dirpath):
    """An executable stand-in for llmrun: prints the ord() of every character of each line of the lines file."""
    path = os.path.join(dirpath, "fake-llmrun")
    script = """#!/usr/bin/env python3
import os, sys
assert sys.argv[1] == "tokenize" and len(sys.argv) == 5 and sys.argv[4] == "special", sys.argv
if os.environ.get("FAKE_LLMRUN_LOG"):
    open(os.environ["FAKE_LLMRUN_LOG"], "a").write("call\\n")
lines = open(sys.argv[3], encoding="utf-8").read().split("\\n")
if lines and lines[-1] == "":
    lines.pop()
for ln in lines:
    print(" ".join(str(ord(c)) for c in ln))
"""
    with open(path, "w", encoding="utf-8") as f:
        f.write(script)
    os.chmod(path, 0o755)
    return path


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

    def test_escape_llmrun_line(self):
        self.assertEqual(tokdiff.escape_llmrun_line("a\nb\tc"), "a\\nb\\tc")
        with self.assertRaises(SystemExit):
            tokdiff.escape_llmrun_line("back\\slash")
        with self.assertRaises(SystemExit):
            tokdiff.escape_llmrun_line("cr\rhere")

    def test_gguf_backend_encodes_via_llmrun(self):
        with tempfile.TemporaryDirectory() as d:
            fake = write_fake_llmrun(d)
            label, encode = tokdiff.load_tokenizer("/fake/model.gguf", fake)
            self.assertEqual(label, "/fake/model.gguf")
            self.assertEqual(encode("ab"), [97, 98])
            self.assertEqual(encode("a\nb"), [97, 92, 110, 98])
            self.assertEqual(encode(""), [])

    def test_gguf_backend_missing_binary(self):
        with tempfile.TemporaryDirectory() as d:
            _, encode = tokdiff.load_tokenizer("/fake/model.gguf", d + "/no-such-llmrun")
            with self.assertRaises(SystemExit) as ctx:
                encode("ab")
            self.assertIn("llmrun binary not found", str(ctx.exception))

    def test_missing_file_names_path_and_server(self):
        with self.assertRaises(SystemExit) as ctx:
            tokdiff.load_tokenizer("/nonexistent/tokenizer.json")
        message = str(ctx.exception)
        self.assertIn("/nonexistent/tokenizer.json", message)
        self.assertIn("deweyserver", message)

    def test_encode_batch_llmrun_batches(self):
        with tempfile.TemporaryDirectory() as d:
            fake = write_fake_llmrun(d)
            log_path = os.path.join(d, "calls.log")
            os.environ["FAKE_LLMRUN_LOG"] = log_path
            try:
                strings = ["s" + str(i) for i in range(25)]
                result = tokdiff.encode_batch_llmrun("/fake/model.gguf", strings, fake, batch=10)
                with open(log_path, encoding="utf-8") as f:
                    log_lines = f.readlines()
                self.assertEqual(len(log_lines), 3)
                expected = [[ord(c) for c in ("s" + str(i))] for i in range(25)]
                self.assertEqual(result, expected)
            finally:
                del os.environ["FAKE_LLMRUN_LOG"]

    def test_encode_batch_llmrun_empty_string(self):
        with tempfile.TemporaryDirectory() as d:
            fake = write_fake_llmrun(d)
            result = tokdiff.encode_batch_llmrun("/fake/model.gguf", [""], fake, batch=10)
            self.assertEqual(result, [[]])

    def test_compare_ids_matches_compare(self):
        strings = ["ab", "cd", "ef"]
        ids_a = [list(enc_cp(s)) for s in strings]
        ids_b = [list(enc_mod(s)) for s in strings]
        result = tokdiff.compare_ids(strings, ids_a, ids_b)
        expected = tokdiff.compare(strings, enc_cp, enc_mod)
        self.assertEqual(result, expected)

    def test_llmrun_backend_skips_unpassable_strings(self):
        with tempfile.TemporaryDirectory() as d:
            strings_path = os.path.join(d, "strings.jsonl")
            with open(strings_path, "w", encoding="utf-8") as f:
                for s in ["plain", "back\\slash", "cr\rhere", "also plain"]:
                    f.write(json.dumps(s) + "\n")
            fake = write_fake_llmrun(d)
            proc = subprocess.run([sys.executable, tokdiff.__file__, strings_path,
                                   "--tok-a", "/fake/model.gguf", "--tok-b", "/fake/model.gguf",
                                   "--llmrun", fake], capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            report = json.loads(proc.stdout)
            self.assertEqual(report["total"], 2)
            self.assertEqual(report["matched"], 2)
            self.assertEqual(report["skipped"], 2)
            self.assertEqual(report["skipped_examples"], ["back\\slash", "cr\rhere"])
            self.assertIn("skipped 2", proc.stderr)

    def test_new_tokenizers_fails_with_pin_message(self):
        # #4680: tokenizers 1.0 has no Tokenizer.encode; load_tokenizer must fail naming the fix.
        import types
        class FakeTok:
            @staticmethod
            def from_file(path):
                return FakeTok()
        fake = types.ModuleType("tokenizers")
        fake.Tokenizer = FakeTok
        fake.__version__ = "1.0.0"
        saved = sys.modules.get("tokenizers")
        sys.modules["tokenizers"] = fake
        with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
            f.write("{}\n")
            path = f.name
        try:
            with self.assertRaises(SystemExit) as ctx:
                tokdiff.load_tokenizer(path)
            msg = str(ctx.exception)
            self.assertIn("tokenizers<0.23", msg)
            self.assertIn("1.0.0", msg)
        finally:
            os.unlink(path)
            if saved is None:
                del sys.modules["tokenizers"]
            else:
                sys.modules["tokenizers"] = saved


if __name__ == "__main__":
    unittest.main()
