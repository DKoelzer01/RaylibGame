#!/usr/bin/env python3
"""trader-examples checks for llmrun. Standard library only.

Builds llmrun and rbmconvert with CMake (Release, headless, LLM tools on)
unless LLMRUN/RBMCONVERT point at existing files. The synthetic model
patches qwen3.context_length in the synthetic GGUF from 128 to 4096 and
reconverits, so the trader prompt fits.
"""
import json
import os
import re
import struct
import subprocess
import tempfile
import unittest


_BUILD = None


def _run(args, timeout=600, env=None):
    return subprocess.run(args, capture_output=True, text=True, timeout=timeout, env=env)


def _existing(env):
    path = os.environ.get(env)
    return path if path and os.path.isfile(path) else None


def _bins():
    global _BUILD
    if _BUILD is not None:
        return _BUILD
    llmrun = _existing("LLMRUN")
    rbmconvert = _existing("RBMCONVERT")
    if llmrun and rbmconvert:
        _BUILD = (llmrun, rbmconvert)
        return _BUILD
    repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    build_dir = tempfile.mkdtemp(prefix="trader-examples-build-")
    out_dir = tempfile.mkdtemp(prefix="trader-examples-out-")
    proc = _run(["cmake", "-S", repo, "-B", build_dir, "-G", "Unix Makefiles",
                 "-DCMAKE_BUILD_TYPE=Release", "-DRAYLIBGAME_HEADLESS=ON",
                 "-DRAYLIBGAME_LLM_TOOLS=ON", "-DGAME_OUTPUT_DIR=" + out_dir])
    if proc.returncode != 0:
        raise AssertionError("cmake configure failed: " + proc.stderr)
    proc = _run(["cmake", "--build", build_dir, "--target", "llmrun", "rbmconvert", "-j", "4"])
    if proc.returncode != 0:
        raise AssertionError("cmake build failed: " + proc.stderr)
    llmrun = os.path.join(out_dir, "llmrun")
    rbmconvert = os.path.join(out_dir, "rbmconvert")
    if not (os.path.isfile(llmrun) and os.path.isfile(rbmconvert)):
        raise AssertionError("built binaries not found in %s" % out_dir)
    _BUILD = (llmrun, rbmconvert)
    return _BUILD


def _fields(line):
    out = {}
    for token in line.split()[1:]:
        if "=" in token:
            key, value = token.split("=", 1)
            out[key] = value
    return out


class TraderExamplesSynthetic(unittest.TestCase):
    def _make_model(self, d):
        _, rbmconvert = _bins()
        gguf = os.path.join(d, "synth.gguf")
        proc = _run([rbmconvert, "--synthetic", "--seed", "1",
                     os.path.join(d, "synth.rbm"), "--gguf", gguf])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        with open(gguf, "rb") as fh:
            data = bytearray(fh.read())
        key = b"qwen3.context_length"
        at = data.find(key)
        self.assertNotEqual(at, -1, "context_length key missing from synthetic GGUF")
        value_at = at + len(key) + 4  # u32 KV type follows the key bytes
        self.assertEqual(struct.unpack_from("<I", data, value_at - 4)[0], 4)
        self.assertEqual(struct.unpack_from("<I", data, value_at)[0], 128)
        struct.pack_into("<I", data, value_at, 4096)
        with open(gguf, "wb") as fh:
            fh.write(data)
        model = os.path.join(d, "synth4096.rbm")
        proc = _run([rbmconvert, gguf, model])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        return model

    def _lines_path(self):
        repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
        return os.path.join(repo, "tools", "llm", "trader_examples_lines.txt")

    def _read_lines(self):
        with open(self._lines_path(), "r", encoding="utf-8") as fh:
            return [line for line in fh.read().splitlines() if line.strip()]

    def _check_blocks(self, proc, inputs, count):
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        headers = [m.start() for m in re.finditer(r"^--- \d+ ---$", proc.stdout, flags=re.MULTILINE)]
        self.assertEqual(len(headers), count, proc.stdout)
        chunks = []
        for pos, nxt in zip(headers, headers[1:] + [len(proc.stdout)]):
            chunks.append(proc.stdout[pos:nxt])
        for idx, (chunk, expected_input) in enumerate(zip(chunks, inputs[:count]), 1):
            lines = chunk.splitlines()
            self.assertTrue(lines and lines[0] == "--- %d ---" % idx, chunk)
            self.assertIn("player: " + expected_input, lines, chunk)
            plan = next((l for l in lines if l.startswith("plan: ")), None)
            self.assertIsNotNone(plan, chunk)
            fields = _fields(plan)
            # Deterministic plans (first entry corrected to the observed "offer": "I will give"
            # is not a Proposal opener, so the step is OfferWait, and with no "each" the
            # reading price stays 0, so `outside` is false)
            expected_plan = (("offer", "egg", 2, 150), ("accept", "shears", 2, 140),
                             ("counter", "egg", 1, 150), ("talk", "-", 0, 0), ("talk", "-", 0, 0))[idx - 1]
            self.assertEqual(fields.get("action"), expected_plan[0], plan)
            self.assertEqual(fields.get("good"), expected_plan[1], plan)
            self.assertEqual(int(fields.get("count", "-1")), expected_plan[2], plan)
            self.assertEqual(int(fields.get("price", "-1")), expected_plan[3], plan)
            fallback = next((l for l in lines if l.startswith("fallback: ")), None)
            self.assertIsNotNone(fallback, chunk)
            if fallback == "fallback: yes":
                self.assertTrue(any(l.startswith("why: ") for l in lines), chunk)
            elif fallback == "fallback: no":
                self.assertNotIn("why=", fallback, chunk)
            else:
                self.fail("unexpected fallback line: " + fallback)
            reply_at = lines.index("reply:")
            self.assertTrue(reply_at + 1 < len(lines), chunk)
            # the line after reply: is the shown speech, no mood check
            internal_at = lines.index("internal:")
            first = lines[internal_at + 1] if internal_at + 1 < len(lines) else ""
            parts = first.split()
            self.assertEqual(len(parts), 2, chunk)
            self.assertIn(parts[0], ("chat", "offer", "accept", "counter", "refuse"), first)
            self.assertIn(parts[1], ("warm", "flat", "wry", "stern", "wary", "glad"), first)
            self.assertIn("model:", lines[internal_at + 4:], chunk)

    def test_lines_file_has_five_lines(self):
        self.assertEqual(len(self._read_lines()), 5, self._lines_path())

    def test_default_limit_prints_five(self):
        llmrun, _ = _bins()
        inputs = self._read_lines()
        with tempfile.TemporaryDirectory() as d:
            model = self._make_model(d)
            proc = _run([llmrun, "trader-examples", model, self._lines_path()], timeout=180)
        self._check_blocks(proc, inputs, 5)

    def test_limit_one(self):
        llmrun, _ = _bins()
        inputs = self._read_lines()
        with tempfile.TemporaryDirectory() as d:
            model = self._make_model(d)
            proc = _run([llmrun, "trader-examples", model, self._lines_path(), "--limit", "1"], timeout=180)
        self._check_blocks(proc, inputs, 1)

    def test_jsonl_rows_use_line_field(self):
        llmrun, _ = _bins()
        rows = [{"line": 'I want "2" eggs, please', "class": "offer", "stock": "egg:120"},
                {"line": "just chatting", "class": "chat", "stock": "egg:120"}]
        with tempfile.TemporaryDirectory() as d:
            model = self._make_model(d)
            jsonl = os.path.join(d, "in.jsonl")
            with open(jsonl, "w", encoding="utf-8") as fh:
                for row in rows:
                    fh.write(json.dumps(row) + "\n")
            proc = _run([llmrun, "trader-examples", model, jsonl, "--limit", "2"], timeout=180)
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        for row in rows:
            self.assertIn("player: " + row["line"], proc.stdout.splitlines(), proc.stdout)
        self.assertNotIn('{"line"', proc.stdout)

    def test_jsonl_row_without_line_is_error(self):
        llmrun, _ = _bins()
        with tempfile.TemporaryDirectory() as d:
            model = self._make_model(d)
            jsonl = os.path.join(d, "bad.jsonl")
            with open(jsonl, "w", encoding="utf-8") as fh:
                fh.write('{"class": "chat"}\n')
            proc = _run([llmrun, "trader-examples", model, jsonl], timeout=180)
        self.assertNotEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertIn("row 1", proc.stderr)
        self.assertIn('"line"', proc.stderr)


if __name__ == "__main__":
    unittest.main()
