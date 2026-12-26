#!/usr/bin/env python3
"""trader-examples checks for llmrun. Standard library only.

Builds llmrun and rbmconvert with CMake (Release, headless, LLM tools on)
unless LLMRUN/RBMCONVERT point at existing files. The synthetic model
patches qwen3.context_length in the synthetic GGUF from 128 to 4096 and
reconverits, so the trader prompt fits.
"""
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
        raise unittest.SkipTest("cmake configure failed: " + proc.stderr)
    proc = _run(["cmake", "--build", build_dir, "--target", "llmrun", "rbmconvert", "-j", "4"])
    if proc.returncode != 0:
        raise unittest.SkipTest("cmake build failed: " + proc.stderr)
    llmrun = os.path.join(out_dir, "llmrun")
    rbmconvert = os.path.join(out_dir, "rbmconvert")
    if not (os.path.isfile(llmrun) and os.path.isfile(rbmconvert)):
        raise unittest.SkipTest("built binaries not found in %s" % out_dir)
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
            self.assertIn(fields.get("action"), ("talk", "offer", "accept", "counter", "refuse"), plan)
            self.assertIn("count=", plan)
            self.assertIn("price=", plan)
            self.assertGreaterEqual(int(fields["count"]), 0, plan)
            self.assertGreaterEqual(int(fields["price"]), 0, plan)
            fallback = next((l for l in lines if l.startswith("fallback: ")), None)
            self.assertIsNotNone(fallback, chunk)
            if fallback.startswith("fallback: yes"):
                self.assertIn("why=", fallback, chunk)
            else:
                self.assertTrue(fallback.startswith("fallback: no"), chunk)
            reply_at = lines.index("reply:")
            first = lines[reply_at + 1] if reply_at + 1 < len(lines) else ""
            parts = first.split()
            self.assertEqual(len(parts), 2, chunk)
            self.assertIn(parts[0], ("chat", "offer", "accept", "counter", "refuse"), first)
            self.assertIn(parts[1], ("warm", "flat", "wry", "stern", "wary", "glad"), first)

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


if __name__ == "__main__":
    unittest.main()
