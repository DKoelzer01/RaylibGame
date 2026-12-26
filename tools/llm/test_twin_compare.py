#!/usr/bin/env python3
"""twin-compare checks for llmrun. Standard library only.

Binary paths come from the LLMRUN and RBMCONVERT environment variables
(falling back to PATH). The synthetic-model test patches
qwen3.context_length in the synthetic GGUF from 128 to 4096 and reconverts,
so the trader prompt fits. Limit 1 keeps the synthetic run fast; the
checked-in lines file still has 30 lines.
"""
import os
import shutil
import struct
import subprocess
import tempfile
import unittest


def _bin(name, env):
    path = os.environ.get(env) or shutil.which(name)
    if not path:
        raise unittest.SkipTest("%s not found (set %s)" % (name, env))
    return path


def _run(args, timeout=180, env=None):
    return subprocess.run(args, capture_output=True, text=True, timeout=timeout, env=env)


def _fields(line):
    out = {}
    for token in line.split()[1:]:
        if "=" in token:
            key, value = token.split("=", 1)
            out[key] = value
    return out


class TwinCompareSynthetic(unittest.TestCase):
    def _make_model(self, d):
        rbmconvert = _bin("rbmconvert", "RBMCONVERT")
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
        return os.path.join(repo, "tools", "llm", "twin_compare_lines.txt")

    def test_ref_and_twin_both_reported(self):
        llmrun = _bin("llmrun", "LLMRUN")
        lines_path = self._lines_path()
        with open(lines_path, "r", encoding="utf-8") as fh:
            non_empty = [line for line in fh.read().splitlines() if line.strip()]
        self.assertEqual(len(non_empty), 30, lines_path)
        with tempfile.TemporaryDirectory() as d:
            model = self._make_model(d)
            env = dict(os.environ)
            env["RAYLIBGAME_CPU_THREADS"] = "8"  # CpuThreads() - 2 must exceed 2 for a pool
            proc = _run([llmrun, "twin-compare", model, lines_path, "--limit", "1"], env=env)
        per_line = [l for l in proc.stdout.splitlines() if l.startswith("twin-compare i=")]
        summaries = [l for l in proc.stdout.splitlines() if l.startswith("twin-compare summary ")]
        self.assertEqual(len(per_line), 1, proc.stdout + proc.stderr)
        self.assertEqual(len(summaries), 1, proc.stdout)
        fields = _fields(per_line[0])
        for name in ("ref_finished", "twin_finished", "ref_outcome_ok", "twin_outcome_ok"):
            self.assertIn(name, fields, per_line[0])
            self.assertIn(fields[name], ("0", "1"), per_line[0])
        self.assertEqual(proc.returncode == 0,
                         fields["ref_finished"] == "1" and fields["twin_finished"] == "1", per_line[0])
        for finished, outcome in (("ref_finished", "ref_outcome_ok"), ("twin_finished", "twin_outcome_ok")):
            if fields[outcome] == "1":
                self.assertEqual(fields[finished], "1", per_line[0])
        for name in ("ref_ms", "twin_ms"):
            self.assertIn(name, fields, per_line[0])
            self.assertGreaterEqual(float(fields[name]), 0, per_line[0])
        for name in ("identical", "same_mood", "ref_finished", "twin_finished",
                     "ref_grammar_ok", "twin_grammar_ok",
                     "ref_outcome_ok", "twin_outcome_ok"):
            self.assertIn(name, fields, per_line[0])
            self.assertIn(fields[name], ("0", "1"), per_line[0])
        self.assertIn(fields.get("action"), ("talk", "offer", "accept", "counter", "refuse"), per_line[0])
        self.assertIn("good", fields, per_line[0])
        self.assertGreaterEqual(int(fields["count"]), 0, per_line[0])
        self.assertGreaterEqual(int(fields["price"]), 0, per_line[0])
        _, after_ref_outcome = per_line[0].split(' ref_outcome="', 1)
        ref_outcome, after_twin_outcome = after_ref_outcome.split('" twin_outcome="', 1)
        twin_outcome = after_twin_outcome.split('"', 1)[0]
        self.assertIn(ref_outcome, per_line[0])
        self.assertIn(twin_outcome, per_line[0])
        _, after_ref = per_line[0].split(' ref="', 1)
        ref_text, after_twin = after_ref.split('" twin="', 1)
        twin_text = after_twin.split('"', 1)[0]
        if fields["identical"] == "1":
            self.assertTrue(ref_text, per_line[0])
            self.assertEqual(ref_text, twin_text, per_line[0])
        summary_fields = _fields(summaries[0])
        self.assertEqual(summary_fields.get("n"), "1", summaries[0])
        for name in ("ref_outcome_ok", "twin_outcome_ok"):
            self.assertIn(name, summary_fields, summaries[0])
            self.assertGreaterEqual(int(summary_fields[name]), 0, summaries[0])
        for name in ("ref_ms_total", "twin_ms_total"):
            self.assertIn(name, summary_fields, summaries[0])
            self.assertGreaterEqual(float(summary_fields[name]), 0, summaries[0])

    def test_first_diff_reported(self):
        llmrun = _bin("llmrun", "LLMRUN")
        lines_path = self._lines_path()
        with tempfile.TemporaryDirectory() as d:
            model = self._make_model(d)
            env = dict(os.environ)
            env["RAYLIBGAME_CPU_THREADS"] = "8"
            proc = _run([llmrun, "twin-compare", model, lines_path, "--limit", "1"], env=env)
        per_line = [l for l in proc.stdout.splitlines() if l.startswith("twin-compare i=")]
        self.assertEqual(len(per_line), 1, proc.stdout + proc.stderr)
        fields = _fields(per_line[0])
        for name in ("first_diff_step", "first_diff_ref", "first_diff_twin"):
            self.assertIn(name, fields, per_line[0])
        self.assertIn(' first_diff_ref_text="', per_line[0])
        self.assertIn(' first_diff_twin_text="', per_line[0])
        _, after_ref = per_line[0].split(' ref="', 1)
        ref_text, after_twin = after_ref.split('" twin="', 1)
        twin_text = after_twin.split('"', 1)[0]
        # first_diff is token-based: -1 when the token sequences match, even if
        # identical=0 because a run did not finish.
        if ref_text == twin_text:
            self.assertEqual(fields["first_diff_step"], "-1", per_line[0])
            self.assertEqual(fields["first_diff_ref"], "-1", per_line[0])
            self.assertEqual(fields["first_diff_twin"], "-1", per_line[0])
        else:
            self.assertGreaterEqual(int(fields["first_diff_step"]), 0, per_line[0])
            if int(fields["first_diff_ref"]) >= 0 and int(fields["first_diff_twin"]) >= 0:
                self.assertNotEqual(fields["first_diff_ref"], fields["first_diff_twin"], per_line[0])

    def test_no_pool_refuses(self):
        llmrun = _bin("llmrun", "LLMRUN")
        lines_path = self._lines_path()
        with tempfile.TemporaryDirectory() as d:
            model = self._make_model(d)
            env = dict(os.environ)
            env["RAYLIBGAME_CPU_THREADS"] = "1"
            proc = _run([llmrun, "twin-compare", model, lines_path, "--limit", "1"], env=env)
        self.assertNotEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertIn("Llm_SharedPool() returned null", proc.stderr)


if __name__ == "__main__":
    unittest.main()
