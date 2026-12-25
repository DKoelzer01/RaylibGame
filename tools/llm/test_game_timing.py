#!/usr/bin/env python3
"""game-timing checks for llmrun (#3123). Standard library only.

Binary paths come from the LLMRUN and RBMCONVERT environment variables
(falling back to PATH). The synthetic-model test patches
qwen3.context_length in the synthetic GGUF from 128 to 4096 and reconverts,
so the trader prompt fits; random weights may still end generation
unfinished, so only the first printed result line is asserted on.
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


class GameTimingDry(unittest.TestCase):
    def test_dry_exits_zero_and_prints_line(self):
        proc = _run([_bin("llmrun", "LLMRUN"), "game-timing", "--dry"])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        lines = [l for l in proc.stdout.splitlines() if l.startswith("game-timing dry")]
        self.assertTrue(lines, proc.stdout)
        self.assertEqual(_fields(lines[0]).get("base_only"), "1", lines[0])


class GameTimingSynthetic(unittest.TestCase):
    def test_first_result_uses_prefix(self):
        rbmconvert = _bin("rbmconvert", "RBMCONVERT")
        llmrun = _bin("llmrun", "LLMRUN")
        with tempfile.TemporaryDirectory() as d:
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
            proc = _run([llmrun, "game-timing", model])
        lines = [l for l in proc.stdout.splitlines() if l.startswith("game-timing mode=")]
        self.assertTrue(lines, "no result line; stdout=%r stderr=%r" % (proc.stdout, proc.stderr))
        fields = _fields(lines[0])
        self.assertEqual(fields.get("run"), "1", lines[0])
        self.assertGreater(int(fields["prefix_tokens"]), 0, lines[0])
        self.assertLess(int(fields["prefilled"]), int(fields["prompt_tokens"]), lines[0])


if __name__ == "__main__":
    unittest.main()
