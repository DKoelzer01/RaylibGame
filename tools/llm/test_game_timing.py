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
        header = [l for l in proc.stdout.splitlines() if l.startswith("game-timing base_only=1")]
        self.assertTrue(header, proc.stdout)
        self.assertEqual(_fields(header[0]).get("inputs"), "game", header[0])
        lines = [l for l in proc.stdout.splitlines() if l.startswith("game-timing mode=")]
        self.assertTrue(lines, "no result line; stdout=%r stderr=%r" % (proc.stdout, proc.stderr))
        fields = _fields(lines[0])
        self.assertEqual(fields.get("run"), "1", lines[0])
        self.assertGreater(int(fields["prefix_tokens"]), 0, lines[0])
        self.assertLess(int(fields["prefilled"]), int(fields["prompt_tokens"]), lines[0])
        self.assertIn("queue_ms", fields, lines[0])
        self.assertIn("pool_wait_ms", fields, lines[0])
        self.assertGreaterEqual(float(fields["queue_ms"]), 0.0, lines[0])
        self.assertGreaterEqual(float(fields["pool_wait_ms"]), 0.0, lines[0])


class GameTimingConvKvResident(unittest.TestCase):
    def test_resident_mib_before_and_after_two_convs(self):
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
            env = dict(os.environ)
            env["RAYLIBGAME_LLM_CONV_KV"] = "1"
            env["RAYLIBGAME_LLM_PREFIX"] = "1"
            proc = _run([llmrun, "game-timing", model, "--runs", "2", "--short-inputs"], env=env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        header = [l for l in proc.stdout.splitlines() if l.startswith("game-timing base_only=1")]
        self.assertTrue(header, proc.stdout)
        self.assertEqual(_fields(header[0]).get("inputs"), "short", header[0])
        out_lines = proc.stdout.splitlines()
        conv_lines = [l for l in out_lines if l.startswith("game-timing mode=conv")]
        self.assertGreaterEqual(len(conv_lines), 8, proc.stdout)
        turn1 = {}
        for line in conv_lines:
            f = _fields(line)
            if f.get("turn") == "1": turn1.setdefault(f.get("conv"), []).append(int(f["prefilled"]))
        self.assertEqual(set(turn1), {"0", "1"}, proc.stdout)
        for v in turn1.values(): self.assertEqual(v, [v[0], v[0]], proc.stdout)  # cold turn 1 repeats
        kept = [l for l in out_lines if l.startswith("game-timing kept_kv_bytes=")]
        self.assertEqual(len(kept), 1, proc.stdout)
        kf = _fields(kept[0])
        self.assertEqual(kf.get("convs"), "2", kept[0])
        self.assertEqual(int(kf["kept_kv_bytes"]), 2 * 2 * 2 * 200 * 32 * 4, kept[0])  # 2 convs x k+v x 2 layers x 200 (kLlmConvKvLimit.ownPositions) x 32 x 4
        resident = [l for l in out_lines if l.startswith("resident_mib=")]
        before = [l for l in resident if "phase=before" in l]
        after = [l for l in resident if "phase=after-two-convs" in l]
        self.assertEqual(len(before), 1, proc.stdout)
        self.assertEqual(len(after), 1, proc.stdout)
        def resident_value(line):
            return int(dict(t.split("=", 1) for t in line.split() if "=" in t)["resident_mib"])
        self.assertGreater(resident_value(before[0]), 0, before[0])
        self.assertGreater(resident_value(after[0]), 0, after[0])
        first_conv = next(i for i, l in enumerate(out_lines) if l.startswith("game-timing mode=conv"))
        last_conv = max(i for i, l in enumerate(out_lines) if l.startswith("game-timing mode=conv"))
        self.assertLess(out_lines.index(before[0]), first_conv)
        self.assertGreater(out_lines.index(after[0]), last_conv)
        self.assertGreater(out_lines.index(kept[0]), last_conv)


if __name__ == "__main__":
    unittest.main()
