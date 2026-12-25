#!/usr/bin/env python3
"""Refusal and scale tests for peft_to_rba.py (#3087). Standard library only; run by LlmPeft.ConverterRefusals.
The numeric round trip through the runtime is LlmPeft.RoundTrip (src/engine/llm/llm_peft_test.cpp)."""
import hashlib
import json
import os
import struct
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import peft_to_rba as p  # noqa: E402
import prompt_probe  # noqa: E402

PRE = "base_model.model.model.layers.0."
SHAPES = {"blk.0.attn_q.weight": (4, 6)}
CFG = {"peft_type": "LORA", "r": 2, "lora_alpha": 6}


def config(**kw):
    return p.read_config(json.dumps(dict(CFG, **kw)).encode())


def safetensors(header, data=b""):
    h = header if isinstance(header, bytes) else json.dumps(header).encode()
    return struct.pack("<Q", len(h)) + h + data


def pair(module="self_attn.q_proj", a=(2, 4), b=(6, 2)):
    return {PRE + module + ".lora_%s.weight" % n: ("F32", list(s), bytes(4 * s[0] * s[1]))
            for n, s in (("A", a), ("B", b))}


class Config(unittest.TestCase):
    def test_scale(self):
        self.assertEqual(config(), (2, 3.0))
        self.assertAlmostEqual(config(use_rslora=True)[1], 6 / 2 ** 0.5, places=6)

    def test_refused(self):
        for kw in ({"peft_type": "LOHA"}, {"r": 0}, {"r": 257}, {"r": True}, {"lora_alpha": "6"},
                   {"lora_alpha": float("nan")}, {"lora_alpha": 1e-60}, {"use_rslora": 1}, {"fan_in_fan_out": True}, {"use_dora": True},
                   {"bias": "all"}, {"lora_bias": True}, {"modules_to_save": ["lm_head"]},
                   {"rank_pattern": {"q_proj": 4}}, {"alpha_pattern": {"q_proj": 4}},
                   {"init_lora_weights": "pissa"}, {"init_lora_weights": "loftq"}):
            with self.subTest(kw=kw), self.assertRaises(p.Refused):
                config(**kw)
        with self.assertRaises(p.Refused):
            p.read_config(b'{"peft_type": "LORA", "r": 2, "r": 4, "lora_alpha": 1}')


class Base(unittest.TestCase):
    def read(self, arch):
        def pstr(b):
            return struct.pack("<I", len(b)) + b

        meta = pstr(b"general.architecture") + struct.pack("<I", 1) + pstr(arch) + bytes(8)
        end = 64 + len(meta)
        head = b"RBM1" + struct.pack("<IIIIIQQQQQ", 1, 1, 0, 0, 1, 64, end, end, end, 0)
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "base.rbm")
            with open(path, "wb") as f:
                f.write(head + meta)
            return p.read_base(path)

    def test_llama_is_refused(self):
        self.assertEqual(self.read(b"qwen3")[1], {})
        with self.assertRaisesRegex(p.Refused, "general.architecture=llama"):
            self.read(b"llama")


class Weights(unittest.TestCase):
    def test_good(self):
        out = p.collect(pair(), 2, SHAPES)
        self.assertEqual([(t[0], t[2]) for t in out], [("blk.0.q.lora_a", (4, 2)), ("blk.0.q.lora_b", (2, 6))])

    def test_bf16_is_widened_exactly(self):
        values = (1.0, -2.5, 0.0)
        bf16 = b"".join(struct.pack("<f", v)[2:] for v in values)
        self.assertEqual(p.payload("BF16", bf16, "t"), (p.F32, struct.pack("<3f", *values)))

    def test_refused_tensors(self):
        for module in ("self_attn.q_norm", "self_attn.rotary", "mlp.router"):
            with self.subTest(module=module), self.assertRaisesRegex(p.Refused, "unsupported target module"):
                p.collect(pair(module), 2, SHAPES)
        lone = pair()
        del lone[PRE + "self_attn.q_proj.lora_B.weight"]
        nan = pair()
        nan[PRE + "self_attn.q_proj.lora_A.weight"] = ("F32", [2, 4], struct.pack("<8f", *[float("inf")] * 8))
        for bad in (lone, nan, pair(a=(2, 5)), pair(b=(2, 6)), {}, pair("self_attn.k_proj"),
                    {"base_model.model.lm_head.lora_A.weight": ("F32", [2, 4], bytes(32))},
                    {"base_model.model.model.embed_tokens.lora_embedding_A": ("F32", [2, 4], bytes(32))},
                    {PRE + "self_attn.q_proj.lora_magnitude_vector": ("F32", [2, 4], bytes(32))}):
            with self.subTest(keys=list(bad)), self.assertRaises(p.Refused):
                p.collect(bad, 2, SHAPES)

    def test_hostile_safetensors(self):
        def entry(**kw):
            return dict({"dtype": "F32", "shape": [1, 2], "data_offsets": [0, 8]}, **kw)

        self.assertEqual(list(p.read_safetensors(safetensors({"t": entry()}, bytes(8)))), ["t"])
        bad = [b"", b"\x01" * 7, struct.pack("<Q", 1 << 63), struct.pack("<Q", 100) + b"{}",
               safetensors(b"[1]"), safetensors(b"{" * 100000), safetensors(b'{"t":1,"t":1}'),
               safetensors({"t": entry(dtype="I64")}, bytes(8)), safetensors({"t": entry(dtype=[])}, bytes(8)),
               safetensors({"t": entry(shape=[-1, -2])}, bytes(8)), safetensors({"t": entry(shape=[2])}, bytes(8)),
               safetensors({"t": entry(shape=[1 << 62, 4])}, bytes(8)),
               safetensors({"t": entry(data_offsets=[0, 80])}, bytes(8)),
               safetensors({"t": entry(data_offsets=[8, 0])}, bytes(8)),
               safetensors({"t": entry()}, bytes(12)), safetensors({"t": entry(), "u": entry()}, bytes(8))]
        for raw in bad:
            with self.subTest(raw=raw[:40]), self.assertRaises(p.Refused):
                p.read_safetensors(raw)


class PromptRecord(unittest.TestCase):
    def test_trainer_hash_and_record(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertIsNone(p.prompt_record(d, b"rba"))
            probe = os.path.join(d, "probe.jsonl")
            with open(probe, "w") as f:
                f.write('{"n": 1}\n{"n": 3}\n')
            prompt_probe.write(d, probe, lambda r: [1, 2] if r["n"] == 1 else [3])
            got = json.loads(p.prompt_record(d, b"rba"))
            self.assertEqual(got, {"kind": "trader_talk", "prompt_sha256": hashlib.sha256(b"1,2\n3\n").hexdigest(),
                                   "adapter_sha256": hashlib.sha256(b"rba").hexdigest()})
            with open(os.path.join(d, "prompt_probe.json"), "w") as f:
                json.dump({"kind": "trader_talk", "prompt_sha256": "zz"}, f)
            with self.assertRaises(p.Refused):
                p.prompt_record(d, b"rba")

    def test_main_removes_stale_prompt_sidecar(self):
        import unittest.mock
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "adapter.rba")
            with open(out + ".prompt.json", "w") as f:
                f.write("stale")
            with unittest.mock.patch.object(p, "convert", return_value=b"rba"), \
                    unittest.mock.patch.object(p, "prompt_record", return_value=None):
                self.assertEqual(p.main(["adapter_dir", "--base", "base.rbm", out]), 0)
            self.assertTrue(os.path.exists(out))
            self.assertFalse(os.path.exists(out + ".prompt.json"))


if __name__ == "__main__":
    unittest.main()
