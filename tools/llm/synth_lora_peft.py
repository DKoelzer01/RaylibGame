#!/usr/bin/env python3
"""SYNTHETIC seeded PEFT-style LoRA adapter for Qwen3-0.6B (NOT a trained adapter). #3124.
Pure python (struct + random.Random): writes adapter_model.safetensors (f32) + adapter_config.json.
Usage: synth_lora_peft.py OUTDIR [SEED=702]"""
import json, random, struct, sys
out = sys.argv[1]; seed = int(sys.argv[2]) if len(sys.argv) > 2 else 702
R, ALPHA, L, H, QO, VO = 4, 8, 28, 1024, 2048, 1024  # Qwen3-0.6B: q 1024->2048, v 1024->1024
rng = random.Random(seed)
def mat(rows, cols, amp):
    return struct.pack("<%df" % (rows * cols), *[(rng.random() * 2 - 1) * amp for _ in range(rows * cols)])
tensors = []  # (name, shape, bytes); order fixed for determinism
for l in range(L):
    for slot, o in (("q_proj", QO), ("v_proj", VO)):
        p = "base_model.model.model.layers.%d.self_attn.%s" % (l, slot)
        tensors.append((p + ".lora_A.weight", [R, H], mat(R, H, 0.05)))
        tensors.append((p + ".lora_B.weight", [o, R], mat(o, R, 0.02)))
hdr, off = {}, 0
for n, s, b in tensors:
    hdr[n] = {"dtype": "F32", "shape": s, "data_offsets": [off, off + len(b)]}; off += len(b)
hdr["__metadata__"] = {"format": "pt", "note": "SYNTHETIC seeded adapter, not trained, seed=%d" % seed}
hb = json.dumps(hdr, separators=(",", ":")).encode(); hb += b" " * (-len(hb) % 8)
with open(out + "/adapter_model.safetensors", "wb") as f:
    f.write(struct.pack("<Q", len(hb))); f.write(hb)
    for _, _, b in tensors: f.write(b)
json.dump({"peft_type": "LORA", "task_type": "CAUSAL_LM", "base_model_name_or_path": "Qwen/Qwen3-0.6B", "r": R,
           "lora_alpha": ALPHA, "lora_dropout": 0.0, "bias": "none", "fan_in_fan_out": False,
           "target_modules": ["q_proj", "v_proj"], "use_rslora": False, "use_dora": False,
           "inference_mode": True}, open(out + "/adapter_config.json", "w"), indent=2)
