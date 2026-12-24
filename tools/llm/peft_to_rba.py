#!/usr/bin/env python3
"""PEFT LoRA checkpoint (adapter_config.json + adapter_model.safetensors) -> runtime .rba adapter (#3087).

Usage: peft_to_rba.py ADAPTER_DIR --base BASE.rbm OUT.rba
BASE.rbm is `rbmconvert Qwen3-0.6B-Q8_0.gguf base.rbm`; the .rba is pinned to that exact file. Standard library only.

Scale is lora_alpha / r, or lora_alpha / sqrt(r) with use_rslora. F32 and F16 tensors are stored as they are, BF16 is
widened to F32 (exact). Modules the runtime applies: q_proj k_proj v_proj o_proj gate_proj up_proj down_proj. Anything
else (embed_tokens, lm_head, norms, biases, modules_to_save, DoRA, ...) is refused, never dropped.
The checkpoint is untrusted input: every size in it is checked before use, and pickle files are never opened.
"""
import argparse
import hashlib
import json
import math
import os
import re
import struct
import sys

SLOTS = ("q", "k", "v", "o", "gate", "up", "down")  # the .rba order
MODULES = {"self_attn.q_proj": "q", "self_attn.k_proj": "k", "self_attn.v_proj": "v", "self_attn.o_proj": "o",
           "mlp.gate_proj": "gate", "mlp.up_proj": "up", "mlp.down_proj": "down"}
BASE_NAMES = {"q": "attn_q", "k": "attn_k", "v": "attn_v", "o": "attn_output",
              "gate": "ffn_gate", "up": "ffn_up", "down": "ffn_down"}
KEY_RE = re.compile(r"base_model\.model\.model\.layers\.(0|[1-9][0-9]{0,3})\.((?:self_attn|mlp)\.[a-z_]+)"
                    r"\.lora_(A|B)\.weight")
MAX_CONFIG = 1 << 20
MAX_HEADER = 16 << 20
MAX_WEIGHTS = 1 << 30
MAX_BASE_PREFIX = 256 << 20
F32, F16 = 0, 1  # .rbm quant ids
DTYPES = {"F32": (4, "f"), "F16": (2, "e"), "BF16": (2, None)}


class Refused(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Refused(msg)


def is_int(v):
    return isinstance(v, int) and not isinstance(v, bool)


def load_json(raw, what):
    def pairs(kv):
        d = dict(kv)
        need(len(d) == len(kv), what + ": duplicate JSON key")
        return d

    try:
        v = json.loads(raw.decode("utf-8"), object_pairs_hook=pairs)
    except (ValueError, RecursionError) as e:
        raise Refused("%s: bad JSON (%s)" % (what, type(e).__name__))
    need(isinstance(v, dict), what + ": not a JSON object")
    return v


def read_capped(path, cap):
    need(os.path.isfile(path), "no file " + path)
    with open(path, "rb") as f:
        data = f.read(cap + 1)
    need(len(data) <= cap, "file too large: " + path)
    return data


def read_config(raw):
    """Returns (r, scale). Refuses every PEFT option that would change the adapter's math and is not applied here."""
    c = load_json(raw, "adapter_config.json")
    need(c.get("peft_type") == "LORA", "peft_type must be LORA, got %r" % (c.get("peft_type"),))
    r, alpha = c.get("r"), c.get("lora_alpha")
    need(is_int(r) and 1 <= r <= 256, "r must be an integer in 1..256")
    need((is_int(alpha) or isinstance(alpha, float)) and 0 < alpha <= 1e9, "lora_alpha must be a positive number")
    rslora = c.get("use_rslora", False)
    need(isinstance(rslora, bool), "use_rslora must be true or false")
    for key in ("fan_in_fan_out", "use_dora", "use_qalora", "lora_bias", "alora_invocation_tokens",
                "modules_to_save", "rank_pattern", "alpha_pattern", "trainable_token_indices"):
        need(not c.get(key), "unsupported config option %s=%r" % (key, c.get(key)))
    need(c.get("bias", "none") == "none", "unsupported config option bias=%r" % (c.get("bias"),))
    init = str(c.get("init_lora_weights", True)).lower()
    need(not init.startswith(("pissa", "olora", "loftq")),
         "unsupported init_lora_weights=%s (it rewrites the base weights)" % init)
    scale = float(alpha) / (math.sqrt(r) if rslora else r)
    scale = struct.unpack("<f", struct.pack("<f", scale))[0]  # as Rba_Write: double(float(scale))
    need(math.isfinite(scale) and scale > 0, "lora_alpha %r: the float32 scale is not a positive number" % alpha)
    return r, scale


def read_safetensors(raw):
    """Returns {name: (dtype, shape, bytes)}; offsets are bounds-checked and must cover the data exactly."""
    need(len(raw) >= 8, "safetensors: truncated")
    n = struct.unpack_from("<Q", raw)[0]
    need(n <= MAX_HEADER and n <= len(raw) - 8, "safetensors: header length out of bounds")
    header = load_json(raw[8:8 + n], "safetensors header")
    header.pop("__metadata__", None)
    data = memoryview(raw)[8 + n:]
    out, spans = {}, []
    for name, t in header.items():
        need(isinstance(t, dict), "safetensors: bad entry " + repr(name))
        dtype, shape, off = t.get("dtype"), t.get("shape"), t.get("data_offsets")
        need(isinstance(dtype, str) and dtype in DTYPES, "unsupported dtype %r in %r" % (dtype, name))
        need(isinstance(shape, list) and len(shape) == 2 and all(is_int(d) and 0 < d <= 1 << 24 for d in shape),
             "tensor %r: shape must be 2 positive integers" % name)
        need(isinstance(off, list) and len(off) == 2 and all(is_int(o) for o in off)
             and 0 <= off[0] <= off[1] <= len(data), "tensor %r: data_offsets out of bounds" % name)
        need(off[1] - off[0] == shape[0] * shape[1] * DTYPES[dtype][0], "tensor %r: size does not match shape" % name)
        out[name] = (dtype, shape, data[off[0]:off[1]])
        spans.append((off[0], off[1]))
    end = 0
    for b, e in sorted(spans):
        need(b == end, "safetensors: tensors overlap or leave a gap")
        end = e
    need(end == len(data), "safetensors: trailing bytes")
    return out


def fnv1a64(data):
    h = 14695981039346656037
    for b in data:
        h = ((h ^ b) * 1099511628211) & 0xFFFFFFFFFFFFFFFF
    return h


def read_base(path):
    """Returns (Llm_ModelHash, {tensor name: (rowLen, rows)}) of a .rbm: only the bytes before its data section."""
    try:
        with open(path, "rb") as f:
            head = f.read(64)
            need(len(head) == 64 and head[:4] == b"RBM1", "base is not a .rbm file")
            n_tensors, n_meta = struct.unpack_from("<II", head, 16)
            meta, table, data = struct.unpack_from("<QQQ", head, 24)
            need(64 <= meta <= table <= data <= MAX_BASE_PREFIX and n_tensors <= 65536 and n_meta <= 65536,
                 "base .rbm: bad header")
            prefix = head + f.read(data - 64)
        need(len(prefix) == data, "base .rbm: truncated")
        pos = meta
        for _ in range(n_meta):
            size = struct.unpack_from("<I", prefix, pos)[0]
            key = prefix[pos + 4:pos + 4 + size]
            pos += 4 + size
            kind = struct.unpack_from("<I", prefix, pos)[0]
            need(kind <= 2, "base .rbm: bad meta section")
            size = struct.unpack_from("<I", prefix, pos + 4)[0] if kind == 1 else 4
            # llama.cpp's GGUF reorders the q_proj/k_proj rows of this architecture; PEFT's lora_B has the original order
            need(key != b"general.architecture" or kind != 1 or prefix[pos + 8:pos + 8 + size] != b"llama",
                 "unsupported base: general.architecture=llama (its q_proj/k_proj rows are permuted in the GGUF; "
                 "the adapter would be silently wrong)")
            pos += 8 + size
        pos, shapes = table, {}
        for _ in range(n_tensors):
            size = struct.unpack_from("<I", prefix, pos)[0]
            name = prefix[pos + 4:pos + 4 + size].decode("utf-8", "replace")
            pos += 4 + size
            n_dims = struct.unpack_from("<I", prefix, pos + 4)[0]
            need(1 <= n_dims <= 4, "base .rbm: bad tensor table")
            dims = struct.unpack_from("<%dQ" % n_dims, prefix, pos + 8)
            pos += 8 + 8 * n_dims + 24
            shapes[name] = (dims[0], dims[1] if n_dims > 1 else 1)
    except (OSError, struct.error) as e:
        raise Refused("base .rbm: %s" % e)
    return fnv1a64(prefix), shapes


def payload(dtype, data, name):
    """(.rbm quant, bytes); refuses non-finite values."""
    if dtype == "BF16":  # little-endian: bf16 is the upper half of the f32
        wide = bytearray(2 * len(data))
        wide[2::4], wide[3::4] = bytes(data[0::2]), bytes(data[1::2])
        data, dtype = wide, "F32"
    size, code = DTYPES[dtype]
    need(all(map(math.isfinite, (v for (v,) in struct.iter_unpack("<" + code, data)))),
         "tensor %r: non-finite value" % name)
    return (F32 if dtype == "F32" else F16), bytes(data)


def collect(tensors, r, shapes):
    """PEFT tensors -> [(rba name, quant, (rowLen, rows), bytes)] in .rba order, shapes checked against the base."""
    found = {}
    for name, (dtype, shape, data) in tensors.items():
        m = KEY_RE.fullmatch(name)
        need(m, "unsupported tensor %r (expected base_model.model.model.layers.N.<module>.lora_A|B.weight)" % name)
        layer, module, ab = int(m.group(1)), m.group(2), m.group(3)
        need(module in MODULES, "unsupported target module %s in %r; the runtime applies LoRA only to %s"
             % (module, name, " ".join(k.split(".")[1] for k in MODULES)))
        slot = MODULES[module]
        base = shapes.get("blk.%d.%s.weight" % (layer, BASE_NAMES[slot]))
        need(base, "tensor %r: the base has no such weight" % name)
        in_dim, out_dim = base
        want = [r, in_dim] if ab == "A" else [out_dim, r]
        need(shape == want, "tensor %r: shape %r, expected %r for this base and r" % (name, shape, want))
        quant, blob = payload(dtype, data, name)
        found[(layer, SLOTS.index(slot), ab)] = (quant, (shape[1], shape[0]), blob)
    need(found, "no LoRA tensors")
    out = []
    for layer, slot, ab in sorted(found):
        need((layer, slot, "B" if ab == "A" else "A") in found,
             "layer %d %s: lora_A and lora_B must both be present" % (layer, SLOTS[slot]))
        quant, dims, blob = found[(layer, slot, ab)]
        out.append(("blk.%d.%s.lora_%s" % (layer, SLOTS[slot], ab.lower()), quant, dims, blob))
    return out


def pstr(s):
    b = s.encode()
    return struct.pack("<I", len(b)) + b


def checked(section):
    return section + struct.pack("<Q", fnv1a64(section))


def align(n):
    return (n + 63) // 64 * 64


def write_rba(base_hash, rank, scale, tensors):
    """The bytes Rba_Write (src/engine/llm/llm_adapter.cpp) produces for the same input."""
    meta = pstr("rba.kind") + struct.pack("<I", 1) + pstr("adapter")
    for key, kind, value in (("rba.version", 0, 1), ("rba.base_hash", 0, base_hash), ("rba.rank", 0, rank),
                             ("rba.scale", 2, struct.unpack("<Q", struct.pack("<d", scale))[0])):
        meta += pstr(key) + struct.pack("<IQ", kind, value)
    meta = checked(meta)
    table, data = b"", bytearray()
    for name, quant, (row_len, rows), blob in tensors:
        data += bytes(align(len(data)) - len(data))
        table += pstr(name) + struct.pack("<IIQQQQQ", quant, 2, row_len, rows, len(data), len(blob), fnv1a64(blob))
        data += blob
    table = checked(table)
    table_off = 64 + len(meta)
    data_off = align(table_off + len(table))
    head = b"RBM1" + struct.pack("<IIIIIQQQQ", 1, 1, 0, len(tensors), 5, 64, table_off, data_off, data_off + len(data))
    out = checked(head) + meta + table
    return out + bytes(data_off - len(out)) + bytes(data)


def convert(adapter_dir, base_path):
    weights = os.path.join(adapter_dir, "adapter_model.safetensors")
    need(os.path.isfile(weights), "no adapter_model.safetensors (adapter_model.bin is pickle and is not read; "
         "save with safe_serialization=True)")
    r, scale = read_config(read_capped(os.path.join(adapter_dir, "adapter_config.json"), MAX_CONFIG))
    tensors = read_safetensors(read_capped(weights, MAX_WEIGHTS))
    base_hash, shapes = read_base(base_path)
    return write_rba(base_hash, r, scale, collect(tensors, r, shapes))


def prompt_record(adapter_dir, rba):
    """The text of OUT.rba.prompt.json: the trainer's prompt_probe.json (prompt_probe.py) bound to these adapter bytes,
    or None when the trainer wrote none. llmrun eval refuses an adapter without it."""
    path = os.path.join(adapter_dir, "prompt_probe.json")
    if not os.path.exists(path):
        return None
    probe = load_json(read_capped(path, MAX_CONFIG), "prompt_probe.json")
    kind, digest = probe.get("kind"), probe.get("prompt_sha256")
    need(isinstance(kind, str) and re.fullmatch(r"[a-z0-9_]+", kind), "prompt_probe.json: bad kind")
    need(isinstance(digest, str) and re.fullmatch(r"[0-9a-f]{64}", digest), "prompt_probe.json: bad prompt_sha256")
    return json.dumps({"kind": kind, "prompt_sha256": digest, "adapter_sha256": hashlib.sha256(rba).hexdigest()}) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description="PEFT LoRA checkpoint -> .rba adapter")
    ap.add_argument("adapter_dir")
    ap.add_argument("--base", required=True, help="the base model .rbm the adapter will run on")
    ap.add_argument("out")
    args = ap.parse_args(argv)
    try:
        rba = convert(args.adapter_dir, args.base)
        record = prompt_record(args.adapter_dir, rba)
        with open(args.out, "wb") as f:
            f.write(rba)
        if record is None:
            # No probe: a stale sidecar from a previous run would bind this adapter to the wrong prompt.
            sidecar = args.out + ".prompt.json"
            if os.path.exists(sidecar):
                os.remove(sidecar)
            print("peft_to_rba: no prompt_probe.json: llmrun eval will refuse this adapter without --unchecked-prompt",
                  file=sys.stderr)
        else:
            with open(args.out + ".prompt.json", "w", encoding="utf-8") as f:
                f.write(record)
    except (Refused, OSError) as e:
        print("peft_to_rba: %s" % e, file=sys.stderr)
        return 1
    print("wrote %s: adapter, %d bytes" % (args.out, len(rba)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
