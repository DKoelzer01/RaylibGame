#!/usr/bin/env python3
"""The trainer's half of the eval prompt check (#3216). The trainer imports this and, with the function that renders its
own training rows, writes ADAPTER_DIR/prompt_probe.json; peft_to_rba.py carries it beside the .rba and `llmrun eval`
refuses an adapter whose hash differs from the prompt it builds itself. Standard library only.

    prompt_probe.write("/out/adapter", "/data/probe.jsonl", render)

probe.jsonl comes with the training data (trader_talk_data.py game RUN prompts). render(row) returns the token ids of a
training row's prompt, up to and including the assistant header, and must be the trainer's own template code.
"""
import hashlib
import json
import os


def prompt_sha256(prompts):
    """AiEval_HashPromptIds: each prompt's ids in decimal joined by ',', every prompt ended by a newline."""
    return hashlib.sha256("".join(",".join(str(int(i)) for i in ids) + "\n" for ids in prompts).encode()).hexdigest()


def write(adapter_dir, probe_path, render, kind="trader_talk"):
    with open(probe_path, encoding="utf-8") as f:
        rows = [json.loads(line) for line in f if line.strip()]
    if not rows:
        raise ValueError("no probe rows in " + probe_path)
    os.makedirs(adapter_dir, exist_ok=True)
    with open(os.path.join(adapter_dir, "prompt_probe.json"), "w", encoding="utf-8") as f:
        json.dump({"kind": kind, "prompt_sha256": prompt_sha256(render(r) for r in rows)}, f)
