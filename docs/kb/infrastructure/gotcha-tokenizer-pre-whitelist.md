---
id: infrastructure.gotcha-tokenizer-pre-whitelist
title: "The pre-tokeniser whitelist: empty, qwen2, qwen3, qwen35, dbrx, smollm; anything else fails to load"
kind: gotcha
area: infrastructure
topics: [llm, tokenizer]
sources: ["src/engine/llm/llm_tokenizer.cpp:Tok_FromParts"]
paths: [src/engine/llm/llm_tokenizer.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-coordinator-6
status: draft
---
Tok_FromParts (src/engine/llm/llm_tokenizer.cpp) accepts these pre-tokeniser values: empty, "qwen2", "qwen3" or "smollm" leave marks and digitGroups false (the same split as qwen2: GPT-2 style, every digit its own piece), "qwen35" sets marks, "dbrx" sets digit grouping; anything else fails with "unknown pre-tokeniser". A base-model swap to a new pre value needs a whitelist entry first. Tests TokLoad.DbrxPreAccepted, TokLoad.SmolmPreAccepted and TokLoad.Qwen3PreAccepted (unit-test block of the same file) cover dbrx, smollm and qwen3.
