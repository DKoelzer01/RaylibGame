---
id: infrastructure.gotcha-tokenizer-pre-whitelist
title: The pre-tokeniser whitelist is empty, qwen2, qwen35, dbrx, smollm; qwen3 is not on it
kind: gotcha
area: infrastructure
topics: [llm, tokenizer]
sources: ["src/engine/llm/llm_tokenizer.cpp:Tok_FromParts"]
paths: [src/engine/llm/llm_tokenizer.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 kbcards-llm-3893-b3
status: draft
---
Tok_FromParts (src/engine/llm/llm_tokenizer.cpp) accepts five pre-tokeniser values: empty or "qwen2" or "smollm" leave marks and digitGroups false ("smollm" uses the same split as qwen2, GPT-2 style, every digit its own piece), "qwen35" sets marks, "dbrx" sets digit grouping; anything else fails with "unknown pre-tokeniser". Proposal 872's claim that only qwen2, qwen35 or absent are accepted is stale: dbrx and smollm were added. "qwen3" is not a whitelist entry. The accepted values are covered by TokLoad.DbrxPreAccepted and TokLoad.SmolmPreAccepted (unit-test block of src/engine/llm/llm_tokenizer.cpp).
