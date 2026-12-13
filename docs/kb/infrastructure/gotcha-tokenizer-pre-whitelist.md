---
id: infrastructure.gotcha-tokenizer-pre-whitelist
title: The pre-tokeniser whitelist is qwen2, qwen35, dbrx; qwen3 is not on it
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
Tok_FromParts (src/engine/llm/llm_tokenizer.cpp) accepts four pre-tokeniser values: empty or "qwen2" no marks, "qwen35" marks on, "dbrx" digit grouping; anything else fails with "unknown pre-tokeniser". Proposal 872's claim that only qwen2, qwen35 or absent are accepted is stale: dbrx was added. "qwen3" is not a whitelist entry.
