---
id: infrastructure.gotcha-llmrun-threads-cli
title: llmrun gen and decbench take --threads; bench positional count
kind: gotcha
area: infrastructure
topics: [llm, cli, threading]
sources: ["tools/llm/llmrun.cpp"]
paths: [tools/llm/llmrun.cpp]
confidence: code-verified
verified: 2026-12-13 8d1bcd14 kbcards-llm-3893-b3
status: draft
---
Proposal 889 said llmrun bench has a positional thread count while gen and decbench had no --threads flag; that half is stale. In tools/llm/llmrun.cpp, gen and decbench accept an optional --threads flag defaulting to 1 (#3598); bench takes the quant name, thread count, then an optional token count positionally. Above 1 the command starts an LlmPool; at 1 it runs serially.
