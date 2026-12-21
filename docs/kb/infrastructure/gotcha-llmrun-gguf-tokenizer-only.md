---
id: infrastructure.gotcha-llmrun-gguf-tokenizer-only
title: llmrun takes .gguf for the tokenizer only; weights load from .rbm
kind: gotcha
area: infrastructure
topics: [llm, tokenizer, tools]
sources: ["tools/llm/llmrun.cpp:LoadTokenizer", "src/engine/llm/llm_model.h:Llm_ModelLoad"]
paths: [tools/llm/llmrun.cpp, src/engine/llm/llm_model.h, tools/llm/rbmconvert.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 kbcards-llm-3893-b2
status: draft
---
In tools/llm/llmrun.cpp, LoadTokenizer accepts .rbm and .gguf, but the .gguf path (bounded read, Gguf_Parse, tokenizer.ggml.* parts into Tok_FromParts) extracts the tokenizer only: Llm_ModelLoad takes an RbmFile, so weights load exclusively from .rbm (Rbm_ReadFile -> Rbm_Parse -> Llm_ModelLoad). A .gguf model must go through tools/llm/rbmconvert first (usage: rbmconvert in.gguf out.rbm); pointing llmrun at a bare .gguf cannot run inference.
