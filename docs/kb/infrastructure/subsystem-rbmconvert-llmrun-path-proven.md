---
id: infrastructure.subsystem-rbmconvert-llmrun-path-proven
title: The offline GGUF to rbmconvert to llmrun path is proven end to end
kind: subsystem
area: infrastructure
topics: [llm, rbm, tooling]
sources: ["tools/llm/rbmconvert.cpp", "docs/project/design/model-runtime.md"]
paths: [tools/llm/rbmconvert.cpp, tools/llm/llmrun.cpp, docs/project/design/model-runtime.md]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 kbcards-llm-3893-b3
status: draft
---
The proven offline path: convert a real llama.cpp-quantised GGUF with rbmconvert (tools/llm/rbmconvert.cpp), then run the .rbm with llmrun (gen, decbench, bench, tokenize). Weights load exclusively from the .rbm (infrastructure.gotcha-llmrun-gguf-tokenizer-only); conversion is the only step reading a GGUF. Measurements live in docs/project/design/model-runtime.md: the llama.cpp baseline comparison and the #3567 decbench section, which notes the forward pass has no thread pool (only llmrun bench uses one).
