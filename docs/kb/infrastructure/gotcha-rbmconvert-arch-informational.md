---
id: infrastructure.gotcha-rbmconvert-arch-informational
title: rbmconvert never fails on an unknown architecture; the arch field is informational
kind: gotcha
area: infrastructure
topics: [llm, rbm]
sources: ["src/engine/llm/llm_convert.cpp:Rbm_ConvertGguf"]
paths: [src/engine/llm/llm_convert.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 kbcards-llm-3893-b3
status: draft
---
Rbm_ConvertGguf (src/engine/llm/llm_convert.cpp) maps general.architecture through a whitelist (qwen3, qwen2, llama, granite) to kRbmArchPlainGqa; any other architecture still converts, stored as kRbmArchUnspecified (kRbmArchHybridDeltaNet is never written). The field is informational: only llmrun info prints it; Llm_ModelLoad reads the meta key. Do not branch on RbmFile.arch.
