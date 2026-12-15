---
id: infrastructure.gotcha-llm-generate-masked-cancel
title: "Llm_GenerateMasked cancel flag: checked in prefill, the decode loop and each step; out is not cleared mid-run"
kind: gotcha
area: infrastructure
topics: [llm, generation, cancel]
sources: ["src/engine/llm/llm_forward.cpp:Llm_GenerateMasked", "src/engine/llm/llm_model.h"]
paths: [src/engine/llm/llm_forward.cpp, src/engine/llm/llm_model.h]
confidence: code-verified
supersedes: []
verified: 2026-12-15 4ecf5285 kb-infra-triage-3893g
status: draft
---
Llm_GenerateMasked (src/engine/llm/llm_forward.cpp) takes a trailing optional const std::atomic<bool>* cancel after onToken. The flag is checked at entry, per layer inside Llm_ForwardPrefill, at the top of each decode-loop iteration, and per layer inside Llm_ForwardToken for every decode step; a checked cancel returns false with *finished left false. Gotcha: out is cleared only at entry, so a cancel that fires mid-decode (for example from the onToken callback) returns false with the tokens emitted before the cancel still in out; only a cancel caught in prefill leaves out empty. A test asserting out.empty() after a mid-decode cancel fails. The default sampler is greedy (temperature 0), so masked runs are deterministic across calls.
