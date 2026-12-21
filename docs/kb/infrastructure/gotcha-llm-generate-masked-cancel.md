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
Llm_GenerateMasked (src/engine/llm/llm_forward.cpp) takes a trailing optional const std::atomic<bool>* cancel after onToken. The flag is checked before each layer inside Llm_ForwardPrefill, at the top of each decode-loop iteration (the first one runs after prefill), and before each layer inside Llm_ForwardToken for every decode step; a checked cancel returns false with *finished left false. Gotcha: out is cleared only at entry and a cancel does not clear it, so tokens appended before the cancel stay in out. A cancel fired from the onToken callback after k tokens returns false with k tokens in out; out is empty only when the cancel is seen before the first token is appended. The mid-decode test in llm_forward.cpp asserts out.size() == 2 after a cancel on the second token, so asserting out.empty() there would fail. The default sampler is greedy (temperature 0), so masked runs with the same inputs return the same tokens.
