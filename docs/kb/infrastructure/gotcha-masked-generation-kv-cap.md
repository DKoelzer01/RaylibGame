---
id: infrastructure.gotcha-masked-generation-kv-cap
title: Masked generation ends unfinished at the kv cap
kind: gotcha
area: infrastructure
topics: [llm, constrained-decoding, fixtures]
sources: ["src/engine/llm/llm_forward.cpp:Llm_GenerateMasked", "src/engine/llm/llm_tokenizer.cpp:Tok_FixtureParts", "src/space/llm.cpp"]
paths: [src/engine/llm/llm_forward.cpp, src/engine/llm/llm_tokenizer.cpp, src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 kbcards-llm-3893-b2
status: draft
---
Llm_GenerateMasked (src/engine/llm/llm_forward.cpp) ends its loop once kv.len reaches min(model.ctx, 4096) and reports finished=false; the Llm engine backend in src/space/llm.cpp turns that into "generation did not finish". The fixture tokenizer is byte-level (Tok_FixtureParts: ids 0..255), so a prompt's byte length is its token count: prompt tokens plus the grammar walk must fit inside model.ctx. A prompt-lengthening change can therefore break an engine-backend test that passed at the same ctx. When the fixture ctx is too small, raise the fixture's context_length (infrastructure.invariant-synth-context-length-pinned), not the grammar or the test.
