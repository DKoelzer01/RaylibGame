---
id: space.invariant-masked-generation-finished-eos
title: "Masked generation: finished only on EOS; an empty allowed set fails the run"
kind: invariant
area: space
topics: [llm, constrained-decoding]
sources: ["src/engine/llm/llm_forward.cpp:Llm_GenerateMasked", "src/engine/llm/llm_gmask.cpp:GMask_Compute", "src/engine/llm/llm_sampler.cpp:Samp_Pick", "src/space/llm.cpp:LlmEngineRun"]
paths: [src/engine/llm/llm_forward.cpp, src/engine/llm/llm_gmask.cpp, src/engine/llm/llm_sampler.cpp, src/engine/llm/llm_model.h, src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
`Llm_GenerateMasked` sets `*finished` true only when EOS is picked. It can return true with finished false: `maxNew` used up, or the KV
reached cap = min(m.ctx, 4096) tokens. `LlmEngineRun` (src/space/llm.cpp) reports that as "generation did not finish", a false
return as "generation failed".

It returns false when:
- the prompt is empty, or longer than cap (with a KV prefix: prefix + prompt + maxNew over cap);
- trie.vocab > m.vocab;
- `Llm_ForwardPrefill` or `Llm_ForwardToken` fails;
- `cancel` is set (`out` keeps the tokens so far);
- no token is allowed (`Samp_Pick` returns -1): no trie child passes `Gram_Step` and the grammar is not accepting;
- `GMask_Advance` rejects the picked token (the header comment omits this case).

Mask mechanics: infrastructure.llm-grammar-mask.
