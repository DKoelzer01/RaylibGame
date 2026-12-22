---
id: space.invariant-masked-generation-finished-eos
title: "Masked generation: finished only on EOS; an empty allowed set fails the run"
kind: invariant
area: space
topics: [llm, constrained-decoding]
sources: ["src/engine/llm/llm_forward.cpp:Llm_GenerateMasked", "src/engine/llm/llm_gmask.cpp:GMask_Compute", "src/engine/llm/llm_sampler.cpp:Samp_Pick"]
paths: [src/engine/llm/llm_forward.cpp, src/engine/llm/llm_gmask.cpp, src/engine/llm/llm_sampler.cpp, src/engine/llm/llm_model.h]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 kbcards-llm-3893-b2
status: draft
---
In Llm_GenerateMasked (llm_forward.cpp), finished becomes true only when the EOS token is picked; the loop breaks with finished=false once the kv cache reaches min(m.ctx, 4096) tokens. The function returns false for these reasons, read from the code: the prompt is empty or longer than min(m.ctx, 4096) tokens; trie.vocab is greater than m.vocab; a forward step fails (Llm_ForwardToken returns false during prefill or during a decode step); no token is allowed (Samp_Pick returns -1 on an empty candidate set); or the grammar cannot advance on the picked token (GMask_Advance returns false), a case the header contract comment omits. GMask_Compute (llm_gmask.cpp) allows eos only when Gram_Accepting(set), and allowed can be empty when no trie child passes Gram_Step; Samp_Pick (llm_sampler.cpp) returns -1 on an empty candidate set. src/space/llm.cpp maps the failures to "generation did not finish" and "generation failed". Samp_Seed only sets the RNG state; the mode comes from the LlmSampler fields. Mask mechanics: infrastructure.llm-grammar-mask.

Also false: the optional `cancel` flag is set (`*finished` stays false, `out` keeps the tokens so far); with a KV prefix,
prefix + prompt + maxNew exceeds min(m.ctx, 4096).
