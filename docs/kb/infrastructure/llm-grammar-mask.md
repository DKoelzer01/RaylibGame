---
id: infrastructure.llm-grammar-mask
title: In-engine LLM grammar mask: lazy byte DFA over a flat trie
kind: subsystem
area: infrastructure
topics: [llm, constrained-decoding]
sources: ["src/engine/llm/llm_gdfa.h", "src/engine/llm/llm_gdfa.cpp:GDfa_Mask", "src/engine/llm/llm_gmask.cpp:GMask_Compute", "src/engine/llm/llm_forward.cpp", "#3369"]
paths: [src/engine/llm/llm_gdfa.h, src/engine/llm/llm_gdfa.cpp, src/engine/llm/llm_gmask.cpp, src/engine/llm/llm_forward.cpp, tools/llm/llmrun.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
Constrained decoding: the grammar is a per-request byte NFA (`llm_grammar.*`). `GMask_Compute` (llm_gmask.cpp) is the
reference oracle, about 21 ms a token on the real 152K vocabulary (an allocation per trie edge). The fast path is
`llm_gdfa.*`: `GFlatTrie` (CSR copy of the GTrie in DFS preorder, `GMask_Flatten`), `GDfa` (a lazy byte DFA: state sets,
`trans[state*256+byte]` with `kGDfaUnknown` -2, `kGDfaDead` -1, `kGDfaOverflow` -3, state cap 20000), `GDfa_Mask` (walks the flat
trie; the returned pointer is valid until the next call), `GDfa_Advance` (1 ok, 0 not allowed, -1 overflow) and a per-state LRU
mask memo (cap 64, 0 = off). `Llm_GenerateMaskedDfa` uses it and falls back to the NFA path from `sets[state]` when the state
cap is hit. Measured by the author (-O3, Qwen3-1.7B vocab, trade grammar, 56 steps): cold mean ~0.7 ms, warm ~0.65 ms, p95
~1.4 ms, ~295 states. Oracle checks: unit tests `LlmGDfa*` / `LlmGFlat*` over all 200 trader-v1 contexts (cold, warm, memo cap
2, memo off) and `llmrun maskbench ... --verify --evals resources/ai/evals/trader-v1.jsonl`. A `GDfa` is mutable and not
thread-safe: one per request or slot; the flat trie is shared const.
Trap: `tools/llm/llmrun.cpp` is not compiled by `tools/sandbox.sh` or the code_worker test run, so a chunk that edits it can
pass with a compile error: build it locally (`cmake --build <dir> --target llmrun`) before committing. In `maskbench --impl
dfa` cold and warm run with the memo off on purpose (a hit costs ~0 ms and hides the walk). Timing needs an -O3 build dir and
a quiet slot.
