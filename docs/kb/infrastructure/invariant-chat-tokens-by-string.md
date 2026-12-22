---
id: infrastructure.invariant-chat-tokens-by-string
title: "The chat path looks up special tokens by string; token ids are pinned by the Qwen3-0.6B golden corpus"
kind: invariant
area: infrastructure
topics: [llm, tokenizer, chatml]
sources: ["src/engine/llm/llm_chat.cpp:Tok_ChatML", "src/engine/llm/llm_tokenizer.cpp:Tok_LoadFromWeightsEnv", tests/golden/tokenizer_qwen3.json, "#3721"]
paths: [src/engine/llm/llm_chat.cpp, src/engine/llm/llm_tokenizer.cpp, tests/golden/tokenizer_qwen3.json]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-coordinator-6
status: draft
---
Tok_ChatML (src/engine/llm/llm_chat.cpp) finds <|im_start|> and <|im_end|> in LlmTokenizer.idOf by string and fails with "no chat tokens" when the vocabulary lacks them; keep added-token ids out of code. Real token ids are pinned by tests/golden/tokenizer_qwen3.json (Qwen3-0.6B, generator tools/llm/gen_tokenizer_golden.py): TokGolden.EncodeMatches and TokGolden.DecodeRoundTrip compare against the base file of the pack named by RAYLIBGAME_LLM_WEIGHTS_DIR. Without that variable or the golden file, or when the pack fails to load (an unknown pre-tokeniser included), both SKIP, so a green run with skips says nothing about ids. After a base-model swap, regenerate the golden file (the generator hard-codes Qwen3-0.6B), run both with the variable set and confirm they did not skip; check that the new pre-tokeniser is accepted (infrastructure.gotcha-tokenizer-pre-whitelist).
