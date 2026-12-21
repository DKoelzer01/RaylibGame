---
id: space.gotcha-synth-tokenizer-byte-level
title: Synthetic test weights encode any ASCII prompt; engine-test failures are generation, not vocabulary
kind: gotcha
area: space
topics: [llm, fixtures, testing]
sources: ["src/engine/llm/llm_tokenizer.cpp:Tok_FixtureParts", "src/engine/llm/llm_bpe.cpp:Tok_EncodePlainSegment"]
paths: [src/engine/llm/llm_tokenizer.cpp, src/engine/llm/llm_bpe.cpp, src/engine/llm/llm_forward.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 kbcards-llm-3893-b2
status: draft
---
The synthetic test tokenizer cannot fail on prompt vocabulary: Tok_FixtureParts (src/engine/llm/llm_tokenizer.cpp) gives ids 0..255 as one token per byte, and Tok_EncodePlainSegment (src/engine/llm/llm_bpe.cpp) falls back to emitting a byte token via t.byteId[b] for any piece it cannot map, so no byte is dropped. Llm_GenerateMasked rejects only an empty prompt or prompt.size() > min(m.ctx, 4096). An engine-backend test that fails after a prompt-lengthening change fails in generation (the masked grammar walk and sampling are prompt-dependent), not in encoding or a length limit. The fixture vocabulary also carries the ChatML specials <|im_start|> and <|im_end|> (Tok_FixtureParts, src/engine/llm/llm_tokenizer.cpp), so Tok_ChatML succeeds on synthetic weights: an engine test whose prompt path uses a chat template fails in generation, not in template encoding. Related: infrastructure.gotcha-masked-generation-kv-cap.
