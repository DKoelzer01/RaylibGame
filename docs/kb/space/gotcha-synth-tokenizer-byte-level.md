---
id: space.gotcha-synth-tokenizer-byte-level
title: Synthetic test weights encode any ASCII prompt; engine-test failures are length or generation, not vocabulary
kind: gotcha
area: space
topics: [llm, fixtures, testing]
sources: ["src/engine/llm/llm_tokenizer.cpp:Tok_FixtureParts", "src/engine/llm/llm_bpe.cpp:Tok_EncodePlainSegment", "src/space/llm.cpp:LlmEngineRun"]
paths: [src/engine/llm/llm_tokenizer.cpp, src/engine/llm/llm_bpe.cpp, src/engine/llm/llm_forward.cpp, src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 coordinator-15 kbpilot
status: draft
---
The synthetic test tokenizer cannot fail on prompt vocabulary: Tok_FixtureParts (src/engine/llm/llm_tokenizer.cpp) gives ids 0..255 as one token per byte, and Tok_EncodePlainSegment (src/engine/llm/llm_bpe.cpp) falls back to emitting a byte token via t.byteId[b] for any piece it cannot map, so no byte is dropped. Length is a separate limit: LlmEngineRun (src/space/llm.cpp) rejects a request with "prompt too long" or "prompt plus maxNew exceeds context" when cached prefix plus prompt (plus maxTokens) exceeds min(model.ctx, 4096). The synthetic model's ctx is 128 tokens, 512 where the fixture WriteSyntheticWeights patches it, so a prompt-lengthening change can break an engine-backend test on length alone: read Llm_LastEngineError first. The fixture vocabulary also carries the ChatML specials <|im_start|> and <|im_end|> (Tok_FixtureParts, src/engine/llm/llm_tokenizer.cpp), so Tok_ChatML succeeds on synthetic weights. Related: infrastructure.gotcha-masked-generation-kv-cap.
