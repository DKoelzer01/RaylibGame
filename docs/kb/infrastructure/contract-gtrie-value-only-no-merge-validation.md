---
id: infrastructure.contract-gtrie-value-only-no-merge-validation
title: "GTrie is value-only; Tok_FromParts does not validate merges against tokens"
kind: contract
area: infrastructure
topics: [llm, tokenizer, grammar]
sources: ["src/engine/llm/llm_gmask.h:GTrie", "src/engine/llm/llm_tokenizer.cpp:Tok_FromParts", "#3598"]
paths: [src/engine/llm/llm_gmask.h, src/engine/llm/llm_tokenizer.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-infra-cards-3893z
status: draft
---
GTrie (src/engine/llm/llm_gmask.h) is a value-only struct: nodes with byte edges and token ids, plus eos and vocab, with no pointers into LlmTokenizer, so a cached trie cannot dangle after the tokenizer is destroyed. Tok_FromParts (src/engine/llm/llm_tokenizer.cpp) rejects only structural problems: an empty token list, a token count above 1<<22, a types vector whose size differs from the token count, and an unknown pre-tokeniser (only empty, qwen2, smollm, qwen35 and dbrx are accepted). Merges go straight into rankOf without any check that they reference existing tokens.
