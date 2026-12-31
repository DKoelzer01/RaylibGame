---
id: infrastructure.invariant-bpe-merges-per-piece
title: "BPE merges never cross a pre-split piece; a KV prefix split must still compare token ids"
kind: invariant
area: infrastructure
topics: [llm, tokenizer, kv-cache]
sources: ["src/engine/llm/llm_bpe.cpp:Tok_EncodePlainSegment", "src/engine/llm/llm_pretok.cpp:Tok_PreSplit", "src/engine/llm/llm_chat.cpp:Tok_ChatML", "src/space/llm.cpp:EngineSplitPrefix"]
paths: [src/engine/llm/llm_bpe.cpp, src/engine/llm/llm_pretok.cpp, src/engine/llm/llm_chat.cpp, src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-coordinator-6
status: draft
---
Tok_EncodePlainSegment (src/engine/llm/llm_bpe.cpp) cuts text into pieces with Tok_PreSplit and runs the BPE merge loop on each piece alone, so no token spans two pieces. Tok_ChatML (src/engine/llm/llm_chat.cpp) encodes each message's role, a newline and its content in one call, between the two special tokens.

A text cut inside a piece can tokenize differently from the same leading part of the full text. So a KV prefix split must compare the prefix's ids with the leading ids of the full encoding and refuse on mismatch, as EngineSplitPrefix (src/space/llm.cpp) does. Do not assume a byte prefix of a string gives a token prefix.
