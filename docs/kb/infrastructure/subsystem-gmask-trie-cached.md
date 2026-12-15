---
id: infrastructure.subsystem-gmask-trie-cached
title: "GMask_TrieCached: single-slot identity cache keyed by address, token count and FNV-1a hash"
kind: subsystem
area: infrastructure
topics: [llm, grammar, cache]
sources: ["src/engine/llm/llm_gmask.cpp:GMask_TrieCached"]
paths: [src/engine/llm/llm_gmask.cpp, src/engine/llm/llm_gmask.h]
confidence: code-verified
supersedes: []
verified: 2026-12-15 4ecf5285 kb-infra-triage-3893g
status: draft
---
GMask_TrieCached (src/engine/llm/llm_gmask.cpp) serves the grammar-mask trie from a single-slot cache: a function-local static Cache { src pointer, token count, hash, std::shared_ptr<const GTrie> } guarded by a std::mutex. Identity is the tokenizer's address AND its token count AND an FNV-1a 64 hash over the token strings, the raw byte strings, the token types and eos; the hash mixes each string's byte length before its bytes, because delimiter-free concatenation alone lets different token lists collide (two tokens "ab","c" versus "a","bc"). On a hit the cached shared_ptr is returned; on a mismatch (a different tokenizer, a changed count, or content mutated in place at the same address) a fresh trie is built and the slot's shared_ptr is reassigned to it, and the previous trie object is not modified, so a shared_ptr already handed to a reader stays valid and unchanged. The cache is single-slot: alternating between two tokenizers rebuilds on every call. GTrie is a plain value struct with no pointers into the tokenizer, so the cached trie does not depend on the tokenizer's storage. Tests: LlmGMask.TrieCachedMatchesFreshBuild, TrieCachedRebuildsForOtherTokenizer, TrieCachedRebuildsWhenContentChangesInPlace and TrieCachedKeyDistinguishesSplitBoundaries, in the unit-test block of llm_gmask.cpp.
