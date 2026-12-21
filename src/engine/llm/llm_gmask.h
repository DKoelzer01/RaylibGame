#pragma once
// Per-token masks over a tokenizer vocabulary (#3121). Threading: any thread, read-only inputs.
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>
#include "llm/llm_grammar.h"
#include "llm/llm_tokenizer.h"

struct GTrie {
    struct Node { std::vector<std::pair<uint8_t, int>> kids; std::vector<int32_t> ids; };  // kids sorted by byte; ids = tokens ending here
    std::vector<Node> nodes;   // nodes[0] = root
    int32_t eos = -1;
    int vocab = 0;
};
// Trie over LlmTokenizer::raw of every token with type 1 (normal) or 6 (byte) and non-empty raw. Control, user-defined, unknown and unused tokens are not in it.
void GMask_BuildTrie(const LlmTokenizer& t, GTrie* out);
// Cached trie for t: built once per identity (address + token count + FNV-1a hash of tokens, raw, types and eos) under a mutex; immutable, do not mutate. A rebuild replaces the cache's shared_ptr; a shared_ptr already returned stays valid and unchanged.
std::shared_ptr<const GTrie> GMask_TrieCached(const LlmTokenizer& t);
// allowed[id] = 1 when the token's bytes keep the match alive from `set`; allowed[eos] = 1 only when the set is accepting. Size = trie.vocab.
void GMask_Compute(const LlmGrammar& g, const GTrie& trie, const std::vector<int>& set, std::vector<uint8_t>* allowed);
// Advance by one token's bytes (eos: leaves the set as it is and succeeds only when accepting). False when not allowed.
bool GMask_Advance(const LlmGrammar& g, const LlmTokenizer& t, const std::vector<int>& set, int32_t id, std::vector<int>* out);
