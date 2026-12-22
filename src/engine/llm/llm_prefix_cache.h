#pragma once
// LRU prefix cache for LLM KV prefixes (#3123 7b-3). Not thread-safe itself: the owner must serialize access (LlmSched uses it from its thread; the game engine uses its own instance under g_engineMu).
#include <cstdint>
#include <list>
#include <memory>
#include <unordered_map>
#include "llm/llm_model.h"

class LlmPrefixCache {
public:
    explicit LlmPrefixCache(size_t capBytes = 128ull << 20);
    static size_t PrefixBytes(const LlmKvPrefix& p);
    std::shared_ptr<const LlmKvPrefix> Find(uint64_t key);
    std::shared_ptr<const LlmKvPrefix> Insert(std::shared_ptr<const LlmKvPrefix> p);
    size_t Bytes() const;
    size_t Count() const;

private:
    size_t cap_;
    size_t bytes_ = 0;
    std::list<std::shared_ptr<const LlmKvPrefix>> lru_;
    std::unordered_map<uint64_t, std::list<std::shared_ptr<const LlmKvPrefix>>::iterator> map_;
};
