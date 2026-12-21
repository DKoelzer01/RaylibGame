#include "llm/llm_prefix_cache.h"

#include <algorithm>

LlmPrefixCache::LlmPrefixCache(size_t capBytes) : cap_(capBytes) {
}

size_t LlmPrefixCache::PrefixBytes(const LlmKvPrefix& p) {
    return (p.k.size() + p.v.size()) * sizeof(float) + (p.kq.size() + p.vq.size()) * sizeof(LlmQ8Block);
}

std::shared_ptr<const LlmKvPrefix> LlmPrefixCache::Find(uint64_t key) {
    auto it = map_.find(key);
    if (it == map_.end()) return nullptr;
    lru_.splice(lru_.begin(), lru_, it->second);
    return *it->second;
}

std::shared_ptr<const LlmKvPrefix> LlmPrefixCache::Insert(std::shared_ptr<const LlmKvPrefix> p) {
    if (!p) return nullptr;
    auto it = map_.find(p->key);
    if (it != map_.end()) {
        lru_.splice(lru_.begin(), lru_, it->second);
        return *it->second;
    }
    bytes_ += PrefixBytes(*p);
    lru_.push_front(p);
    map_[p->key] = lru_.begin();

    while (bytes_ > cap_ && lru_.size() > 1) {
        auto victim = lru_.end();
        for (auto it = std::prev(lru_.end()); it != lru_.begin(); --it) {
            if (it->use_count() == 1) { victim = it; break; }
        }
        if (victim == lru_.end()) break;
        bytes_ -= PrefixBytes(**victim);
        map_.erase((*victim)->key);
        lru_.erase(victim);
    }
    return p;
}

size_t LlmPrefixCache::Bytes() const {
    return bytes_;
}

size_t LlmPrefixCache::Count() const {
    return map_.size();
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
std::shared_ptr<const LlmKvPrefix> MakePrefix(uint64_t key, size_t floats) {
    auto p = std::make_shared<LlmKvPrefix>();
    p->k.resize(floats);
    p->v.resize(floats);
    p->key = key;
    return p;
}
}

TEST(LlmPrefixCache, EvictsIdleOnly) {
    LlmPrefixCache cache(20000);
    cache.Insert(MakePrefix(1, 1000));
    cache.Insert(MakePrefix(2, 1000));
    auto b = cache.Find(2);
    cache.Insert(MakePrefix(3, 1000));
    EXPECT_EQ(cache.Bytes(), 16000u);
    EXPECT_EQ(cache.Find(1), nullptr);
    EXPECT_NE(cache.Find(2), nullptr);
    EXPECT_NE(cache.Find(3), nullptr);
    EXPECT_EQ(cache.Count(), 2u);
    EXPECT_EQ(cache.Bytes(), 16000u);

    cache.Find(3);
    cache.Find(3);
    cache.Insert(MakePrefix(4, 1000));
    EXPECT_NE(cache.Find(2), nullptr);
    EXPECT_EQ(cache.Count(), 2u);
}

TEST(LlmPrefixCache, LruOrder) {
    LlmPrefixCache cache(20000);
    cache.Insert(MakePrefix(1, 1000));
    cache.Insert(MakePrefix(2, 1000));
    cache.Find(1);
    cache.Insert(MakePrefix(3, 1000));
    EXPECT_EQ(cache.Find(2), nullptr);
    EXPECT_NE(cache.Find(1), nullptr);
    EXPECT_NE(cache.Find(3), nullptr);
}

TEST(LlmPrefixCache, AllHeldMayExceedCap) {
    LlmPrefixCache cache(20000);
    auto p1 = cache.Insert(MakePrefix(1, 1000));
    auto p2 = cache.Insert(MakePrefix(2, 1000));
    auto p3 = cache.Insert(MakePrefix(3, 1000));
    EXPECT_EQ(cache.Count(), 3u);
    EXPECT_EQ(cache.Bytes(), 24000u);
    p1.reset();
    p2.reset();
    p3.reset();
    cache.Insert(MakePrefix(4, 1000));
    EXPECT_EQ(cache.Count(), 2u);
}
#endif
