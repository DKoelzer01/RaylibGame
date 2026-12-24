#include "llm/llm_gmask.h"
#include <algorithm>
#include <memory>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

// Build a trie over raw bytes of tokens with type 1 or 6 and non-empty raw.
void GMask_BuildTrie(const LlmTokenizer& t, GTrie* out) {
    out->nodes.clear();
    out->nodes.push_back(GTrie::Node());  // root node
    out->vocab = static_cast<int32_t>(t.tokens.size());
    out->eos = t.eos;

    for (size_t id = 0; id < t.tokens.size(); ++id) {
        if (t.types[id] != 1 && t.types[id] != 6) continue;
        if (t.raw[id].empty()) continue;

        int node = 0;
        for (size_t bi = 0; bi < t.raw[id].size(); ++bi) {
            uint8_t byte = static_cast<uint8_t>(t.raw[id][bi]);

            // Find child with this byte via linear search.
            int child = -1;
            // Re-index nodes[node] fresh after any push_back.
            auto& kids = out->nodes[node].kids;
            for (size_t ki = 0; ki < kids.size(); ++ki) {
                if (kids[ki].first == byte) {
                    child = kids[ki].second;
                    break;
                }
            }

            if (child < 0) {
                // Create new node.
                child = static_cast<int>(out->nodes.size());
                out->nodes.push_back(GTrie::Node());
                // Re-index nodes[node] after push_back invalidated references.
                auto& kids2 = out->nodes[node].kids;
                // Insert (byte, child) at sorted position.
                auto pos = std::lower_bound(kids2.begin(), kids2.end(),
                    std::make_pair(byte, 0),
                    [](const std::pair<uint8_t, int>& a, const std::pair<uint8_t, int>& b) {
                        return a.first < b.first;
                    });
                kids2.insert(pos, std::make_pair(byte, child));
            }

            node = child;
        }

        // Push the id to the end node's ids.
        out->nodes[node].ids.push_back(static_cast<int32_t>(id));
    }
}

std::shared_ptr<const GTrie> GMask_TrieCached(const LlmTokenizer& t) {
    // FNV-1a 64 over tokens, raw (each string's length mixed in before its bytes, so a
    // different split of the same bytes is a different key), types and eos: cheap identity
    // check so changed content rebuilds.
    uint64_t h = 1469598103934665603ULL;
    for (const std::string& s : t.tokens) {
        for (size_t li = 0; li < sizeof(size_t); ++li) { h ^= static_cast<uint8_t>(s.size() >> (8 * li)); h *= 1099511628211ULL; }
        for (char c : s) { h ^= static_cast<uint8_t>(c); h *= 1099511628211ULL; }
    }
    for (const std::string& s : t.raw) {
        for (size_t li = 0; li < sizeof(size_t); ++li) { h ^= static_cast<uint8_t>(s.size() >> (8 * li)); h *= 1099511628211ULL; }
        for (char c : s) { h ^= static_cast<uint8_t>(c); h *= 1099511628211ULL; }
    }
    for (uint8_t ty : t.types) { h ^= ty; h *= 1099511628211ULL; }
    for (int b = 0; b < 4; ++b) { h ^= static_cast<uint8_t>(static_cast<uint32_t>(t.eos) >> (8 * b)); h *= 1099511628211ULL; }
    struct Cache { const LlmTokenizer* src = nullptr; size_t count = 0; uint64_t hash = 0; std::shared_ptr<const GTrie> trie; };
    static Cache cache;
    static std::mutex mtx;
    std::lock_guard<std::mutex> lock(mtx);
    if (cache.src == &t && cache.count == t.tokens.size() && cache.hash == h) return cache.trie;
    auto fresh = std::make_shared<GTrie>();
    GMask_BuildTrie(t, fresh.get());
    cache.src = &t; cache.count = t.tokens.size(); cache.hash = h; cache.trie = fresh;
    return cache.trie;
}

// Compute allowed[id] for every token in the vocabulary given the current match position.
void GMask_Compute(const LlmGrammar& g, const GTrie& trie, const std::vector<int>& set, std::vector<uint8_t>* allowed) {
    allowed->assign(trie.vocab, 0);

    // Iterative DFS: stack of (node, current set).
    std::vector<std::pair<int, std::vector<int>>> stack;
    stack.push_back(std::make_pair(0, set));

    while (!stack.empty()) {
        // Move the top into a local, then pop_back.
        auto entry = std::move(stack.back());
        stack.pop_back();

        int node = entry.first;
        const std::vector<int>& curSet = entry.second;

        for (size_t ki = 0; ki < trie.nodes[node].kids.size(); ++ki) {
            uint8_t byte = trie.nodes[node].kids[ki].first;
            int child = trie.nodes[node].kids[ki].second;

            std::vector<int> next;
            if (!Gram_Step(g, curSet, byte, &next)) continue;

            // Every id in the child's ids gets allowed[id] = 1.
            for (size_t ii = 0; ii < trie.nodes[child].ids.size(); ++ii) {
                (*allowed)[trie.nodes[child].ids[ii]] = 1;
            }
            stack.push_back(std::make_pair(child, std::move(next)));
        }
    }

    // If eos is in range and the set is accepting, allow eos.
    if (trie.eos >= 0 && trie.eos < trie.vocab && Gram_Accepting(g, set)) {
        (*allowed)[trie.eos] = 1;
    }
}

// Advance by one token's bytes. Returns false when not allowed.
bool GMask_Advance(const LlmGrammar& g, const LlmTokenizer& t, const std::vector<int>& set, int32_t id, std::vector<int>* out) {
    // EOS handling: leaves the set as it is, succeeds only when accepting.
    if (id == t.eos && t.eos >= 0) {
        *out = set;
        return Gram_Accepting(g, set);
    }

    // id must be in range with type 1 or 6.
    if (id < 0 || id >= static_cast<int32_t>(t.tokens.size())) return false;
    if (t.types[id] != 1 && t.types[id] != 6) return false;
    if (t.raw[id].empty()) return false;

    // Walk raw[id]'s bytes with two alternating vectors (never the same vector as in and out).
    std::vector<int> curA = set;
    std::vector<int> curB;
    std::vector<int>* cur = &curA;
    std::vector<int>* nxt = &curB;

    for (size_t bi = 0; bi < t.raw[id].size(); ++bi) {
        uint8_t byte = static_cast<uint8_t>(t.raw[id][bi]);
        if (!Gram_Step(g, *cur, byte, nxt)) {
            out->clear();
            return false;
        }
        // *nxt now holds the result; swap pointers so cur points to it next iteration.
        std::swap(cur, nxt);
    }

    *out = *cur;
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {

class LlmGMask : public ::testing::Test {
protected:
    void SetUp() override {
        Tok_FixtureParts(&tokens, &merges, &types);
        // Find first type-3 token for eos.
        int32_t eosId = -1;
        for (size_t i = 0; i < types.size(); ++i) {
            if (types[i] == 3) { eosId = static_cast<int32_t>(i); break; }
        }
        ASSERT_GE(eosId, 0);
        std::string err;
        ASSERT_TRUE(Tok_FromParts(tokens, merges, types, "qwen2", -1, eosId, -1, &t, &err)) << err;
        GMask_BuildTrie(t, &trie);
    }

    std::vector<std::string> tokens, merges;
    std::vector<uint8_t> types;
    LlmTokenizer t;
    GTrie trie;
};

}  // namespace

TEST_F(LlmGMask, BasicAltGrammar) {
    LlmGrammar g;
    std::string err;
    ASSERT_TRUE(Gram_CompileText("root ::= \"ab\" | \"ac\"", "root", &g, &err)) << err;

    std::vector<int> set;
    Gram_Start(g, &set);

    std::vector<uint8_t> allowed;
    GMask_Compute(g, trie, set, &allowed);

    // At the start, every allowed token's raw must be "a", "ab" or "ac".
    for (int id = 0; id < trie.vocab; ++id) {
        if (allowed[id]) {
            const std::string& raw = t.raw[id];
            EXPECT_TRUE(raw == "a" || raw == "ab" || raw == "ac")
                << "id " << id << " raw = " << raw;
        }
    }

    // byteId['a'] allowed.
    EXPECT_EQ(allowed[t.byteId['a']], 1);
    // byteId['z'] not allowed.
    EXPECT_EQ(allowed[t.byteId['z']], 0);
    // eos not allowed.
    EXPECT_EQ(allowed[trie.eos], 0);

    // After GMask_Advance of byteId['a'] then byteId['c']: eos allowed, no other token.
    std::vector<int> set1;
    ASSERT_TRUE(GMask_Advance(g, t, set, t.byteId['a'], &set1));

    std::vector<int> set2;
    ASSERT_TRUE(GMask_Advance(g, t, set1, t.byteId['c'], &set2));

    std::vector<uint8_t> allowed2;
    GMask_Compute(g, trie, set2, &allowed2);

    // eos allowed.
    EXPECT_EQ(allowed2[trie.eos], 1);
    // No other token allowed.
    for (int id = 0; id < trie.vocab; ++id) {
        if (id == trie.eos) continue;
        EXPECT_EQ(allowed2[id], 0) << "id " << id << " should not be allowed";
    }
}

TEST_F(LlmGMask, StarGrammar) {
    LlmGrammar g;
    std::string err;
    ASSERT_TRUE(Gram_CompileText("root ::= \"x\"*", "root", &g, &err)) << err;

    std::vector<int> set;
    Gram_Start(g, &set);

    std::vector<uint8_t> allowed;
    GMask_Compute(g, trie, set, &allowed);

    // eos allowed at the start (empty match is accepting).
    EXPECT_EQ(allowed[trie.eos], 1);

    // After byteId['x'].
    std::vector<int> set1;
    ASSERT_TRUE(GMask_Advance(g, t, set, t.byteId['x'], &set1));

    std::vector<uint8_t> allowed1;
    GMask_Compute(g, trie, set1, &allowed1);

    // eos allowed after byteId['x'].
    EXPECT_EQ(allowed1[trie.eos], 1);
}

TEST_F(LlmGMask, AdvanceFailsOnBadByte) {
    LlmGrammar g;
    std::string err;
    ASSERT_TRUE(Gram_CompileText("root ::= \"ab\" | \"ac\"", "root", &g, &err)) << err;

    std::vector<int> set;
    Gram_Start(g, &set);

    // GMask_Advance fails for byteId['z'] at the start.
    std::vector<int> out;
    EXPECT_FALSE(GMask_Advance(g, t, set, t.byteId['z'], &out));
    EXPECT_TRUE(out.empty());
}

TEST_F(LlmGMask, ConsistencyOverVocab) {
    LlmGrammar g;
    std::string err;
    ASSERT_TRUE(Gram_CompileText("root ::= [a-c]{1,4} \"!\"", "root", &g, &err)) << err;

    std::vector<int> set;
    Gram_Start(g, &set);

    std::vector<uint8_t> allowed;
    GMask_Compute(g, trie, set, &allowed);

    // For every id with types 1 or 6 and non-empty raw, allowed[id] != 0 iff GMask_Advance succeeds.
    for (int id = 0; id < trie.vocab; ++id) {
        if (t.types[id] != 1 && t.types[id] != 6) continue;
        if (t.raw[id].empty()) continue;

        std::vector<int> out;
        bool advanceOk = GMask_Advance(g, t, set, static_cast<int32_t>(id), &out);
        EXPECT_EQ(allowed[id] != 0, advanceOk)
            << "id " << id << " raw = " << t.raw[id];
    }
}

TEST_F(LlmGMask, TrieCachedMatchesFreshBuild) {
    std::shared_ptr<const GTrie> p = GMask_TrieCached(t);
    EXPECT_EQ(p.get(), GMask_TrieCached(t).get());

    GTrie fresh;
    GMask_BuildTrie(t, &fresh);
    EXPECT_EQ(p->nodes.size(), fresh.nodes.size());
    EXPECT_EQ(p->vocab, fresh.vocab);
    EXPECT_EQ(p->eos, fresh.eos);

    for (size_t id = 0; id < t.tokens.size(); ++id) {
        if (t.types[id] != 1 && t.types[id] != 6) continue;
        if (t.raw[id].empty()) continue;

        // Walk in cached trie.
        int nodeA = 0;
        for (size_t bi = 0; bi < t.raw[id].size(); ++bi) {
            uint8_t byte = static_cast<uint8_t>(t.raw[id][bi]);
            int child = -1;
            for (const auto& kv : p->nodes[nodeA].kids) {
                if (kv.first == byte) { child = kv.second; break; }
            }
            EXPECT_NE(child, -1) << "id " << id << " byte " << bi;
            if (child < 0) break;
            nodeA = child;
        }
        bool foundA = false;
        for (int tid : p->nodes[nodeA].ids) { if (tid == static_cast<int32_t>(id)) { foundA = true; break; } }
        EXPECT_TRUE(foundA) << "cached trie missing id " << id;

        // Walk in fresh trie.
        int nodeB = 0;
        for (size_t bi = 0; bi < t.raw[id].size(); ++bi) {
            uint8_t byte = static_cast<uint8_t>(t.raw[id][bi]);
            int child = -1;
            for (const auto& kv : fresh.nodes[nodeB].kids) {
                if (kv.first == byte) { child = kv.second; break; }
            }
            EXPECT_NE(child, -1) << "id " << id << " byte " << bi;
            if (child < 0) break;
            nodeB = child;
        }
        bool foundB = false;
        for (int tid : fresh.nodes[nodeB].ids) { if (tid == static_cast<int32_t>(id)) { foundB = true; break; } }
        EXPECT_TRUE(foundB) << "fresh trie missing id " << id;
    }
}

TEST_F(LlmGMask, TrieCachedRebuildsForOtherTokenizer) {
    std::vector<std::string> tb, mb;
    std::vector<uint8_t> yb;
    Tok_FixtureParts(&tb, &mb, &yb);
    tb.resize(tb.size() - 2);
    yb.resize(yb.size() - 2);
    int32_t eosB = -1;
    for (size_t i = 0; i < yb.size(); ++i) {
        if (yb[i] == 3) { eosB = static_cast<int32_t>(i); break; }
    }
    ASSERT_GE(eosB, 0);

    LlmTokenizer tB;
    std::string err;
    ASSERT_TRUE(Tok_FromParts(tb, mb, yb, "qwen2", -1, eosB, -1, &tB, &err)) << err;

    size_t aVocab = static_cast<size_t>(GMask_TrieCached(t)->vocab);
    std::shared_ptr<const GTrie> r = GMask_TrieCached(tB);

    EXPECT_EQ(r->vocab, static_cast<int>(tB.tokens.size()));
    EXPECT_NE(static_cast<size_t>(r->vocab), aVocab);
    EXPECT_EQ(r->eos, eosB);
}

TEST_F(LlmGMask, TrieCachedRebuildsWhenContentChangesInPlace) {
    std::shared_ptr<const GTrie> p1 = GMask_TrieCached(t);
    ASSERT_NE(p1.get(), nullptr);
    GTrie before;
    GMask_BuildTrie(t, &before);
    // First type-1 token with non-empty raw.
    size_t id = 0;
    bool found = false;
    for (size_t i = 0; i < t.types.size(); ++i) {
        if (t.types[i] == 1 && !t.raw[i].empty()) { id = i; found = true; break; }
    }
    ASSERT_TRUE(found);
    // Mutate the stored token string in place; same tokenizer address.
    t.tokens[id] = t.tokens[id] + "X";
    std::shared_ptr<const GTrie> p2 = GMask_TrieCached(t);
    EXPECT_NE(p2.get(), p1.get());  // key changed: the cache slot was rebuilt
    // p1 is still valid and unchanged.
    EXPECT_EQ(p1->nodes.size(), before.nodes.size());
    EXPECT_EQ(p1->vocab, before.vocab);
    EXPECT_EQ(p1->eos, before.eos);
    // p2 matches a fresh build of the mutated tokenizer.
    GTrie fresh;
    GMask_BuildTrie(t, &fresh);
    EXPECT_EQ(p2->nodes.size(), fresh.nodes.size());
    EXPECT_EQ(p2->vocab, fresh.vocab);
    // Unchanged content: the cache returns the same object.
    std::shared_ptr<const GTrie> p3 = GMask_TrieCached(t);
    EXPECT_EQ(p3.get(), p2.get());
    // Mutate one type in place: the token leaves the trie.
    t.types[id] = 3;
    std::shared_ptr<const GTrie> p4 = GMask_TrieCached(t);
    EXPECT_NE(p4.get(), p3.get());
    GTrie fresh2;
    GMask_BuildTrie(t, &fresh2);
    EXPECT_EQ(p4->nodes.size(), fresh2.nodes.size());
    EXPECT_EQ(p4->vocab, fresh2.vocab);
    // p2's content is unchanged by the later rebuild.
    EXPECT_EQ(p2->vocab, fresh.vocab);
}

TEST_F(LlmGMask, TrieCachedKeyDistinguishesSplitBoundaries) {
    std::vector<std::string> tb, mb;
    std::vector<uint8_t> yb;
    Tok_FixtureParts(&tb, &mb, &yb);
    // Fixture ids 256/257 are "he"/"ll" (type 1). A splits "abc" as "ab"|"c", B as
    // "a"|"bc": same count and bytes, only lengths differ.
    tb[256] = "ab"; tb[257] = "c";
    LlmTokenizer t;
    std::string err;
    ASSERT_TRUE(Tok_FromParts(tb, mb, yb, "qwen2", -1, 508, -1, &t, &err)) << err;
    std::shared_ptr<const GTrie> pA = GMask_TrieCached(t);
    tb[256] = "a"; tb[257] = "bc";
    ASSERT_TRUE(Tok_FromParts(tb, mb, yb, "qwen2", -1, 508, -1, &t, &err)) << err;
    std::shared_ptr<const GTrie> pB = GMask_TrieCached(t);
    ASSERT_NE(pB.get(), pA.get());  // same address, new content: must rebuild
    GTrie fresh;
    GMask_BuildTrie(t, &fresh);
    ASSERT_EQ(pB->nodes.size(), fresh.nodes.size());
    EXPECT_EQ(pB->vocab, fresh.vocab);
    for (size_t i = 0; i < fresh.nodes.size(); ++i) {
        EXPECT_EQ(pB->nodes[i].kids, fresh.nodes[i].kids);
        EXPECT_EQ(pB->nodes[i].ids, fresh.nodes[i].ids);
    }
}

#endif  // RAYLIBGAME_UNIT_TESTS
