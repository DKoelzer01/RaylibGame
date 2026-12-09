#include "llm/llm_gdfa.h"
#include <vector>

// CSR copy of the trie, nodes renumbered in DFS preorder: the root becomes 0, kids are visited in ascending byte order
// and a whole subtree is emitted before the next sibling, so every child index is greater than its parent's.
void GMask_Flatten(const GTrie& t, GFlatTrie* out) {
    out->kidStart.clear();
    out->kidByte.clear();
    out->kidNode.clear();
    out->idStart.clear();
    out->ids.clear();
    out->vocab = t.vocab;
    out->eos = t.eos;

    const size_t N = t.nodes.size();
    if (N == 0) return;

    // Iterative DFS from the root: order[new] = old node index. Kids go on the stack back to front so the first (lowest
    // byte) kid is popped first, and a node is numbered when it is popped, before any of its descendants.
    std::vector<int> order;                 // order[new] = old node index
    std::vector<uint32_t> newIdx(N);        // newIdx[old] = new index
    std::vector<int> stack{0};
    while (!stack.empty()) {
        int old = stack.back();
        stack.pop_back();
        newIdx[old] = static_cast<uint32_t>(order.size());
        order.push_back(old);
        for (int k = static_cast<int>(t.nodes[old].kids.size()) - 1; k >= 0; --k) {
            stack.push_back(t.nodes[old].kids[k].second);
        }
    }

    // Emit the nodes in preorder: the start offsets of a node are pushed before its items, so kidStart[n] / idStart[n]
    // are the sizes at that moment and kidStart[n+1] / idStart[n+1] the sizes after the node's items.
    out->kidStart.reserve(N + 1);
    out->idStart.reserve(N + 1);
    for (size_t n = 0; n < N; ++n) {
        const int old = order[n];
        out->kidStart.push_back(static_cast<uint32_t>(out->kidByte.size()));
        out->idStart.push_back(static_cast<uint32_t>(out->ids.size()));
        for (size_t k = 0; k < t.nodes[old].kids.size(); ++k) {
            out->kidByte.push_back(t.nodes[old].kids[k].first);
            out->kidNode.push_back(newIdx[t.nodes[old].kids[k].second]);
        }
        for (size_t ii = 0; ii < t.nodes[old].ids.size(); ++ii) {
            out->ids.push_back(t.nodes[old].ids[ii]);
        }
    }
    out->kidStart.push_back(static_cast<uint32_t>(out->kidByte.size()));
    out->idStart.push_back(static_cast<uint32_t>(out->ids.size()));
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <string>

namespace {

// The fixture tokenizer, its trie and the flat copy of that trie (same fixture setup as LlmGMask in llm_gmask.cpp).
struct GdfaTok {
    LlmTokenizer t;
    GTrie trie;
    GFlatTrie flat;
    bool Init(std::string* err) {
        std::vector<std::string> tokens, merges;
        std::vector<uint8_t> types;
        Tok_FixtureParts(&tokens, &merges, &types);
        int32_t eosId = -1;
        for (size_t i = 0; i < types.size(); ++i) {
            if (types[i] == 3) { eosId = static_cast<int32_t>(i); break; }
        }
        if (!Tok_FromParts(tokens, merges, types, "qwen2", -1, eosId, -1, &t, err)) return false;
        GMask_BuildTrie(t, &trie);
        GMask_Flatten(trie, &flat);
        return true;
    }
};

}  // namespace

TEST(LlmGFlat, Counts) {
    GdfaTok g;
    std::string err;
    ASSERT_TRUE(g.Init(&err)) << err;

    EXPECT_EQ(g.flat.kidStart.size(), g.trie.nodes.size() + 1);
    EXPECT_EQ(g.flat.idStart.size(), g.trie.nodes.size() + 1);

    size_t kidSum = 0, idSum = 0;
    for (size_t n = 0; n < g.trie.nodes.size(); ++n) {
        kidSum += g.trie.nodes[n].kids.size();
        idSum += g.trie.nodes[n].ids.size();
    }
    EXPECT_EQ(g.flat.kidByte.size(), kidSum);
    EXPECT_EQ(g.flat.kidNode.size(), kidSum);
    EXPECT_EQ(g.flat.ids.size(), idSum);

    EXPECT_EQ(g.flat.vocab, g.trie.vocab);
    EXPECT_EQ(g.flat.eos, g.trie.eos);
}

TEST(LlmGFlat, EveryTokenOnceAtItsPath) {
    GdfaTok g;
    std::string err;
    ASSERT_TRUE(g.Init(&err)) << err;

    // Every token the trie holds (type 1 or 6, non-empty raw) must be found by walking its bytes from the root.
    size_t counted = 0;
    for (size_t id = 0; id < g.t.tokens.size(); ++id) {
        if (g.t.types[id] != 1 && g.t.types[id] != 6) continue;
        if (g.t.raw[id].empty()) continue;
        ++counted;

        uint32_t node = 0;
        for (size_t bi = 0; bi < g.t.raw[id].size(); ++bi) {
            const uint8_t byte = static_cast<uint8_t>(g.t.raw[id][bi]);
            int32_t next = -1;
            for (uint32_t e = g.flat.kidStart[node]; e < g.flat.kidStart[node + 1]; ++e) {
                if (g.flat.kidByte[e] == byte) { next = static_cast<int32_t>(g.flat.kidNode[e]); break; }
            }
            ASSERT_GE(next, 0) << "id " << id << " raw = " << g.t.raw[id] << " byte " << (int)byte;
            node = static_cast<uint32_t>(next);
        }
        bool atEnd = false;
        for (uint32_t ii = g.flat.idStart[node]; ii < g.flat.idStart[node + 1]; ++ii) {
            if (g.flat.ids[ii] == static_cast<int32_t>(id)) { atEnd = true; break; }
        }
        EXPECT_TRUE(atEnd) << "id " << id << " raw = " << g.t.raw[id];
    }
    EXPECT_EQ(g.flat.ids.size(), counted);
}

TEST(LlmGFlat, PreorderAndSorted) {
    GdfaTok g;
    std::string err;
    ASSERT_TRUE(g.Init(&err)) << err;

    for (uint32_t n = 0; n < g.trie.nodes.size(); ++n) {
        uint8_t prev = 0;
        for (uint32_t e = g.flat.kidStart[n]; e < g.flat.kidStart[n + 1]; ++e) {
            EXPECT_GT(g.flat.kidNode[e], n) << "node " << n << " edge " << e;
            if (e > g.flat.kidStart[n]) EXPECT_GT(g.flat.kidByte[e], prev) << "node " << n << " edge " << e;
            prev = g.flat.kidByte[e];
        }
    }
}

#endif  // RAYLIBGAME_UNIT_TESTS
