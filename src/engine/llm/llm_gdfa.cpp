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

// 64-bit FNV-1a hash over the set's ints.
static uint64_t GDfa_Hash(const std::vector<int>& set) {
    uint64_t h = 0xcbf29ce484222325ULL;
    for (int v : set) {
        uint64_t u = static_cast<uint64_t>(static_cast<uint32_t>(v));
        h ^= u;
        h *= 0x100000001b3ULL;
    }
    return h;
}

void GDfa_Init(const LlmGrammar& g, GDfa* d) {
    d->g = &g;
    d->sets.clear();
    d->intern.clear();
    d->trans.clear();
    d->accepting.clear();
    d->overflow = false;
    d->transFilled = 0;
    d->start = -1;
    d->memo.clear();
    d->memoClock = 0;
    d->memoHits = 0;
    d->memoMisses = 0;

    // Intern Gram_Start's set as state 0 even if maxStates is 1.
    std::vector<int> startSet;
    Gram_Start(g, &startSet);
    // Force intern regardless of maxStates for the start state.
    const uint64_t h = GDfa_Hash(startSet);
    const int32_t id = static_cast<int32_t>(d->sets.size());
    d->sets.push_back(startSet);
    d->trans.resize(d->sets.size() * 256, kGDfaUnknown);
    d->accepting.push_back(Gram_Accepting(g, startSet) ? 1 : 0);
    d->intern[h].push_back(id);
    d->start = 0;
}

int32_t GDfa_Intern(GDfa* d, const std::vector<int>& set) {
    const uint64_t h = GDfa_Hash(set);
    auto it = d->intern.find(h);
    if (it != d->intern.end()) {
        // Hash hit: compare the full set.
        for (int32_t id : it->second) {
            if (d->sets[id] == set) return id;
        }
    }
    // New state.
    if (d->sets.size() >= d->maxStates) {
        d->overflow = true;
        return kGDfaOverflow;
    }
    const int32_t id = static_cast<int32_t>(d->sets.size());
    d->sets.push_back(set);
    // 256 x kGDfaUnknown into trans.
    d->trans.insert(d->trans.end(), 256, kGDfaUnknown);
    d->accepting.push_back(Gram_Accepting(*d->g, set) ? 1 : 0);
    d->intern[h].push_back(id);
    return id;
}

int32_t GDfa_Step(GDfa* d, int32_t s, uint8_t b) {
    const size_t idx = static_cast<size_t>(s) * 256 + b;
    if (d->trans[idx] != kGDfaUnknown) return d->trans[idx];

    // Compute next set before touching sets (no reference may outlive an intern).
    std::vector<int> next;
    if (!Gram_Step(*d->g, d->sets[s], b, &next)) {
        d->trans[idx] = kGDfaDead;
        d->transFilled++;
        return kGDfaDead;
    }

    int32_t ns = GDfa_Intern(d, next);
    if (ns == kGDfaOverflow) {
        // Leave the entry unknown.
        return kGDfaOverflow;
    }
    d->trans[idx] = ns;
    d->transFilled++;
    return ns;
}

bool GDfa_Accepting(const GDfa& d, int32_t s) {
    return d.accepting[s] != 0;
}

// Advance by one token's bytes. Same rules as GMask_Advance (llm_gmask.cpp:93): id == t.eos && t.eos >= 0 -> *out = s,
// ok only if the state accepts; id out of range, type not 1 or 6, or empty raw -> 0; else GDfa_Step every byte of t.raw[id];
// a dead step -> 0; an overflow step -> -1.
int32_t GDfa_Advance(GDfa* d, const LlmTokenizer& t, int32_t s, int32_t id, int32_t* out) {
    // EOS handling: leaves the state as it is, succeeds only when accepting.
    if (id == t.eos && t.eos >= 0) {
        *out = s;
        return GDfa_Accepting(*d, s) ? 1 : 0;
    }

    // id must be in range with type 1 or 6.
    if (id < 0 || id >= static_cast<int32_t>(t.tokens.size())) { *out = -1; return 0; }
    if (t.types[id] != 1 && t.types[id] != 6) { *out = -1; return 0; }
    if (t.raw[id].empty()) { *out = -1; return 0; }

    // Walk raw[id]'s bytes.
    int32_t cur = s;
    for (size_t bi = 0; bi < t.raw[id].size(); ++bi) {
        const uint8_t byte = static_cast<uint8_t>(t.raw[id][bi]);
        int32_t next = GDfa_Step(d, cur, byte);
        if (next == kGDfaDead) { *out = -1; return 0; }
        if (next == kGDfaOverflow) { *out = -1; return -1; }
        cur = next;
    }

    *out = cur;
    return 1;
}

// Allowed-token mask for DFA state s: the same walk as GMask_Compute (llm_gmask.cpp:56) over the flat trie, but the
// per-node set is the DFA state, so a state is visited once instead of once per trie path. With memoCap > 0, masks are
// memoised per (state, maskLen) with LRU eviction.
const uint8_t* GDfa_Mask(GDfa* d, const GFlatTrie& ft, int32_t s, size_t maskLen) {
    if (maskLen < static_cast<size_t>(ft.vocab)) return nullptr;

    if (d->memoCap > 0) {
        for (size_t i = 0; i < d->memo.size(); ++i) {
            if (d->memo[i].state == s && d->memo[i].len == maskLen) {
                d->memo[i].stamp = ++d->memoClock;
                d->memoHits++;
                return d->memo[i].mask.data();
            }
        }
    }

    d->mask.assign(maskLen, 0);
    d->stackNode.clear();
    d->stackState.clear();
    d->stackNode.push_back(0);
    d->stackState.push_back(s);

    while (!d->stackNode.empty()) {
        const uint32_t node = d->stackNode.back();
        const int32_t st = d->stackState.back();
        d->stackNode.pop_back();
        d->stackState.pop_back();

        for (uint32_t e = ft.kidStart[node]; e < ft.kidStart[node + 1]; ++e) {
            const uint8_t byte = ft.kidByte[e];
            // GDfa_Step may grow d->trans, so no pointer into it may outlive the call.
            int32_t ns = d->trans[static_cast<size_t>(st) * 256 + byte];
            if (ns == kGDfaUnknown) ns = GDfa_Step(d, st, byte);
            if (ns == kGDfaDead) continue;
            if (ns == kGDfaOverflow) return nullptr;

            const uint32_t child = ft.kidNode[e];
            for (uint32_t ii = ft.idStart[child]; ii < ft.idStart[child + 1]; ++ii) {
                const int32_t id = ft.ids[ii];
                if (id >= 0 && id < ft.vocab) d->mask[id] = 1;
            }
            // Only a node with an edge can lead to more ids.
            if (ft.kidStart[child] < ft.kidStart[child + 1]) {
                d->stackNode.push_back(child);
                d->stackState.push_back(ns);
            }
        }
    }

    // If eos is in range and the state is accepting, allow eos.
    if (ft.eos >= 0 && ft.eos < ft.vocab && GDfa_Accepting(*d, s)) d->mask[ft.eos] = 1;

    if (d->memoCap > 0) {
        d->memoMisses++;
        if (d->memo.size() < d->memoCap) {
            d->memo.push_back(GDfa::Memo{ s, maskLen, ++d->memoClock, d->mask });
            return d->memo.back().mask.data();
        } else {
            size_t lru = 0;
            for (size_t i = 1; i < d->memo.size(); ++i) {
                if (d->memo[i].stamp < d->memo[lru].stamp) lru = i;
            }
            d->memo[lru].state = s;
            d->memo[lru].len = maskLen;
            d->memo[lru].stamp = ++d->memoClock;
            d->memo[lru].mask = d->mask;
            return d->memo[lru].mask.data();
        }
    }

    return d->mask.data();
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <string>
#include <functional>
#include <cstdio>
#include <cstring>
#include "llm/aigrammar.h"
#include "llm/aischema.h"
#include "llm/aijson.h"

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

// --- LlmGDfaCore tests ---

TEST(LlmGDfaCore, StepMatchesNfa) {
    LlmGrammar g;
    std::string err;
    ASSERT_TRUE(Gram_CompileText("root ::= [a-c]{1,4} \"!\"", "root", &g, &err)) << err;

    GDfa d;
    GDfa_Init(g, &d);

    // From state 0, for every byte 0..255, GDfa_Step is kGDfaDead iff Gram_Step is false.
    for (int b = 0; b < 256; ++b) {
        const uint8_t byte = static_cast<uint8_t>(b);
        int32_t ds = GDfa_Step(&d, 0, byte);
        std::vector<int> nfaSet;
        bool nfaOk = Gram_Step(g, d.sets[0], byte, &nfaSet);
        if (!nfaOk) {
            EXPECT_EQ(ds, kGDfaDead) << "byte " << b;
        } else {
            EXPECT_GE(ds, 0) << "byte " << b;
            EXPECT_EQ(d.sets[ds], nfaSet) << "byte " << b;
            EXPECT_EQ(static_cast<bool>(GDfa_Accepting(d, ds)), Gram_Accepting(g, nfaSet)) << "byte " << b;
        }
    }

    // Repeat from the state reached by 'a'.
    int32_t s1 = GDfa_Step(&d, 0, 'a');
    ASSERT_GE(s1, 0);
    for (int b = 0; b < 256; ++b) {
        const uint8_t byte = static_cast<uint8_t>(b);
        int32_t ds = GDfa_Step(&d, s1, byte);
        std::vector<int> nfaSet;
        bool nfaOk = Gram_Step(g, d.sets[s1], byte, &nfaSet);
        if (!nfaOk) {
            EXPECT_EQ(ds, kGDfaDead) << "from 'a', byte " << b;
        } else {
            EXPECT_GE(ds, 0) << "from 'a', byte " << b;
            EXPECT_EQ(d.sets[ds], nfaSet) << "from 'a', byte " << b;
            EXPECT_EQ(static_cast<bool>(GDfa_Accepting(d, ds)), Gram_Accepting(g, nfaSet)) << "from 'a', byte " << b;
        }
    }

    // Repeat from the state reached by 'a','b'.
    int32_t s2 = GDfa_Step(&d, s1, 'b');
    ASSERT_GE(s2, 0);
    for (int b = 0; b < 256; ++b) {
        const uint8_t byte = static_cast<uint8_t>(b);
        int32_t ds = GDfa_Step(&d, s2, byte);
        std::vector<int> nfaSet;
        bool nfaOk = Gram_Step(g, d.sets[s2], byte, &nfaSet);
        if (!nfaOk) {
            EXPECT_EQ(ds, kGDfaDead) << "from 'ab', byte " << b;
        } else {
            EXPECT_GE(ds, 0) << "from 'ab', byte " << b;
            EXPECT_EQ(d.sets[ds], nfaSet) << "from 'ab', byte " << b;
            EXPECT_EQ(static_cast<bool>(GDfa_Accepting(d, ds)), Gram_Accepting(g, nfaSet)) << "from 'ab', byte " << b;
        }
    }
}

TEST(LlmGDfaCore, TradeGrammar) {
    AiSchema schema;
    std::string err;
    ASSERT_TRUE(AiSchema_Load("trade_reply", &schema, &err)) << err;

    AiJson ctx;
    ASSERT_TRUE(AiJson_Parse(
        R"({"items":[{"id":"egg","side":"sell","qty":32,"lo":99,"hi":134},{"id":"shears","side":"buy","qty":4,"lo":148,"hi":229}]})",
        &ctx, &err)) << err;

    LlmGrammar g;
    ASSERT_TRUE(AiGrammar_Compile(schema, ctx, &g, &err)) << err;

    GDfa d;
    GDfa_Init(g, &d);

    const std::string input = "offer warm\n";
    int32_t state = d.start;
    std::vector<int> nfaSet;
    Gram_Start(g, &nfaSet);
    EXPECT_EQ(d.sets[state], nfaSet);

    for (size_t i = 0; i < input.size(); ++i) {
        const uint8_t byte = static_cast<uint8_t>(input[i]);
        int32_t next = GDfa_Step(&d, state, byte);
        ASSERT_GE(next, 0) << "byte " << i << " = " << (int)byte;

        // Lock-step: the DFA state's set must equal the NFA set from Gram_Step.
        std::vector<int> expected;
        ASSERT_TRUE(Gram_Step(g, nfaSet, byte, &expected)) << "byte " << i;
        EXPECT_EQ(d.sets[next], expected) << "byte " << i;
        nfaSet = expected;
        state = next;
    }
}

TEST(LlmGDfaCore, Dedup) {
    LlmGrammar g;
    std::string err;
    ASSERT_TRUE(Gram_CompileText("root ::= [a-c]{1,4} \"!\"", "root", &g, &err)) << err;

    GDfa d;
    GDfa_Init(g, &d);

    // First pass: step "abc".
    int32_t s1 = GDfa_Step(&d, 0, 'a');
    int32_t s2 = GDfa_Step(&d, s1, 'b');
    int32_t s3 = GDfa_Step(&d, s2, 'c');
    ASSERT_GE(s1, 0);
    ASSERT_GE(s2, 0);
    ASSERT_GE(s3, 0);

    size_t setsSize = d.sets.size();
    size_t filledAfterFirst = d.transFilled;

    // Second pass: step the same bytes again.
    int32_t r1 = GDfa_Step(&d, 0, 'a');
    int32_t r2 = GDfa_Step(&d, r1, 'b');
    int32_t r3 = GDfa_Step(&d, r2, 'c');

    EXPECT_EQ(r1, s1);
    EXPECT_EQ(r2, s2);
    EXPECT_EQ(r3, s3);
    EXPECT_EQ(d.sets.size(), setsSize);
    EXPECT_EQ(d.transFilled, filledAfterFirst);
}

TEST(LlmGDfaCore, Overflow) {
    LlmGrammar g;
    std::string err;
    ASSERT_TRUE(Gram_CompileText("root ::= [a-c]{1,4} \"!\"", "root", &g, &err)) << err;

    GDfa d;
    d.maxStates = 2;
    GDfa_Init(g, &d);

    // Stepping 'a','b','c' must return kGDfaOverflow at some step.
    int32_t s1 = GDfa_Step(&d, 0, 'a');
    int32_t s2 = -1;
    int32_t s3 = -1;
    bool gotOverflow = false;

    if (s1 != kGDfaOverflow) {
        s2 = GDfa_Step(&d, s1, 'b');
        if (s2 != kGDfaOverflow) {
            s3 = GDfa_Step(&d, s2, 'c');
        }
    }

    // At least one step must have returned kGDfaOverflow.
    gotOverflow = (s1 == kGDfaOverflow) || (s2 == kGDfaOverflow) || (s3 == kGDfaOverflow);
    EXPECT_TRUE(gotOverflow);
    EXPECT_TRUE(d.overflow);
    EXPECT_LE(d.sets.size(), static_cast<size_t>(2));
}

// --- LlmGDfaAdvance tests ---

TEST(LlmGDfaAdvance, MatchesGMaskAdvance) {
    GdfaTok g;
    std::string err;
    ASSERT_TRUE(g.Init(&err)) << err;

    // Test with [a-c]{1,4} "!" grammar.
    {
        LlmGrammar gram;
        ASSERT_TRUE(Gram_CompileText("root ::= [a-c]{1,4} \"!\"", "root", &gram, &err)) << err;

        GDfa d;
        GDfa_Init(gram, &d);

        // Recursive helper: at depth, for every id compare GDfa_Advance with GMask_Advance.
        std::function<void(int32_t, const std::vector<int>&, int)> recurse = [&](int32_t s, const std::vector<int>& nset, int depth) {
            if (depth >= 3) return;

            std::vector<int32_t> okIds;
            for (int32_t id = 0; id < g.flat.vocab; ++id) {
                int32_t o = -1;
                int32_t result = GDfa_Advance(&d, g.t, s, id, &o);

                std::vector<int> expected;
                bool nfaOk = GMask_Advance(gram, g.t, nset, id, &expected);

                if (result == 1) {
                    EXPECT_TRUE(nfaOk) << "id " << id << " depth " << depth;
                    EXPECT_EQ(d.sets[o], expected) << "id " << id << " depth " << depth;
                    EXPECT_EQ(static_cast<bool>(GDfa_Accepting(d, o)), Gram_Accepting(gram, expected)) << "id " << id << " depth " << depth;
                    okIds.push_back(id);
                } else {
                    EXPECT_FALSE(nfaOk) << "id " << id << " depth " << depth;
                    EXPECT_EQ(result, 0) << "id " << id << " depth " << depth;
                    if (id != g.t.eos) EXPECT_EQ(o, -1) << "id " << id << " depth " << depth;  // eos leaves *out = s, like GMask_Advance
                }
            }

            // Recurse into the first 6 ok ids in ascending order.
            int count = 0;
            for (int32_t id : okIds) {
                if (count >= 6) break;
                int32_t o = -1;
                int32_t result = GDfa_Advance(&d, g.t, s, id, &o);
                ASSERT_EQ(result, 1);

                std::vector<int> expected;
                bool nfaOk = GMask_Advance(gram, g.t, nset, id, &expected);
                ASSERT_TRUE(nfaOk);

                recurse(o, expected, depth + 1);
                ++count;
            }
        };

        std::vector<int> startSet;
        Gram_Start(gram, &startSet);
        recurse(d.start, startSet, 0);
    }

    // Test with trade grammar.
    {
        AiSchema schema;
        ASSERT_TRUE(AiSchema_Load("trade_reply", &schema, &err)) << err;

        AiJson ctx;
        ASSERT_TRUE(AiJson_Parse(
            R"({"items":[{"id":"egg","side":"sell","qty":32,"lo":99,"hi":134},{"id":"shears","side":"buy","qty":4,"lo":148,"hi":229}]})",
            &ctx, &err)) << err;

        LlmGrammar gram;
        ASSERT_TRUE(AiGrammar_Compile(schema, ctx, &gram, &err)) << err;

        GDfa d;
        GDfa_Init(gram, &d);

        // Recursive helper: at depth, for every id compare GDfa_Advance with GMask_Advance.
        std::function<void(int32_t, const std::vector<int>&, int)> recurse = [&](int32_t s, const std::vector<int>& nset, int depth) {
            if (depth >= 3) return;

            std::vector<int32_t> okIds;
            for (int32_t id = 0; id < g.flat.vocab; ++id) {
                int32_t o = -1;
                int32_t result = GDfa_Advance(&d, g.t, s, id, &o);

                std::vector<int> expected;
                bool nfaOk = GMask_Advance(gram, g.t, nset, id, &expected);

                if (result == 1) {
                    EXPECT_TRUE(nfaOk) << "id " << id << " depth " << depth;
                    EXPECT_EQ(d.sets[o], expected) << "id " << id << " depth " << depth;
                    EXPECT_EQ(static_cast<bool>(GDfa_Accepting(d, o)), Gram_Accepting(gram, expected)) << "id " << id << " depth " << depth;
                    okIds.push_back(id);
                } else {
                    EXPECT_FALSE(nfaOk) << "id " << id << " depth " << depth;
                    EXPECT_EQ(result, 0) << "id " << id << " depth " << depth;
                    if (id != g.t.eos) EXPECT_EQ(o, -1) << "id " << id << " depth " << depth;  // eos leaves *out = s, like GMask_Advance
                }
            }

            // Recurse into the first 6 ok ids in ascending order.
            int count = 0;
            for (int32_t id : okIds) {
                if (count >= 6) break;
                int32_t o = -1;
                int32_t result = GDfa_Advance(&d, g.t, s, id, &o);
                ASSERT_EQ(result, 1);

                std::vector<int> expected;
                bool nfaOk = GMask_Advance(gram, g.t, nset, id, &expected);
                ASSERT_TRUE(nfaOk);

                recurse(o, expected, depth + 1);
                ++count;
            }
        };

        std::vector<int> startSet;
        Gram_Start(gram, &startSet);
        recurse(d.start, startSet, 0);
    }
}

TEST(LlmGDfaAdvance, OverflowReturnsMinusOne) {
    GdfaTok tok;
    std::string err;
    ASSERT_TRUE(tok.Init(&err)) << err;

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText("root ::= [a-c]{1,4} \"!\"", "root", &g, &err)) << err;

    GDfa d;
    d.maxStates = 2;
    GDfa_Init(g, &d);

    // Advancing byteId 'a' then 'b' then 'c' (each from the previous result) returns -1 at some step.
    int32_t s1 = d.start;
    int32_t out1 = -1;
    int32_t r1 = GDfa_Advance(&d, tok.t, s1, tok.t.byteId['a'], &out1);

    int32_t out2 = -1;
    int32_t r2 = 0;
    if (r1 == 1) {
        r2 = GDfa_Advance(&d, tok.t, out1, tok.t.byteId['b'], &out2);
    }

    int32_t out3 = -1;
    int32_t r3 = 0;
    if (r2 == 1) {
        r3 = GDfa_Advance(&d, tok.t, out2, tok.t.byteId['c'], &out3);
    }

    // At least one step must have returned -1.
    bool gotOverflow = (r1 == -1) || (r2 == -1) || (r3 == -1);
    EXPECT_TRUE(gotOverflow);
    EXPECT_TRUE(d.overflow);
}

// --- LlmGDfaMask tests ---

// Every "ctx" of the trader eval set, one per JSONL line (cwd = repo root, like AiSchema's eval test).
static std::vector<AiJson> ReadEvalCtxs() {
    std::vector<AiJson> ctxs;
    FILE* f = fopen("resources/ai/evals/trader-v1.jsonl", "rb");
    if (f == nullptr) return ctxs;
    std::string text;
    char buf[4096];
    size_t got;
    while ((got = fread(buf, 1, sizeof(buf), f)) > 0) text.append(buf, got);
    fclose(f);

    size_t pos = 0;
    while (pos < text.size()) {
        size_t nl = text.find('\n', pos);
        std::string line = nl == std::string::npos ? text.substr(pos) : text.substr(pos, nl - pos);
        pos = nl == std::string::npos ? text.size() : nl + 1;
        if (line.empty()) continue;
        AiJson j;
        std::string err;
        if (!AiJson_Parse(line, &j, &err)) continue;
        const AiJson* ctx = j.Get("ctx");
        if (ctx == nullptr) continue;
        ctxs.push_back(*ctx);
    }
    return ctxs;
}

static void RunTraderOracle(size_t memoCap, int cases) {
    GdfaTok g;
    std::string err;
    ASSERT_TRUE(g.Init(&err)) << err;

    AiSchema schema;
    ASSERT_TRUE(AiSchema_Load("trade_reply", &schema, &err)) << err;

    const std::vector<AiJson> ctxs = ReadEvalCtxs();
    ASSERT_EQ(ctxs.size(), 200u);

    size_t total = 0;
    for (size_t c = 0; c < static_cast<size_t>(cases); ++c) {
        LlmGrammar gram;
        ASSERT_TRUE(AiGrammar_Compile(schema, ctxs[c], &gram, &err)) << err;

        // One DFA per case; the walk runs twice on it (cold: it builds trans, warm: it reuses it).
        GDfa d;
        GDfa_Init(gram, &d);
        d.memoCap = memoCap;
        for (int pass = 0; pass < 2; ++pass) {
            int32_t state = d.start;
            std::vector<int> set;
            Gram_Start(gram, &set);

            for (int k = 0; k < 400; ++k) {
                std::vector<uint8_t> allowed;
                GMask_Compute(gram, g.trie, set, &allowed);
                const uint8_t* got = GDfa_Mask(&d, g.flat, state, static_cast<size_t>(g.flat.vocab));
                ASSERT_TRUE(got != nullptr) << "case " << c << " step " << k;
                ASSERT_EQ(memcmp(got, allowed.data(), static_cast<size_t>(g.flat.vocab)), 0)
                    << "case " << c << " step " << k;

                // The candidates the sampler may pick from: every allowed id except eos, ascending.
                std::vector<int32_t> candidates;
                for (int32_t id = 0; id < g.flat.vocab; ++id) {
                    if (id == g.flat.eos) continue;
                    if (allowed[id] != 0) candidates.push_back(id);
                }
                if (candidates.empty()) break;
                if (g.flat.eos >= 0 && g.flat.eos < g.flat.vocab && allowed[g.flat.eos] != 0 && k >= 20) break;

                const int32_t id = candidates[static_cast<size_t>((k * 7919 + static_cast<int>(c))) % candidates.size()];

                std::vector<int> nextSet;
                ASSERT_TRUE(GMask_Advance(gram, g.t, set, id, &nextSet)) << "case " << c << " step " << k << " id " << id;
                int32_t out = -1;
                ASSERT_EQ(GDfa_Advance(&d, g.t, state, id, &out), 1) << "case " << c << " step " << k << " id " << id;
                EXPECT_EQ(d.sets[out], nextSet) << "case " << c << " step " << k;
                EXPECT_EQ(static_cast<bool>(GDfa_Accepting(d, out)), Gram_Accepting(gram, nextSet))
                    << "case " << c << " step " << k;

                set = nextSet;
                state = out;
                ++total;
            }
        }
    }
    if (cases == 200) EXPECT_GT(total, 2000u);
}

TEST(LlmGDfaMask, TraderEvalMatchesOracle) {
    RunTraderOracle(64, 200);
}

TEST(LlmGDfaMask, MaskLenPadded) {
    GdfaTok g;
    std::string err;
    ASSERT_TRUE(g.Init(&err)) << err;

    const size_t vocab = static_cast<size_t>(g.flat.vocab);
    LlmGrammar gram;
    ASSERT_TRUE(Gram_CompileText("root ::= [a-c]{1,4} \"!\"", "root", &gram, &err)) << err;

    GDfa d;
    GDfa_Init(gram, &d);

    // A padded mask: the same prefix as the plain one, zeros past the vocabulary.
    std::vector<uint8_t> plain;
    GMask_Compute(gram, g.trie, d.sets[d.start], &plain);
    const uint8_t* padded = GDfa_Mask(&d, g.flat, d.start, vocab + 7);
    ASSERT_TRUE(padded != nullptr);
    EXPECT_EQ(memcmp(padded, plain.data(), vocab), 0);
    for (size_t i = vocab; i < vocab + 7; ++i) EXPECT_EQ(padded[i], 0) << "index " << i;

    // Too short to hold the vocabulary: refused.
    EXPECT_TRUE(GDfa_Mask(&d, g.flat, d.start, vocab - 1) == nullptr);
}

TEST(LlmGDfaMask, StateCapReturnsNull) {
    GdfaTok g;
    std::string err;
    ASSERT_TRUE(g.Init(&err)) << err;

    AiSchema schema;
    ASSERT_TRUE(AiSchema_Load("trade_reply", &schema, &err)) << err;

    const std::vector<AiJson> ctxs = ReadEvalCtxs();
    ASSERT_EQ(ctxs.size(), 200u);

    LlmGrammar gram;
    ASSERT_TRUE(AiGrammar_Compile(schema, ctxs[0], &gram, &err)) << err;

    GDfa d;
    d.maxStates = 3;
    GDfa_Init(gram, &d);

    // A walk on a capped DFA must hit an overflow step and refuse the mask.
    bool sawNull = false;
    int32_t state = d.start;
    for (int k = 0; k < 400 && !sawNull; ++k) {
        if (GDfa_Mask(&d, g.flat, state, static_cast<size_t>(g.flat.vocab)) == nullptr) { sawNull = true; break; }
        std::vector<uint8_t> allowed;
        GMask_Compute(gram, g.trie, d.sets[state], &allowed);
        std::vector<int32_t> candidates;
        for (int32_t id = 0; id < g.flat.vocab; ++id) {
            if (id == g.flat.eos) continue;
            if (allowed[id] != 0) candidates.push_back(id);
        }
        if (candidates.empty()) break;
        int32_t out = -1;
        if (GDfa_Advance(&d, g.t, state, candidates[static_cast<size_t>(k * 7919) % candidates.size()], &out) != 1) break;
        state = out;
    }
    EXPECT_TRUE(sawNull);
    EXPECT_TRUE(d.overflow);
}

// --- LlmGDfaMemo tests ---

TEST(LlmGDfaMemo, OracleMemoCap2) {
    RunTraderOracle(2, 60);
}

TEST(LlmGDfaMemo, OracleMemoOff) {
    RunTraderOracle(0, 20);
}

TEST(LlmGDfaMemo, HitsAndLru) {
    GdfaTok tok;
    std::string err;
    ASSERT_TRUE(tok.Init(&err)) << err;

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText("root ::= [a-c]{1,4} \"!\"", "root", &g, &err)) << err;

    GDfa d;
    GDfa_Init(g, &d);
    d.memoCap = 2;

    const int32_t s0 = d.start;
    int32_t out = -1;
    ASSERT_EQ(GDfa_Advance(&d, tok.t, s0, tok.t.byteId['a'], &out), 1);
    const int32_t s1 = out;
    ASSERT_EQ(GDfa_Advance(&d, tok.t, s1, tok.t.byteId['a'], &out), 1);
    const int32_t s2 = out;

    const size_t len = static_cast<size_t>(tok.flat.vocab);
    // A returned pointer is valid only until the next GDfa_Mask call, so each mask is checked right away.
    auto check = [&](int32_t s) {
        const uint8_t* m = GDfa_Mask(&d, tok.flat, s, len);
        ASSERT_TRUE(m != nullptr);
        std::vector<uint8_t> expected;
        GMask_Compute(g, tok.trie, d.sets[s], &expected);
        EXPECT_EQ(memcmp(m, expected.data(), len), 0) << "state " << s;
    };
    check(s0);  // miss
    check(s0);  // hit
    check(s1);  // miss
    check(s2);  // miss, evicts s0 (least recently used)
    check(s0);  // miss again, evicts s1
    check(s2);  // hit

    EXPECT_EQ(d.memoHits, 2u);
    EXPECT_EQ(d.memoMisses, 4u);
    EXPECT_EQ(d.memo.size(), 2u);
}

#endif  // RAYLIBGAME_UNIT_TESTS
