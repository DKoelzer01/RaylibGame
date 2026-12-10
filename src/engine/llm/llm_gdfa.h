#pragma once
// Flat (CSR) copy of GTrie for fast grammar masks (#3369). CPU only, any thread, read-only inputs.
#include <cstdint>
#include <unordered_map>
#include <vector>
#include "llm/llm_gmask.h"
#include "llm/llm_grammar.h"

struct GFlatTrie {
    std::vector<uint32_t> kidStart;  // size nodes+1: the edges of node n are [kidStart[n], kidStart[n+1])
    std::vector<uint8_t> kidByte;    // per edge: its byte
    std::vector<uint32_t> kidNode;   // per edge: the child node
    std::vector<uint32_t> idStart;   // size nodes+1: token ids ending at node n are ids[idStart[n] .. idStart[n+1])
    std::vector<int32_t> ids;
    int32_t vocab = 0, eos = -1;
};
// CSR copy of `t`, nodes renumbered in DFS preorder (root 0, kids in ascending byte order, a subtree fully before the
// next sibling), so every child index > its parent. vocab, eos copied; *out cleared first.
void GMask_Flatten(const GTrie& t, GFlatTrie* out);

// Lazy byte DFA over the NFA (#3369). Not thread-safe: one GDfa per request.
constexpr int32_t kGDfaUnknown = -2, kGDfaDead = -1, kGDfaOverflow = -3;
struct GDfa {
    const LlmGrammar* g = nullptr;
    std::vector<std::vector<int>> sets;  // state id -> sorted NFA set (as Gram_Start/Gram_Step make them)
    std::unordered_map<uint64_t, std::vector<int32_t>> intern;  // set hash -> state ids with that hash
    std::vector<int32_t> trans;          // state*256+byte: kGDfaUnknown, kGDfaDead or the next state
    std::vector<uint8_t> accepting;      // per state: Gram_Accepting
    std::vector<uint8_t> mask;           // scratch for GDfa_Mask
    std::vector<int32_t> stackNode, stackState;  // scratch for GDfa_Mask: the walk's (node, state) stack
    struct Memo {
        int32_t state = -1;
        size_t len = 0;
        uint64_t stamp = 0;
        std::vector<uint8_t> mask;
    };
    size_t memoCap = 64;  // 0 = off
    std::vector<Memo> memo;
    uint64_t memoClock = 0;
    size_t memoHits = 0, memoMisses = 0;
    int32_t start = -1;
    size_t maxStates = 20000;
    bool overflow = false;               // a new state was refused because sets.size() >= maxStates
    size_t transFilled = 0;              // trans entries computed so far
};
// reset sets/intern/trans/accepting/overflow/transFilled/memo/memoClock/memoHits/memoMisses (keep maxStates and memoCap);
// d->g=&g; intern Gram_Start's set as state 0 even if maxStates is 1; start=0
void GDfa_Init(const LlmGrammar& g, GDfa* d);
// existing state id, or a new one; kGDfaOverflow (and d->overflow=true) when new and sets.size() >= maxStates.
// New state: push set, 256 x kGDfaUnknown into trans, accepting flag = Gram_Accepting
int32_t GDfa_Intern(GDfa* d, const std::vector<int>& set);
// trans[s*256+b] if known; else Gram_Step(*d->g, d->sets[s], b, &next) (finish it before touching sets: no reference
// may outlive an intern): false -> store kGDfaDead; true -> GDfa_Intern: overflow -> return kGDfaOverflow and leave
// the entry unknown, else store the state. transFilled++ when an entry is stored. Returns state, kGDfaDead or kGDfaOverflow
int32_t GDfa_Step(GDfa* d, int32_t s, uint8_t b);
bool GDfa_Accepting(const GDfa& d, int32_t s);
// Advance by one token's bytes. Same rules as GMask_Advance (llm_gmask.cpp:93): id == t.eos && t.eos >= 0 -> *out = s,
// ok only if the state accepts; id out of range, type not 1 or 6, or empty raw -> 0; else GDfa_Step every byte of t.raw[id];
// a dead step -> 0; an overflow step -> -1.
int32_t GDfa_Advance(GDfa* d, const LlmTokenizer& t, int32_t s, int32_t id, int32_t* out);
// Allowed-token mask for DFA state s; size maskLen (>= ft.vocab, else nullptr). Bit-identical to GMask_Compute on
// sets[s] for ids < ft.vocab (eos set only if 0 <= eos < vocab and the state accepts); ids >= vocab are 0. nullptr if a
// step overflows (d->overflow set). With memoCap > 0, per-(state, maskLen) masks are memoised with LRU eviction; a
// returned pointer is valid until the next GDfa_Mask call on d.
const uint8_t* GDfa_Mask(GDfa* d, const GFlatTrie& ft, int32_t s, size_t maskLen);
