#pragma once
// Flat (CSR) copy of GTrie for fast grammar masks (#3369). CPU only, any thread, read-only inputs.
#include <cstdint>
#include <vector>
#include "llm/llm_gmask.h"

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
