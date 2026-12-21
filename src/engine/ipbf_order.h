#pragma once
// Morton (Z-order) cell keys and the particle reorder of IPBF (#4210, S0 #4176, pass g plan item A1).
#include "ipbf.h"

#include <cstdint>
#include <vector>

namespace Ipbf {

// Morton key of cell (ix, iy, iz): 21 bits per axis interleaved, x in the least-significant bit
// positions. Only bits 0..20 of each axis take part (higher bits dropped; negatives via uint32_t).
uint64_t MortonKey(int ix, int iy, int iz);

// The permutation that sorts particles by (MortonKey of their kRadius cell, original index): perm[new] = old. A total
// order on integer keys, so the result is the same on any machine and thread count. Cells are counted from the
// minimum cell of pos (keys stay small and non-negative). scratch is reused across calls.
void MortonOrder(const std::vector<Vec3>& pos, std::vector<int>& perm, std::vector<uint64_t>& scratch);

// a[new] = old a[perm[new]] for one state array (tmp: scratch of the same type)
template <class T> void ApplyPerm(std::vector<T>& a, const std::vector<int>& perm, std::vector<T>& tmp) {
    if (a.size() != perm.size()) return;
    tmp.resize(a.size());
    for (size_t k = 0; k < perm.size(); ++k) tmp[k] = a[(size_t)perm[k]];
    a.swap(tmp);
}

} // namespace Ipbf
