#include "ipbf_order.h"

#include <algorithm>
#include <cmath>

namespace Ipbf {

uint64_t MortonKey(int ix, int iy, int iz) {
    const uint32_t ux = (uint32_t)ix, uy = (uint32_t)iy, uz = (uint32_t)iz;
    uint64_t key = 0;
    for (int k = 0; k < 21; ++k) {
        key |= (uint64_t)((ux >> k) & 1) << (3 * k);
        key |= (uint64_t)((uy >> k) & 1) << (3 * k + 1);
        key |= (uint64_t)((uz >> k) & 1) << (3 * k + 2);
    }
    return key;
}

void MortonOrder(const std::vector<Vec3>& pos, std::vector<int>& perm, std::vector<uint64_t>& keys) {
    const int n = (int)pos.size();
    perm.resize(n);
    if (n == 0) return;
    int ox = (int)std::floor(pos[0].x / kRadius), oy = (int)std::floor(pos[0].y / kRadius),
        oz = (int)std::floor(pos[0].z / kRadius);
    for (const Vec3& p : pos) {
        ox = std::min(ox, (int)std::floor(p.x / kRadius));
        oy = std::min(oy, (int)std::floor(p.y / kRadius));
        oz = std::min(oz, (int)std::floor(p.z / kRadius));
    }
    keys.resize(n);
    for (int i = 0; i < n; ++i) {
        keys[i] = MortonKey((int)std::floor(pos[i].x / kRadius) - ox, (int)std::floor(pos[i].y / kRadius) - oy,
                            (int)std::floor(pos[i].z / kRadius) - oz);
        perm[i] = i;
    }
    std::sort(perm.begin(), perm.end(), [&](int a, int b) { return keys[a] != keys[b] ? keys[a] < keys[b] : a < b; });
}

} // namespace Ipbf

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

namespace {
using namespace Ipbf;

TEST(IpbfOrder, MortonKeyInterleave) {
    EXPECT_EQ(MortonKey(1, 0, 0), 1ull);
    EXPECT_EQ(MortonKey(0, 1, 0), 2ull);
    EXPECT_EQ(MortonKey(0, 0, 1), 4ull);
    EXPECT_EQ(MortonKey(2, 0, 0), 8ull);
    EXPECT_EQ(MortonKey(0, 2, 0), 16ull);
    EXPECT_EQ(MortonKey(0, 0, 2), 32ull);
    EXPECT_EQ(MortonKey(3, 5, 2), 171ull);
    uint64_t all21 = 0;
    for (int k = 0; k < 21; ++k) all21 |= 1ull << (3 * k);
    EXPECT_EQ(MortonKey(2097151, 0, 0), all21);
    EXPECT_EQ(MortonKey((1 << 21) | 1, 0, 0), 1ull);
    EXPECT_EQ(MortonKey(-1, 0, 0), MortonKey(2097151, 0, 0));
}

TEST(IpbfOrder, MortonOrderStableAndComplete) {
    // two particles per cell, given in reverse cell order: sorted by cell, the original index order kept within a cell
    std::vector<Vec3> pos;
    for (int c = 3; c >= 0; --c)
        for (int q = 0; q < 2; ++q) pos.push_back({ 0.25f + 0.5f * (c & 1), 0.25f + 0.5f * (c >> 1), 0.1f + 0.2f * q });
    std::vector<int> perm;
    std::vector<uint64_t> keys;
    MortonOrder(pos, perm, keys);
    const std::vector<int> want = { 6, 7, 4, 5, 2, 3, 0, 1 };
    EXPECT_EQ(perm, want);
    std::vector<Vec3> tmp;
    ApplyPerm(pos, perm, tmp);
    EXPECT_FLOAT_EQ(pos[0].x, 0.25f);
    EXPECT_FLOAT_EQ(pos[0].y, 0.25f);
}

} // namespace
#endif
