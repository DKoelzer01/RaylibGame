#include "microcell.h"

#include <algorithm>

namespace {
int Popcount16(uint16_t v) { // a small static popcount (no __builtin, no std::popcount)
    int n = 0;
    while (v) { v &= (uint16_t)(v - 1); ++n; }
    return n;
}
uint16_t RowMask(int x0, int x1) { // bits x0..x1-1 of a row; x1-x0 == 16 -> 0xFFFF
    if (x1 - x0 == 16) return 0xFFFF;
    return (uint16_t)(((1u << (x1 - x0)) - 1u) << x0);
}
bool LayerEmpty(const MicroLayer& l) { // a layer exists only while it has bits
    for (int y = 0; y < kMicroBits; ++y)
        for (int z = 0; z < kMicroBits; ++z)
            if (l.rows[y][z]) return false;
    return true;
}
} // namespace

bool MicroCell::get(int x, int y, int z) const {
    if (x < 0 || x >= kMicroBits || y < 0 || y >= kMicroBits || z < 0 || z >= kMicroBits) return false;
    for (const MicroLayer& l : layers)
        if ((l.rows[y][z] >> x) & 1u) return true;
    return false;
}

int MicroCell::materialAt(int x, int y, int z) const {
    if (x < 0 || x >= kMicroBits || y < 0 || y >= kMicroBits || z < 0 || z >= kMicroBits) return -1;
    for (const MicroLayer& l : layers)
        if ((l.rows[y][z] >> x) & 1u) return l.material;
    return -1;
}

int MicroCell::bitCount() const {
    int n = 0;
    for (const MicroLayer& l : layers)
        for (int y = 0; y < kMicroBits; ++y)
            for (int z = 0; z < kMicroBits; ++z)
                n += Popcount16(l.rows[y][z]);
    return n;
}

int MicroCell::bitCount(uint8_t material) const {
    int n = 0;
    for (const MicroLayer& l : layers) {
        if (l.material != material) continue;
        for (int y = 0; y < kMicroBits; ++y)
            for (int z = 0; z < kMicroBits; ++z)
                n += Popcount16(l.rows[y][z]);
    }
    return n;
}

bool MicroCell::empty() const { return layers.empty(); }

MicroChange MicroCell::setBox(int x0, int y0, int z0, int x1, int y1, int z1, uint8_t material, const uint16_t (*blocked)[16]) {
    MicroChange ch;
    x0 = std::clamp(x0, 0, kMicroBits); x1 = std::clamp(x1, 0, kMicroBits);
    y0 = std::clamp(y0, 0, kMicroBits); y1 = std::clamp(y1, 0, kMicroBits);
    z0 = std::clamp(z0, 0, kMicroBits); z1 = std::clamp(z1, 0, kMicroBits);
    if (x0 >= x1 || y0 >= y1 || z0 >= z1) return ch; // an empty box is a no-op
    const uint16_t mask = RowMask(x0, x1);
    MicroLayer* own = nullptr;
    for (MicroLayer& l : layers) if (l.material == material) { own = &l; break; }
    // Pass 1 (no changes): does any row want bits the material does not already hold?
    bool adds = false;
    for (int y = y0; y < y1 && !adds; ++y)
        for (int z = z0; z < z1 && !adds; ++z) {
            const uint16_t skip = blocked ? (uint16_t)(blocked[y][z] & mask) : 0;
            const uint16_t fill = (uint16_t)(mask & ~skip);
            if (fill & ~(own ? own->rows[y][z] : (uint16_t)0)) adds = true;
        }
    if (adds && !own && (int)layers.size() == kMicroLayersMax) { ch.ok = false; return ch; }
    if (adds && !own) { // a new layer for `material`
        layers.push_back(MicroLayer{});
        layers.back().material = material;
        for (MicroLayer& l : layers) if (l.material == material) { own = &l; break; } // re-find it after the push
    }
    // Pass 2: take the fill's bits from every other layer, give them to `own`.
    int rem[256] = {};
    for (int y = y0; y < y1; ++y)
        for (int z = z0; z < z1; ++z) {
            const uint16_t skip = blocked ? (uint16_t)(blocked[y][z] & mask) : 0;
            const uint16_t fill = (uint16_t)(mask & ~skip);
            if (!own) { ch.skipped += Popcount16(skip); continue; } // nothing added: only count the skips
            ch.skipped += Popcount16(skip);
            for (MicroLayer& l : layers) {
                if (&l == own) continue;
                const uint16_t take = (uint16_t)(l.rows[y][z] & fill);
                l.rows[y][z] = (uint16_t)(l.rows[y][z] & ~take);
                rem[l.material] += Popcount16(take);
            }
            const uint16_t newBits = (uint16_t)(fill & ~own->rows[y][z]);
            own->rows[y][z] = (uint16_t)(own->rows[y][z] | fill);
            ch.added += Popcount16(newBits);
        }
    for (int m = 0; m < 256; ++m) if (rem[m] > 0) ch.removed.emplace_back((uint8_t)m, rem[m]);
    layers.erase(std::remove_if(layers.begin(), layers.end(), LayerEmpty), layers.end());
    boxesValid = false;
    return ch;
}

MicroChange MicroCell::clearBox(int x0, int y0, int z0, int x1, int y1, int z1, int onlyMaterial) {
    MicroChange ch;
    x0 = std::clamp(x0, 0, kMicroBits); x1 = std::clamp(x1, 0, kMicroBits);
    y0 = std::clamp(y0, 0, kMicroBits); y1 = std::clamp(y1, 0, kMicroBits);
    z0 = std::clamp(z0, 0, kMicroBits); z1 = std::clamp(z1, 0, kMicroBits);
    if (x0 >= x1 || y0 >= y1 || z0 >= z1) return ch; // an empty box is a no-op
    const uint16_t mask = RowMask(x0, x1);
    int rem[256] = {};
    for (MicroLayer& l : layers) {
        if (onlyMaterial >= 0 && l.material != onlyMaterial) continue;
        for (int y = y0; y < y1; ++y)
            for (int z = z0; z < z1; ++z) {
                const uint16_t take = (uint16_t)(l.rows[y][z] & mask);
                l.rows[y][z] = (uint16_t)(l.rows[y][z] & ~take);
                rem[l.material] += Popcount16(take);
            }
    }
    for (int m = 0; m < 256; ++m) if (rem[m] > 0) ch.removed.emplace_back((uint8_t)m, rem[m]);
    layers.erase(std::remove_if(layers.begin(), layers.end(), LayerEmpty), layers.end());
    boxesValid = false;
    return ch;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(MicroCell, SetGetClear) {
    MicroCell c;
    const MicroChange ch = c.setBox(2, 3, 5, 4, 6, 9, 1);
    EXPECT_TRUE(ch.ok);
    EXPECT_EQ(ch.added, 24); // 2 x 3 x 4 voxels
    EXPECT_EQ(c.bitCount(), 24);
    EXPECT_TRUE(c.get(2, 3, 5));
    EXPECT_FALSE(c.get(4, 0, 0)); // x == 4 is outside [2,4)
    EXPECT_FALSE(c.get(16, 0, 0));
    EXPECT_EQ(c.materialAt(3, 4, 6), 1);
    EXPECT_EQ(c.materialAt(4, 0, 0), -1);
    const MicroChange cl = c.clearBox(2, 3, 5, 4, 6, 9);
    EXPECT_TRUE(cl.ok);
    EXPECT_EQ(cl.removed.size(), 1u);
    EXPECT_EQ(cl.removed[0].first, 1);
    EXPECT_EQ(cl.removed[0].second, 24);
    EXPECT_TRUE(c.empty());
}

TEST(MicroCell, OverwriteMovesBitsBetweenMaterials) {
    MicroCell c;
    c.setBox(4, 4, 4, 6, 6, 6, 1);
    const MicroChange ch = c.setBox(4, 4, 4, 6, 6, 6, 2);
    EXPECT_TRUE(ch.ok);
    EXPECT_EQ(ch.added, 8);
    EXPECT_EQ(ch.removed.size(), 1u);
    EXPECT_EQ(ch.removed[0].first, 1);
    EXPECT_EQ(ch.removed[0].second, 8);
    EXPECT_EQ(c.bitCount(1), 0);
    EXPECT_EQ(c.layers.size(), 1u); // the emptied material-1 layer is gone
    EXPECT_EQ(c.bitCount(2), 8);

    MicroCell d;
    d.setBox(0, 0, 0, 16, 1, 1, 1); // a 16-bit row of material 1
    const MicroChange ch2 = d.setBox(8, 0, 0, 12, 1, 1, 2);
    EXPECT_TRUE(ch2.ok);
    EXPECT_EQ(ch2.added, 4);
    EXPECT_EQ(ch2.removed.size(), 1u);
    EXPECT_EQ(ch2.removed[0].first, 1);
    EXPECT_EQ(ch2.removed[0].second, 4);
    EXPECT_EQ(d.bitCount(1), 12);
    EXPECT_EQ(d.bitCount(2), 4);
}

TEST(MicroCell, LayerCapRefuses) {
    MicroCell c;
    for (int m = 0; m < 8; ++m) { // 8 materials, 1 bit each at x = m
        const MicroChange ch = c.setBox(m, 0, 0, m + 1, 1, 1, (uint8_t)m);
        ASSERT_TRUE(ch.ok);
    }
    EXPECT_EQ(c.layers.size(), 8u);
    const MicroChange ch = c.setBox(8, 0, 0, 9, 1, 1, 8); // a 9th material: refused, nothing changed
    EXPECT_FALSE(ch.ok);
    EXPECT_EQ(c.bitCount(), 8);
    EXPECT_EQ(c.layers.size(), 8u);
    const MicroChange ch2 = c.setBox(0, 1, 0, 1, 2, 1, 0); // a 2nd bit of material 0 (row y=1, clear of the others) is fine
    EXPECT_TRUE(ch2.ok);
    EXPECT_EQ(ch2.added, 1);
    EXPECT_EQ(c.bitCount(), 9);
    EXPECT_EQ(c.bitCount(0), 2);
}

TEST(MicroCell, BlockedBitsSkipped) {
    MicroCell c;
    uint16_t blocked[16][16] = {};
    for (int x = 0; x < 8; ++x) blocked[0][0] |= (uint16_t)(1u << x); // x 0..7 set on row y=0, z=0
    const MicroChange ch = c.setBox(0, 0, 0, 16, 1, 1, 1, blocked);
    EXPECT_TRUE(ch.ok);
    EXPECT_EQ(ch.skipped, 8);
    EXPECT_EQ(ch.added, 8);
    EXPECT_EQ(c.bitCount(), 8);
}
#endif
