// (#3405) Micro: the bits (1/16 cell) a part's cell shape fills. See plots.h.
#include "plots.h"

#include <deque>
#include <mutex>

namespace {
struct MaskCacheEntry { CellShape key; MicroMask mask; };
// The cache is read from any thread and written by the first caller of each shape, so it takes a lock.
std::mutex& CacheMutex() { static std::mutex m; return m; }

// Exact float equality of the shape's values that decide the mask: full, planes, and n and d for i < planes.
bool SameShape(const CellShape& a, const CellShape& b) {
    if (a.full != b.full || a.planes != b.planes) return false;
    for (int i = 0; i < a.planes; ++i) {
        if (a.n[i].x != b.n[i].x || a.n[i].y != b.n[i].y || a.n[i].z != b.n[i].z || a.d[i] != b.d[i]) return false;
    }
    return true;
}
}

const MicroMask& MicroShapeMask(const CellShape& s) {
    // The masks are pure data of the shape's values and never change, so the cache is never invalidated.
    static std::deque<MaskCacheEntry> cache;
    {
        std::lock_guard<std::mutex> lock(CacheMutex());
        for (const MaskCacheEntry& e : cache) if (SameShape(e.key, s)) return e.mask;
    }
    // Compute the mask: bit (x,y,z) is set when the centre of its 1/16 cell is solid.
    MicroMask mask{};
    for (int y = 0; y < 16; ++y)
        for (int z = 0; z < 16; ++z) {
            uint16_t row = 0;
            for (int x = 0; x < 16; ++x) {
                const Vector3 p = { (x + 0.5f) / 16.0f, (y + 0.5f) / 16.0f, (z + 0.5f) / 16.0f };
                bool solid = true; // full: the whole cube; else the cube cut by the planes
                for (int i = 0; i < s.planes && solid && !s.full; ++i)
                    solid = s.n[i].x * p.x + s.n[i].y * p.y + s.n[i].z * p.z <= s.d[i];
                if (solid) row |= (uint16_t)(1u << x);
            }
            mask.rows[y][z] = row;
        }
    std::lock_guard<std::mutex> lock(CacheMutex());
    for (const MaskCacheEntry& e : cache) if (SameShape(e.key, s)) return e.mask; // another thread got here first
    if (cache.size() >= 256) return mask; // the cache is full: hand back a scratch mask instead of growing it
    cache.push_back({ s, mask });
    return cache.back().mask;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
// The shape of the part's first cell (Footprint keeps the part's own shape for it).
CellShape ShapeOf(PartType t, uint8_t orient) {
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(Part{ t, { 0, 0, 0 }, orient, 0 }, fp);
    EXPECT_EQ(fp.size(), 1u) << "part " << (int)t << " orientation " << (int)orient;
    CellShape s = fp.empty() ? CellShape{} : fp[0].second; // a copy: the mask's reference must outlive the footprint
    return s;
}
int BitCount16(uint16_t r) {
    int n = 0;
    while (r) { r = (uint16_t)(r & (uint16_t)(r - 1)); ++n; } // one step per set bit
    return n;
}
int BitCount(const MicroMask& m) {
    int n = 0;
    for (int y = 0; y < 16; ++y) for (int z = 0; z < 16; ++z) n += BitCount16(m.rows[y][z]);
    return n;
}
}

// (#3405) A Cube's shape is the whole cell: every one of the 256 rows is full.
TEST(MicroShape, FullCubeAllSet) {
    const CellShape shape = ShapeOf(PartType::Cube, 0);
    const MicroMask& m = MicroShapeMask(shape);
    for (int y = 0; y < 16; ++y)
        for (int z = 0; z < 16; ++z)
            EXPECT_EQ(m.rows[y][z], (uint16_t)0xFFFF) << "row (" << y << ", " << z << ")";
}

// (#3405) A Slab (orientation 0) is the lower half of the cell: half of the 4096 bits, all in the lower 8 rows.
TEST(MicroShape, SlabIsLowerHalf) {
    const CellShape shape = ShapeOf(PartType::Slab, 0);
    const MicroMask& m = MicroShapeMask(shape);
    int lower = 0, upper = 0;
    for (int y = 0; y < 16; ++y)
        for (int z = 0; z < 16; ++z) {
            const int bits = BitCount16(m.rows[y][z]);
            if (y < 8) lower += bits;
            else upper += bits;
        }
    const int bits = lower + upper;
    bool lowerFull = true, upperFull = true;
    for (int y = 0; y < 16; ++y)
        for (int z = 0; z < 16; ++z) {
            if (y < 8 && m.rows[y][z] != (uint16_t)0xFFFF) lowerFull = false;
            if (y >= 8 && m.rows[y][z] != (uint16_t)0xFFFF) upperFull = false;
        }
    EXPECT_EQ(bits, 2048) << "the slab fills 2048 of the cell's 4096 bits";
    EXPECT_TRUE(lowerFull || upperFull)
        << "the slab's 2048 bits are either all in the rows y < 8 or all in the rows y >= 8: "
        << lower << " bits in y < 8, " << upper << " in y >= 8";
}

// (#3405) A Pane (orientation 0) is a thin board through the middle: some bits, far fewer than a quarter of the cell.
TEST(MicroShape, PaneMiddleOnly) {
    const CellShape shape = ShapeOf(PartType::Pane, 0);
    const MicroMask& m = MicroShapeMask(shape);
    const int bits = BitCount(m);
    EXPECT_GT(bits, 0);
    EXPECT_LT(bits, 2048) << "a pane is thinner than half the cell";
}
#endif // RAYLIBGAME_UNIT_TESTS
