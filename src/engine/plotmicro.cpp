// (#3405) Micro: the bits (1/16 cell) a part's cell shape fills. See plots.h.
#include "plots.h"

#include <algorithm>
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

// The cells holding bits widen the micro box, which only ever grows (an edit never shrinks it back).
void Plot::growMicroBox(Int3 c) {
    if (microMin.x > microMax.x) { microMin = microMax = c; return; }
    microMin = { std::min(microMin.x, c.x), std::min(microMin.y, c.y), std::min(microMin.z, c.z) };
    microMax = { std::max(microMax.x, c.x), std::max(microMax.y, c.y), std::max(microMax.z, c.z) };
}

// (#3405) The cells a box of plot bits overlaps: floor-divide the bit range by 16, negative-safe.
namespace {
int BitCell(int bit) { return bit >= 0 ? bit / kMicroBits : -((-bit + kMicroBits - 1) / kMicroBits); }
// Bits of one axis inside cell `c`, clipped to the cell's 0..15.
void AxisBits(int lo, int hi, int c, int& b0, int& b1) {
    b0 = std::max(lo, c * kMicroBits);
    b1 = std::min(hi, (c + 1) * kMicroBits);
}
// The edit's `removed` merged by material, ascending, no zeros.
std::vector<std::pair<uint8_t,int>> MergeRemoved(const std::vector<std::pair<uint8_t,int>>& a, const std::vector<std::pair<uint8_t,int>>& b) {
    std::vector<std::pair<uint8_t,int>> out;
    for (const auto& p : a) {
        auto it = std::find_if(out.begin(), out.end(), [&](const std::pair<uint8_t,int>& q) { return q.first == p.first; });
        if (it == out.end()) out.push_back(p); else it->second += p.second;
    }
    for (const auto& p : b) {
        auto it = std::find_if(out.begin(), out.end(), [&](const std::pair<uint8_t,int>& q) { return q.first == p.first; });
        if (it == out.end()) out.push_back(p); else it->second += p.second;
    }
    std::sort(out.begin(), out.end(), [](const std::pair<uint8_t,int>& p, const std::pair<uint8_t,int>& q) { return p.first < q.first; });
    out.erase(std::remove_if(out.begin(), out.end(), [](const std::pair<uint8_t,int>& p) { return p.second <= 0; }), out.end());
    return out;
}
} // namespace

MicroResult Plot::microApply(const MicroEdit& e) {
    MicroResult r;
    const int bits[3][2] = { { e.lo.x, e.hi.x }, { e.lo.y, e.hi.y }, { e.lo.z, e.hi.z } }; // lo/hi are already plot bits
    for (int a = 0; a < 3; ++a) if (bits[a][1] - bits[a][0] < 1 || bits[a][1] - bits[a][0] > kMicroEditMax) { r.ok = false; return r; } // an empty or over-long edit
    const int c0[3] = { BitCell(bits[0][0]), BitCell(bits[1][0]), BitCell(bits[2][0]) };
    const int c1[3] = { BitCell(bits[0][1] - 1), BitCell(bits[1][1] - 1), BitCell(bits[2][1] - 1) };
    // A cell that would need a 9th layer refuses the whole edit before anything changes.
    if (e.add)
        for (int z = c0[2]; z <= c1[2]; ++z)
            for (int y = c0[1]; y <= c1[1]; ++y)
                for (int x = c0[0]; x <= c1[0]; ++x) {
                    const Int3 cell{ x, y, z };
                    auto it = micro.find(cell);
                    if (it == micro.end()) continue;
                    const MicroCell& mc = it->second;
                    bool own = false;
                    for (const MicroLayer& l : mc.layers) if (l.material == e.material) { own = true; break; }
                    if (!own && (int)mc.layers.size() >= kMicroLayersMax) { r.ok = false; return r; }
                }
    std::vector<std::pair<uint8_t,int>> removed;
    std::vector<Int3> touched; // the cells this edit visits: only they need the empty / grow check afterwards
    for (int z = c0[2]; z <= c1[2]; ++z)
        for (int y = c0[1]; y <= c1[1]; ++y)
            for (int x = c0[0]; x <= c1[0]; ++x) {
                const Int3 cell{ x, y, z };
                int b0[3], b1[3];
                AxisBits(bits[0][0], bits[0][1], x, b0[0], b1[0]);
                AxisBits(bits[1][0], bits[1][1], y, b0[1], b1[1]);
                AxisBits(bits[2][0], bits[2][1], z, b0[2], b1[2]);
                touched.push_back(cell);
                auto it = micro.find(cell);
                if (e.add) {
                    // A part's shape keeps its own bits: a micro box only fills what the cell's shape leaves free.
                    auto cr = cells.find(cell);
                    const uint16_t (*blocked)[16] = cr == cells.end() ? nullptr : MicroShapeMask(cr->second.shape).rows;
                    // setBox takes cell-local 0..16: shift the absolute bit range by the cell's origin.
                    const MicroChange ch = micro[cell].setBox(b0[0] - x * kMicroBits, b0[1] - y * kMicroBits, b0[2] - z * kMicroBits,
                                                              b1[0] - x * kMicroBits, b1[1] - y * kMicroBits, b1[2] - z * kMicroBits,
                                                              e.material, blocked);
                    r.added += ch.added; r.skipped += ch.skipped;
                    removed = MergeRemoved(removed, ch.removed);
                } else if (it != micro.end()) { // a cell without bits takes nothing
                    // clearBox takes cell-local 0..16: shift the absolute bit range by the cell's origin.
                    const MicroChange ch = it->second.clearBox(b0[0] - x * kMicroBits, b0[1] - y * kMicroBits, b0[2] - z * kMicroBits,
                                                               b1[0] - x * kMicroBits, b1[1] - y * kMicroBits, b1[2] - z * kMicroBits,
                                                               e.onlyMaterial);
                    removed = MergeRemoved(removed, ch.removed);
                }
            }
    // A cell left without bits goes away, and so does one this edit created and filled with nothing.
    for (const Int3& cell : touched) {
        auto it = micro.find(cell);
        if (it == micro.end()) continue;
        if (it->second.empty()) micro.erase(it);
        else growMicroBox(cell);
    }
    r.removed = removed;
    r.changed = r.added > 0 || !removed.empty();
    if (r.changed) ++microVersion;
    return r;
}

bool Plot::microBlocks(Int3 cell, const CellShape& s) const {
    auto it = micro.find(cell);
    if (it == micro.end()) return false;
    const MicroMask& m = MicroShapeMask(s);
    for (const MicroLayer& l : it->second.layers)
        for (int y = 0; y < kMicroBits; ++y)
            for (int z = 0; z < kMicroBits; ++z)
                if (l.rows[y][z] & m.rows[y][z]) return true;
    return false;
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

// ---- (#3405) Plot::microApply / microBlocks ----

// A box across cell faces spreads its bits over every cell it crosses, and only the micro version moves.
TEST(PlotMicro, BoxAcrossCells) {
    Plot p;
    const uint32_t version = p.version;
    const MicroEdit e{ { -4, 0, 0 }, { 20, 4, 4 } }; // 24 x 4 x 4 bits, from bit -4 of cell x = -1 to bit 19 of cell x = 1
    const MicroResult r = p.microApply(e);
    EXPECT_TRUE(r.ok);
    EXPECT_EQ(r.added, 384) << "24 * 4 * 4 bits, none of them blocked";
    EXPECT_EQ(r.skipped, 0);
    EXPECT_TRUE(r.changed);
    EXPECT_EQ(p.microVersion, 1u);
    EXPECT_EQ(p.version, version) << "micro edits are not part placements";
    EXPECT_EQ(p.micro.size(), 3u) << "cells x = -1, 0 and 1";
    EXPECT_TRUE(p.micro.count({ -1, 0, 0 }) == 1);
    EXPECT_TRUE(p.micro.count({ 0, 0, 0 }) == 1);
    EXPECT_TRUE(p.micro.count({ 1, 0, 0 }) == 1);
    const MicroCell& full = p.micro.at({ 0, 0, 0 });
    const MicroCell& edge = p.micro.at({ -1, 0, 0 });
    EXPECT_EQ(full.bitCount(), 256) << "bits 0 .. 15 of that cell";
    EXPECT_EQ(edge.bitCount(), 64) << "bits -4 .. -1 of that cell (local 12 .. 15)";
    // The box starts at bit -4, so local 12..15 of cell x = -1 are set and local 0..11 are not.
    EXPECT_TRUE(p.micro.at({ -1, 0, 0 }).get(12, 0, 0));
    EXPECT_FALSE(p.micro.at({ -1, 0, 0 }).get(11, 0, 0));
    EXPECT_TRUE(p.microMin == (Int3{ -1, 0, 0 })) << "the box grew over the cells holding bits";
    EXPECT_TRUE(p.microMax == (Int3{ 1, 0, 0 }));
}

// A part's shape holds its own bits: a box over a full cell's bits is skipped whole.
TEST(PlotMicro, MaskedByPartShape) {
    Plot p;
    ASSERT_GE(p.place(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    const MicroEdit e{ { 0, 0, 0 }, { 16, 16, 16 } }; // the whole cell (0,0,0)
    const MicroResult r = p.microApply(e);
    EXPECT_TRUE(r.ok);
    EXPECT_EQ(r.added, 0);
    EXPECT_EQ(r.skipped, 4096) << "16 * 16 * 16 bits, all of them the part's";
    EXPECT_FALSE(r.changed);
    EXPECT_EQ(p.microVersion, 0u);
    EXPECT_TRUE(p.micro.empty()) << "a cell with nothing in it holds no entry";
}

// Adding a box and taking the same box out again leaves the plot as it was, and bumps only the micro version twice.
TEST(PlotMicro, VersionUntouched) {
    Plot p;
    ASSERT_GE(p.place(Part{ PartType::Cube, { 5, 5, 5 }, 0, 0 }), 0);
    const uint32_t version = p.version;
    const size_t cells = p.cells.size();
    const MicroResult add = p.microApply(MicroEdit{ { 0, 0, 0 }, { 16, 16, 16 } }); // material 0, the whole cell (0,0,0)
    EXPECT_TRUE(add.ok);
    EXPECT_EQ(add.added, 4096);
    const MicroResult out = p.microApply(MicroEdit{ { 0, 0, 0 }, { 16, 16, 16 }, 0, false }); // the same box, taken out again
    EXPECT_TRUE(out.ok);
    EXPECT_TRUE((out.removed == std::vector<std::pair<uint8_t,int>>{ { 0, 4096 } }));
    EXPECT_TRUE(p.micro.empty());
    EXPECT_EQ(p.microVersion, 2u) << "one bump per edit that changed a bit";
    EXPECT_EQ(p.version, version);
    EXPECT_EQ(p.cells.size(), cells);
}

// A cell that already holds 8 materials refuses a 9th, and the refusal changes nothing anywhere in the box.
TEST(PlotMicro, LayerCapRefusedAtomically) {
    Plot p;
    for (int m = 0; m < 8; ++m) { // one bit of each material, at bits (16 + m, 1, 1): cell (1,0,0), empty of parts (a bit holds one material)
        MicroEdit one{ { 16 + m, 1, 1 }, { 17 + m, 2, 2 } };
        one.material = (uint8_t)m;
        const MicroResult r = p.microApply(one);
        EXPECT_TRUE(r.ok) << "material " << m;
        EXPECT_EQ(r.added, 1) << "material " << m << ": added " << r.added << ", skipped " << r.skipped
                              << ", micro cells " << p.micro.size() << ", microVersion " << p.microVersion;
        ASSERT_EQ(p.micro.size(), 1u) << "material " << m << ": the bit landed in cell (1,0,0)";
    }
    ASSERT_EQ(p.micro.at({ 1, 0, 0 }).layers.size(), 8u);
    const MicroResult r = p.microApply(MicroEdit{ { 16, 1, 1 }, { 32, 2, 2 }, 9 }); // the 9th material, over that cell and its +x neighbour
    EXPECT_FALSE(r.ok);
    EXPECT_FALSE(r.changed);
    EXPECT_EQ(p.micro.size(), 1u);
    EXPECT_EQ(p.microVersion, 8u) << "the refusal changed nothing";
    EXPECT_EQ(p.micro.at({ 1, 0, 0 }).bitCount(), 8);
}

// An edit over more than kMicroEditMax bits on one axis is refused before anything changes.
TEST(PlotMicro, TooLongRefusedAtomically) {
    Plot p;
    const uint32_t microVersion = p.microVersion;
    const MicroResult r = p.microApply(MicroEdit{ { 0, 0, 0 }, { 65, 1, 1 } }); // 65 bits on x, over the cap of 64
    EXPECT_FALSE(r.ok);
    EXPECT_FALSE(r.changed);
    EXPECT_TRUE(p.micro.empty());
    EXPECT_EQ(p.microVersion, microVersion);
}
#endif // RAYLIBGAME_UNIT_TESTS
