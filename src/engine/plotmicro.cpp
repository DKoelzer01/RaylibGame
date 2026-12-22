// (#3405) Micro: the bits (1/16 cell) a part's cell shape fills. See plots.h.
#include "plots.h"
#include "micromesh.h" // (#3405) MicroSectionInput, the input of a section's micro mesh
#include "netproto.h" // (#3405) NetMicro, the wire form of a micro edit
#include "microstamp.h" // (#3405) MicroStamp_ToBoxes: expand a stamp request into boxes
#include "voxel.h" // (#3405) PlanetField::materialSky, the sky probe of microSnapshot

#include <algorithm>
#include <climits>
#include <deque>
#include <mutex>
#include <raymath.h>

namespace {
struct MaskCacheEntry { CellShape key; MicroMask mask; };
// The cache is read from any thread and written by the first caller of each shape, so it takes a lock.
std::mutex& CacheMutex() { static std::mutex m; return m; }

// Exact float equality of the shape's values that decide the mask: full, unioned, planes, and n and d for i < planes.
bool SameShape(const CellShape& a, const CellShape& b) {
    if (a.full != b.full || a.unioned != b.unioned || a.planes != b.planes) return false;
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
                auto inside = [&](int i) { return s.n[i].x * p.x + s.n[i].y * p.y + s.n[i].z * p.z <= s.d[i]; };
                const bool any = s.unioned && s.planes >= 2; // (#3727) the union of the half-spaces, not their intersection
                bool solid = s.full || !any; // full: the whole cube; else the cube cut by the planes
                for (int i = 0; i < s.planes && !s.full; ++i)
                    solid = any ? (solid || inside(i)) : (solid && inside(i));
                if (solid) row |= (uint16_t)(1u << x);
            }
            mask.rows[y][z] = row;
        }
    std::lock_guard<std::mutex> lock(CacheMutex());
    for (const MaskCacheEntry& e : cache) if (SameShape(e.key, s)) return e.mask; // another thread got here first
    if (cache.size() >= 256) { static thread_local MicroMask scratch; scratch = mask; return scratch; } // the cache is full: a per-thread scratch mask (a reference to the local `mask` dangled)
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
// The section of a cell, the same floor division as plots.cpp's SectionOf, which is not visible here.
Int3 MicroSectionOf(Int3 c) {
    auto fd = [](int a) { return a >= 0 ? a / kSectionCells : -((-a + kSectionCells - 1) / kSectionCells); };
    return { fd(c.x), fd(c.y), fd(c.z) };
}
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
                    // A part's shape keeps its own bits, and so does another material's: an Add skips every bit that is not free.
                    uint16_t blockedRows[16][16]{};
                    auto cr = cells.find(cell);
                    if (cr != cells.end()) {
                        const MicroMask& m = MicroShapeMask(cr->second.shape);
                        for (int y = 0; y < 16; ++y) for (int z = 0; z < 16; ++z) blockedRows[y][z] = m.rows[y][z];
                    }
                    if (it != micro.end()) // the bits of every layer but the one being added stay theirs
                        for (const MicroLayer& l : it->second.layers) if (l.material != e.material)
                            for (int y = 0; y < 16; ++y) for (int z = 0; z < 16; ++z) blockedRows[y][z] |= l.rows[y][z];
                    // setBox takes cell-local 0..16: shift the absolute bit range by the cell's origin.
                    const MicroChange ch = micro[cell].setBox(b0[0] - x * kMicroBits, b0[1] - y * kMicroBits, b0[2] - z * kMicroBits,
                                                              b1[0] - x * kMicroBits, b1[1] - y * kMicroBits, b1[2] - z * kMicroBits,
                                                              e.material, blockedRows);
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
    if (r.changed) {
        ++microVersion;
        for (const Int3& cell : touched) markMicroDirty(cell); // (#3405) the sections this edit's bits touch
    }
    return r;
}

// (#3405) The same edit as it arrives over the wire: every box of the NetMicro becomes one MicroEdit at the origin's plot
// bits, applied in order. A Stamp (mode 2) is expanded into boxes via MicroStamp_ToBoxes and applied as a normal Add.
MicroResult Plot::microApplyNet(const NetMicro& m) {
    MicroResult r;
    if (m.mode == 2) { NetMicro e; if (!MicroStamp_ToBoxes(m, e)) { r.ok = false; return r; } return microApplyNet(e); }
    if (m.boxes.empty() || m.mode > 2) { r.ok = false; return r; } // no boxes, or a mode this plot does not apply
    std::vector<MicroEdit> edits; // the boxes, in the message's order
    edits.reserve(m.boxes.size());
    for (const NetMicroBox& b : m.boxes) {
        const int lo[3] = { (int)m.x + b.ox, (int)m.y + b.oy, (int)m.z + b.oz }; // the message's origin in plot bits
        const int hi[3] = { lo[0] + b.sx, lo[1] + b.sy, lo[2] + b.sz };
        for (int a = 0; a < 3; ++a) if (hi[a] - lo[a] < 1 || hi[a] - lo[a] > kMicroEditMax) { r.ok = false; return r; } // a box is 1..64 bits per axis
        edits.push_back(MicroEdit{ { lo[0], lo[1], lo[2] }, { hi[0], hi[1], hi[2] }, m.material, m.mode == 0 });
    }
    for (const MicroEdit& e : edits) {
        const MicroResult one = microApply(e);
        r.added += one.added; r.skipped += one.skipped;
        r.removed = MergeRemoved(r.removed, one.removed);
        r.changed = r.changed || one.changed;
        if (!one.ok) { r.ok = false; return r; } // the layer cap: the boxes applied so far stay, the host refuses the edit
    }
    return r;
}

// (#3405) The host's probes of one box: its centre and its corners, each corner half a bit inside, in bits from the
// plot origin, then through toBody like every plot point. A box reaching into a claim shows at its corners, not just
// its centre.
void Plot::microBoxProbes(const NetMicro& m, const NetMicroBox& b, Vector3 out[9]) const {
    const float bit = kCellSize / 16.0f; // one plot bit in metres
    auto toBodyBits = [&](float bx, float by, float bz) { return toBody(Vector3{ bx * bit, by * bit, bz * bit }); };
    const float lo[3] = { (float)m.x + b.ox, (float)m.y + b.oy, (float)m.z + b.oz }; // the box's low end in plot bits
    const float hi[3] = { lo[0] + b.sx, lo[1] + b.sy, lo[2] + b.sz };                 // its high end
    out[0] = toBodyBits((lo[0] + hi[0]) * 0.5f, (lo[1] + hi[1]) * 0.5f, (lo[2] + hi[2]) * 0.5f); // the centre
    for (int dx = 0; dx < 2; ++dx) for (int dy = 0; dy < 2; ++dy) for (int dz = 0; dz < 2; ++dz) {
        const float c[3] = { dx ? hi[0] - 0.5f : lo[0] + 0.5f, dy ? hi[1] - 0.5f : lo[1] + 0.5f, dz ? hi[2] - 0.5f : lo[2] + 0.5f };
        out[1 + dx + 2 * dy + 4 * dz] = toBodyBits(c[0], c[1], c[2]); // half a bit inside the box
    }
}

// (#3405) The micro mesh's dirty sections of one cell: its own section, and the neighbours' when the cell sits on a
// section face (the micro mesh culls its faces against the neighbouring section, as the part mesh does).
void Plot::markMicroDirty(Int3 cell) {
    if (micro.empty() && microVersion == 0) return; // (#3405) a plot that never held bits has no micro mesh; one whose last bit just went still marks (its mesh must be dropped)
    for (int a = 0; a < 7; ++a) {
        Int3 c = cell;
        if (a == 1) c.x--; else if (a == 2) c.x++; else if (a == 3) c.y--; else if (a == 4) c.y++; else if (a == 5) c.z--; else if (a == 6) c.z++;
        microDirty.insert(MicroSectionOf(c));
    }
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

bool Plot::raycastFine(const DVec3& o, Vector3 d, float maxDist, FineHit& hit) const {
    if (cells.empty() && micro.empty()) return false;
    const float bitSize = kCellSize / kMicroBits;
    Vector3 p = Vector3Scale(toPlot(o), 1.0f / bitSize);
    const Vector3 bd = { Vector3DotProduct(d, east), Vector3DotProduct(d, up), Vector3DotProduct(d, north) };
    Int3 b = { (int)floorf(p.x), (int)floorf(p.y), (int)floorf(p.z) };
    const int sx = bd.x > 0 ? 1 : -1, sy = bd.y > 0 ? 1 : -1, sz = bd.z > 0 ? 1 : -1;
    auto inv = [](float v) { return fabsf(v) > 1e-9f ? 1.0f / fabsf(v) : 1e30f; };
    const float tdx = inv(bd.x), tdy = inv(bd.y), tdz = inv(bd.z);
    float tx = (bd.x > 0 ? (b.x + 1 - p.x) : (p.x - b.x)) * tdx;
    float ty = (bd.y > 0 ? (b.y + 1 - p.y) : (p.y - b.y)) * tdy;
    float tz = (bd.z > 0 ? (b.z + 1 - p.z) : (p.z - b.z)) * tdz;
    const float maxT = maxDist / bitSize;

    Int3 lastCell = { INT_MIN, INT_MIN, INT_MIN };
    const MicroMask* lastMask = nullptr;
    const MicroCell* lastMicro = nullptr;
    int lastPart = -1;

    auto solid = [&](Int3 bit, Int3 face, float t) {
        Int3 cell = { BitCell(bit.x), BitCell(bit.y), BitCell(bit.z) };
        if (!(cell == lastCell)) {
            lastCell = cell;
            lastMask = nullptr;
            lastMicro = nullptr;
            lastPart = -1;
            auto cr = cells.find(cell);
            if (cr != cells.end()) {
                lastMask = &MicroShapeMask(cr->second.shape);
                lastPart = cr->second.part;
            }
            auto mr = micro.find(cell);
            if (mr != micro.end()) lastMicro = &mr->second;
        }
        Int3 local = { bit.x - cell.x * kMicroBits, bit.y - cell.y * kMicroBits, bit.z - cell.z * kMicroBits };
        if (lastMask && (lastMask->rows[local.y][local.z] & (1u << local.x))) {
            hit.cell = cell;
            hit.bit = bit;
            hit.face = face;
            hit.micro = false;
            hit.part = lastPart;
            hit.dist = t * bitSize;
            return true;
        }
        if (lastMicro && lastMicro->get(local.x, local.y, local.z)) {
            hit.cell = cell;
            hit.bit = bit;
            hit.face = face;
            hit.micro = true;
            hit.part = -1;
            hit.dist = t * bitSize;
            return true;
        }
        return false;
    };

    Int3 face = { 0, 0, 0 };
    float t = 0.0f;
    while (t <= maxT) {
        if (solid(b, face, t)) return true;
        if (tx < ty && tx < tz) { b.x += sx; t = tx; tx += tdx; face = { -sx, 0, 0 }; }
        else if (ty < tz) { b.y += sy; t = ty; ty += tdy; face = { 0, -sy, 0 }; }
        else { b.z += sz; t = tz; tz += tdz; face = { 0, 0, -sz }; }
    }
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
// Two micro cells hold the same bits: the same layers, in the same order, with the same rows.
bool SameMicro(const MicroCell& a, const MicroCell& b) {
    if (a.layers.size() != b.layers.size()) return false;
    for (size_t i = 0; i < a.layers.size(); ++i) {
        if (a.layers[i].material != b.layers[i].material) return false;
        for (int y = 0; y < kMicroBits; ++y)
            for (int z = 0; z < kMicroBits; ++z)
                if (a.layers[i].rows[y][z] != b.layers[i].rows[y][z]) return false;
    }
    return true;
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

// (#3727) The valley roof's mask is the union of its wedges, and its own cache entry: the same planes intersected are empty.
TEST(MicroShape, ValleyRoofIsTheUnionOfItsWedges) {
    CellShape s = ShapeOf(PartType::ValleyRoof, 0);
    EXPECT_EQ(BitCount(MicroShapeMask(s)), 1152);
    s.unioned = false;
    EXPECT_EQ(BitCount(MicroShapeMask(s)), 0);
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

// An Add never takes the bits of another material: those bits are skipped, never moved.
TEST(PlotMicro, AddDoesNotOverwriteOtherMaterial) {
    Plot p;
    const MicroResult a = p.microApply(MicroEdit{ { 0, 0, 0 }, { 4, 4, 4 }, 1 });
    ASSERT_TRUE(a.ok);
    EXPECT_EQ(a.added, 64);
    const MicroResult b = p.microApply(MicroEdit{ { 0, 0, 0 }, { 8, 4, 4 }, 2 }); // x 0..3 holds material 1, x 4..7 is free
    ASSERT_TRUE(b.ok);
    EXPECT_EQ(b.added, 64) << "only the free x 4..7 lands";
    EXPECT_EQ(b.skipped, 64) << "the bits of material 1 are skipped, not moved";
    EXPECT_TRUE(b.removed.empty());
    EXPECT_EQ(p.micro.at({ 0, 0, 0 }).bitCount(1), 64);
    EXPECT_EQ(p.micro.at({ 0, 0, 0 }).bitCount(2), 64);
    const uint32_t microVersion = p.microVersion;
    const MicroResult c = p.microApply(MicroEdit{ { 0, 0, 0 }, { 4, 4, 4 }, 2 }); // wholly over material 1
    ASSERT_TRUE(c.ok);
    EXPECT_EQ(c.added, 0);
    EXPECT_FALSE(c.changed);
    EXPECT_TRUE(c.removed.empty());
    EXPECT_EQ(p.micro.at({ 0, 0, 0 }).bitCount(1), 64);
    EXPECT_EQ(p.microVersion, microVersion);
}

// ---- (#3405) canPlace against bits ----

// A part over bits is refused, next to them it is not, and once the bits are gone the part fits.
TEST(PlotMicro, PartRefusedOverBits) {
    Plot p;
    const MicroResult add = p.microApply(MicroEdit{ { 2, 2, 2 }, { 3, 3, 3 } }); // one bit of cell (0,0,0)
    ASSERT_TRUE(add.ok);
    EXPECT_EQ(add.added, 1);
    EXPECT_FALSE(p.canPlace(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 })) << "the bit is inside the cube's shape";
    EXPECT_TRUE(p.canPlace(Part{ PartType::Cube, { 1, 0, 0 }, 0, 0 })) << "another cell is untouched by the bit";
    const MicroResult out = p.microApply(MicroEdit{ { 2, 2, 2 }, { 3, 3, 3 }, 0, false }); // the bit back out
    ASSERT_TRUE(out.ok);
    EXPECT_TRUE(p.canPlace(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }));
}

// Taking a part out leaves the bits it did not own where they are.
TEST(PlotMicro, RemovingPartKeepsBits) {
    Plot p;
    const int idx = p.place(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 });
    ASSERT_GE(idx, 0);
    const MicroResult add = p.microApply(MicroEdit{ { 16, 0, 0 }, { 20, 4, 4 } }); // 4 x 4 x 4 bits of the neighbouring cell (1,0,0)
    ASSERT_TRUE(add.ok);
    EXPECT_EQ(add.added, 64);
    ASSERT_TRUE(p.remove(idx));
    EXPECT_EQ(p.micro.at(Int3{ 1, 0, 0 }).bitCount(), 64) << "the bits stay: removing a part never takes them";
}

// A slab fills one half of its cell, so a bit in the other half lands; a second slab in that cell is refused by the cell.
TEST(PlotMicro, SlabAllowsBitsInItsEmptyHalf) {
    Plot p;
    const CellShape shape = ShapeOf(PartType::Slab, 0); // the slab's own shape, as Footprint gives it
    const MicroMask& m = MicroShapeMask(shape);
    int empty = -1; // a row y the slab's shape leaves free
    for (int y = 0; y < kMicroBits; ++y) if (m.rows[y][0] == 0) { empty = y; break; }
    ASSERT_GE(empty, 0) << "the slab's shape leaves a whole row of the cell empty";
    const MicroResult add = p.microApply(MicroEdit{ { 0, empty, 0 }, { 1, empty + 1, 1 } }); // one bit in that row, cell (0,0,0)
    EXPECT_TRUE(add.ok);
    EXPECT_EQ(add.added, 1) << "added " << add.added << ", skipped " << add.skipped;
    const int idx = p.place(Part{ PartType::Slab, { 0, 0, 0 }, 0, 0 });
    ASSERT_GE(idx, 0) << "the slab's own half is free, so the slab still fits";
    EXPECT_FALSE(p.canPlace(Part{ PartType::Slab, { 0, 0, 0 }, 0, 0 })) << "the cell is taken by the first slab";
}

// ---- (#3405) Plot::microApplyNet ----

// The boxes of a NetMicro land where the same two boxes would land as direct edits: the same bits, the same total.
TEST(PlotMicroNet, AddBoxesMatchesDirectApply) {
    Plot p, q;
    NetMicro m; // two disjoint boxes of 4 x 2 x 2 bits, the second one cell over on x
    m.mode = 0; m.material = 2;
    m.boxes = { { 0, 0, 0, 4, 2, 2 }, { 16, 0, 0, 4, 2, 2 } };
    const MicroResult r = p.microApplyNet(m);
    EXPECT_TRUE(r.ok);
    const MicroResult a = q.microApply(MicroEdit{ { 0, 0, 0 }, { 4, 2, 2 }, 2 });
    const MicroResult b = q.microApply(MicroEdit{ { 16, 0, 0 }, { 20, 2, 2 }, 2 });
    EXPECT_EQ(r.added, a.added + b.added) << "the two boxes added " << a.added << " and " << b.added << " bits";
    EXPECT_EQ(r.skipped, a.skipped + b.skipped);
    ASSERT_EQ(p.micro.size(), q.micro.size());
    for (const auto& kv : q.micro) {
        const auto it = p.micro.find(kv.first);
        ASSERT_TRUE(it != p.micro.end()) << "cell (" << kv.first.x << ", " << kv.first.y << ", " << kv.first.z << ")";
        EXPECT_TRUE(SameMicro(it->second, kv.second)) << "cell (" << kv.first.x << ", " << kv.first.y << ", " << kv.first.z << ")";
    }
}

// A Remove over the bits a plot holds gives them back by material, and the cells go away.
TEST(PlotMicroNet, RemoveRefundsByMaterial) {
    Plot p;
    NetMicro add; // 2 x 2 x 2 cells of material 3 at the origin: 32 x 32 x 32 plot bits
    add.mode = 0; add.material = 3;
    add.boxes = { { 0, 0, 0, 32, 32, 32 } };
    const MicroResult a = p.microApplyNet(add);
    ASSERT_TRUE(a.ok);
    EXPECT_EQ(a.added, 32768) << "32 * 32 * 32 bits";
    NetMicro rem; // the same box taken out again
    rem.mode = 1; rem.material = 3;
    rem.boxes = { { 0, 0, 0, 32, 32, 32 } };
    const MicroResult r = p.microApplyNet(rem);
    EXPECT_TRUE(r.ok);
    EXPECT_TRUE((r.removed == std::vector<std::pair<uint8_t,int>>{ { 3, 32768 } }));
    EXPECT_TRUE(p.micro.empty()) << "a cell without bits holds no entry";
    EXPECT_EQ(p.microVersion, 2u) << "one bump per NetMicro edit that changed a bit";
}

// (#3405) The host's probes of a box: the centre, and the eight corners half a bit inside. With m.x = 16 and a 32 x 16 x 16
// box (2 m in x, 1 m in y and z), a bit is 1/32 m, so the centre sits at x = 1.0 m and the corners at the 16.5 and 47.5
// bits of x and at the 0.5 and 15.5 bits of y and z.
TEST(PlotMicroNet, BoxProbesAreCentreAndInsetCorners) {
    Plot p;
    p.east = { 1, 0, 0 }; p.up = { 0, 1, 0 }; p.north = { 0, 0, 1 }; p.origin = DVec3(0, 0, 0);
    NetMicro m; m.x = 16;
    NetMicroBox b{ 0, 0, 0, 32, 16, 16 };
    Vector3 o[9];
    p.microBoxProbes(m, b, o);
    EXPECT_NEAR(o[0].x, 1.0, 1e-5); EXPECT_NEAR(o[0].y, 0.25, 1e-5); EXPECT_NEAR(o[0].z, 0.25, 1e-5);
    EXPECT_NEAR(o[1].x, 16.5 / 32, 1e-5); EXPECT_NEAR(o[1].y, 0.5 / 32, 1e-5); EXPECT_NEAR(o[1].z, 0.5 / 32, 1e-5);
    EXPECT_NEAR(o[2].x, 47.5 / 32, 1e-5); EXPECT_NEAR(o[2].y, 0.5 / 32, 1e-5); EXPECT_NEAR(o[2].z, 0.5 / 32, 1e-5);
    EXPECT_NEAR(o[3].x, 16.5 / 32, 1e-5); EXPECT_NEAR(o[3].y, 15.5 / 32, 1e-5); EXPECT_NEAR(o[3].z, 0.5 / 32, 1e-5);
    EXPECT_NEAR(o[5].x, 16.5 / 32, 1e-5); EXPECT_NEAR(o[5].y, 0.5 / 32, 1e-5); EXPECT_NEAR(o[5].z, 15.5 / 32, 1e-5);
    EXPECT_NEAR(o[8].x, 47.5 / 32, 1e-5); EXPECT_NEAR(o[8].y, 15.5 / 32, 1e-5); EXPECT_NEAR(o[8].z, 15.5 / 32, 1e-5);
}

// A Stamp with an unknown name is refused, and a mode above 2 is not a mode: both are refused outright.
TEST(PlotMicroNet, StampAndBadModeRefused) {
    Plot p;
    NetMicro stamp;
    stamp.mode = 2; stamp.stamp = "nope";
    stamp.boxes = { { 0, 0, 0, 4, 4, 4 } };
    const MicroResult r = p.microApplyNet(stamp);
    EXPECT_FALSE(r.ok);
    NetMicro bad;
    bad.mode = 5; bad.material = 1;
    bad.boxes = { { 0, 0, 0, 4, 4, 4 } };
    const MicroResult r2 = p.microApplyNet(bad);
    EXPECT_FALSE(r2.ok);
    EXPECT_TRUE(p.micro.empty());
    EXPECT_EQ(p.microVersion, 0u) << "nothing was applied";
}

// A Stamp (mode 2) with a known name is expanded into boxes and applied as an Add.
TEST(PlotMicroNet, StampModeAdds) {
    ASSERT_TRUE(MicroStamps_Load());
    Plot p;
    NetMicro m;
    m.mode = 2; m.material = 1; m.stamp = "sill"; // sill is one box 16 x 2 x 4 bits = 128 bits
    // x, y, z = 0, orient = 0 (defaults)
    const MicroResult r = p.microApplyNet(m);
    EXPECT_TRUE(r.ok);
    EXPECT_EQ(r.added, 128);
    EXPECT_EQ(p.micro.at(Int3{0,0,0}).bitCount(), 128);
    // An unknown stamp "nope" gives !r.ok on a fresh plot.
    Plot p2;
    NetMicro bad;
    bad.mode = 2; bad.material = 1; bad.stamp = "nope";
    const MicroResult r2 = p2.microApplyNet(bad);
    EXPECT_FALSE(r2.ok);
}

// Two plots fed the same edits in the same order hold the same bits, layer by layer.
TEST(PlotMicroNet, TwoPlotsConverge) {
    Plot a, b;
    NetMicro first; // material 1 over 8 x 8 x 8 bits at the origin
    first.mode = 0; first.material = 1;
    first.boxes = { { 0, 0, 0, 8, 8, 8 } };
    NetMicro second; // material 4 over the same box: a bit holds one material, so the second layer stays empty
    second.mode = 0; second.material = 4;
    second.boxes = { { 0, 0, 0, 8, 8, 8 } };
    NetMicro third; // material 1 taken back out of 4 x 4 x 4 bits of it
    third.mode = 1; third.material = 1;
    third.boxes = { { 0, 0, 0, 4, 4, 4 } };
    const NetMicro* edits[3] = { &first, &second, &third };
    for (const NetMicro* m : edits) {
        EXPECT_TRUE(a.microApplyNet(*m).ok);
        EXPECT_TRUE(b.microApplyNet(*m).ok);
    }
    ASSERT_EQ(a.micro.size(), b.micro.size());
    for (const auto& kv : a.micro) {
        const auto it = b.micro.find(kv.first);
        ASSERT_TRUE(it != b.micro.end()) << "cell (" << kv.first.x << ", " << kv.first.y << ", " << kv.first.z << ")";
        EXPECT_TRUE(SameMicro(kv.second, it->second)) << "cell (" << kv.first.x << ", " << kv.first.y << ", " << kv.first.z << ")";
    }
}

// ---- (#3405) PlotSet::save / PlotSet::load: the microblock cells of the plots9 text ----

// One plot at (0, 100, 0) m with a Cube at cell (5,5,5) and three micro edits: a 20 x 3 x 2 bit box of material 2 from
// bit -4 of x, a single bit of material 7 at (40,40,40), and a 16 x 16 x 2 board of material 3 at (100,0,0).
void FillMicroPlot(PlotSet& set) {
    Plot* p = set.createAt(1, Vector3{ 0.0f, 100.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    ASSERT_GE(p->place(Part{ PartType::Cube, { 5, 5, 5 }, 0, 0 }), 0);
    EXPECT_TRUE(p->microApply(MicroEdit{ { -4, 0, 0 }, { 16, 3, 2 }, 2 }).ok);
    EXPECT_TRUE(p->microApply(MicroEdit{ { 40, 40, 40 }, { 41, 41, 41 }, 7 }).ok);
    EXPECT_TRUE(p->microApply(MicroEdit{ { 100, 0, 0 }, { 116, 16, 2 }, 3 }).ok);
}

// The bits and the part of a plot survive a save and a load: the same micro cells, the same layers, the same box, the
// same parts.
TEST(PlotMicroSave, SaveLoadRoundTrip) {
    PlotSet set;
    FillMicroPlot(set);
    ASSERT_EQ(set.plots.size(), 1u);
    const Plot& want = *set.plots[0];
    ASSERT_FALSE(want.micro.empty());
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    set.save(f);
    rewind(f);
    PlotSet back;
    ASSERT_TRUE(back.load(f));
    fclose(f);
    ASSERT_EQ(back.plots.size(), 1u);
    const Plot& got = *back.plots[0];
    EXPECT_EQ(got.micro.size(), want.micro.size()) << "the cells holding bits came back";
    for (const auto& kv : want.micro) {
        const auto it = got.micro.find(kv.first);
        ASSERT_TRUE(it != got.micro.end()) << "cell (" << kv.first.x << ", " << kv.first.y << ", " << kv.first.z << ")";
        EXPECT_TRUE(SameMicro(it->second, kv.second)) << "cell (" << kv.first.x << ", " << kv.first.y << ", " << kv.first.z << ")";
    }
    EXPECT_TRUE(got.microMin == want.microMin) << "the micro box came back";
    EXPECT_TRUE(got.microMax == want.microMax);
    ASSERT_EQ(got.parts.size(), want.parts.size());
    for (size_t i = 0; i < want.parts.size(); ++i) {
        EXPECT_EQ((int)got.parts[i].type, (int)want.parts[i].type) << "part " << i;
        EXPECT_TRUE(got.parts[i].origin == want.parts[i].origin) << "part " << i;
        EXPECT_EQ(got.parts[i].orient, want.parts[i].orient) << "part " << i;
        EXPECT_EQ(got.parts[i].material, want.parts[i].material) << "part " << i;
    }
    EXPECT_EQ(got.partAt({ 5, 5, 5 }), want.partAt({ 5, 5, 5 })) << "the Cube's cell";
}

// A plot without microblocks still saves as plots7: the tag older builds read.
TEST(PlotMicroSave, OldTagStaysPlots7) {
    PlotSet set;
    Plot* p = set.createAt(1, Vector3{ 0.0f, 100.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    ASSERT_GE(p->place(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    ASSERT_TRUE(p->micro.empty());
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    set.save(f);
    rewind(f);
    char line[256] = {};
    ASSERT_NE(fgets(line, sizeof line, f), nullptr) << "the tag line";
    fclose(f);
    EXPECT_STREQ(line, "plots7 1\n");
}

// An old plots7 text (no micro line) still loads: one plot, no bits.
TEST(PlotMicroSave, OldTagLoads) {
    const char* text = "plots7 1\nplot 1 0.0000 100.0000 0.0000 0 0.0\nwear 0 0.00\nformed 0\nbelts 0\n";
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    ASSERT_GE(fputs(text, f), 0);
    rewind(f);
    PlotSet set;
    EXPECT_TRUE(set.load(f));
    fclose(f);
    ASSERT_EQ(set.plots.size(), 1u);
    EXPECT_TRUE(set.plots[0]->micro.empty()) << "a plots7 text holds no micro line";
    EXPECT_EQ(set.plots[0]->partCount(), 0);
}

// A cell line whose text is not a MicroCell refuses the whole load.
TEST(PlotMicroSave, CorruptMicroLineFails) {
    PlotSet set;
    FillMicroPlot(set);
    ASSERT_EQ(set.plots.size(), 1u);
    ASSERT_FALSE(set.plots[0]->micro.empty());
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    set.save(f);
    rewind(f);
    std::string text;
    char line[16384];
    while (fgets(line, sizeof line, f)) text += line;
    fclose(f);
    const size_t at = text.find("micro ");
    ASSERT_NE(at, std::string::npos) << "the cells are in the text";
    const size_t first = text.find('\n', at) + 1; // the first cell's line, after "micro <n>"
    ASSERT_LT(first, text.size());
    const size_t end = text.find(' ', first); // past the cell's x y z
    ASSERT_NE(end, std::string::npos);
    text.replace(end + 1, std::string::npos, "zz\n"); // the encoded text, corrupted
    f = tmpfile();
    ASSERT_NE(f, nullptr);
    ASSERT_GE(fputs(text.c_str(), f), 0);
    rewind(f);
    PlotSet back;
    EXPECT_FALSE(back.load(f));
    fclose(f);
}
// ---- (#3405) the micro mesh's dirty sections and its snapshot ----

// A bit near a section face marks that section and the one over the face, and only those.
TEST(PlotMicroMesh, DirtyMarksSectionAndNeighbour) {
    Plot p;
    ASSERT_TRUE(p.microApply(MicroEdit{ { 240, 0, 0 }, { 241, 1, 1 } }).ok); // one bit of cell (15,0,0)
    EXPECT_TRUE(p.microDirty.count({ 0, 0, 0 }) == 1);
    EXPECT_TRUE(p.microDirty.count({ 1, 0, 0 }) == 1) << "the cell sits on the x = 15 face of its section";
    EXPECT_TRUE(p.microDirty.count({ 2, 0, 0 }) == 0);
}

// Placing a part marks the sections around its cell too, once the plot holds bits (without bits there is no micro mesh).
TEST(PlotMicroMesh, PartEditMarksDirty) {
    Plot p;
    ASSERT_TRUE(p.microApply(MicroEdit{ { 0, 0, 0 }, { 1, 1, 1 } }).ok); // one bit of cell (0,0,0)
    p.microDirty.clear();
    ASSERT_GE(p.place(Part{ PartType::Cube, { 3, 3, 3 }, 0, 0 }), 0);
    EXPECT_TRUE(p.microDirty.count({ 0, 0, 0 }) == 1);
}

// A plot without bits marks no dirty section: the part edit is of no interest to a micro mesh that does not exist.
TEST(PlotMicroMesh, NoBitsNoMicroDirty) {
    Plot p;
    ASSERT_GE(p.place(Part{ PartType::Cube, { 3, 3, 3 }, 0, 0 }), 0);
    EXPECT_TRUE(p.microDirty.empty());
}

// A snapshot copies the section's bits, the ring around them and the parts' shape rasters, and refuses an empty section.
TEST(PlotMicroMesh, SnapshotCopiesRingAndMasks) {
    Plot p;
    ASSERT_GE(p.place(Part{ PartType::Cube, { 15, 0, 0 }, 0, 0 }), 0);
    ASSERT_TRUE(p.microApply(MicroEdit{ { 256, 0, 0 }, { 257, 1, 1 } }).ok); // one bit of cell (16,0,0), section {1,0,0}
    MicroSectionInput in;
    EXPECT_FALSE(p.microSnapshot({ 0, 0, 0 }, nullptr, in)) << "no cell of that section holds bits";
    ASSERT_TRUE(p.microApply(MicroEdit{ { 240, 16, 16 }, { 241, 17, 17 } }).ok); // one bit of cell (15,1,1)
    ASSERT_TRUE(p.microSnapshot({ 0, 0, 0 }, nullptr, in));
    EXPECT_TRUE(in.key == (Int3{ 0, 0, 0 }));
    EXPECT_TRUE(in.cells.count({ 15, 1, 1 }) == 1);
    EXPECT_TRUE(in.cells.count({ 16, 0, 0 }) == 1) << "the ring around the section is copied too";
    EXPECT_TRUE(in.masks.count({ 15, 0, 0 }) == 1) << "the part in the section";
    EXPECT_EQ((int)in.matColor.size(), BuildMaterialCount());
}

// A bit's face against a neighbouring cell's part is culled only when that part blocks the view: glass is seen through.
TEST(PlotMicroMesh, BitNextToGlassKeepsItsFace) {
  Plot p;
  ASSERT_GE(p.place(Part{ PartType::Cube, { 0, 0, 0 }, 0, 3 }), 0); // build material 3 is "glass"
  ASSERT_GE(p.place(Part{ PartType::Cube, { 2, 0, 0 }, 0, 0 }), 0); // material 0, stone brick: opaque
  ASSERT_STREQ(GetBuildMaterial(3).item, "glass");
  ASSERT_TRUE(p.microApply(MicroEdit{ { 16, 4, 4 }, { 17, 5, 5 } }).ok); // cell (1,0,0), local x 0: touches the glass cube
  ASSERT_TRUE(p.microApply(MicroEdit{ { 31, 4, 4 }, { 32, 5, 5 } }).ok); // cell (1,0,0), local x 15: touches the stone cube
  MicroSectionInput in; ASSERT_TRUE(p.microSnapshot({ 0, 0, 0 }, nullptr, in));
  EXPECT_TRUE(in.masks.count({ 0, 0, 0 }) == 0) << "glass does not cull";
  EXPECT_TRUE(in.masks.count({ 2, 0, 0 }) == 1) << "stone does";
  MicroSectionMesh out; MicroSection_Mesh(in, out);
  EXPECT_EQ(out.triangles(), 22) << "two single bits = 12 quads, minus the one face against the stone cube";
}

// ---- (#3405 M15) Plot::raycastFine ----

// A ray misses a single stud when it passes beside it.
TEST(PlotRay, PassesEmptyBits) {
    Plot p;
    p.east = { 1, 0, 0 };
    p.up = { 0, 1, 0 };
    p.north = { 0, 0, 1 };
    p.origin = DVec3(0, 0, 0);
    ASSERT_TRUE(p.microApply(MicroEdit{ { 4, 4, 0 }, { 5, 5, 1 } }).ok);
    Plot::FineHit hit;
    EXPECT_FALSE(p.raycastFine(DVec3(10.5 / 32.0, 4.5 / 32.0, -1.0), { 0, 0, 1 }, 3.0f, hit)) << "miss: bit x 10";
}

// A ray hits the face of a stud.
TEST(PlotRay, HitsStudFace) {
    Plot p;
    p.east = { 1, 0, 0 };
    p.up = { 0, 1, 0 };
    p.north = { 0, 0, 1 };
    p.origin = DVec3(0, 0, 0);
    ASSERT_TRUE(p.microApply(MicroEdit{ { 4, 4, 0 }, { 5, 5, 1 } }).ok);
    Plot::FineHit hit;
    ASSERT_TRUE(p.raycastFine(DVec3(4.5 / 32.0, 4.5 / 32.0, -1.0), { 0, 0, 1 }, 3.0f, hit));
    EXPECT_TRUE(hit.micro);
    EXPECT_EQ(hit.cell, (Int3{ 0, 0, 0 }));
    EXPECT_EQ(hit.bit, (Int3{ 4, 4, 0 }));
    EXPECT_EQ(hit.face, (Int3{ 0, 0, -1 }));
    EXPECT_NEAR(hit.dist, 1.0f, 0.04f);
}

// A ray hits a part's shape, not its whole cell.
TEST(PlotRay, HitsPaneNotItsCell) {
    Plot p;
    p.east = { 1, 0, 0 };
    p.up = { 0, 1, 0 };
    p.north = { 0, 0, 1 };
    p.origin = DVec3(0, 0, 0);
    const int idx = p.place(Part{ PartType::Slab, { 0, 0, 0 }, 0, 0 });
    ASSERT_GE(idx, 0);
    Plot::FineHit hit;
    ASSERT_TRUE(p.raycastFine(DVec3(0.25, 0.25, 0.25), { 0, -1, 0 }, 2.0f, hit)) << "hits the slab's top";
    EXPECT_FALSE(hit.micro);
    EXPECT_GE(hit.part, 0);
    EXPECT_NEAR(hit.dist, 0.25 - 8.0 / 32.0, 0.04f);
    EXPECT_FALSE(p.raycastFine(DVec3(-1.0, 12.5 / 32.0, 0.25), { 1, 0, 0 }, 3.0f, hit)) << "passes through the empty half";
}

// ---- (#3405 M12) the cached under-roof sky probe of a micro cell ----

// Bits in one cell probe the sky above it once: the cache holds the answer, and a second bit in the same cell (which does
// not shade) reads it back without another probe.
TEST(MicroSky, MicroEditsDoNotReprobe) {
    Plot p;
    ASSERT_TRUE(p.microApply(MicroEdit{ { 32, 0, 32 }, { 33, 1, 33 } }).ok); // one bit of cell (2,0,2)
    MicroSectionInput in;
    ASSERT_TRUE(p.microSnapshot({ 0, 0, 0 }, nullptr, in));
    EXPECT_EQ(p.microProbeCount, 1) << "the cell's one probe";
    ASSERT_TRUE(p.microSnapshot({ 0, 0, 0 }, nullptr, in));
    EXPECT_EQ(p.microProbeCount, 1) << "the second snapshot reads the cache";
    ASSERT_TRUE(p.microApply(MicroEdit{ { 34, 0, 34 }, { 35, 1, 35 } }).ok); // another bit of the same cell
    ASSERT_TRUE(p.microSnapshot({ 0, 0, 0 }, nullptr, in));
    EXPECT_EQ(p.microProbeCount, 1) << "a bit does not shade";
}

// A part over the cell drops its probe: the next snapshot probes again and the cell reads dimmer than the open sky. A part
// in a column 30 cells (15 m) away leaves the cache alone.
TEST(MicroSky, RoofDarkens) {
    gSkyProbes = true; // (#369) the probes are on: RAYLIBGAME_SKY_PROBES=0 turns them off
    Plot p;
    ASSERT_TRUE(p.microApply(MicroEdit{ { 32, 0, 32 }, { 33, 1, 33 } }).ok); // one bit of cell (2,0,2)
    MicroSectionInput in;
    ASSERT_TRUE(p.microSnapshot({ 0, 0, 0 }, nullptr, in));
    ASSERT_EQ(p.microProbeCount, 1);
    ASSERT_GE(p.place(Part{ PartType::Cube, { 2, 3, 2 }, 0, 0 }), 0) << "the roof over the cell";
    EXPECT_TRUE(p.microSkyCache.empty()) << "markDirty dropped the probe of the shaded cell";
    ASSERT_TRUE(p.microSnapshot({ 0, 0, 0 }, nullptr, in));
    EXPECT_EQ(p.microProbeCount, 2);
    ASSERT_TRUE(in.sky.count({ 2, 0, 2 }) == 1); // the cell's own share
    const float underRoof = in.sky[{ 2, 0, 2 }];
    EXPECT_LT(underRoof, 1.0f) << "the roof stops the rays above the cell";
    ASSERT_TRUE(p.microApply(MicroEdit{ { 32, 0, 32 }, { 33, 1, 33 } }).ok); // the probe is back in the cache
    ASSERT_EQ(p.microProbeCount, 2);
    ASSERT_GE(p.place(Part{ PartType::Cube, { 32, 3, 2 }, 0, 0 }), 0) << "a column 30 cells (15 m) away";
    EXPECT_EQ(p.microProbeCount, 2) << "the far column is out of reach";
    ASSERT_TRUE(p.microSnapshot({ 0, 0, 0 }, nullptr, in));
    EXPECT_EQ(p.microProbeCount, 2) << "and leaves the cache untouched";
}

// (#4881) Minimal's sun gate shuts a cell with a block straight up, not one beside a wall (which only dims its sky share).
TEST(MicroSky, SunShutUnderARoofNotBesideAWall) {
    gSkyProbes = true;
    struct Restore { bool was = gSunShutFlags; ~Restore() { gSunShutFlags = was; } } restore;
    gSunShutFlags = true;
    Plot p;
    ASSERT_TRUE(p.microApply(MicroEdit{ { 32, 0, 32 }, { 33, 1, 33 } }).ok); // one bit of cell (2,0,2)
    for (int y = 0; y < 6; ++y)
        for (int z = 0; z < 5; ++z) ASSERT_GE(p.place(Part{ PartType::Cube, { 3, y, z }, 0, 0 }), 0);
    MicroSectionInput in;
    ASSERT_TRUE(p.microSnapshot({ 0, 0, 0 }, nullptr, in));
    EXPECT_LT((in.sky[{ 2, 0, 2 }]), 1.0f) << "the wall hides part of the sky";
    EXPECT_EQ(in.sunShut.count({ 2, 0, 2 }), 0u) << "but not the sun";
    ASSERT_GE(p.place(Part{ PartType::Cube, { 2, 4, 2 }, 0, 0 }), 0);
    ASSERT_TRUE(p.microSnapshot({ 0, 0, 0 }, nullptr, in));
    EXPECT_EQ(in.sunShut.count({ 2, 0, 2 }), 1u);
    MicroSectionMesh mesh;
    MicroSection_Mesh(in, mesh);
    ASSERT_FALSE(mesh.sky.empty());
    EXPECT_FLOAT_EQ(mesh.sky[1], mesh.sky[0] + 2.0f) << "the sun's texcoord carries the flag";
}

// (#3405 M14) collideCells meets the micro bits: a sphere rests on a 2-bit sill, passes beside a rod whose face is out of
// reach, and an empty plot hits nothing.
TEST(PlotMicroCollide, SphereRestsOnSill) {
    Plot p;
    p.east = { 1, 0, 0 }; p.up = { 0, 1, 0 }; p.north = { 0, 0, 1 };
    ASSERT_TRUE(p.microApply(MicroEdit{ { 0, 0, 0 }, { 16, 2, 16 } }).ok); // a floor 2 bits = 0.125 cell high in cell 0,0,0
    Vector3 pos = { 0.5f, 0.325f, 0.5f };
    Vector3 n;
    const bool hit = p.collideCells(pos, 0.3f, n, nullptr, 0.0f);
    EXPECT_TRUE(hit);
    EXPECT_NEAR(pos.y, 0.125f + 0.3f, 1e-3f);
}

TEST(PlotMicroCollide, SpherePassesBesideRod) {
    Plot p;
    p.east = { 1, 0, 0 }; p.up = { 0, 1, 0 }; p.north = { 0, 0, 1 };
    ASSERT_TRUE(p.microApply(MicroEdit{ { 7, 0, 7 }, { 9, 16, 9 }, 1 }).ok); // the rod
    Vector3 pos = { 0.8f, 0.5f, 0.5f };
    Vector3 n;
    // The rod's x face is at 9/16 = 0.5625; the gap 0.2375 is wider than the 0.2 radius.
    EXPECT_FALSE(p.collideCells(pos, 0.2f, n, nullptr, 0.0f));
    EXPECT_EQ(pos.x, 0.8f);
    pos = { 0.7f, 0.5f, 0.5f };
    EXPECT_TRUE(p.collideCells(pos, 0.2f, n, nullptr, 0.0f));
    EXPECT_GT(pos.x, 0.7f) << "pushed out in +x";
}

TEST(PlotMicroCollide, NoBitsNoHit) {
    Plot p;
    p.east = { 1, 0, 0 }; p.up = { 0, 1, 0 }; p.north = { 0, 0, 1 };
    Vector3 pos = { 0.5f, 0.5f, 0.5f };
    Vector3 n;
    EXPECT_FALSE(p.collideCells(pos, 0.3f, n, nullptr, 0.0f));
}
#endif // RAYLIBGAME_UNIT_TESTS
