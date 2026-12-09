// v2 roof builder (#3244 E9): roof parts (role Roof) on each volume.
// Deterministic: integer maths only, no rand().
#include "structplan.h"
#include "voxel.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <set>
#include <string>
#include <vector>

namespace {
using Key = std::array<int, 4>;
using Seen = std::set<Key>;

uint8_t RoofMaterial(const BuildingStyle& st, bool wall) {
    return (uint8_t)std::max(0, BuildMaterialForItem(wall ? st.palette.wall.c_str() : st.palette.roof.c_str()));
}

uint8_t SlopeOrientFacing(int dx, int dz) {
    for (int o = 0; o < 24; ++o) {
        const int* m = Orientation(o);
        if (m[2] == dx && m[5] == 0 && m[8] == dz && m[1] == 0 && m[4] == 1 && m[7] == 0) return (uint8_t)o;
    }
    return 0;
}

// The origin that puts part t (orientation o) with its footprint's min corner at boxMin.
Int3 PlaceInBox(PartType t, uint8_t o, Int3 boxMin) {
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(Part{ t, { 0, 0, 0 }, o, 0 }, fp);
    int minX = fp[0].first.x, minY = fp[0].first.y, minZ = fp[0].first.z;
    for (const auto& c : fp) {
        minX = std::min(minX, c.first.x);
        minY = std::min(minY, c.first.y);
        minZ = std::min(minZ, c.first.z);
    }
    return { boxMin.x - minX, boxMin.y - minY, boxMin.z - minZ };
}

bool AddPart(SpBuilt& out, Seen& seen, PartType t, Int3 origin, uint8_t o, uint8_t mat) {
    if (!seen.insert(Key{ (int)t, origin.x, origin.y, origin.z }).second) return false;
    out.parts.push_back(Part{ t, origin, o, mat });
    out.roles.push_back(SpRole::Roof);
    return true;
}

// A volume seen in roof axes: a runs along the ridge (the longer side), c across it (the span, rising from the eaves).
struct RoofAxes {
    bool alongX = true; // a = world x, c = world z; else a = world z, c = world x
    int a0 = 0, aLen = 0, c0 = 0, s = 0; // cells: a in [a0, a0+aLen), c in [c0, c0+2s); s = span in bu
    explicit RoofAxes(const SpRect& V) {
        alongX = V.w >= V.h;
        a0 = 2 * (alongX ? V.x : V.y);
        aLen = 2 * (alongX ? V.w : V.h);
        c0 = 2 * (alongX ? V.y : V.x);
        s = alongX ? V.h : V.w;
    }
    Int3 World(int a, int y, int c) const { return alongX ? Int3{ a, y, c } : Int3{ c, y, a }; }
};

// A Slope2 whose 2x2x2 box starts at (a, y, c) in roof axes, facing dc (-1 or +1) across the span (its low side).
void AddSlope(SpBuilt& out, Seen& seen, const RoofAxes& R, int a, int y, int c, int dc, uint8_t mat) {
    const uint8_t o = R.alongX ? SlopeOrientFacing(0, dc) : SlopeOrientFacing(dc, 0);
    const Int3 origin = PlaceInBox(PartType::Slope2, o, R.World(a, y, c));
    if (AddPart(out, seen, PartType::Slope2, origin, o, mat)) return;
    // A turned Slope2's origin lies in the next box, so it can meet the origin of a neighbouring volume's Slope2: the
    // same wedge then goes in as single cells (Cube for the whole cells, Slope for the cut ones: the same planes).
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(Part{ PartType::Slope2, origin, o, mat }, fp);
    for (const auto& cell : fp) {
        if (!cell.second.full && AddPart(out, seen, PartType::Slope, PlaceInBox(PartType::Slope, o, cell.first), o, mat)) continue;
        AddPart(out, seen, PartType::Cube, cell.first, 0, mat);
    }
}

void FlatStub(SpBuilt& out, Seen& seen, const SpRect& V, int b, uint8_t roofM) {
    for (int i = 0; i < V.w; ++i)
        for (int j = 0; j < V.h; ++j) AddPart(out, seen, PartType::Slab2, Int3{ 2 * V.x + 2 * i, b, 2 * V.y + 2 * j }, 0, roofM);
}

// Slope rows rise from both eaves to the ridge over the full length; an odd span gets a Slab2 ridge row. Each gable
// end (the first and last 2-cell column along a) is a Block triangle under the slopes, in the wall material.
void Gable(SpBuilt& out, Seen& seen, const SpRect& V, int b, uint8_t roofM, uint8_t wallM) {
    const RoofAxes R(V);
    const int rows = R.s / 2;
    const int cFar = R.c0 + 2 * R.s;
    for (int a = R.a0; a < R.a0 + R.aLen; a += 2) {
        for (int r = 0; r < rows; ++r) {
            AddSlope(out, seen, R, a, b + 2 * r, R.c0 + 2 * r, -1, roofM);
            AddSlope(out, seen, R, a, b + 2 * r, cFar - 2 * r - 2, 1, roofM);
        }
        if (R.s % 2 == 1) AddPart(out, seen, PartType::Slab2, R.World(a, b + 2 * rows, R.c0 + 2 * rows), 0, roofM);
    }
    // Under the slope at bu row r (from the near eave) the cells y in [b, b+2r) are free: r Blocks; the middle row of
    // an odd span has rows Blocks under its ridge slab.
    for (int a : { R.a0, R.a0 + R.aLen - 2 }) {
        for (int r = 0; r < R.s; ++r) {
            const int n = std::min(r, R.s - 1 - r);
            for (int k = 0; k < n; ++k) AddPart(out, seen, PartType::Block, R.World(a, b + 2 * k, R.c0 + 2 * r), 0, wallM);
        }
        if (R.aLen == 2) break; // one column: both ends are the same
    }
}

// One slope plane rising from the c0 eave, at most 12 cells; past that a Slab2 deck at the top.
void Shed(SpBuilt& out, Seen& seen, const SpRect& V, int b, uint8_t roofM) {
    const RoofAxes R(V);
    const int rows = std::min(R.s, 6);
    for (int a = R.a0; a < R.a0 + R.aLen; a += 2) {
        for (int r = 0; r < rows; ++r) AddSlope(out, seen, R, a, b + 2 * r, R.c0 + 2 * r, -1, roofM);
        for (int r = rows; r < R.s; ++r) AddPart(out, seen, PartType::Slab2, R.World(a, b + 2 * rows - 1, R.c0 + 2 * r), 0, roofM);
    }
}

// 1 + the highest footprint cell of the Wall-role parts inside V's cells; -1 if there are none.
int WallTopBase(const SpBuilt& out, const SpRect& V) {
    int top = -1;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (size_t i = 0; i < out.parts.size() && i < out.roles.size(); ++i) {
        if (out.roles[i] != SpRole::Wall) continue;
        fp.clear();
        Plot::Footprint(out.parts[i], fp);
        for (const auto& c : fp)
            if (c.first.x >= 2 * V.x && c.first.x < 2 * (V.x + V.w) && c.first.z >= 2 * V.y && c.first.z < 2 * (V.y + V.h))
                top = std::max(top, c.first.y);
    }
    return top < 0 ? -1 : top + 1;
}
} // namespace

void StructPlan_BuildRoofV2(const StructPlan& p, const SpMass& m, const BuildingStyle& st, unsigned seed, SpBuilt& out) {
    (void)seed;
    const uint8_t roofM = RoofMaterial(st, false);
    const uint8_t wallM = RoofMaterial(st, true);
    // Roof bases from the walls, before any roof part is added.
    std::vector<int> base(m.volumes.size(), 0);
    for (size_t v = 0; v < m.volumes.size(); ++v) {
        const int wb = WallTopBase(out, m.volumes[v]);
        base[v] = wb >= 0 ? wb : m.storeys[v] * st.storeyCells;
    }
    Seen seen;
    for (const Part& part : out.parts) seen.insert({ (int)part.type, part.origin.x, part.origin.y, part.origin.z });
    for (size_t v = 0; v < m.volumes.size(); ++v) {
        if (m.kinds[v] == "porch") continue;
        const SpRect V = m.volumes[v];
        const int s = std::min(V.w, V.h);
        const int b = base[v];
        std::string kind = p.roofV2;
        if (kind != "gable" && kind != "shed" && kind != "hip" && kind != "cone" && kind != "flat" && kind != "sawtooth") kind = "gable";
        if (s > 12 && (kind == "gable" || kind == "hip" || kind == "cone")) kind = "flat";
        if (s < 2) kind = "flat";
        if (kind == "shed") Shed(out, seen, V, b, roofM);
        else if (kind == "flat") FlatStub(out, seen, V, b, roofM);
        else Gable(out, seen, V, b, roofM, wallM); // gable; hip, cone and sawtooth fall back to gable for now
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
void CheckRoof(const SpBuilt& out, int b, int W, int H) {
    ASSERT_EQ(out.roles.size(), out.parts.size());
    std::set<std::pair<int, int>> covered;
    for (size_t i = 0; i < out.parts.size(); ++i) {
        if (out.roles[i] != SpRole::Roof) continue;
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(out.parts[i], fp);
        for (const auto& c : fp) {
            EXPECT_GE(c.first.y, b);
            EXPECT_GE(c.first.x, 0);
            EXPECT_LT(c.first.x, W);
            EXPECT_GE(c.first.z, 0);
            EXPECT_LT(c.first.z, H);
            covered.insert({ c.first.x, c.first.z });
        }
        EXPECT_LE(out.parts[i].origin.y - b, 12);
    }
    for (int x = 0; x < W; ++x)
        for (int z = 0; z < H; ++z) EXPECT_EQ(covered.count({ x, z }), 1u);
    std::vector<std::array<int, 5>> keys;
    for (const Part& part : out.parts) keys.push_back({ (int)part.type, part.origin.x, part.origin.y, part.origin.z, part.orient });
    std::sort(keys.begin(), keys.end());
    for (size_t i = 1; i < keys.size(); ++i) EXPECT_TRUE(keys[i - 1] != keys[i]);
}

// No two roof parts hold the same cell (the gable-end Blocks stay under the slopes).
void CheckNoSharedCells(const SpBuilt& out) {
    std::set<std::array<int, 3>> cells;
    for (size_t i = 0; i < out.parts.size(); ++i) {
        if (out.roles[i] != SpRole::Roof) continue;
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(out.parts[i], fp);
        for (const auto& c : fp) EXPECT_TRUE(cells.insert({ c.first.x, c.first.y, c.first.z }).second) << c.first.x << "," << c.first.y << "," << c.first.z;
    }
}

const BuildingStyle* CottageStyle() {
    const StructKind* k = StructKind_Get("cottage");
    if (k == nullptr) return nullptr;
    for (const std::string& culture : k->cultures)
        if (const BuildingStyle* st = StructStyle_Get(culture)) return st;
    return nullptr;
}
} // namespace

TEST(StructRoof, SlopeOrientFacing) {
    for (std::array<int, 2> d : { std::array<int, 2>{1, 0}, std::array<int, 2>{-1, 0}, std::array<int, 2>{0, 1}, std::array<int, 2>{0, -1} }) {
        const int dx = d[0], dz = d[1];
        const int o = SlopeOrientFacing(dx, dz);
        ASSERT_GE(o, 0);
        ASSERT_LT(o, 24);
        const int* m = Orientation(o);
        ASSERT_EQ(m[1], 0);
        ASSERT_EQ(m[4], 1);
        ASSERT_EQ(m[7], 0);
        ASSERT_EQ(m[2], dx);
        ASSERT_EQ(m[5], 0);
        ASSERT_EQ(m[8], dz);
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(Part{ PartType::Slope2, { 0, 0, 0 }, (uint8_t)o, 0 }, fp);
        ASSERT_EQ(fp.size(), 6);
        int full = 0, SFx = 0, SFz = 0, SAx = 0, SAz = 0;
        for (const auto& c : fp) {
            SAx += c.first.x;
            SAz += c.first.z;
            if (c.second.full) {
                ++full;
                SFx += c.first.x;
                SFz += c.first.z;
            }
        }
        ASSERT_EQ(full, 2);
        ASSERT_LT(dx * (3 * SFx - SAx) + dz * (3 * SFz - SAz), 0);
    }
}

TEST(StructRoof, GableCoversTop) {
    const StructKind* k = StructKind_Get("cottage");
    ASSERT_TRUE(k != nullptr);
    const BuildingStyle* st = nullptr;
    for (const std::string& culture : k->cultures) {
        st = StructStyle_Get(culture);
        if (st != nullptr) break;
    }
    ASSERT_TRUE(st != nullptr);
    StructPlan p;
    p.building = "cottage";
    p.culture = st->culture;
    p.storeys = 1;
    p.roofV2 = "gable";
    SpMass m;
    m.volumes = { { 0, 0, 8, 6 } };
    m.w = 8;
    m.h = 6;
    m.storeys = { 1 };
    m.kinds = { "main" };
    SpBuilt out;
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    CheckRoof(out, st->storeyCells, 16, 12);
}

TEST(StructRoof, ShedCoversTop) {
    const StructKind* k = StructKind_Get("cottage");
    ASSERT_TRUE(k != nullptr);
    const BuildingStyle* st = nullptr;
    for (const std::string& culture : k->cultures) {
        st = StructStyle_Get(culture);
        if (st != nullptr) break;
    }
    ASSERT_TRUE(st != nullptr);
    StructPlan p;
    p.building = "cottage";
    p.culture = st->culture;
    p.storeys = 1;
    p.roofV2 = "shed";
    SpMass m;
    m.volumes = { { 0, 0, 8, 6 } };
    m.w = 8;
    m.h = 6;
    m.storeys = { 1 };
    m.kinds = { "main" };
    SpBuilt out;
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    CheckRoof(out, st->storeyCells, 16, 12);
}

// Deeper than wide (the ridge runs along z), odd spans (a Slab2 ridge row): gable and shed still cover the top, and no
// two roof parts share a cell.
TEST(StructRoof, OddSpanAlongZ) {
    const BuildingStyle* st = CottageStyle();
    ASSERT_TRUE(st != nullptr);
    for (const char* kind : { "gable", "shed", "hip", "flat" })
        for (std::array<int, 2> wh : { std::array<int, 2>{ 5, 9 }, std::array<int, 2>{ 7, 4 }, std::array<int, 2>{ 2, 3 }, std::array<int, 2>{ 3, 3 } }) {
            StructPlan p;
            p.building = "cottage";
            p.culture = st->culture;
            p.storeys = 1;
            p.roofV2 = kind;
            SpMass m;
            m.volumes = { { 0, 0, wh[0], wh[1] } };
            m.w = wh[0];
            m.h = wh[1];
            m.storeys = { 1 };
            m.kinds = { "main" };
            SpBuilt out;
            StructPlan_BuildRoofV2(p, m, *st, 0, out);
            SCOPED_TRACE(std::string(kind) + " " + std::to_string(wh[0]) + "x" + std::to_string(wh[1]));
            CheckRoof(out, st->storeyCells, 2 * wh[0], 2 * wh[1]);
            CheckNoSharedCells(out);
        }
}

// Two volumes side by side (an L or a wing): a turned Slope2's origin lies in the next box, so the two roofs can meet at
// one origin; both tops stay covered, with no type+origin twice and no shared cell.
TEST(StructRoof, AdjacentVolumes) {
    const BuildingStyle* st = CottageStyle();
    ASSERT_TRUE(st != nullptr);
    const std::array<SpRect, 2> pairs[] = {
        { SpRect{ 0, 0, 4, 4 }, SpRect{ 4, 0, 4, 6 } }, { SpRect{ 0, 0, 6, 4 }, SpRect{ 0, 4, 4, 5 } },
        { SpRect{ 0, 2, 4, 4 }, SpRect{ 4, 0, 3, 8 } }, { SpRect{ 0, 0, 5, 3 }, SpRect{ 5, 0, 6, 3 } },
        { SpRect{ 0, 0, 3, 6 }, SpRect{ 3, 1, 6, 4 } }, { SpRect{ 2, 0, 4, 4 }, SpRect{ 0, 4, 8, 4 } },
    };
    for (const char* kind : { "gable", "shed" })
        for (const auto& pr : pairs) {
            StructPlan p;
            p.building = "cottage";
            p.culture = st->culture;
            p.storeys = 1;
            p.roofV2 = kind;
            SpMass m;
            m.volumes = { pr[0], pr[1] };
            m.w = std::max(pr[0].x + pr[0].w, pr[1].x + pr[1].w);
            m.h = std::max(pr[0].y + pr[0].h, pr[1].y + pr[1].h);
            m.storeys = { 1, 1 };
            m.kinds = { "main", "wing" };
            SpBuilt out;
            StructPlan_BuildRoofV2(p, m, *st, 0, out);
            SCOPED_TRACE(std::string(kind) + " pair at " + std::to_string(pr[1].x) + "," + std::to_string(pr[1].y));
            CheckNoSharedCells(out);
            std::set<std::pair<int, int>> covered;
            std::vector<std::pair<Int3, CellShape>> fp;
            for (const Part& part : out.parts) {
                fp.clear();
                Plot::Footprint(part, fp);
                for (const auto& c : fp) covered.insert({ c.first.x, c.first.z });
            }
            for (const SpRect& V : pr)
                for (int x = 2 * V.x; x < 2 * (V.x + V.w); ++x)
                    for (int z = 2 * V.y; z < 2 * (V.y + V.h); ++z) EXPECT_EQ(covered.count({ x, z }), 1u) << x << "," << z;
            std::set<Key> keys;
            for (const Part& part : out.parts) EXPECT_TRUE(keys.insert(Key{ (int)part.type, part.origin.x, part.origin.y, part.origin.z }).second);
        }
}

// Through the shell: every roof part on a volume sits above that volume's walls, and each volume's top is covered.
TEST(StructRoof, RoofAboveWalls) {
    for (const char* kindName : { "cottage", "hall", "workshop" }) {
        const StructKind* k = StructKind_Get(kindName);
        ASSERT_TRUE(k != nullptr) << kindName;
        for (const std::string& culture : k->cultures) {
            const BuildingStyle* st = StructStyle_Get(culture);
            if (st == nullptr) continue;
            for (int storeys = k->storeysMin; storeys <= k->storeysMax; ++storeys)
                for (unsigned seed = 0; seed < 20; ++seed) {
                    SiteBrief brief;
                    brief.building = kindName; brief.culture = culture; brief.size = "small"; brief.storeys = storeys;
                    StructPlan p; std::string err;
                    ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;
                    const SpMass m = StructPlan_Mass(p, seed);
                    const SpLayout L = StructPlan_LayoutV2(p, m, seed);
                    std::vector<SpDoor> doors; std::vector<SpIssue> issues;
                    StructPlan_DoorsV2(p, m, L, doors, issues);
                    SpBuilt out;
                    ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));
                    ASSERT_EQ(out.roles.size(), out.parts.size());
                    for (size_t v = 0; v < m.volumes.size(); ++v) {
                        if (m.kinds[v] == "porch") continue;
                        const SpRect& V = m.volumes[v];
                        auto inV = [&](const Int3& c) { return c.x >= 2 * V.x && c.x < 2 * (V.x + V.w) && c.z >= 2 * V.y && c.z < 2 * (V.y + V.h); };
                        int wallTop = -1;
                        std::set<std::pair<int, int>> covered;
                        std::vector<std::pair<Int3, CellShape>> fp;
                        for (size_t j = 0; j < out.parts.size(); ++j) {
                            fp.clear();
                            Plot::Footprint(out.parts[j], fp);
                            for (const auto& c : fp) {
                                if (!inV(c.first)) continue;
                                if (out.roles[j] == SpRole::Wall) wallTop = std::max(wallTop, c.first.y);
                            }
                        }
                        for (size_t j = 0; j < out.parts.size(); ++j) {
                            if (out.roles[j] != SpRole::Roof) continue;
                            fp.clear();
                            Plot::Footprint(out.parts[j], fp);
                            for (const auto& c : fp) {
                                if (!inV(c.first)) continue;
                                EXPECT_GT(c.first.y, wallTop) << kindName << " " << culture << " seed " << seed << " vol " << v;
                                covered.insert({ c.first.x, c.first.z });
                            }
                        }
                        EXPECT_EQ((int)covered.size(), 4 * V.w * V.h) << kindName << " " << culture << " seed " << seed << " vol " << v;
                    }
                }
        }
    }
}
#endif
