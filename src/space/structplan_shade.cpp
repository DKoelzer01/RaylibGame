// (#3726) Shade variants: the generator sets Part::tint on walls, plinths and roofs (ruling: a tint per placed part, no
// extra materials). Darker at the base, corners, openings, under roofs and along roof edges; elsewhere two shades in
// smooth clusters.
#include "structplan.h"

#include <algorithm>
#include <array>
#include <map>
#include <utility>
#include <vector>

namespace {

// Tint steps (PartTintFactor: 5 percent each). GUESS values.
struct ShadeRow { SpRole role; uint8_t light, mid, dark; };
constexpr ShadeRow kShades[] = {
    { SpRole::Wall, 0, 1, 3 },
    { SpRole::Plinth, 0, 1, 3 },
    { SpRole::Roof, 0, 1, 3 },
};

using Cells = std::map<std::array<int, 3>, SpRole>; // cell -> role of the part in it

// Is a cell of the box lo..hi (inclusive) one of `roles` (a bit per SpRole)?
bool Any(const Cells& cells, Int3 lo, Int3 hi, unsigned roles) {
    for (int x = lo.x; x <= hi.x; ++x)
        for (int y = lo.y; y <= hi.y; ++y)
            for (int z = lo.z; z <= hi.z; ++z) {
                const auto it = cells.find({ x, y, z });
                if (it != cells.end() && (roles & (1u << (int)it->second))) return true;
            }
    return false;
}

constexpr unsigned Bit(SpRole r) { return 1u << (int)r; }

// A wall or plinth part filling the box lo..hi: at the base, a corner, beside an opening, or under a roof.
bool WallShaded(const Cells& cells, Int3 lo, Int3 hi) {
    if (lo.y < 2) return true; // the ground metre
    if (Any(cells, { lo.x - 1, hi.y + 1, lo.z - 1 }, { hi.x + 1, hi.y + 2, hi.z + 1 }, Bit(SpRole::Roof))) return true;
    const unsigned solid = Bit(SpRole::Wall) | Bit(SpRole::Plinth) | Bit(SpRole::Column);
    const unsigned opening = Bit(SpRole::Window) | Bit(SpRole::Door);
    // The four side faces: -x, +x, -z, +z.
    const std::pair<Int3, Int3> side[4] = {
        { { lo.x - 1, lo.y, lo.z }, { lo.x - 1, hi.y, hi.z } }, { { hi.x + 1, lo.y, lo.z }, { hi.x + 1, hi.y, hi.z } },
        { { lo.x, lo.y, lo.z - 1 }, { hi.x, hi.y, lo.z - 1 } }, { { lo.x, lo.y, hi.z + 1 }, { hi.x, hi.y, hi.z + 1 } } };
    bool wall[4];
    for (int i = 0; i < 4; ++i) {
        if (Any(cells, side[i].first, side[i].second, opening)) return true;
        wall[i] = Any(cells, side[i].first, side[i].second, solid);
    }
    if (wall[0] != wall[1] && wall[2] != wall[3]) return true; // an L corner
    // A hole in the wall line (a doorway): the wall runs on one side, the other is empty with wall above it (a lintel).
    for (int i = 0; i < 4; ++i)
        if (!wall[i] && wall[i ^ 1] && !Any(cells, side[i].first, side[i].second, ~0u)
            && Any(cells, { side[i].first.x, hi.y + 1, side[i].first.z }, { side[i].second.x, hi.y + 4, side[i].second.z }, solid))
            return true;
    return false;
}

// A roof part on the roof's outline: a side neighbour has no roof at this height, one below or one above.
bool RoofEdge(const Cells& cells, Int3 lo, Int3 hi) {
    const unsigned roof = Bit(SpRole::Roof);
    const int y0 = lo.y - 1, y1 = hi.y + 1;
    return !Any(cells, { lo.x - 1, y0, lo.z }, { lo.x - 1, y1, hi.z }, roof) || !Any(cells, { hi.x + 1, y0, lo.z }, { hi.x + 1, y1, hi.z }, roof)
        || !Any(cells, { lo.x, y0, lo.z - 1 }, { hi.x, y1, lo.z - 1 }, roof) || !Any(cells, { lo.x, y0, hi.z + 1 }, { hi.x, y1, hi.z + 1 }, roof);
}

// One in three 4x4x4-cell clusters takes the middle shade.
bool MidCluster(Int3 c, unsigned seed) {
    uint32_t h = seed * 0x9e3779b1u;
    for (int key : { c.x >> 2, c.y >> 2, c.z >> 2 }) { h = (h ^ (uint32_t)key) * 0x85ebca6bu; h ^= h >> 13; }
    return h % 3 == 0;
}

} // namespace

uint8_t StructShade_Tint(SpRole role, bool shaded, bool midCluster) {
    for (const ShadeRow& r : kShades)
        if (r.role == role) return shaded ? r.dark : midCluster ? r.mid : r.light;
    return 0;
}

void StructPlan_Shade(SpBuilt& out, unsigned seed) {
    if (out.roles.size() != out.parts.size()) return; // only the v2 shell records roles
    Cells cells;
    std::vector<std::pair<Int3, Int3>> box(out.parts.size());
    std::vector<std::pair<Int3, CellShape>> fp;
    for (size_t i = 0; i < out.parts.size(); ++i) {
        fp.clear();
        Plot::Footprint(out.parts[i], fp);
        Int3 lo = out.parts[i].origin, hi = lo;
        if (!fp.empty()) lo = hi = fp[0].first;
        for (const auto& c : fp) {
            lo = { std::min(lo.x, c.first.x), std::min(lo.y, c.first.y), std::min(lo.z, c.first.z) };
            hi = { std::max(hi.x, c.first.x), std::max(hi.y, c.first.y), std::max(hi.z, c.first.z) };
            cells[{ c.first.x, c.first.y, c.first.z }] = out.roles[i];
        }
        box[i] = { lo, hi };
    }
    for (size_t i = 0; i < out.parts.size(); ++i) {
        const SpRole role = out.roles[i];
        const auto [lo, hi] = box[i];
        bool shaded = false;
        if (role == SpRole::Wall || role == SpRole::Plinth) shaded = WallShaded(cells, lo, hi);
        else if (role == SpRole::Roof) shaded = RoofEdge(cells, lo, hi);
        out.parts[i].tint = StructShade_Tint(role, shaded, MidCluster(out.parts[i].origin, seed));
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(StructShade, TintByRole) {
    for (SpRole r : { SpRole::Wall, SpRole::Plinth, SpRole::Roof }) {
        EXPECT_EQ(StructShade_Tint(r, false, false), 0);
        EXPECT_EQ(StructShade_Tint(r, false, true), 1);
        EXPECT_EQ(StructShade_Tint(r, true, false), 3);
        EXPECT_EQ(StructShade_Tint(r, true, true), 3);
    }
    for (SpRole r : { SpRole::Trim, SpRole::Window, SpRole::Floor, SpRole::Prop, SpRole::Rubble })
        EXPECT_EQ(StructShade_Tint(r, true, true), 0);
}

// A wall of 1-cell cubes along x with a 1-cell doorway and a lintel, and a corner leg along z.
TEST(StructShade, DarkAtBaseCornerAndDoorway) {
    SpBuilt out;
    auto add = [&out](int x, int y, int z) {
        out.parts.push_back(Part{ PartType::Cube, { x, y, z }, 0, 0 });
        out.roles.push_back(SpRole::Wall);
    };
    for (int y = 0; y < 6; ++y) {
        for (int x = 0; x < 12; ++x)
            if (x != 8 || y >= 4) add(x, y, 0);
        add(0, y, 1);
        add(0, y, 2);
    }
    StructPlan_Shade(out, 1);
    auto tintAt = [&out](int x, int y, int z) {
        for (const Part& p : out.parts)
            if (p.origin == Int3{ x, y, z }) return (int)p.tint;
        return -1;
    };
    EXPECT_EQ(tintAt(4, 0, 0), 3); // base
    EXPECT_EQ(tintAt(0, 3, 0), 3); // corner
    EXPECT_EQ(tintAt(7, 2, 0), 3); // doorway jambs
    EXPECT_EQ(tintAt(9, 2, 0), 3);
    EXPECT_LE(tintAt(4, 3, 0), 1); // the plain face
}

TEST(StructShade, DarkUnderEaves) {
    SpBuilt out;
    auto add = [&out](int x, int y, int z, SpRole role) {
        out.parts.push_back(Part{ PartType::Cube, { x, y, z }, 0, 0 });
        out.roles.push_back(role);
    };
    add(0, 5, 0, SpRole::Wall);   // eave one cell in +x at hi.y+1
    add(1, 6, 0, SpRole::Roof);
    add(10, 5, 0, SpRole::Wall);  // eave one cell in +z at hi.y+1
    add(10, 6, 1, SpRole::Roof);
    add(20, 5, 0, SpRole::Wall);  // roof four cells above: not under it
    add(20, 9, 0, SpRole::Roof);
    add(30, 5, 0, SpRole::Wall);  // roof two cells to the side: beyond the eave
    add(32, 6, 0, SpRole::Roof);
    StructPlan_Shade(out, 1);
    auto tintAt = [&out](int x, int y, int z) {
        for (const Part& p : out.parts)
            if (p.origin == Int3{ x, y, z }) return (int)p.tint;
        return -1;
    };
    EXPECT_EQ(tintAt(0, 5, 0), 3);
    EXPECT_EQ(tintAt(10, 5, 0), 3);
    EXPECT_LE(tintAt(20, 5, 0), 1);
    EXPECT_LE(tintAt(30, 5, 0), 1);
}

TEST(StructShade, BuiltHouseHasShades) {
    SiteBrief brief;
    brief.building = "cottage"; brief.culture = "medieval"; brief.size = "small"; brief.storeys = 1;
    SpBuilt out;
    std::vector<SpIssue> issues;
    ASSERT_TRUE(StructPlan_BuildV2(brief, 3, out, issues));
    ASSERT_EQ(out.parts.size(), out.roles.size());
    int light = 0, dark = 0, darkRoof = 0, plainRoof = 0;
    for (size_t i = 0; i < out.parts.size(); ++i) {
        const int t = out.parts[i].tint;
        if (out.roles[i] == SpRole::Wall) { if (t == 3) ++dark; else ++light; }
        else if (out.roles[i] == SpRole::Roof) { if (t == 3) ++darkRoof; else ++plainRoof; }
        else if (out.roles[i] != SpRole::Plinth) EXPECT_EQ(t, 0) << "part " << i;
    }
    EXPECT_GT(light, 0);
    EXPECT_GT(dark, 0);
    EXPECT_GT(darkRoof, 0);
    EXPECT_GT(plainRoof, 0);
}
#endif
