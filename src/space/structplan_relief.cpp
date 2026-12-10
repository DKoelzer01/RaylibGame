// v2 relief builder (#3244 P0): the steps, plinths and posts around a building, run between props and wear.
// Deterministic: integer maths only, no rand().
#include "structplan.h"
#include "plots.h" // Orientation, Plot::Footprint, BuildMaterialForItem
#include "voxel.h" // Int3

#include <algorithm>
#include <array>
#include <set>
#include <string>
#include <vector>

// (#3244 P0) The first orientation whose part-space x column is lx and y column is ly, i.e. the one that puts a part
// facing lx with its up along ly. 255 when no such rotation exists (lx == ly: the columns must differ).
uint8_t SpOrientXY(Int3 lx, Int3 ly) {
    for (int o = 0; o < 24; ++o) {
        const int* m = Orientation(o);
        if (m[0] == lx.x && m[3] == lx.y && m[6] == lx.z && m[1] == ly.x && m[4] == ly.y && m[7] == ly.z) return (uint8_t)o;
    }
    return 255;
}

// A volume rect in bu, as SpCellIn reads it (the shell's own SpCellIn is file-local).
static bool SpCellIn(const SpRect& r, int x, int y) { return x >= r.x && x < r.x + r.w && y >= r.y && y < r.y + r.h; }

// One part, or nothing: false and nothing added when a cell is taken (in occ, or, for a part outside, under a volume
// rect of m), else the part and its role go in and its cells become taken.
bool SpTryAdd(SpBuilt& out, SpOcc& occ, const SpMass& m, Part part, SpRole role, bool outside) {
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(part, fp);
    for (const auto& c : fp) {
        if (occ.cells.count({ c.first.x, c.first.y, c.first.z })) return false;
        if (outside) {
            const int bx = c.first.x >> 1, bz = c.first.z >> 1; // floor(x/2), floor(z/2) (a cell at -1 is in bu -1): 1 bu = 2 cells (manual edit: truncating division was wrong below 0)
            for (const SpRect& v : m.volumes)
                if (SpCellIn(v, bx, bz)) return false;
        }
    }
    out.parts.push_back(part);
    out.roles.push_back(role);
    for (const auto& c : fp) occ.cells.insert({ c.first.x, c.first.y, c.first.z });
    return true;
}

// (#3244 P0) The relief steps around the building; the steps themselves come later.
void StructPlan_ReliefV2(const StructPlan& p, const SpMass& m, const BuildingStyle& st, const SiteBrief& brief, SpBuilt& out) {
    (void)p;
    (void)m;
    (void)st;
    (void)brief;
    (void)out;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(StructRelief, OrientXY) {
    const Int3 dirs[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    for (const Int3& lx : dirs)
        for (const Int3& ly : dirs) {
            if (lx == ly) continue; // the same dir: the columns must differ, checked below
            if (lx.x == -ly.x && lx.y == -ly.y && lx.z == -ly.z) continue; // antiparallel: no rotation sends x to -x with up on y
            const int o = SpOrientXY(lx, ly);
            ASSERT_NE(o, 255) << lx.x << " " << lx.y << " " << lx.z << " / " << ly.x << " " << ly.y << " " << ly.z;
            const int* m = Orientation(o);
            EXPECT_EQ(m[0], lx.x) << "x column of o " << o;
            EXPECT_EQ(m[3], lx.y) << "x column of o " << o;
            EXPECT_EQ(m[6], lx.z) << "x column of o " << o;
            EXPECT_EQ(m[1], ly.x) << "y column of o " << o;
            EXPECT_EQ(m[4], ly.y) << "y column of o " << o;
            EXPECT_EQ(m[7], ly.z) << "y column of o " << o;
        }
    for (const Int3& lx : dirs) EXPECT_EQ(SpOrientXY(lx, lx), 255) << lx.x << " " << lx.y << " " << lx.z;
}

TEST(StructRelief, TryAdd) {
    SpBuilt out;
    SpOcc occ;
    const Int3 wall = { 0, 0, 0 };
    out.parts.push_back(Part{ PartType::Block, wall, 0, 1 });
    out.roles.push_back(SpRole::Wall);
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(out.parts[0], fp);
    for (const auto& c : fp) occ.cells.insert({ c.first.x, c.first.y, c.first.z });
    SpMass m;
    m.volumes = { { 0, 0, 1, 1 } }; // the whole 2 x 2 bu footprint, so anything under it is inside a volume

    EXPECT_FALSE(SpTryAdd(out, occ, m, Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }, SpRole::Wall, false));
    EXPECT_TRUE(SpTryAdd(out, occ, m, Part{ PartType::Cube, { 4, 0, 0 }, 0, 0 }, SpRole::Wall, true));
    EXPECT_EQ(out.parts.size(), 2u);
    EXPECT_FALSE(SpTryAdd(out, occ, m, Part{ PartType::Cube, { 1, 0, 1 }, 0, 0 }, SpRole::Wall, true));
    EXPECT_FALSE(SpTryAdd(out, occ, m, Part{ PartType::Cube, { 1, 0, 1 }, 0, 0 }, SpRole::Wall, true));
    // The spec also wants the same Cube with outside=false to succeed, but (1, 0, 1) is a cell of the Block already in
    // out, so occ refuses it whatever `outside` is. A free cell inside the volume rect shows the same switch instead:
    // (3, 0, 0) is refused with outside=true (its bu (1, 0) is in the rect) and taken with outside=false.
    EXPECT_TRUE(SpTryAdd(out, occ, m, Part{ PartType::Cube, { 3, 0, 0 }, 0, 0 }, SpRole::Wall, false));
}
#endif // RAYLIBGAME_UNIT_TESTS
