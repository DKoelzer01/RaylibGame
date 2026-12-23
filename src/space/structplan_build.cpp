#include "structplan.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <set>
#include <string>
#include <vector>

// Structure shell (#3159 phase A): the walls, door/gate gaps, ladders, slabs and flat roof of a StructPlan.
// Cells: a Block is 2x2x2 cells (1 m); a room rect is in block units (bu), 1 bu = 2 cells, so a rect of w bu is 2w cells.
// Storey k starts at cell y = 6k: 3 m per storey, 1.5 m of it wall, wall, wall.

namespace {

// Same two lines as structures.cpp: the shell's randomness is the plan's own name, so it never moves.
uint32_t Hash(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdull; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ull; x ^= x >> 33;
    return (uint32_t)x;
}
float Unit(uint32_t& s) { s = Hash(s + 0x9e3779b97f4a7c15ull); return (s >> 8) * (1.0f / 16777216.0f); }

constexpr int kStorey = 6; // cells per storey (3 m)

bool SpPlaced(const SpRect& r) { return r.w > 0 && r.h > 0; }

int SpRoomIndex(const StructPlan& p, const std::string& id) {
    for (int i = 0; i < (int)p.rooms.size(); i++)
        if (p.rooms[i].id == id) return i;
    return -1;
}

// The room's outer cell box from its rect: cells x in [2R.x, 2R.x + 2R.w), z in [2R.y, 2R.y + 2R.h).
bool SpInCells(const SpRect& R, int x, int z) {
    return x >= 2 * R.x && x < 2 * R.x + 2 * R.w && z >= 2 * R.y && z < 2 * R.y + 2 * R.h;
}
// The outer 1-bu ring: a wall bu, the rest interior.
bool SpRingBu(const SpRect& R, int bx, int by) {
    const bool edge = bx == R.x || bx == R.x + R.w - 1 || by == R.y || by == R.y + R.h - 1;
    return edge && bx >= R.x && bx < R.x + R.w && by >= R.y && by < R.y + R.h;
}

// The orientation whose local +x points along `dir` (a unit step), or 0 when none does.
int SpOrientX(const Int3& dir) {
    for (int o = 0; o < 24; o++) {
        const int* m = Orientation(o);
        if (m[0] == dir.x && m[3] == dir.y && m[6] == dir.z) return o;
    }
    return 0;
}

// The first orientation whose local +x is perpendicular to the wall: a vertical wall line runs along z, so its gate
// faces +-x; a horizontal one runs along x, so its gate faces +-z.
int SpOrientGate(bool vertical) {
    const Int3 want[2] = { vertical ? Int3{ 1, 0, 0 } : Int3{ 0, 0, 1 }, vertical ? Int3{ -1, 0, 0 } : Int3{ 0, 0, -1 } };
    for (int o = 0; o < 24; o++) {
        const int* m = Orientation(o);
        const Int3 x = { m[0], m[3], m[6] };
        for (const Int3& w : want) if (x.x == w.x && x.y == w.y && x.z == w.z) return o;
    }
    return 0;
}

} // anonymous namespace
bool StructPlan_BuildShell(const StructPlan& p, const SpLayout& L, SpBuilt& out) {
    uint32_t h = 2166136261u;
    for (char c : p.name) h = (h ^ (uint32_t)(unsigned char)c) * 16777619u;
    const uint8_t wallM = (uint8_t)std::max(0, BuildMaterialForItem(p.wallMat.c_str()));
    const uint8_t floorM = (uint8_t)std::max(0, BuildMaterialForItem(p.floorMat.c_str()));
    out.floorMat = floorM; // (#3979)

    // One Block per (floor, wall bu) at each of the storey's three levels; two rooms sharing a wall bu would
    // otherwise build the same wall twice.
    std::set<std::pair<int, std::pair<int, int>>> walls;
    for (int i = 0; i < (int)p.rooms.size(); i++) {
        const SpRect& R = L.rooms[i];
        if (!SpPlaced(R)) continue;
        const int k = p.rooms[i].floor;
        for (int by = R.y; by < R.y + R.h; by++)
            for (int bx = R.x; bx < R.x + R.w; bx++) {
                if (!SpRingBu(R, bx, by)) continue;
                if (!walls.insert({ k, { bx, by } }).second) continue;
                for (int lv = 0; lv < 3; lv++)
                    out.parts.push_back(Part{ PartType::Block, { 2 * bx, k * kStorey + 2 * lv, 2 * by }, 0, wallM });
            }
    }

    // Door and gate gaps: the wall blocks standing in the gap are pulled back out, one SpDoor per placed room the
    // link touches.
    for (const SpLink& lnk : p.links) {
        if (lnk.type != SpLinkType::Door && lnk.type != SpLinkType::Gate) continue;
        const int ai = SpRoomIndex(p, lnk.a), bi = SpRoomIndex(p, lnk.b);
        const bool aOut = lnk.a == "outside", bOut = lnk.b == "outside";
        if ((aOut && bOut) || (!aOut && !bOut && (ai < 0 || bi < 0))) continue;
        if (!aOut && !SpPlaced(L.rooms[ai])) continue;
        if (!bOut && !SpPlaced(L.rooms[bi])) continue;
        const SpRect& A = aOut ? L.rooms[bi] : L.rooms[ai]; // the rect the gap is cut in
        const SpRect& B = aOut ? L.rooms[ai] : L.rooms[bi]; // the other end, when there is one
        const int k = p.rooms[aOut ? bi : ai].floor;
        int gx = 0, gy = 0;    // the gap's wall bu
        bool vertical = false; // the wall line runs along z
        int lo = 0, hi = 0;    // the overlap along the wall line, bu
        if (aOut || bOut) {
            // Outside: one side of the rect, the whole of that side's length, the gap somewhere along it.
            // 0 -x, 1 +x, 2 -y, 3 +y: a hashed start, then the first side not shared with a placed room on the same
            // floor (a door there would open into the neighbour's wall, not outside)
            const int ri = aOut ? bi : ai;
            const auto shared = [&](int s) {
                for (int j = 0; j < (int)p.rooms.size(); j++) {
                    if (j == ri || p.rooms[j].floor != k || !SpPlaced(L.rooms[j])) continue;
                    const SpRect& R = L.rooms[j];
                    const bool ovY = std::min(A.y + A.h, R.y + R.h) > std::max(A.y, R.y);
                    const bool ovX = std::min(A.x + A.w, R.x + R.w) > std::max(A.x, R.x);
                    if ((s == 0 && R.x + R.w == A.x && ovY) || (s == 1 && R.x == A.x + A.w && ovY) ||
                        (s == 2 && R.y + R.h == A.y && ovX) || (s == 3 && R.y == A.y + A.h && ovX)) return true;
                }
                return false;
            };
            int side = (int)((uint32_t)(Unit(h) * 4) % 4);
            for (int tries = 0; tries < 4 && shared(side); tries++) side = (side + 1) % 4;
            vertical = side == 0 || side == 1;
            const int len = vertical ? A.h : A.w;
            const int start = vertical ? A.y : A.x;
            // the ring column (x for a +-x side) or row (y for a +-y side) of that side: across the along axis
            const int at = side == 0 ? A.x : side == 1 ? A.x + A.w - 1 : side == 2 ? A.y : A.y + A.h - 1;
            lo = start; hi = start + len;
            const int along = len <= 2 ? start + len / 2 : start + 1 + (int)((uint32_t)(Unit(h) * (uint32_t)(len - 2)) % (uint32_t)(len - 2));
            gx = vertical ? at : along;
            gy = vertical ? along : at;
        } else if (B.x == A.x + A.w) { vertical = true; gx = A.x + A.w - 1; lo = std::max(A.y, B.y); hi = std::min(A.y + A.h, B.y + B.h); }
        else if (B.x + B.w == A.x) { vertical = true; gx = A.x; lo = std::max(A.y, B.y); hi = std::min(A.y + A.h, B.y + B.h); }
        else if (B.y == A.y + A.h) { vertical = false; gy = A.y + A.h - 1; lo = std::max(A.x, B.x); hi = std::min(A.x + A.w, B.x + B.w); }
        else if (B.y + B.h == A.y) { vertical = false; gy = A.y; lo = std::max(A.x, B.x); hi = std::min(A.x + A.w, B.x + B.w); }
        else continue; // the rects do not share a wall line: no gap to cut
        if (hi <= lo) continue;
        // Room-room: the gap bu along the shared overlap, by the same rule as an outside wall.
        int across = 0; // the layout abuts rooms, so a shared wall is two bu thick: the step into B's ring column
        if (!aOut && !bOut) {
            const int len = hi - lo;
            const int along = len <= 2 ? lo + len / 2 : lo + 1 + (int)((uint32_t)(Unit(h) * (uint32_t)(len - 2)) % (uint32_t)(len - 2));
            if (vertical) { gy = along; across = B.x == A.x + A.w ? 1 : -1; }
            else          { gx = along; across = B.y == A.y + A.h ? 1 : -1; }
        }
        // The gap: the wall blocks standing in it (A's ring bu and, between rooms, B's behind it) at the two walkable
        // levels are pulled out.
        for (int t = 0; t <= (across != 0 ? 1 : 0); t++) {
            const int bx = gx + (vertical ? t * across : 0), by = gy + (vertical ? 0 : t * across);
            for (int lv = 0; lv < 2; lv++) {
                const int y = k * kStorey + 2 * lv;
                out.parts.erase(std::remove_if(out.parts.begin(), out.parts.end(), [bx, y, by](const Part& q) {
                    return q.type == PartType::Block && q.origin.x == 2 * bx && q.origin.y == y && q.origin.z == 2 * by;
                }), out.parts.end());
            }
        }
        if (lnk.type == SpLinkType::Gate) { // a gate swings in the gap, one leaf per level, across the wall
            const int orient = SpOrientGate(vertical);
            for (int lv = 0; lv < 2; lv++)
                out.parts.push_back(Part{ PartType::Gate, { 2 * gx, k * kStorey + 2 * lv, 2 * gy }, (uint8_t)orient, 0 });
        }
        if (!aOut) out.doors.push_back(SpDoor{ ai, gx, gy });
        if (!bOut) out.doors.push_back(SpDoor{ bi, gx, gy });
    }

    // Ladders: from the lower room up through the upper one's cell rect, standing against a wall cell of the lower
    // room so the column can be reached from the floor below.
    for (const SpLink& lnk : p.links) {
        if (lnk.type != SpLinkType::Ladder) continue;
        const int ai = SpRoomIndex(p, lnk.a), bi = SpRoomIndex(p, lnk.b);
        if (ai < 0 || bi < 0 || !SpPlaced(L.rooms[ai]) || !SpPlaced(L.rooms[bi])) continue;
        const int k = p.rooms[ai].floor;
        if (p.rooms[bi].floor != k + 1) continue;
        const SpRect& A = L.rooms[ai];
        const SpRect& B = L.rooms[bi];
        // Candidates: the lower room's interior cells inside the upper room's cell rect that touch its ring.
        std::vector<Int3> cand;
        for (int z = 2 * A.y + 2; z < 2 * A.y + 2 * A.h - 2; z++)
            for (int x = 2 * A.x + 2; x < 2 * A.x + 2 * A.w - 2; x++) {
                if (!SpInCells(B, x, z)) continue;
                const Int3 step[4] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, 0, -1 }, { 0, 0, 1 } }; // one cell: the 4 face neighbours
                bool nearRing = false;
                for (const Int3& s : step)
                    if (SpRingBu(A, (x + s.x) / 2, (z + s.z) / 2)) { nearRing = true; break; }
                if (nearRing) cand.push_back(Int3{ x, 0, z });
            }
        if (cand.empty()) continue; // no cell of the lower room lies under the upper one: no ladder
        const Int3 cell = cand[(uint32_t)(Unit(h) * (uint32_t)cand.size()) % (uint32_t)cand.size()];
        const Int3 step[4] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, 0, -1 }, { 0, 0, 1 } }; // one cell: the 4 face neighbours
        Int3 to = step[0];
        for (const Int3& s : step) if (SpRingBu(A, (cell.x + s.x) / 2, (cell.z + s.z) / 2)) { to = s; break; }
        const int orient = SpOrientX(to); // the ladder leans on the wall it faces
        const int y0 = k * kStorey + 1, y1 = k * kStorey + 6; // the run: 5 cells of climbing, one of them the floor above
        for (int y = y0; y <= y1; y++)
            out.parts.push_back(Part{ PartType::Ladder, { cell.x, y, cell.z }, (uint8_t)orient, floorM });
        out.ladders.push_back(SpLadder{ ai, cell.x, y0, cell.z, y0, y1 });
    }

    // Slabs: the floor of every storey above the ground, minus the cells a ladder column comes up through.
    for (int i = 0; i < (int)p.rooms.size(); i++) {
        const SpRect& R = L.rooms[i];
        if (!SpPlaced(R)) continue;
        const int k = p.rooms[i].floor;
        if (k < 1) continue;
        const int y = k * kStorey;
        for (int z = 2 * R.y + 2; z < 2 * R.y + 2 * R.h - 2; z++)
            for (int x = 2 * R.x + 2; x < 2 * R.x + 2 * R.w - 2; x++) {
                bool inLadder = false;
                for (const SpLadder& ld : out.ladders)
                    if (ld.y1 == y && x >= ld.x && x < ld.x + 2 && z >= ld.z && z < ld.z + 2) { inLadder = true; break; }
                if (!inLadder) out.parts.push_back(Part{ PartType::Slab, { x, y, z }, 0, floorM });
            }
    }

    // A flat roof: one slab per cell of the top storey's rooms.
    if (p.roof == "flat") {
        const int y = p.floors * kStorey;
        for (int i = 0; i < (int)p.rooms.size(); i++) {
            const SpRect& R = L.rooms[i];
            if (!SpPlaced(R) || p.rooms[i].floor != p.floors - 1) continue;
            for (int z = 2 * R.y; z < 2 * R.y + 2 * R.h; z++)
                for (int x = 2 * R.x; x < 2 * R.x + 2 * R.w; x++)
                    out.parts.push_back(Part{ PartType::Slab, { x, y, z }, 0, floorM });
        }
    }
    return true;
}
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {

const char* kWall = "plan 1\nname Wall count\nkind ruin\nbiomes Meadow\nstyle stone_brick oak_planks\nfootprint 8 8\nfloors 1\nroof none\nstory test \"wall count test plan for the shell\"\nroom a 0 8 8 entry\nlink outside a door\n";

StructPlan ParseWall(const char* text) {
    StructPlan p;
    std::string err;
    EXPECT_TRUE(StructPlan_Parse(text, p, err)) << err;
    return p;
}

int CountBlocks(const SpBuilt& b) {
    int n = 0;
    for (const Part& q : b.parts) if (q.type == PartType::Block) ++n;
    return n;
}

} // anonymous namespace

TEST(StructPlanBuild, WallCount1Room) {
    StructPlan p = ParseWall(kWall);
    SpLayout L;
    // Pushed one by one: GCC 13's vector::operator=(initializer_list) trips -Werror=nonnull on a false path.
    L.rooms.push_back(SpRect{ 0, 0, 4, 4 });
    SpBuilt out;
    ASSERT_TRUE(StructPlan_BuildShell(p, L, out));
    EXPECT_EQ(CountBlocks(out), 34); // 12 wall bu per room, 3 blocks each, less the 2 bu of the door gap
    const int stone = BuildMaterialForItem("stone_brick");
    for (const Part& q : out.parts)
        if (q.type == PartType::Block) EXPECT_EQ((int)q.material, stone);
}

TEST(StructPlanBuild, DoorGap) {
    StructPlan p = ParseWall(kWall);
    SpLayout L;
    // Pushed one by one: GCC 13's vector::operator=(initializer_list) trips -Werror=nonnull on a false path.
    L.rooms.push_back(SpRect{ 0, 0, 4, 4 });
    SpBuilt out;
    ASSERT_TRUE(StructPlan_BuildShell(p, L, out));
    ASSERT_EQ(out.doors.size(), 1u);
    const SpDoor d = out.doors[0];
    auto has = [&](int y) {
        for (const Part& q : out.parts)
            if (q.type == PartType::Block && q.origin.x == 2 * d.x && q.origin.y == y && q.origin.z == 2 * d.y) return true;
        return false;
    };
    EXPECT_FALSE(has(0)); // the gap is open at floor level
    EXPECT_FALSE(has(2));
    EXPECT_TRUE(has(4));  // the wall above the doorway still stands
}

TEST(StructPlanBuild, LadderColumn) {
    StructPlan p = ParseWall("plan 1\nname Wall count\nkind ruin\nbiomes Meadow\nstyle stone_brick oak_planks\nfootprint 8 8\nfloors 2\nroof none\nstory test \"wall count test plan for the shell\"\nroom a 0 8 8 entry\nroom b 1 8 8 hall\nlink outside a door\nlink a b ladder\n");
    SpLayout L;
    // Pushed one by one: GCC 13's vector::operator=(initializer_list) trips -Werror=nonnull on a false path.
    L.rooms.push_back(SpRect{ 0, 0, 4, 4 });
    L.rooms.push_back(SpRect{ 0, 0, 4, 4 });
    SpBuilt out;
    ASSERT_TRUE(StructPlan_BuildShell(p, L, out));
    ASSERT_EQ(out.ladders.size(), 1u);
    const int wood = BuildMaterialForItem("oak_planks");
    int rungs = 0;
    for (const Part& q : out.parts) {
        if (q.type != PartType::Ladder) continue;
        ++rungs;
        EXPECT_GE(q.origin.y, 1); // the column runs from 1 cell above the lower floor to the floor above it
        EXPECT_LE(q.origin.y, 6);
        EXPECT_GE(q.origin.x, 2) << "the ladder stands inside the room";
        EXPECT_LT(q.origin.x, 6);
        EXPECT_GE(q.origin.z, 2);
        EXPECT_LT(q.origin.z, 6);
        EXPECT_EQ((int)q.material, wood);
        const int* m = Orientation(q.orient);
        const Int3 dx{ m[0], m[3], m[6] }; // its local +x: the step towards the wall it leans on
        EXPECT_LE(std::abs(dx.x) + std::abs(dx.y) + std::abs(dx.z), 1);
        // The cell one step along local +x lies in a wall bu of room a's ring: the ladder leans on a wall.
        const int bx = (q.origin.x + dx.x) / 2, bz = (q.origin.z + dx.z) / 2;
        EXPECT_TRUE((bx == 0 || bx == 3 || bz == 0 || bz == 3) && bx >= 0 && bx < 4 && bz >= 0 && bz < 4)
            << "cell " << q.origin.x << "," << q.origin.y << "," << q.origin.z << " step " << dx.x << "," << dx.z;
    }
    EXPECT_EQ(rungs, 6);
    EXPECT_EQ(out.ladders[0].y0, 1);
    EXPECT_EQ(out.ladders[0].y1, 6);
}

#endif // RAYLIBGAME_UNIT_TESTS
