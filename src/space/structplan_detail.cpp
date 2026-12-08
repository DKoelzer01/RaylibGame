#include "structplan.h"
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

// Structure detail (#3159 phase A): props (campfire, torch), chests, cache, story resolution.
// A room rect R in block units (bu, 1 bu = 2 cells) gives cells x in [2R.x, 2R.x+2R.w), z in [2R.y, 2R.y+2R.h).
// Interior = minus the outer 2 cells (the wall ring). Storey k starts at cell y = 6k.

namespace {

uint32_t Hash(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdull; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ull; x ^= x >> 33;
    return (uint32_t)x;
}
float Unit(uint32_t& s) { s = Hash(s + 0x9e3779b97f4a7c15ull); return (s >> 8) * (1.0f / 16777216.0f); }

struct RoomProp {
    std::string part;
    int count = 1;
    std::string place;
};

struct PropEntry {
    std::vector<RoomProp> props;
};

const std::map<std::string, PropEntry>& LoadPropTable() {
    static std::map<std::string, PropEntry> table;
    static bool loaded = false;
    if (loaded) return table;
    loaded = true;
    FILE* f = fopen("resources/data/structure_rooms.txt", "r");
    if (!f) return table;
    char line[512];
    while (fgets(line, sizeof(line), f)) {
        std::string s(line);
        while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back();
        if (s.empty() || s[0] == '#') continue;
        // Split on '|'
        std::vector<std::string> fields;
        size_t pos = 0;
        while (pos < s.size()) {
            size_t next = s.find('|', pos);
            if (next == std::string::npos) next = s.size();
            std::string field = s.substr(pos, next - pos);
            // Trim
            size_t start = field.find_first_not_of(" \t");
            size_t end = field.find_last_not_of(" \t");
            if (start != std::string::npos)
                field = field.substr(start, end - start + 1);
            else
                field.clear();
            fields.push_back(field);
            pos = next + 1;
        }
        if (fields.empty() || fields[0].empty()) continue;
        std::string tag = fields[0];
        PropEntry entry;
        for (size_t i = 1; i < fields.size(); i++) {
            if (fields[i].empty()) continue;
            // Parse "<part> <count> <place>"
            std::vector<std::string> words;
            {
                std::string w;
                for (char c : fields[i]) {
                    if (c == ' ' || c == '\t') {
                        if (!w.empty()) { words.push_back(w); w.clear(); }
                    } else {
                        w += c;
                    }
                }
                if (!w.empty()) words.push_back(w);
            }
            if (words.size() >= 3) {
                RoomProp rp;
                rp.part = words[0];
                rp.count = std::max(0, atoi(words[1].c_str()));
                rp.place = words[2];
                entry.props.push_back(rp);
            }
        }
        table[tag] = entry;
    }
    fclose(f);
    return table;
}

bool SpPlaced(const SpRect& r) { return r.w > 0 && r.h > 0; }

// Centre cell of a rect: clamped to interior.
Int3 CentreCell(const SpRect& R) {
    int cx = std::clamp(2 * R.x + R.w, 2 * R.x + 2, 2 * (R.x + R.w) - 3);
    int cz = std::clamp(2 * R.y + R.h, 2 * R.y + 2, 2 * (R.y + R.h) - 3);
    return Int3{ cx, 0, cz };
}

// Check if a cell is in the interior (not in the outer 2-cell ring).
bool IsInterior(const SpRect& R, int x, int z) {
    return x >= 2 * R.x + 2 && x < 2 * R.x + 2 * R.w - 2
        && z >= 2 * R.y + 2 && z < 2 * R.y + 2 * R.h - 2;
}

// Check if an interior cell is adjacent to a non-interior cell (next to the ring).
bool IsNextToRing(const SpRect& R, int x, int z) {
    const int dx[] = { -1, 1, 0, 0 };
    const int dz[] = { 0, 0, -1, 1 };
    for (int i = 0; i < 4; i++) {
        int nx = x + dx[i], nz = z + dz[i];
        if (!IsInterior(R, nx, nz)) {
            // Check if the neighbour is within the room's outer cell box
            if (nx >= 2 * R.x && nx < 2 * R.x + 2 * R.w && nz >= 2 * R.y && nz < 2 * R.y + 2 * R.h)
                return true;
        }
    }
    return false;
}

// Collect interior cells that are next to the ring.
std::vector<Int3> CollectWallCells(const SpRect& R) {
    std::vector<Int3> cells;
    for (int z = 2 * R.y + 2; z < 2 * R.y + 2 * R.h - 2; z++)
        for (int x = 2 * R.x + 2; x < 2 * R.x + 2 * R.w - 2; x++)
            if (IsNextToRing(R, x, z))
                cells.push_back(Int3{ x, 0, z });
    return cells;
}

} // anonymous namespace
bool StructPlan_BuildDetail(const StructPlan& p, const SpLayout& L, unsigned seed, const SiteBrief& brief, SpBuilt& out) {
    const auto& propTable = LoadPropTable();
    uint32_t h = seed;

    // Props per placed room, in plan order.
    for (int i = 0; i < (int)p.rooms.size(); i++) {
        const SpRect& R = L.rooms[i];
        if (!SpPlaced(R)) continue;
        const int k = p.rooms[i].floor;
        const int y = 6 * k;
        const std::string& tag = p.rooms[i].tag;
        auto it = propTable.find(tag);
        if (it == propTable.end()) continue; // unknown tag: no props

        const Int3 c = CentreCell(R);
        for (const RoomProp& rp : it->second.props) {
            if (rp.part == "campfire") {
                out.parts.push_back(Part{ PartType::Campfire, { c.x, y, c.z }, 0, 0 });
            } else if (rp.part == "torch") {
                // Torch parts on distinct interior cells next to the ring, chosen by seeded Fisher-Yates.
                std::vector<Int3> candidates = CollectWallCells(R);
                if (candidates.empty()) continue;
                // Fisher-Yates shuffle
                for (int j = (int)candidates.size() - 1; j > 0; j--) {
                    int idx = (int)((uint32_t)(Unit(h) * (uint32_t)(j + 1)) % (uint32_t)(j + 1));
                    std::swap(candidates[j], candidates[idx]);
                }
                int placed = 0;
                for (int j = 0; j < (int)candidates.size() && placed < rp.count; j++) {
                    out.parts.push_back(Part{ PartType::Torch, { candidates[j].x, y, candidates[j].z }, 0, 0 });
                    placed++;
                }
            }
        }
    }

    // Chests, per loot.
    for (const SpLoot& loot : p.loots) {
        int roomIdx = -1;
        for (int i = 0; i < (int)p.rooms.size(); i++)
            if (p.rooms[i].id == loot.room) { roomIdx = i; break; }
        if (roomIdx < 0) continue;
        const SpRect& R = L.rooms[roomIdx];
        if (!SpPlaced(R)) continue;
        const int k = p.rooms[roomIdx].floor;
        const int y = 6 * k;
        const Int3 c = CentreCell(R);

        // Door cell: first out.doors with room == roomIdx, else c.
        Int3 doorCell = c;
        for (const SpDoor& d : out.doors) {
            if (d.room == roomIdx) {
                doorCell = Int3{ 2 * d.x, y, 2 * d.y };
                break;
            }
        }

        // Pick the side (0 -x, 1 +x, 2 -z, 3 +z) farthest from the door cell along its axis; ties -> lowest.
        // Side positions along their axis:
        // 0 -x: x = 2*R.x + 2
        // 1 +x: x = 2*(R.x + R.w) - 3
        // 2 -z: z = 2*R.y + 2
        // 3 +z: z = 2*(R.y + R.h) - 3
        const int sx[4] = { 2 * R.x + 2, 2 * (R.x + R.w) - 3, 0, 0 };
        const int sz[4] = { 0, 0, 2 * R.y + 2, 2 * (R.y + R.h) - 3 };
        int bestSide = 0;
        int bestDist = -1;
        for (int side = 0; side < 4; side++) {
            int dist;
            if (side < 2) // x axis
                dist = std::abs(sx[side] - doorCell.x);
            else // z axis
                dist = std::abs(sz[side] - doorCell.z);
            if (dist > bestDist) {
                bestDist = dist;
                bestSide = side;
            }
        }

        // Chest origin based on side, clamped so origin..origin+1 stays in the interior.
        Int3 origin;
        if (bestSide == 0) { // -x
            origin = Int3{ 2 * R.x + 2, y, c.z - 1 };
        } else if (bestSide == 1) { // +x
            origin = Int3{ 2 * (R.x + R.w) - 4, y, c.z - 1 };
        } else if (bestSide == 2) { // -z
            origin = Int3{ c.x - 1, y, 2 * R.y + 2 };
        } else { // +z
            origin = Int3{ c.x - 1, y, 2 * (R.y + R.h) - 4 };
        }
        // Clamp so origin..origin+1 stays in the interior.
        // Interior x range: [2*R.x+2, 2*R.x+2*R.w-2), size = 2*R.w-4.
        // Interior z range: [2*R.y+2, 2*R.y+2*R.h-2), size = 2*R.h-4.
        // Chest is 2x2x2 cells, so origin.x and origin.x+1 must be in interior x range.
        int minX = 2 * R.x + 2, maxX = 2 * R.x + 2 * R.w - 4; // origin.x max so that origin.x+1 < 2*R.x+2*R.w-2
        int minZ = 2 * R.y + 2, maxZ = 2 * R.y + 2 * R.h - 4;
        origin.x = std::clamp(origin.x, minX, maxX);
        origin.z = std::clamp(origin.z, minZ, maxZ);

        out.parts.push_back(Part{ PartType::Chest, origin, 0, 0 });
        out.loots.push_back({ loot.table, origin });
    }

    // Cache.
    if (!p.cacheRoom.empty()) {
        int roomIdx = -1;
        for (int i = 0; i < (int)p.rooms.size(); i++)
            if (p.rooms[i].id == p.cacheRoom) { roomIdx = i; break; }
        if (roomIdx >= 0) {
            const SpRect& R = L.rooms[roomIdx];
            if (SpPlaced(R)) {
                const int k = p.rooms[roomIdx].floor;
                const int y = 6 * k;
                const Int3 c = CentreCell(R);
                const uint8_t mat = (uint8_t)(p.cacheKind == "vault" ? 1 : 0);
                out.parts.push_back(Part{ PartType::RuinCache, { c.x, y, c.z }, 0, mat });
                out.loots.push_back({ p.cacheKind, Int3{ c.x, y, c.z } });
            }
        }
    }

    // Story: replace each "@slot" in brief.facts.
    out.story = p.story;
    for (const auto& [slot, text] : brief.facts) {
        size_t pos = 0;
        while ((pos = out.story.find(slot, pos)) != std::string::npos) {
            out.story.replace(pos, slot.size(), text);
            pos += text.size();
        }
    }

    out.size = Int3{ p.footW, 6 * p.floors + (p.roof == "flat" ? 1 : 0), p.footH };
    out.bury = p.bury;
    out.guards.clear();
    for (const SpGuard& g : p.guards)
        out.guards.push_back({ g.species, g.count });

    // C6b: damage, decay, support repair
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {

const char* kBase = "plan 1\nname Detail props\nkind ruin\nbiomes Meadow\nstyle stone_brick oak_planks\nfootprint 16 8\nfloors 1\nroof none\nstory test \"built by @founder long ago\"\nroom a 0 8 8 hearth\nroom b 0 8 8 storage\nlink outside a door\nlink a b door\n";

StructPlan ParseBase() {
    StructPlan p;
    std::string err;
    EXPECT_TRUE(StructPlan_Parse(kBase, p, err)) << err;
    return p;
}

} // anonymous namespace

TEST(StructPlanDetail, ChestPlaced) {
    StructPlan p;
    std::string err;
    ASSERT_TRUE(StructPlan_Parse(std::string(kBase) + "loot b ruin_common\n", p, err)) << err;
    SpLayout L;
    L.rooms = { SpRect{ 0, 0, 4, 4 }, SpRect{ 4, 0, 4, 4 } };
    SpBuilt out;
    ASSERT_TRUE(StructPlan_BuildShell(p, L, out));
    SiteBrief brief;
    brief.facts = { { "@founder", "Ada" } };
    ASSERT_TRUE(StructPlan_BuildDetail(p, L, 5u, brief, out));

    int chestCount = 0;
    Int3 chestOrigin = { 0, 0, 0 };
    for (const Part& q : out.parts) {
        if (q.type == PartType::Chest) {
            ++chestCount;
            chestOrigin = q.origin;
            EXPECT_GE(q.origin.x, 8);
            EXPECT_LT(q.origin.x, 16);
            EXPECT_GE(q.origin.z, 0);
            EXPECT_LT(q.origin.z, 8);
        }
    }
    EXPECT_EQ(chestCount, 1);
    ASSERT_EQ(out.loots.size(), 1u);
    EXPECT_EQ(out.loots[0].first, "ruin_common");
    EXPECT_EQ(out.loots[0].second, chestOrigin);
}

TEST(StructPlanDetail, CachePlaced) {
    StructPlan p;
    std::string err;
    ASSERT_TRUE(StructPlan_Parse(std::string(kBase) + "cache a vault\n", p, err)) << err;
    SpLayout L;
    L.rooms = { SpRect{ 0, 0, 4, 4 }, SpRect{ 4, 0, 4, 4 } };
    SpBuilt out;
    ASSERT_TRUE(StructPlan_BuildShell(p, L, out));
    SiteBrief brief;
    brief.facts = { { "@founder", "Ada" } };
    ASSERT_TRUE(StructPlan_BuildDetail(p, L, 5u, brief, out));

    int cacheCount = 0;
    Int3 cacheOrigin = { 0, 0, 0 };
    for (const Part& q : out.parts) {
        if (q.type == PartType::RuinCache) {
            ++cacheCount;
            cacheOrigin = q.origin;
            EXPECT_GE(q.origin.x, 0);
            EXPECT_LT(q.origin.x, 8);
            EXPECT_GE(q.origin.z, 0);
            EXPECT_LT(q.origin.z, 8);
            EXPECT_EQ((int)q.material, 1);
        }
    }
    EXPECT_EQ(cacheCount, 1);
    bool foundVault = false;
    for (const auto& l : out.loots)
        if (l.first == "vault") foundVault = true;
    EXPECT_TRUE(foundVault);
}

TEST(StructPlanDetail, PropsAndStory) {
    StructPlan p = ParseBase();
    SpLayout L;
    L.rooms = { SpRect{ 0, 0, 4, 4 }, SpRect{ 4, 0, 4, 4 } };
    SpBuilt out;
    ASSERT_TRUE(StructPlan_BuildShell(p, L, out));
    SiteBrief brief;
    brief.facts = { { "@founder", "Ada" } };
    ASSERT_TRUE(StructPlan_BuildDetail(p, L, 5u, brief, out));

    int campfireCount = 0;
    for (const Part& q : out.parts) {
        if (q.type == PartType::Campfire) {
            ++campfireCount;
            EXPECT_EQ(q.origin.y, 0);
            EXPECT_GE(q.origin.x, 0);
            EXPECT_LT(q.origin.x, 8);
        }
    }
    EXPECT_EQ(campfireCount, 1);

    int torchCount = 0;
    for (const Part& q : out.parts)
        if (q.type == PartType::Torch) ++torchCount;
    EXPECT_EQ(torchCount, 2);

    EXPECT_EQ(out.story, "built by Ada long ago");
    EXPECT_EQ(out.size.x, 16);
    EXPECT_EQ(out.size.y, 6);
    EXPECT_EQ(out.size.z, 8);
}

#endif // RAYLIBGAME_UNIT_TESTS
