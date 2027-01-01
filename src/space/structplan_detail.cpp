#include "structplan.h"
#include "decor.h" // (#3244 E11 C30) the decor catalog the "decor" props draw from
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <tuple>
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

// Keyed (culture, tag): a culture line wins over the "any" line of the same tag.
const std::map<std::pair<std::string, std::string>, PropEntry>& LoadPropTable() {
    static std::map<std::pair<std::string, std::string>, PropEntry> table;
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
        // First field "tag [culture]": word 0 is the tag, word 1 the culture (no culture: every culture).
        std::vector<std::string> head;
        {
            std::string w;
            for (char c : fields[0]) {
                if (c == ' ' || c == '\t') {
                    if (!w.empty()) { head.push_back(w); w.clear(); }
                } else {
                    w += c;
                }
            }
            if (!w.empty()) head.push_back(w);
        }
        if (head.empty()) continue;
        const std::string tag = head[0];
        const std::string culture = head.size() > 1 ? head[1] : std::string("any");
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
        table[{ culture, tag }] = entry;
    }
    fclose(f);
    return table;
}

// The culture's own line for the tag, else the line without a culture, else nothing.
const PropEntry* FindRoomProps(const std::string& culture, const std::string& tag) {
    const auto& table = LoadPropTable();
    auto it = table.find({ culture, tag });
    if (it != table.end()) return &it->second;
    it = table.find({ "any", tag });
    if (it != table.end()) return &it->second;
    return nullptr;
}

bool SpPlaced(const SpRect& r) { return r.w > 0 && r.h > 0; }

// (#3563) cell -> bu index, floor.
static int SpBuIdx(int c, int u) { return c >= 0 ? c / u : -((-c + u - 1) / u); }

// Centre cell of a rect: clamped to interior.
Int3 CentreCell(const SpRect& R, int u) {
    int cx = std::clamp(u * R.x + u * R.w / 2, u * (R.x + 1), u * (R.x + R.w) - 3);
    int cz = std::clamp(u * R.y + u * R.h / 2, u * (R.y + 1), u * (R.y + R.h) - 3);
    return Int3{ cx, 0, cz };
}

// Check if a cell is in the interior (not in the outer 2-cell ring).
bool IsInterior(const SpRect& R, int x, int z, int u) {
    return x >= u * (R.x + 1) && x < u * (R.x + R.w - 1)
        && z >= u * (R.y + 1) && z < u * (R.y + R.h - 1);
}

// Check if an interior cell is adjacent to a non-interior cell (next to the ring).
bool IsNextToRing(const SpRect& R, int x, int z, int u) {
    const int dx[] = { -1, 1, 0, 0 };
    const int dz[] = { 0, 0, -1, 1 };
    for (int i = 0; i < 4; i++) {
        int nx = x + dx[i], nz = z + dz[i];
        if (!IsInterior(R, nx, nz, u)) {
            // Check if the neighbour is within the room's outer cell box
            if (nx >= u * R.x && nx < u * (R.x + R.w) && nz >= u * R.y && nz < u * (R.y + R.h))
                return true;
        }
    }
    return false;
}

// Collect interior cells that are next to the ring.
std::vector<Int3> CollectWallCells(const SpRect& R, int u) {
    std::vector<Int3> cells;
    for (int z = u * (R.y + 1); z < u * (R.y + R.h - 1); z++)
        for (int x = u * (R.x + 1); x < u * (R.x + R.w - 1); x++)
            if (IsNextToRing(R, x, z, u))
                cells.push_back(Int3{ x, 0, z });
    return cells;
}

// The cell a storey's contents stand in: the ground floor's 0, above it the cell over the storey's floor slab (y 6k).
int StoreyFloorY(int k) { return 6 * k + (k > 0 ? 1 : 0); }

// (#3244 E11 C30) The v2 props: the room's interior bus (the bu ring one inside the walls) on the room's storey floor,
// seeded so the same plan and seed always place the same props.
struct SpBusCell { int bx, by; };

// The lowest cell y the prop stands in: the lowest of [y0, y0+4) whose own cell is free and whose cell below is
// taken (y0 = 0 counts as taken, the ground).
int FloorYOf(const std::set<std::tuple<int, int, int>>& used, int bx, int by, int y0, int u) {
    for (int y = y0; y < y0 + 4; ++y) {
        if (used.count(std::make_tuple(u * bx, y, u * by))) continue;
        if (y == 0 || used.count(std::make_tuple(u * bx, y - 1, u * by))) return y;
    }
    return -1;
}

// A catalog entry of the culture, or nullptr when the culture has none.
const DecorEntry* CultureDecor(const std::string& culture, uint32_t& s) {
    std::vector<int> idx;
    for (int j = 0; j < Decor_Count(); ++j) {
        const DecorEntry* e = Decor_Get(j);
        if (e == nullptr) continue;
        for (const std::string& c : e->cultures)
            if (c == culture) { idx.push_back(j); break; }
    }
    if (idx.empty()) return nullptr;
    const int pick = idx[(size_t)((uint32_t)(Unit(s) * (uint32_t)idx.size()) % (uint32_t)idx.size())];
    return Decor_Get(pick);
}

} // anonymous namespace

// (#3563) At u = 1 a decor is a fixed 2 x 2 cell prop (1 m): its bu must sit on the even-cell
// lattice so the prop's two cells in each direction never straddle the next decor's. Always true
// at u = 2, where a decor is one bu.
static bool DecorBuOk(int u, int bx, int by) { return u != 1 || (bx % 2 == 0 && by % 2 == 0); }

// (#3563) At u = 1 the campfire (2 x 1 x 2) and chest (2 x 2 x 2) are fixed 2-cell props too (1 m):
// their bu sits on the even lattice, never straddling the next prop's. Always true at u = 2.
static bool TwoCellPropBuOk(int u, int bx, int by) { return DecorBuOk(u, bx, by); }

void StructPlan_PropsV2(const StructPlan& p, const SpLayout& L, unsigned seed, const SiteBrief& brief, SpBuilt& out) {
    const int u = SpUnit(p); // (#3563) cells per bu
    uint32_t s = (uint32_t)seed ^ 0x9709u; // (#3244 E11 C30) the props' own stream: the shell's draws never move a prop
    // Occupied cells: every part the shell already built.
    std::set<std::tuple<int, int, int>> used;
    std::vector<std::pair<Int3, CellShape>> fp;
    auto addCells = [&used, &fp](const Part& q) {
        fp.clear();
        Plot::Footprint(q, fp);
        for (const auto& c : fp) used.insert(std::make_tuple(c.first.x, c.first.y, c.first.z));
    };
    for (const Part& q : out.parts) addCells(q);
    // Props keep doorways, stair flights and ladder columns clear: a prop there would shut the way through.
    // The bu of a cell (1 bu = u cells), floored for the negative cells.
    auto toBU = [u](int v) { return SpBuIdx(v, u); };
    std::set<std::pair<int, int>> keepClear;
    auto keepAround = [&keepClear](int bx, int by) {
        for (int dz = -1; dz <= 1; ++dz)
            for (int dx = -1; dx <= 1; ++dx) keepClear.insert({ bx + dx, by + dz });
    };
    for (const SpDoor& d : out.doors) keepAround(d.x, d.y); // the door gap is already in bu
    // (#3563) The gap of a wall shared by two rooms is 2 bu deep (the shell's gaps hold {gbx,gby} and
    // {gbx+cx,gby+cy}); SpDoor holds one of the two bu, so the doorway's front on the other room's side
    // is 2 bu away from it. keepAround clears only the 3x3 around the held bu, leaving that far-side
    // front free for a prop, which then shuts the doorway (measured: medieval hall small 2 storeys
    // seed 2, room 1 at bu 8,7, gap bu rows 6 and 7, prop at bu 8,5 blocked the door and made loot
    // probe cell 16,0,18 unreachable). Keep the four bu at distance 2 on the axes clear as well.
    for (const SpDoor& d : out.doors) {
        keepClear.insert({ d.x - 2, d.y });
        keepClear.insert({ d.x + 2, d.y });
        keepClear.insert({ d.x, d.y - 2 });
        keepClear.insert({ d.x, d.y + 2 });
    }
    for (const Part& q : out.parts) {
        if (q.type != PartType::Stair) continue;
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(q, fp);
        for (const auto& c : fp) keepAround(toBU(c.first.x), toBU(c.first.z));
    }
    for (const SpLadder& l : out.ladders) keepAround(toBU(l.x), toBU(l.z));
    // A part fits when none of its cells is taken; placing it takes them.
    auto fits = [&](const Part& q) {
        fp.clear();
        Plot::Footprint(q, fp);
        for (const auto& c : fp) if (used.count(std::make_tuple(c.first.x, c.first.y, c.first.z))) return false;
        for (const auto& c : fp) used.insert(std::make_tuple(c.first.x, c.first.y, c.first.z));
        return true;
    };
    // (#3372) The number of 4-connected components of the room's free interior bus: a prop or chest that raises
    // it cuts the room in two and can shut a lower room off from the rest.
    auto comps = [&](const SpRect& R, int sy) -> int {
        std::set<std::pair<int, int>> seen;
        std::vector<std::pair<int, int>> stack;
        int n = 0;
        for (int by = R.y + 1; by <= R.y + R.h - 2; ++by) {
            for (int bx = R.x + 1; bx <= R.x + R.w - 2; ++bx) {
                if (seen.count({ bx, by })) continue;
                bool free = true;
                for (int dy = 0; dy <= 1 && free; ++dy)
                    for (int cz = 0; cz <= u - 1 && free; ++cz)
                        for (int cx = 0; cx <= u - 1; ++cx)
                            if (used.count(std::make_tuple(u * bx + cx, sy + dy, u * by + cz))) { free = false; break; }
                if (!free) continue;
                ++n;
                stack.push_back({ bx, by });
                seen.insert({ bx, by });
                while (!stack.empty()) {
                    const std::pair<int, int> c = stack.back();
                    stack.pop_back();
                    const int dx[4] = { 1, -1, 0, 0 };
                    const int dz[4] = { 0, 0, 1, -1 };
                    for (int d = 0; d < 4; ++d) {
                        const int nx = c.first + dx[d], nz = c.second + dz[d];
                        if (nx < R.x + 1 || nx > R.x + R.w - 2 || nz < R.y + 1 || nz > R.y + R.h - 2) continue;
                        if (seen.count({ nx, nz })) continue;
                        bool nfree = true;
                        for (int dy = 0; dy <= 1 && nfree; ++dy)
                            for (int cz = 0; cz <= u - 1 && nfree; ++cz)
                                for (int cx = 0; cx <= u - 1; ++cx)
                                    if (used.count(std::make_tuple(u * nx + cx, sy + dy, u * nz + cz))) { nfree = false; break; }
                        if (!nfree) continue;
                        seen.insert({ nx, nz });
                        stack.push_back({ nx, nz });
                    }
                }
            }
        }
        return n;
    };
    const BuildingStyle* st = StructStyle_Get(brief.culture);
    const int storeyCells = st != nullptr ? st->storeyCells : 6; // cells per storey (1 cell = 0.5 m)
    for (int i = 0; i < (int)p.rooms.size(); ++i) {
        if (!SpPlaced(L.rooms[i])) continue;
        const SpRect& R = L.rooms[i];
        const PropEntry* entry = FindRoomProps(brief.culture, p.rooms[i].tag);
        if (entry == nullptr) continue;
        // The interior bus: the bu one inside the wall ring.
        std::vector<SpBusCell> bus;
        for (int by = R.y + 1; by <= R.y + R.h - 2; ++by)
            for (int bx = R.x + 1; bx <= R.x + R.w - 2; ++bx)
                bus.push_back(SpBusCell{ bx, by });
        if (bus.empty()) continue;
        const int y0 = p.rooms[i].floor * storeyCells;
        const int sy = p.rooms[i].floor >= 1 ? y0 + 1 : 0;
        // The floor height of each bu; a bu with none is dropped.
        std::vector<SpBusCell> floorBus;
        std::vector<int> floorY;
        for (const SpBusCell& b : bus) {
            const int y = FloorYOf(used, b.bx, b.by, y0, u);
            if (y < 0) continue;
            floorBus.push_back(b);
            floorY.push_back(y);
        }
        if (floorBus.empty()) continue;
        for (const RoomProp& rp : entry->props) {
            if (brief.decor == "low" && rp.part == "decor") continue; // decor low skips decor props only
            // Candidate order: a seeded Fisher-Yates of the room's interior bus; "centre" props try the bu nearest
            // the room centre first, "wall" props only the bus along the room's outer bu ring.
            std::vector<size_t> order(floorBus.size());
            for (size_t j = 0; j < order.size(); ++j) order[j] = j;
            for (size_t j = order.size() - 1; j > 0; --j) {
                const size_t k = (size_t)((uint32_t)(Unit(s) * (uint32_t)(j + 1)) % (uint32_t)(j + 1));
                std::swap(order[j], order[k]);
            }
            const double cx = R.x + 0.5 * R.w, cy = R.y + 0.5 * R.h; // the room centre in bu
            std::vector<size_t> cand;
            for (size_t j : order) {
                const SpBusCell& b = floorBus[j];
                if (keepClear.count({ b.bx, b.by })) continue;
                if (rp.place == "wall" && !(b.bx == R.x + 1 || b.bx == R.x + R.w - 2 || b.by == R.y + 1 || b.by == R.y + R.h - 2))
                    continue;
                cand.push_back(j);
            }
            if (rp.place == "centre")
                std::stable_sort(cand.begin(), cand.end(), [&](size_t a, size_t b) {
                    const double da = (floorBus[a].bx - cx) * (floorBus[a].bx - cx) + (floorBus[a].by - cy) * (floorBus[a].by - cy);
                    const double db = (floorBus[b].bx - cx) * (floorBus[b].bx - cx) + (floorBus[b].by - cy) * (floorBus[b].by - cy);
                    return da < db;
                });
            int placed = 0;
            for (size_t j : cand) {
                if (placed >= rp.count) break;
                const SpBusCell& b = floorBus[j];
                const int y = floorY[j];
                Part part{ SpUnitPart(u), { u * b.bx, y, u * b.by }, 0, 0 };
                if (rp.part == "torch") part.type = PartType::Torch;
                else if (rp.part == "campfire") {
                    if (!TwoCellPropBuOk(u, b.bx, b.by)) continue; // (#3563) u = 1: the 2-cell campfire steps by 2 cells
                    part.type = PartType::Campfire;
                }
                else if (rp.part == "decor") {
                    const DecorEntry* e = CultureDecor(brief.culture, s);
                    if (e == nullptr) break; // the culture has no decor of its own
                    if (!DecorBuOk(u, b.bx, b.by)) continue; // (#3563) u = 1: the 2-cell decor steps by 2 cells
                    part.type = e->tall ? PartType::DecorTall : PartType::Decor;
                    part.material = (uint8_t)(Decor_Find(e->name.c_str()));
                } else continue; // an unknown part name changes nothing
                const int before = comps(R, sy);
                if (!fits(part)) continue;
                if (comps(R, sy) > before) { // (#3372) the prop would split the room's free bus: drop it
                    for (const auto& c : fp) used.erase(std::make_tuple(c.first.x, c.first.y, c.first.z));
                    continue;
                }
                out.parts.push_back(part);
                out.roles.push_back(SpRole::Prop);
                ++placed;
            }
        }
    }
    // (#3244 E13 C37) v2 loot chests: one chest in the storage room, or the first hall when the plan has no storage room.
    bool hasStorage = false;
    for (const SpRoom& r : p.rooms) if (r.tag == "storage") { hasStorage = true; break; }
    for (int i = 0; i < (int)p.rooms.size(); ++i) {
        if (!SpPlaced(L.rooms[i])) continue;
        if (hasStorage) {
            if (p.rooms[i].tag != "storage") continue;
        } else {
            if (p.rooms[i].tag != "hall") continue;
            hasStorage = true; // only the first hall gets the chest
        }
        const SpRect& R = L.rooms[i];
        const int y0 = p.rooms[i].floor * storeyCells;
        const int sy = p.rooms[i].floor >= 1 ? y0 + 1 : 0;
        const std::string table = (brief.culture == "colony" || brief.culture == "steampunk") ? "crash_tech" : "ruin_common";
        bool placed = false;
        for (int by = R.y + 1; by <= R.y + R.h - 2 && !placed; ++by) {
            for (int bx = R.x + 1; bx <= R.x + R.w - 2 && !placed; ++bx) {
                if (keepClear.count({ bx, by })) continue;
                if (!TwoCellPropBuOk(u, bx, by)) continue; // (#3563) u = 1: the 2-cell chest steps by 2 cells
                const int y = FloorYOf(used, bx, by, y0, u);
                if (y < 0) continue;
                Part part{ PartType::Chest, { u * bx, y, u * by }, 0, 0 };
                const int before = comps(R, sy);
                if (!fits(part)) continue;
                if (comps(R, sy) > before) { // (#3372) the chest would split the room's free bus: drop it
                    for (const auto& c : fp) used.erase(std::make_tuple(c.first.x, c.first.y, c.first.z));
                    continue;
                }
                out.parts.push_back(part);
                out.roles.push_back(SpRole::Prop);
                out.loots.push_back({ table, part.origin });
                placed = true;
            }
        }
    }
}
bool StructPlan_BuildDetail(const StructPlan& p, const SpLayout& L, unsigned seed, const SiteBrief& brief, SpBuilt& out) {
    const int u = SpUnit(p); // (#3563) cells per bu
    uint32_t h = seed;

    // Chests, per loot.
    for (const SpLoot& loot : p.loots) {
        int roomIdx = -1;
        for (int i = 0; i < (int)p.rooms.size(); i++)
            if (p.rooms[i].id == loot.room) { roomIdx = i; break; }
        if (roomIdx < 0) continue;
        const SpRect& R = L.rooms[roomIdx];
        if (!SpPlaced(R)) continue;
        const int k = p.rooms[roomIdx].floor;
        const int y = StoreyFloorY(k);
        const Int3 c = CentreCell(R, u);

        // Door cell: first out.doors with room == roomIdx, else c.
        Int3 doorCell = c;
        for (const SpDoor& d : out.doors) {
            if (d.room == roomIdx) {
                doorCell = Int3{ u * d.x, y, u * d.y };
                break;
            }
        }

        // Pick the side (0 -x, 1 +x, 2 -z, 3 +z) farthest from the door cell along its axis; ties -> lowest.
        // Side positions along their axis:
        // 0 -x: x = u * (R.x + 1)
        // 1 +x: x = u * (R.x + R.w) - 3
        // 2 -z: z = u * (R.y + 1)
        // 3 +z: z = u * (R.y + R.h) - 3
        const int sx[4] = { u * (R.x + 1), u * (R.x + R.w) - 3, 0, 0 };
        const int sz[4] = { 0, 0, u * (R.y + 1), u * (R.y + R.h) - 3 };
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
            origin = Int3{ u * (R.x + 1), y, c.z - 1 };
        } else if (bestSide == 1) { // +x
            origin = Int3{ u * (R.x + R.w) - 4, y, c.z - 1 };
        } else if (bestSide == 2) { // -z
            origin = Int3{ c.x - 1, y, u * (R.y + 1) };
        } else { // +z
            origin = Int3{ c.x - 1, y, u * (R.y + R.h) - 4 };
        }
        // Clamp so origin..origin+1 stays in the interior.
        // Interior x range: [u*(R.x+1), u*(R.x+R.w-1)), size = u*R.w-4.
        // Interior z range: [u*(R.y+1), u*(R.y+R.h-1)), size = u*R.h-4.
        // Chest is 2x2x2 cells, so origin.x and origin.x+1 must be in interior x range.
        int minX = u * (R.x + 1), maxX = u * (R.x + R.w) - 4; // origin.x max so that origin.x+1 < u*(R.x+R.w-1)
        int minZ = u * (R.y + 1), maxZ = u * (R.y + R.h) - 4;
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
                const int y = StoreyFloorY(k);
                const Int3 c = CentreCell(R, u);
                const uint8_t mat = (uint8_t)(p.cacheKind == "vault" ? 1 : 0);
                out.parts.push_back(Part{ PartType::RuinCache, { c.x, y, c.z }, 0, mat });
                out.loots.push_back({ p.cacheKind, Int3{ c.x, y, c.z } });
            }
        }
    }

    // Props per placed room, in plan order.
    std::set<std::tuple<int, int, int>> used;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (const Part& q : out.parts) {
        fp.clear();
        Plot::Footprint(q, fp);
        for (const auto& c : fp) used.insert({ c.first.x, c.first.y, c.first.z });
    }
    auto fits = [&](const Part& q) {
        fp.clear();
        Plot::Footprint(q, fp);
        for (const auto& c : fp) if (used.count({ c.first.x, c.first.y, c.first.z })) return false;
        for (const auto& c : fp) used.insert({ c.first.x, c.first.y, c.first.z });
        return true;
    };
    for (int i = 0; i < (int)p.rooms.size(); i++) {
        const SpRect& R = L.rooms[i];
        if (!SpPlaced(R)) continue;
        const int k = p.rooms[i].floor;
        const int y = StoreyFloorY(k);
        const std::string& tag = p.rooms[i].tag;
        const PropEntry* entry = FindRoomProps(brief.culture, tag);
        if (!entry) continue; // unknown tag or culture: no props

        const Int3 c = CentreCell(R, u);
        for (const RoomProp& rp : entry->props) {
            if (rp.part == "campfire") {
                Part part{ PartType::Campfire, { c.x, y, c.z }, 0, 0 };
                if (fits(part)) out.parts.push_back(part);
            } else if (rp.part == "torch") {
                // Torch parts on distinct interior cells next to the ring, chosen by seeded Fisher-Yates.
                std::vector<Int3> candidates = CollectWallCells(R, u);
                if (candidates.empty()) continue;
                // Fisher-Yates shuffle
                for (int j = (int)candidates.size() - 1; j > 0; j--) {
                    int idx = (int)((uint32_t)(Unit(h) * (uint32_t)(j + 1)) % (uint32_t)(j + 1));
                    std::swap(candidates[j], candidates[idx]);
                }
                int placed = 0;
                for (int j = 0; j < (int)candidates.size() && placed < rp.count; j++) {
                    Part part{ PartType::Torch, { candidates[j].x, y, candidates[j].z }, 0, 0 };
                    if (fits(part)) {
                        out.parts.push_back(part);
                        placed++;
                    }
                }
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

    // Damage and decay (#3159 phase B). How high a part stands, 0 at the ground floor to 1 at the roof: the higher the
    // part, the more of it a collapse takes and the slower it rots.
    const float topY = (float)std::max(1, 6 * p.floors); // cells
    auto rise = [topY](const Part& part) { return (part.origin.y + 0.5f) / topY; };

    for (const SpDamage& dmg : p.damages) {
        int i = -1;
        for (int j = 0; j < (int)p.rooms.size(); j++)
            if (p.rooms[j].id == dmg.room) { i = j; break; }
        if (i < 0 || L.rooms[i].w == 0) continue; // an unknown or unplaced room keeps everything
        const SpRect& R = L.rooms[i];
        const int k = p.rooms[i].floor;
        for (int j = 0; j < (int)out.parts.size();) {
            Part& q = out.parts[j];
            if (!(q.origin.x >= u * R.x && q.origin.x < u * (R.x + R.w)
                && q.origin.z >= u * R.y && q.origin.z < u * (R.y + R.h)
                && q.origin.y >= 6 * k && q.origin.y < 6 * k + 6)) { ++j; continue; } // not in this room's storey
            const float up = rise(q);
            if (dmg.kind == "collapsed") {
                // A collapse takes the shell apart from the top down: the higher the block, the likelier it falls.
                if (q.type != PartType::Block && q.type != PartType::Slab && q.type != SpUnitPart(u)) { ++j; continue; }
                if (Unit(h) < dmg.f * (0.35f + 1.3f * up)) out.parts.erase(out.parts.begin() + j);
                else ++j;
            } else if (dmg.kind == "burnt") {
                // Fire: the wall material turns to basalt; the floor material only burns away.
                const int wallIdx = std::max(0, BuildMaterialForItem(p.wallMat.c_str()));
                const int floorIdx = std::max(0, BuildMaterialForItem(p.floorMat.c_str()));
                if (q.type != PartType::Block && q.type != PartType::Slab && q.type != SpUnitPart(u)) { ++j; continue; }
                if ((int)q.material == wallIdx) {
                    if (Unit(h) < dmg.f) q.material = (uint8_t)std::max(0, BuildMaterialForItem("basalt_brick"));
                    ++j;
                } else if ((int)q.material == floorIdx) {
                    if (Unit(h) < dmg.f) out.parts.erase(out.parts.begin() + j);
                    else ++j;
                } else ++j;
            } else if (dmg.kind == "looted") {
                // Thieves take chests, but the last loot of the site always stays: every site keeps a reward.
                if (q.type != PartType::Chest) { ++j; continue; }
                size_t lootIdx = out.loots.size();
                for (size_t t = 0; t < out.loots.size(); t++)
                    if (out.loots[t].second == q.origin) { lootIdx = t; break; }
                if (lootIdx < out.loots.size() && lootIdx + 1 < out.loots.size()) {
                    out.loots.erase(out.loots.begin() + lootIdx);
                    out.parts.erase(out.parts.begin() + j);
                } else ++j;
            } else ++j; // an unknown kind changes nothing
        }
    }

    // Decay rots the shell away; chests and the cache are loot, not building, so they stay. Its own stream keeps the
    // rot identical whatever damage lines the plan carries.
    if (p.decay > 0.f) {
        uint32_t hd = (uint32_t)seed ^ 0xdecaf;
        for (int j = 0; j < (int)out.parts.size();) {
            Part& q = out.parts[j];
            if (q.type == PartType::Chest || q.type == PartType::RuinCache) { ++j; continue; }
            if (Unit(hd) < p.decay * (0.35f + 1.3f * rise(q))) out.parts.erase(out.parts.begin() + j);
            else ++j;
        }
    }

    // Repair: drop every part whose absolute footprint cells do not reach the ground floor. Connectivity uses
    // the six-face neighbours of the absolute cell coordinates returned by Plot::Footprint.
    if (!out.parts.empty()) {
        std::map<std::tuple<int, int, int>, std::vector<int>> owners;
        std::vector<std::vector<std::tuple<int, int, int>>> cellsOf(out.parts.size());
        for (int i = 0; i < (int)out.parts.size(); ++i) {
            std::vector<std::pair<Int3, CellShape>> footprint;
            Plot::Footprint(out.parts[i], footprint);
            for (const auto& cell : footprint) {
                owners[{ cell.first.x, cell.first.y, cell.first.z }].push_back(i);
                cellsOf[i].push_back({ cell.first.x, cell.first.y, cell.first.z });
            }
        }

        // Flood over parts: a part on the ground is supported, and so is every part with a cell face-adjacent to
        // any cell of a supported part (all of a part's cells spread, not only the one it was reached through).
        std::vector<bool> supported(out.parts.size(), false);
        std::vector<int> queue;
        for (int i = 0; i < (int)out.parts.size(); ++i)
            for (const auto& c : cellsOf[i])
                if (std::get<1>(c) == 0) { supported[i] = true; queue.push_back(i); break; }
        static const int kStep[6][3] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };
        for (size_t head = 0; head < queue.size(); ++head) {
            for (const auto& c : cellsOf[queue[head]])
                for (const auto& s : kStep) {
                    auto found = owners.find({ std::get<0>(c) + s[0], std::get<1>(c) + s[1], std::get<2>(c) + s[2] });
                    if (found == owners.end()) continue;
                    for (int partIndex : found->second)
                        if (!supported[partIndex]) { supported[partIndex] = true; queue.push_back(partIndex); }
                }
        }

        std::vector<Part> kept;
        kept.reserve(out.parts.size());
        for (int i = 0; i < (int)out.parts.size(); ++i) {
            if (supported[i]) kept.push_back(out.parts[i]);
            else ++out.repaired;
        }
        out.parts.swap(kept);
    }

    // Normalise: put the built footprint at the origin without changing its relative layout.
    if (!out.parts.empty()) {
        Int3 minimum = out.parts.front().origin;
        for (const Part& part : out.parts) {
            minimum.x = std::min(minimum.x, part.origin.x);
            minimum.y = std::min(minimum.y, part.origin.y);
            minimum.z = std::min(minimum.z, part.origin.z);
        }
        for (Part& part : out.parts) {
            part.origin.x -= minimum.x;
            part.origin.y -= minimum.y;
            part.origin.z -= minimum.z;
        }
        for (auto& loot : out.loots) {
            loot.second.x -= minimum.x;
            loot.second.y -= minimum.y;
            loot.second.z -= minimum.z;
        }
        // Ladders are in cells; doors in bu (u cells; the wall ring sits on even cells, so the shift is even)
        for (SpLadder& l : out.ladders) { l.x -= minimum.x; l.z -= minimum.z; l.y -= minimum.y; l.y0 -= minimum.y; l.y1 -= minimum.y; }
        for (SpDoor& d : out.doors) { d.x -= SpBuIdx(minimum.x, u); d.y -= SpBuIdx(minimum.z, u); }
    }

    return true;
}

bool StructPlan_Build(const std::string& text, const SiteBrief& brief, unsigned seed, SpBuilt& out, std::vector<SpIssue>& issues) {
    StructPlan p;
    std::string err;
    if (!StructPlan_Parse(text, p, err)) { issues.push_back({ "parse", err }); return false; }
    StructPlan_CheckPlan(p, issues);
    if (!issues.empty()) return false;
    SpLayout L = StructPlan_Layout(p, seed, SpLimits{}, issues);
    if (!issues.empty()) return false;
    StructPlan_BuildShell(p, L, out);
    return StructPlan_BuildDetail(p, L, seed, brief, out);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {

const char* kBase = "plan 1\nname Detail props\nkind ruin\nbiomes Meadow\nstyle stone_brick oak_planks\nfootprint 16 8\nfloors 1\nroof none\nstory test \"built by @founder long ago\"\nroom a 0 8 8 hearth\nroom b 0 8 8 storage\nlink outside a door\nlink a b door\n";

const char* kWall = "plan 1\nname Wall count\nkind ruin\nbiomes Meadow\nstyle stone_brick oak_planks\nfootprint 8 8\nfloors 1\nroof none\nstory test \"wall count test plan for the shell\"\nroom a 0 8 8 entry\nlink outside a door\n";

const char* kWall2 = "plan 1\nname Wall count\nkind ruin\nbiomes Meadow\nstyle stone_brick oak_planks\nfootprint 8 8\nfloors 1\nroof none\nstory test \"wall count test plan for the shell\"\nroom a 0 8 8 entry\nlink outside a door\n";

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
    // Pushed one by one: GCC 13's vector::operator=(initializer_list) trips -Werror=nonnull on a false path.
    L.rooms.push_back(SpRect{ 0, 0, 4, 4 });
    L.rooms.push_back(SpRect{ 4, 0, 4, 4 });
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
    // Pushed one by one: GCC 13's vector::operator=(initializer_list) trips -Werror=nonnull on a false path.
    L.rooms.push_back(SpRect{ 0, 0, 4, 4 });
    L.rooms.push_back(SpRect{ 4, 0, 4, 4 });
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
    // Pushed one by one: GCC 13's vector::operator=(initializer_list) trips -Werror=nonnull on a false path.
    L.rooms.push_back(SpRect{ 0, 0, 4, 4 });
    L.rooms.push_back(SpRect{ 4, 0, 4, 4 });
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

TEST(StructPlanDetail, PropsByCulture) {
    const PropEntry* n = FindRoomProps("native", "shrine");
    ASSERT_NE(n, nullptr);
    ASSERT_EQ(n->props.size(), 2u); // torch 3 wall, decor 1 centre
    EXPECT_EQ(n->props[0].count, 3);
    const PropEntry* m = FindRoomProps("medieval", "shrine");
    ASSERT_NE(m, nullptr);
    EXPECT_EQ(m->props[0].count, 2);
    EXPECT_EQ(FindRoomProps("native", "no_such_tag"), nullptr);
}

TEST(StructPlanDetail, CollapsedRemovesTop) {
    StructPlan p;
    std::string err;
    ASSERT_TRUE(StructPlan_Parse(std::string(kWall) + "damage a collapsed 0.9\n", p, err)) << err;
    SpLayout L;
    // Pushed one by one: GCC 13's vector::operator=(initializer_list) trips -Werror=nonnull on a false path.
    L.rooms.push_back(SpRect{ 0, 0, 4, 4 });
    SpBuilt out;
    ASSERT_TRUE(StructPlan_BuildShell(p, L, out));
    SiteBrief brief;
    ASSERT_TRUE(StructPlan_BuildDetail(p, L, 5u, brief, out));

    int blocks = 0;
    for (const Part& q : out.parts) {
        if (q.type != PartType::Block) continue;
        ++blocks;
        EXPECT_NE(q.origin.y, 4) << "the top level of the wall falls first";
    }
    EXPECT_LT(blocks, 34);
}

TEST(StructPlanDetail, BurntTurnsBasalt) {
    StructPlan p;
    std::string err;
    ASSERT_TRUE(StructPlan_Parse(std::string(kWall) + "damage a burnt 1.0\n", p, err)) << err;
    SpLayout L;
    // Pushed one by one: GCC 13's vector::operator=(initializer_list) trips -Werror=nonnull on a false path.
    L.rooms.push_back(SpRect{ 0, 0, 4, 4 });
    SpBuilt out;
    ASSERT_TRUE(StructPlan_BuildShell(p, L, out));
    SiteBrief brief;
    ASSERT_TRUE(StructPlan_BuildDetail(p, L, 5u, brief, out));

    const int stone = BuildMaterialForItem("stone_brick");
    const int basalt = BuildMaterialForItem("basalt_brick");
    bool sawBasalt = false;
    for (const Part& q : out.parts) {
        if (q.type != PartType::Block) continue;
        EXPECT_NE((int)q.material, stone) << "the fire takes the wall material";
        if ((int)q.material == basalt) sawBasalt = true;
    }
    EXPECT_TRUE(sawBasalt);
}

TEST(StructPlanDetail, DecayKeepsNothingAtOne) {
    StructPlan p;
    std::string err;
    ASSERT_TRUE(StructPlan_Parse(std::string(kWall) + "decay 0.9\n", p, err)) << err;
    SpLayout L;
    // Pushed one by one: GCC 13's vector::operator=(initializer_list) trips -Werror=nonnull on a false path.
    L.rooms.push_back(SpRect{ 0, 0, 4, 4 });
    SpBuilt out;
    ASSERT_TRUE(StructPlan_BuildShell(p, L, out));
    SiteBrief brief;
    ASSERT_TRUE(StructPlan_BuildDetail(p, L, 5u, brief, out));

    int blocks = 0;
    for (const Part& q : out.parts)
        if (q.type == PartType::Block) ++blocks;
    EXPECT_LT(blocks, 34);
    EXPECT_GT(blocks, 0);
}

TEST(StructPlanDetail, RepairDropsFloaters) {
    StructPlan p;
    std::string err;
    ASSERT_TRUE(StructPlan_Parse(kWall2, p, err)) << err;
    SpLayout L;
    // Pushed one by one: GCC 13's vector::operator=(initializer_list) trips -Werror=nonnull on a false path.
    L.rooms.push_back(SpRect{ 0, 0, 4, 4 });
    SiteBrief brief;
    SpBuilt out;
    ASSERT_TRUE(StructPlan_BuildShell(p, L, out));
    out.parts.push_back(Part{ PartType::Block, { 2, 12, 2 }, 0, 0 });
    ASSERT_TRUE(StructPlan_BuildDetail(p, L, 5u, brief, out));

    EXPECT_EQ(out.repaired, 1);
    for (const Part& q : out.parts) EXPECT_NE(q.origin.y, 12);
    EXPECT_EQ(out.size.x, 8);
    EXPECT_EQ(out.size.y, 6);
    EXPECT_EQ(out.size.z, 8);
}

TEST(StructPlanDetail, BuildEndToEnd) {
    SpBuilt out;
    std::vector<SpIssue> issues;
    SiteBrief brief;
    ASSERT_TRUE(StructPlan_Build(kWall2, brief, 5u, out, issues));
    for (const SpIssue& issue : issues)
        std::printf("%s: %s\n", issue.validator.c_str(), issue.message.c_str());
    ASSERT_TRUE(issues.empty());

    int blocks = 0;
    for (const Part& q : out.parts)
        if (q.type == PartType::Block) ++blocks;
    EXPECT_EQ(blocks, 34);
}

TEST(StructPlanDetail, NoPartsOverlap) {
    for (const char* kind : { "ruin", "camp" }) {
        for (unsigned seed = 1; seed <= 40; seed++) {
            SiteBrief brief = StructPlan_PlaceholderBrief(kind, "Meadow", seed);
            SpBuilt out;
            std::vector<SpIssue> issues;
            ASSERT_TRUE(StructPlan_Build(StructPlan_RuleWrite(brief, seed), brief, seed, out, issues));

            std::set<std::tuple<int, int, int>> cells;
            for (const Part& q : out.parts) {
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(q, fp);
                for (const auto& c : fp) {
                    auto cell = std::make_tuple(c.first.x, c.first.y, c.first.z);
                    if (!cells.insert(cell).second) {
                        ADD_FAILURE() << kind << " seed " << seed << " cell (" << std::get<0>(cell) << ", "
                                      << std::get<1>(cell) << ", " << std::get<2>(cell) << ") part " << (int)q.type;
                        break;
                    }
                }
            }

            for (const auto& loot : out.loots) {
                bool found = false;
                for (const Part& q : out.parts) {
                    if ((q.type == PartType::Chest || q.type == PartType::RuinCache) && q.origin == loot.second) {
                        found = true;
                        break;
                    }
                }
                EXPECT_TRUE(found) << kind << " seed " << seed << " loot origin has no chest or cache";
            }
        }
    }
}

TEST(StructPlanDetail, DecorPlacedV2) {
    // (#3244 E11 C30) Every culture's own building gets decor from its own catalog entries, and no two parts share a cell.
    const std::pair<const char*, const char*> cases[] = { { "medieval", "hall" }, { "native", "hall" }, { "steampunk", "hall" }, { "colony", "hab" } };
    for (const auto& cse : cases) {
        int total = 0;
        for (unsigned seed = 1; seed <= 20; ++seed) {
            SiteBrief brief;
            brief.building = cse.second;
            brief.culture = cse.first;
            brief.size = "small";
            brief.storeys = 1;
            brief.wear = 0.f;
            SpBuilt out;
            std::vector<SpIssue> issues;
            ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, issues)) << cse.first << " seed " << seed;
            ASSERT_EQ(out.roles.size(), out.parts.size());
            std::set<std::tuple<int, int, int>> cells;
            for (size_t j = 0; j < out.parts.size(); ++j) {
                if (out.roles[j] == SpRole::Prop
                    && (out.parts[j].type == PartType::Decor || out.parts[j].type == PartType::DecorTall)) {
                    ++total;
                    const DecorEntry* e = Decor_Get(out.parts[j].material);
                    ASSERT_NE(e, nullptr) << cse.first << " seed " << seed;
                    bool own = false;
                    for (const std::string& c : e->cultures) if (c == cse.first) own = true;
                    EXPECT_TRUE(own) << cse.first << " seed " << seed << " decor " << e->name;
                }
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(out.parts[j], fp);
                for (const auto& c : fp) {
                    const auto key = std::make_tuple(c.first.x, c.first.y, c.first.z);
                    EXPECT_TRUE(cells.insert(key).second)
                        << cse.first << " seed " << seed << " cell (" << c.first.x << ", " << c.first.y << ", "
                        << c.first.z << ") part " << (int)out.parts[j].type;
                }
            }
        }
        EXPECT_GT(total, 0) << cse.first;
    }
}

TEST(StructPlanDetail, PropsKeepWaysClear) {
    for (unsigned seed = 1; seed <= 20; ++seed) {
        SiteBrief brief;
        brief.building = "hall";
        brief.culture = "medieval";
        brief.size = "small";
        brief.storeys = 2;
        brief.wear = 0.f;
        SpBuilt out;
        std::vector<SpIssue> issues;
        ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, issues)) << "seed " << seed;
        for (size_t j = 0; j < out.parts.size(); ++j) {
            if (out.roles[j] != SpRole::Prop) continue;
            const Int3 origin = out.parts[j].origin;
            const int bx = origin.x / 2, bz = origin.z / 2; // the prop's bu (1 bu = 2 cells)
            for (const SpDoor& d : out.doors) {
                // Chebyshev distance 1: a prop on the door's bu or beside it stands in the doorway.
                if (std::abs(bx - d.x) <= 1 && std::abs(bz - d.y) <= 1)
                    ADD_FAILURE() << "seed " << seed << " prop at " << origin.x << "," << origin.z << " blocks a door";
            }
        }
    }
}

TEST(StructPlanDetail, ChestsInStorageV2) {
    // (#3244 E13 C37) Every v2 loot is a chest at its cell, with the culture's table.
    const std::pair<const char*, const char*> cases[] = { { "medieval", "hall" }, { "native", "hall" }, { "steampunk", "hall" }, { "colony", "hab" } };
    for (const auto& cse : cases) {
        int total = 0;
        for (unsigned seed = 1; seed <= 10; ++seed) {
            SiteBrief brief;
            brief.building = cse.second;
            brief.culture = cse.first;
            brief.size = "small";
            brief.storeys = 1;
            brief.wear = 0.f;
            SpBuilt out;
            std::vector<SpIssue> issues;
            ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, issues)) << cse.first << " seed " << seed;
            const std::string want = (cse.first == std::string("colony") || cse.first == std::string("steampunk")) ? "crash_tech" : "ruin_common";
            for (const auto& loot : out.loots) {
                bool found = false;
                for (const Part& q : out.parts)
                    if (q.type == PartType::Chest && q.origin == loot.second) found = true;
                EXPECT_TRUE(found) << cse.first << " seed " << seed << " loot origin has no chest";
                EXPECT_EQ(loot.first, want) << cse.first << " seed " << seed;
            }
            total += (int)out.loots.size();
        }
        EXPECT_GT(total, 0) << cse.first;
    }
}

TEST(StructPlanDetail, MachineWreckScrapOnly) {
    // (#3244 E11 C31) Machine wrecks break open for scrap only: no working machine stands among them, and a wreck is
    // the only part that breaks into machine_scrap.
    const std::pair<const char*, const char*> cases[] = { { "steampunk", "workshop" }, { "colony", "hab" } };
    for (const auto& cse : cases) {
        int wrecks = 0;
        for (unsigned seed = 1; seed <= 30; ++seed) {
            SiteBrief brief;
            brief.building = cse.second;
            brief.culture = cse.first;
            brief.size = "small";
            brief.storeys = 1;
            brief.wear = 0.f;
            SpBuilt out;
            std::vector<SpIssue> issues;
            ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, issues)) << cse.first << " seed " << seed;
            for (size_t j = 0; j < out.parts.size(); ++j) {
                const Part& part = out.parts[j];
                // A loot chest and a cold campfire count as machines (IsMachine) and are meant to be there.
                EXPECT_FALSE(IsMachine(part.type) && part.type != PartType::Chest && part.type != PartType::Campfire) << cse.first << " seed " << seed << " part " << (int)part.type;
                if (Decor_PartBreakTable(part) == "machine_scrap") ++wrecks;
            }
        }
        EXPECT_GT(wrecks, 0) << cse.first;
    }
    // Medieval has no wreck entries of its own: no part there breaks into machine_scrap.
    for (unsigned seed = 1; seed <= 30; ++seed) {
        SiteBrief brief;
        brief.building = "hall";
        brief.culture = "medieval";
        brief.size = "small";
        brief.storeys = 1;
        brief.wear = 0.f;
        SpBuilt out;
        std::vector<SpIssue> issues;
        ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, issues)) << "medieval seed " << seed;
        for (size_t j = 0; j < out.parts.size(); ++j)
            EXPECT_NE(Decor_PartBreakTable(out.parts[j]), "machine_scrap") << "medieval seed " << seed;
    }
}

TEST(StructPlanDetail, SpBuIdxGridUnit) {
    EXPECT_EQ(SpBuIdx(0, 2), 0);
    EXPECT_EQ(SpBuIdx(2, 2), 1);
    EXPECT_EQ(SpBuIdx(-1, 2), -1);
    EXPECT_EQ(SpBuIdx(-3, 2), -2);
    EXPECT_EQ(SpBuIdx(2, 1), 2);
    EXPECT_EQ(SpBuIdx(-1, 1), -1);

    // Determinism: the same brief and seed always produce identical parts.
    for (unsigned seed = 1; seed <= 5; ++seed) {
        SiteBrief brief;
        brief.building = "cottage";
        brief.culture = "medieval";
        brief.size = "small";
        brief.storeys = 1;
        brief.wear = 0.f;

        SpBuilt out1;
        std::vector<SpIssue> issues1;
        ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out1, issues1)) << "seed " << seed;

        SpBuilt out2;
        std::vector<SpIssue> issues2;
        ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out2, issues2)) << "seed " << seed;

        ASSERT_EQ(out1.parts.size(), out2.parts.size()) << "seed " << seed;
        for (size_t i = 0; i < out1.parts.size(); ++i) {
            EXPECT_EQ(out1.parts[i].type, out2.parts[i].type) << "seed " << seed << " part " << i;
            EXPECT_EQ(out1.parts[i].origin.x, out2.parts[i].origin.x) << "seed " << seed << " part " << i;
            EXPECT_EQ(out1.parts[i].origin.y, out2.parts[i].origin.y) << "seed " << seed << " part " << i;
            EXPECT_EQ(out1.parts[i].origin.z, out2.parts[i].origin.z) << "seed " << seed << " part " << i;
            EXPECT_EQ(out1.parts[i].orient, out2.parts[i].orient) << "seed " << seed << " part " << i;
            EXPECT_EQ(out1.parts[i].material, out2.parts[i].material) << "seed " << seed << " part " << i;
            EXPECT_EQ(out1.roles[i], out2.roles[i]) << "seed " << seed << " part " << i;
        }
        EXPECT_GT(out1.parts.size(), 0u) << "seed " << seed;
    }
}

TEST(StructPlanDetail, DecorGridOneStep) {
    EXPECT_TRUE(DecorBuOk(2, 3, 5));
    EXPECT_TRUE(DecorBuOk(2, 0, 1));
    EXPECT_TRUE(DecorBuOk(1, 2, 4));
    EXPECT_TRUE(DecorBuOk(1, -2, 0));
    EXPECT_FALSE(DecorBuOk(1, 3, 4));
    EXPECT_FALSE(DecorBuOk(1, 2, 5));

    std::set<std::tuple<int, int, int>> cells;
    int bx[] = { 2, 4, 2, 4 };
    int by[] = { 2, 2, 4, 4 };
    for (int i = 0; i < 4; ++i) {
        Part p{ PartType::Decor, { bx[i], 0, by[i] }, 0, 0 };
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(p, fp);
        for (const auto& c : fp) {
            EXPECT_TRUE(cells.insert(std::make_tuple(c.first.x, c.first.y, c.first.z)).second);
        }
    }

    Part offLattice{ PartType::Decor, { 3, 0, 2 }, 0, 0 };
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(offLattice, fp);
    bool shares = false;
    for (const auto& c : fp) {
        if (cells.count(std::make_tuple(c.first.x, c.first.y, c.first.z))) {
            shares = true;
            break;
        }
    }
    EXPECT_TRUE(shares);
}

TEST(StructPlanDetail, ChestCampfireGridOneStep) {
    for (int bx = 0; bx <= 6; ++bx) // u = 2: placement unchanged
        for (int by = 0; by <= 6; ++by)
            EXPECT_TRUE(TwoCellPropBuOk(2, bx, by));
    EXPECT_TRUE(TwoCellPropBuOk(1, 2, 4));
    EXPECT_TRUE(TwoCellPropBuOk(1, -2, 0));
    EXPECT_FALSE(TwoCellPropBuOk(1, 3, 4));
    EXPECT_FALSE(TwoCellPropBuOk(1, 2, 5));

    std::set<std::tuple<int, int, int>> cells; // u = 1: even-bus parts share no cell
    Part on[] = { { PartType::Chest, { 2, 0, 2 }, 0, 0 },
                  { PartType::Campfire, { 4, 0, 2 }, 0, 0 },
                  { PartType::Decor, { 2, 0, 4 }, 0, 0 } };
    for (const Part& q : on) {
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(q, fp);
        for (const auto& c : fp)
            EXPECT_TRUE(cells.insert(std::make_tuple(c.first.x, c.first.y, c.first.z)).second);
    }
    Part off{ PartType::Chest, { 3, 0, 2 }, 0, 0 }; // odd bus: straddles into the cells above
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(off, fp);
    bool shares = false;
    for (const auto& c : fp)
        if (cells.count(std::make_tuple(c.first.x, c.first.y, c.first.z))) { shares = true; break; }
    EXPECT_TRUE(shares);
}

#endif // RAYLIBGAME_UNIT_TESTS
