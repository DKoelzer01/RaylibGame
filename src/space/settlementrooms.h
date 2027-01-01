#ifndef SETTLEMENTROOMS_H
#define SETTLEMENTROOMS_H

// Settlement rooms (#3775): enclosed rooms with at least one door, each given a role from its furniture.
// Derived, never saved. The game reads them through Settlement_Rooms, which scans a large plot on a job (#5611).
// In build mode the rooms near the camera are outlined on their floor, in a colour per role.

#include "stationvolumes.h"
#include <algorithm>
#include <unordered_set>
#include <utility>
#include <vector>

class Scene;

enum SettlementRole { kRoleNone = 0, kRoleBedroom, kRoleWorkshop, kRoleKitchen, kRoleLibrary, kRoleStorage, kRoleCouncil, kRoleCount };
struct FurnitureEntry { PartType type; SettlementRole role; };
constexpr FurnitureEntry kFurniture[] = { // data-driven
    { PartType::Bed, kRoleBedroom },
    { PartType::Anvil, kRoleWorkshop }, { PartType::Kiln, kRoleWorkshop },
    { PartType::Bloomery, kRoleWorkshop }, { PartType::ForgeHammer, kRoleWorkshop },
    { PartType::Cauldron, kRoleKitchen }, { PartType::Campfire, kRoleKitchen },
    { PartType::ResearchTable, kRoleLibrary }, { PartType::Chest, kRoleStorage },
    { PartType::Table, kRoleKitchen }, { PartType::Bench, kRoleWorkshop }, // (#3775) appended
    { PartType::Shelf, kRoleLibrary }, { PartType::Seat, kRoleCouncil },
};
struct SettlementRoom {
    std::vector<Int3> members;
    int cells = 0;
    Int3 seed{};
    int doors = 0; // distinct door cells sharing a face with a member cell
    SettlementRole role = kRoleNone;
    int furniture[kRoleCount] = {}; // distinct part count per role
    std::vector<std::pair<Vector3, Vector3>> outline; // filled by Settlement_Rooms only (which drops `members`)
};

// The rooms of `plot`: the sealed cells of each connected set of empty cells that touch at least one door on their
// boundary. A door (gate, hatch or airlock) always seals, even when open: it is part of the wall between rooms.
// It reads nothing but its arguments, so a job can run it on a copy of them.
using SettlementCells = std::unordered_map<Int3, Plot::CellRef>;

// The occupied box grown by one cell all round; its corner cell is empty, so the outside. `cells` must not be empty.
inline std::pair<Int3, Int3> Settlement_ScanBox(const SettlementCells& cells) {
    Int3 lo = cells.begin()->first, hi = lo;
    for (const auto& kv : cells) {
        lo = { std::min(lo.x, kv.first.x), std::min(lo.y, kv.first.y), std::min(lo.z, kv.first.z) };
        hi = { std::max(hi.x, kv.first.x), std::max(hi.y, kv.first.y), std::max(hi.z, kv.first.z) };
    }
    return { { lo.x - 1, lo.y - 1, lo.z - 1 }, { hi.x + 1, hi.y + 1, hi.z + 1 } };
}

inline std::vector<SettlementRoom> Settlement_FindRooms(const SettlementCells& cells, const std::vector<Part>& plotParts,
                                                        const std::unordered_map<int, float>& damage, long long* visited = nullptr) {
    std::vector<SettlementRoom> rooms;
    if (visited) *visited = 0;
    if (cells.empty()) return rooms;
    auto seals = [&](Int3 c) {
        const auto it = cells.find(c);
        if (it == cells.end()) return false;
        const Part& p = plotParts[it->second.part];
        if (p.type == PartType::Gate || IsHatchType(p.type)) return true; // a door seals, open or shut
        if (!it->second.shape.full || PartPassesAir(p)) return false;
        const auto d = damage.find(it->second.part);
        return d == damage.end() || d->second < 1.0f;
    };
    auto isDoor = [&](Int3 c) {
        const auto it = cells.find(c);
        if (it == cells.end()) return false;
        const Part& p = plotParts[it->second.part];
        return p.type == PartType::Gate || IsHatchType(p.type);
    };
    // Cluster occupied cells by 26-connectivity, so the flood never walks empty space between separate structures.
    std::vector<std::pair<Int3, Int3>> boxes;
    {
        std::unordered_set<Int3> clusterSeen;
        for (const auto& kv : cells) {
            const Int3 start = kv.first;
            if (clusterSeen.count(start)) continue;
            Int3 lo = start, hi = start;
            std::vector<Int3> stack{ start };
            clusterSeen.insert(start);
            while (!stack.empty()) {
                const Int3 c = stack.back();
                stack.pop_back();
                lo = { std::min(lo.x, c.x), std::min(lo.y, c.y), std::min(lo.z, c.z) };
                hi = { std::max(hi.x, c.x), std::max(hi.y, c.y), std::max(hi.z, c.z) };
                for (int dz = -1; dz <= 1; ++dz)
                    for (int dy = -1; dy <= 1; ++dy)
                        for (int dx = -1; dx <= 1; ++dx) {
                            if (dx == 0 && dy == 0 && dz == 0) continue;
                            const Int3 m{ c.x + dx, c.y + dy, c.z + dz };
                            if (cells.count(m) && clusterSeen.insert(m).second) stack.push_back(m);
                        }
            }
            boxes.push_back({ { lo.x - 1, lo.y - 1, lo.z - 1 }, { hi.x + 1, hi.y + 1, hi.z + 1 } }); // grown by one cell all round
        }
    }
    // Merge boxes that overlap or touch, until none do: a shared wall must stay in one box.
    for (bool merged = true; merged;) {
        merged = false;
        for (size_t i = 0; i < boxes.size() && !merged; ++i)
            for (size_t j = i + 1; j < boxes.size(); ++j) {
                const auto& a = boxes[i];
                const auto& b = boxes[j];
                if (a.first.x <= b.second.x + 1 && b.first.x <= a.second.x + 1 &&
                    a.first.y <= b.second.y + 1 && b.first.y <= a.second.y + 1 &&
                    a.first.z <= b.second.z + 1 && b.first.z <= a.second.z + 1) {
                    boxes[i] = { { std::min(a.first.x, b.first.x), std::min(a.first.y, b.first.y), std::min(a.first.z, b.first.z) },
                                 { std::max(a.second.x, b.second.x), std::max(a.second.y, b.second.y), std::max(a.second.z, b.second.z) } };
                    boxes.erase(boxes.begin() + (long)j);
                    merged = true;
                    break;
                }
            }
    }
    long long fillInserted = 0;
    for (const auto& box : boxes) {
        const Int3 lo = box.first, hi = box.second;
        std::unordered_set<Int3> seen;
        auto fill = [&](Int3 start, std::vector<Int3>& members) { // a stack fill of the non-sealing cells connected to `start`
            std::vector<Int3> stack{ start };
            if (seen.insert(start).second) ++fillInserted;
            members.push_back(start);
            while (!stack.empty()) {
                const Int3 c = stack.back();
                stack.pop_back();
                const Int3 n[6] = { { c.x + 1, c.y, c.z }, { c.x - 1, c.y, c.z }, { c.x, c.y + 1, c.z }, { c.x, c.y - 1, c.z }, { c.x, c.y, c.z + 1 }, { c.x, c.y, c.z - 1 } };
                for (const Int3& m : n) {
                    if (m.x < lo.x || m.y < lo.y || m.z < lo.z || m.x > hi.x || m.y > hi.y || m.z > hi.z) continue;
                    if (seals(m) || !seen.insert(m).second) continue;
                    ++fillInserted;
                    stack.push_back(m);
                    members.push_back(m);
                }
            }
        };
        for (int z = lo.z; z <= hi.z; ++z)
            for (int y = lo.y; y <= hi.y; ++y)
                for (int x = lo.x; x <= hi.x; ++x) {
                    const Int3 c{ x, y, z };
                    if (seals(c) || seen.count(c)) continue;
                    SettlementRoom r;
                    r.seed = c;
                    fill(c, r.members);
                    r.cells = (int)r.members.size();
                    bool touchesBorder = false; // a fill reaching the box border is the outside, as in the old lo-corner fill
                    for (const Int3& m : r.members)
                        if (m.x == lo.x || m.x == hi.x || m.y == lo.y || m.y == hi.y || m.z == lo.z || m.z == hi.z) { touchesBorder = true; break; }
                    if (touchesBorder) continue;
                // Doors on the boundary: the set of door-part cells among the members' 6 face neighbours.
                std::unordered_set<Int3> doors;
                const Int3 n[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
                for (const Int3& m : r.members)
                    for (const Int3& d : n) {
                        const Int3 f{ m.x + d.x, m.y + d.y, m.z + d.z };
                        if (isDoor(f)) doors.insert(f);
                    }
                if (doors.empty()) continue; // not a room: no door on its boundary
                r.doors = (int)doors.size();
                // Furniture: the distinct part indices of members and their face neighbours.
                std::unordered_set<int> parts;
                for (const Int3& m : r.members) {
                    const auto it = cells.find(m);
                    if (it != cells.end()) parts.insert(it->second.part);
                    for (const Int3& d : n) {
                        const Int3 f{ m.x + d.x, m.y + d.y, m.z + d.z };
                        const auto fit = cells.find(f);
                        if (fit != cells.end()) parts.insert(fit->second.part);
                    }
                }
                for (int part : parts) {
                    const Part& p = plotParts[part];
                    for (const FurnitureEntry& e : kFurniture) {
                        if (p.type == e.type) {
                            r.furniture[e.role]++; // a part counts once, not per cell
                            break;
                        }
                    }
                }
                // SettlementRole: the strictly largest count; a tie keeps the earlier table order.
                SettlementRole best = kRoleNone;
                int bestCount = 0;
                for (int i = 1; i < kRoleCount; ++i) {
                    if (r.furniture[i] > bestCount) {
                        bestCount = r.furniture[i];
                        best = (SettlementRole)i;
                    }
                }
                r.role = best;
                rooms.push_back(std::move(r));
            }
    }
    std::sort(rooms.begin(), rooms.end(), [](const SettlementRoom& a, const SettlementRoom& b) { // z,y,x order, as the old scan found them
        if (a.seed.z != b.seed.z) return a.seed.z < b.seed.z;
        if (a.seed.y != b.seed.y) return a.seed.y < b.seed.y;
        return a.seed.x < b.seed.x;
    });
    if (visited) *visited = fillInserted;
    return rooms;
}

inline std::vector<SettlementRoom> Settlement_FindRooms(const Plot& plot) {
    return Settlement_FindRooms(plot.cells, plot.parts, plot.damage);
}

// The perimeter of a room's lowest cell layer as line segments in plot metres: just above the floor and just inside
// the walls, so the lines don't z-fight with them.
inline std::vector<std::pair<Vector3, Vector3>> Settlement_RoomOutline(const SettlementRoom& r) {
    std::vector<std::pair<Vector3, Vector3>> lines;
    if (r.members.empty()) return lines;
    int floorY = r.members.front().y;
    for (const Int3& m : r.members) floorY = std::min(floorY, m.y);
    std::unordered_set<Int3> layer;
    for (const Int3& m : r.members) if (m.y == floorY) layer.insert(m);
    constexpr float kIn = 0.03f;
    const float y = floorY * kCellSize + kIn;
    for (const Int3& m : layer) {
        const float x0 = m.x * kCellSize, x1 = x0 + kCellSize, z0 = m.z * kCellSize, z1 = z0 + kCellSize;
        if (!layer.count({ m.x - 1, m.y, m.z })) lines.push_back({ { x0 + kIn, y, z0 }, { x0 + kIn, y, z1 } });
        if (!layer.count({ m.x + 1, m.y, m.z })) lines.push_back({ { x1 - kIn, y, z0 }, { x1 - kIn, y, z1 } });
        if (!layer.count({ m.x, m.y, m.z - 1 })) lines.push_back({ { x0, y, z0 + kIn }, { x1, y, z0 + kIn } });
        if (!layer.count({ m.x, m.y, m.z + 1 })) lines.push_back({ { x0, y, z1 - kIn }, { x1, y, z1 - kIn } });
    }
    return lines;
}

// A scan box of up to this many cells is scanned where it is asked for (a 12x6x12 house is 1568, about 1 ms at -O3).
constexpr long long kSettlementSyncCells = 1600;
// (#5611) The game's one way to a plot's rooms (main thread only): `outline` filled, `members` dropped. A small box is
// scanned in place. A larger one is copied and scanned on a WorldJobs job; until that lands this returns the last
// finished scan (empty before the first), so an answer is late by the job, never partial. A damaged plot is scanned
// again once its scan is `damagedAge` seconds old (at least 1 s on a job). The result is valid until the next call.
// `upToDate` is set to whether the result was scanned from the plot as it is now (versions and destroyed parts): a
// caller that does something it can't undo must ignore a result that wasn't.
const std::vector<SettlementRoom>& Settlement_Rooms(const Plot& plot, double damagedAge = 0.0, bool* upToDate = nullptr);
void Settlement_ResetRooms();     // forgets every plot's scan
int Settlement_InPlaceScans();    // flood fills run on the calling thread so far (tests)

// (inside BeginMode3D) outlines the rooms of every plot near the camera, seen through walls.
void Settlement_DrawRoomOutlines(Scene& world);
int Settlement_RoomOutlinesDrawn(); // how many rooms the last call drew

#endif // SETTLEMENTROOMS_H
