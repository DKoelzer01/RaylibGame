#ifndef SETTLEMENTROOMS_H
#define SETTLEMENTROOMS_H

// Settlement rooms (#3775): enclosed rooms with at least one door, each given a role from its furniture.
// Derived, never saved.

#include "stationvolumes.h"
#include <algorithm>
#include <unordered_set>
#include <vector>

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
};

// The rooms of `plot`: the sealed cells of each connected set of empty cells that touch at least one door on their
// boundary. A door (gate, hatch or airlock) always seals, even when open: it is part of the wall between rooms.
inline std::vector<SettlementRoom> Settlement_FindRooms(const Plot& plot) {
    std::vector<SettlementRoom> rooms;
    if (plot.cells.empty()) return rooms;
    // The occupied box grown by one cell all round; its corner cell is empty, so the outside.
    Int3 lo = plot.cells.begin()->first, hi = lo;
    for (const auto& kv : plot.cells) {
        lo = { std::min(lo.x, kv.first.x), std::min(lo.y, kv.first.y), std::min(lo.z, kv.first.z) };
        hi = { std::max(hi.x, kv.first.x), std::max(hi.y, kv.first.y), std::max(hi.z, kv.first.z) };
    }
    lo = { lo.x - 1, lo.y - 1, lo.z - 1 };
    hi = { hi.x + 1, hi.y + 1, hi.z + 1 };
    auto seals = [&](Int3 c) {
        const auto it = plot.cells.find(c);
        if (it == plot.cells.end()) return false;
        const Part& p = plot.parts[it->second.part];
        if (p.type == PartType::Gate || IsHatchType(p.type)) return true; // a door seals, open or shut
        if (!it->second.shape.full || PartPassesAir(p)) return false;
        const auto d = plot.damage.find(it->second.part);
        return d == plot.damage.end() || d->second < 1.0f;
    };
    auto isDoor = [&](Int3 c) {
        const auto it = plot.cells.find(c);
        if (it == plot.cells.end()) return false;
        const Part& p = plot.parts[it->second.part];
        return p.type == PartType::Gate || IsHatchType(p.type);
    };
    std::unordered_set<Int3> seen;
    auto fill = [&](Int3 start, std::vector<Int3>& members) { // a stack fill of the non-sealing cells connected to `start`
        std::vector<Int3> stack{ start };
        seen.insert(start);
        members.push_back(start);
        while (!stack.empty()) {
            const Int3 c = stack.back();
            stack.pop_back();
            const Int3 n[6] = { { c.x + 1, c.y, c.z }, { c.x - 1, c.y, c.z }, { c.x, c.y + 1, c.z }, { c.x, c.y - 1, c.z }, { c.x, c.y, c.z + 1 }, { c.x, c.y, c.z - 1 } };
            for (const Int3& m : n) {
                if (m.x < lo.x || m.y < lo.y || m.z < lo.z || m.x > hi.x || m.y > hi.y || m.z > hi.z) continue;
                if (seals(m) || !seen.insert(m).second) continue;
                stack.push_back(m);
                members.push_back(m);
            }
        }
    };
    std::vector<Int3> outside;
    fill(lo, outside); // the outside: dropped, but its cells stay in `seen`
    for (int z = lo.z; z <= hi.z; ++z)
        for (int y = lo.y; y <= hi.y; ++y)
            for (int x = lo.x; x <= hi.x; ++x) {
                const Int3 c{ x, y, z };
                if (seals(c) || seen.count(c)) continue;
                SettlementRoom r;
                r.seed = c;
                fill(c, r.members);
                r.cells = (int)r.members.size();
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
                    const auto it = plot.cells.find(m);
                    if (it != plot.cells.end()) parts.insert(it->second.part);
                    for (const Int3& d : n) {
                        const Int3 f{ m.x + d.x, m.y + d.y, m.z + d.z };
                        const auto fit = plot.cells.find(f);
                        if (fit != plot.cells.end()) parts.insert(fit->second.part);
                    }
                }
                for (int part : parts) {
                    const Part& p = plot.parts[part];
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
    return rooms;
}

#endif // SETTLEMENTROOMS_H
