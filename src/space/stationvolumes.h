#ifndef STATIONVOLUMES_H
#define STATIONVOLUMES_H

// Plan 13 step 3 (#1275): the sealed rooms of a station plot, found from its parts. A room is a set of empty cells enclosed
// by cells that seal air; one that touches the outside (a missing or destroyed wall cell) is not a room: its air is gone,
// which is how a breach vents it. The air model (stationair.h) gets one module per room.

#include "plots.h"
#include <algorithm>
#include <unordered_set>
#include <vector>

// A part that lets air through even in a full cell: wiring, belts, pipes, a torch, a ladder, a fence or a gate (a gate is a
// door: doors between rooms come with the module parts).
inline bool PartPassesAir(PartType t) {
    return t == PartType::Cable || t == PartType::Conveyor || t == PartType::Pipe || t == PartType::Outlet || t == PartType::Torch ||
           t == PartType::Ladder || t == PartType::Fence || t == PartType::Gate || t == PartType::Shaft || t == PartType::Lever;
}

struct AirRoom {
    int cells = 0;       // empty cells in it
    float volume = 0.0f; // m^3
    Int3 seed{};         // one of its cells
};

// The enclosed rooms of `plot`: flood fill (6-connected) of the cells that do not seal air, from a shell one cell outside
// the occupied box; what that reaches is outside, every other connected set of such cells is a room. A cell seals air when its
// part fills it (CellShape::full), is not in PartPassesAir and is not out of action (Plot::damage >= 1: a destroyed part
// stays attached but no longer holds air).
inline std::vector<AirRoom> Station_FindRooms(const Plot& plot) {
    std::vector<AirRoom> rooms;
    if (plot.cells.empty()) return rooms;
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
        if (!it->second.shape.full || PartPassesAir(p.type)) return false;
        const auto d = plot.damage.find(it->second.part);
        return d == plot.damage.end() || d->second < 1.0f;
    };
    std::unordered_set<Int3> seen;
    auto fill = [&](Int3 start, int& count) { // a stack fill of the non-sealing cells connected to `start` inside the box
        std::vector<Int3> stack{ start };
        seen.insert(start);
        while (!stack.empty()) {
            const Int3 c = stack.back();
            stack.pop_back();
            ++count;
            const Int3 n[6] = { { c.x + 1, c.y, c.z }, { c.x - 1, c.y, c.z }, { c.x, c.y + 1, c.z }, { c.x, c.y - 1, c.z }, { c.x, c.y, c.z + 1 }, { c.x, c.y, c.z - 1 } };
            for (const Int3& m : n) {
                if (m.x < lo.x || m.y < lo.y || m.z < lo.z || m.x > hi.x || m.y > hi.y || m.z > hi.z) continue;
                if (seals(m) || !seen.insert(m).second) continue;
                stack.push_back(m);
            }
        }
    };
    int outside = 0;
    fill(lo, outside); // the box's corner cell is empty by construction: the outside
    for (int z = lo.z; z <= hi.z; ++z)
        for (int y = lo.y; y <= hi.y; ++y)
            for (int x = lo.x; x <= hi.x; ++x) {
                const Int3 c{ x, y, z };
                if (seals(c) || seen.count(c)) continue;
                AirRoom r;
                r.seed = c;
                fill(c, r.cells);
                r.volume = (float)r.cells * kCellSize * kCellSize * kCellSize;
                rooms.push_back(r);
            }
    return rooms;
}

#endif
