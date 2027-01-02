#ifndef STATIONVOLUMES_H
#define STATIONVOLUMES_H

// Plan 13 step 3 (#1275): the sealed rooms of a station plot, found from its parts. A room is a set of empty cells enclosed
// by cells that seal air; one that touches the outside (a missing or destroyed wall cell) is not a room: its air is gone,
// which is how a breach vents it. The air model (stationair.h) gets one module per room.

#include "plots.h"
#include <algorithm>
#include <unordered_map>
#include <unordered_set>
#include <vector>

// A part that lets air through even in a full cell: wiring, belts, pipes, a torch, a ladder, a fence or a gate (a gate is a
// door: doors between rooms come with the module parts).
// A solid gate (a vault door or a portcullis, shut) is a door that holds air; a plain gate is walked through, and leaks.
inline bool PartPassesAir(const Part& p) {
    const PartType t = p.type;
    return t == PartType::Cable || t == PartType::Conveyor || t == PartType::Pipe || t == PartType::Outlet || t == PartType::Torch ||
           t == PartType::Ladder || t == PartType::Fence || (t == PartType::Gate && !GateSolid(p)) || HatchOpen(p) || t == PartType::Shaft || t == PartType::Lever;
}

struct AirRoom {
    int cells = 0;       // empty cells in it
    float volume = 0.0f; // m^3
    Int3 seed{};         // one of its cells
    std::vector<Int3> members; // every cell of it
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
        const bool door = (p.type == PartType::Gate && GateSolid(p)) || HatchShut(p); // a shut door is a thin board that fills its opening
        if ((!it->second.shape.full && !door) || PartPassesAir(p)) return false;
        const auto d = plot.damage.find(it->second.part);
        return d == plot.damage.end() || d->second < 1.0f;
    };
    std::unordered_set<Int3> seen;
    auto fill = [&](Int3 start, int& count, std::vector<Int3>* members) { // a stack fill of the non-sealing cells connected to `start` inside the box
        std::vector<Int3> stack{ start };
        seen.insert(start);
        while (!stack.empty()) {
            const Int3 c = stack.back();
            stack.pop_back();
            ++count;
            if (members) members->push_back(c);
            const Int3 n[6] = { { c.x + 1, c.y, c.z }, { c.x - 1, c.y, c.z }, { c.x, c.y + 1, c.z }, { c.x, c.y - 1, c.z }, { c.x, c.y, c.z + 1 }, { c.x, c.y, c.z - 1 } };
            for (const Int3& m : n) {
                if (m.x < lo.x || m.y < lo.y || m.z < lo.z || m.x > hi.x || m.y > hi.y || m.z > hi.z) continue;
                if (seals(m) || !seen.insert(m).second) continue;
                stack.push_back(m);
            }
        }
    };
    int outside = 0;
    fill(lo, outside, nullptr); // the box's corner cell is empty by construction: the outside
    for (int z = lo.z; z <= hi.z; ++z)
        for (int y = lo.y; y <= hi.y; ++y)
            for (int x = lo.x; x <= hi.x; ++x) {
                const Int3 c{ x, y, z };
                if (seals(c) || seen.count(c)) continue;
                AirRoom r;
                r.seed = c;
                fill(c, r.cells, &r.members);
                r.volume = (float)r.cells * kCellSize * kCellSize * kCellSize;
                rooms.push_back(std::move(r));
            }
    return rooms;
}

// The pressure (atm) of each room of `now` after the plot changed from `before` (with `beforeP`): a room keeps the volume-
// weighted mean pressure of the old rooms its cells were in; cells that were outside or in no old room count as vacuum, so
// a room sealed off a vented space starts empty and a room split by a new wall keeps its air on both sides. `fresh`: the
// first scan of a plot whose station has a positive reserve, where every room starts at 1 atm (air is derived, not saved:
// only breaches are, as walls); a first scan with an empty reserve starts at 0.
inline std::vector<float> Station_CarryPressure(const std::vector<AirRoom>& before, const std::vector<float>& beforeP, const std::vector<AirRoom>& now, bool fresh) {
    std::vector<float> out(now.size(), fresh ? 1.0f : 0.0f);
    if (fresh) return out;
    std::unordered_map<Int3, float> was; // cell -> its old room's pressure
    for (size_t i = 0; i < before.size() && i < beforeP.size(); ++i)
        for (const Int3& c : before[i].members) was[c] = beforeP[i];
    for (size_t i = 0; i < now.size(); ++i) {
        float sum = 0.0f;
        for (const Int3& c : now[i].members) {
            const auto it = was.find(c);
            if (it != was.end()) sum += it->second;
        }
        out[i] = now[i].members.empty() ? 0.0f : sum / (float)now[i].members.size();
    }
    return out;
}

// (#1275) Refill: a plot carrying a StationCore refills its sealed rooms toward 1.0 atm from the station's air reserve.
constexpr float kAirRefillPerSec = 0.05f; // atm per second toward 1.0 (GUESS, #1275)

// One step of room air: supplied refills p toward 1.0 atm at kAirRefillPerSec per second, taking p's rise times `volume`
// (m^3) out of `reserve` (m^3 of air at 1 atm) and no further than the reserve goes; not supplied leaves both unchanged
// (a room open to space vents at once, #2677). dt: seconds, >= 0, caller clamps it.
inline void Station_StepRoomAir(float& p, float dt, bool supplied, float volume, float& reserve) {
    if (!supplied || volume <= 0.0f) return;
    const float add = std::min({ 1.0f - p, kAirRefillPerSec * dt, reserve / volume });
    if (add <= 0.0f) return;
    p = std::min(1.0f, p + add);
    reserve = std::max(0.0f, reserve - add * volume);
}

#endif
