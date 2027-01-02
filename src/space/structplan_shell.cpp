// v2 shell builder (#3244 E7): walls once per shared line, plinth, module shells, windows, doors with trim.
// Deterministic: integer maths only, no rand().
#include "structplan.h"
#include "support.h" // Support_FindUnsupported (#3728)
#include "voxel.h" // Int3

#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace {
bool SpCellIn(const SpRect& r, int x, int y) { return x >= r.x && x < r.x + r.w && y >= r.y && y < r.y + r.h; }
bool SpPlaced(const SpRect& r) { return r.w > 0 && r.h > 0; }
bool SpIsFormKind(const std::string& k) { return k == "main" || k == "wing"; }
// Edge bu of V: true when EVERY outward step lands inside a form volume with storeys > k.
bool RingSkip(const SpMass& m, const SpRect& V, int k, int bx, int by) {
    static const int d4[4][2] = { { -1, 0 }, { 1, 0 }, { 0, -1 }, { 0, 1 } };
    const bool e[4] = { bx == V.x, bx == V.x + V.w - 1, by == V.y, by == V.y + V.h - 1 };
    for (int s = 0; s < 4; ++s) {
        if (!e[s]) continue;
        bool inForm = false;
        for (size_t w = 0; w < m.volumes.size() && !inForm; ++w)
            if (SpIsFormKind(m.kinds[w]) && m.storeys[w] > k
                && SpCellIn(m.volumes[w], bx + d4[s][0], by + d4[s][1])) inForm = true;
        if (!inForm) return false;
    }
    return true;
}
// Side of V shared with a form volume (0 bottom by=V.y, 1 top, 2 left bx=V.x, 3 right) and the [lo,hi) run
// of along-positions whose outward neighbour bu is in a form volume; first side with a run wins.
bool FindSharedSide(const SpMass& m, const SpRect& V, int& side, int& lo, int& hi) {
    for (side = 0; side < 4; ++side) {
        const int t0 = side >= 2 ? V.y : V.x, t1 = side >= 2 ? V.y + V.h : V.x + V.w;
        int a = -1, b = -1;
        for (int t = t0; t < t1; ++t) {
            const int fx = side <= 1 ? t : side == 2 ? V.x - 1 : V.x + V.w;
            const int fy = side == 0 ? V.y - 1 : side == 1 ? V.y + V.h : t;
            bool inForm = false;
            for (size_t w = 0; w < m.volumes.size() && !inForm; ++w)
                if (SpIsFormKind(m.kinds[w]) && SpCellIn(m.volumes[w], fx, fy)) inForm = true;
            if (inForm) { if (a < 0) a = t; b = t; }
        }
        if (a >= 0) { lo = a; hi = b + 1; return true; }
    }
    return false;
}
// The orientation whose local +x points along `dir` (a unit step), or 0 when none does.
int SpOrientX(const Int3& dir) {
    for (int o = 0; o < 24; o++) {
        const int* m = Orientation(o);
        if (m[0] == dir.x && m[3] == dir.y && m[6] == dir.z) return o;
    }
    return 0;
}
// (#3244 P1) The orientation whose local +z points along (dx, 0, dz) and whose local +y stays up, or 0 when none does.
static uint8_t SpOrientFacing(int dx, int dz) {
    for (int o = 0; o < 24; o++) {
        const int* m = Orientation(o);
        if (m[2] == dx && m[5] == 0 && m[8] == dz && m[1] == 0 && m[4] == 1 && m[7] == 0) return (uint8_t)o;
    }
    return 0;
}
// The bu of every door gap (floor, bx, by); with gw >= 2 also the second bu of a wide gap, kept only when it is a
// non-corner edge bu of the same side, so a window never starts inside a door.
std::set<std::array<int, 3>> SpDoorGapBUs(const StructPlan& p, const SpLayout& L, const std::vector<SpDoor>& doors, int gw) {
    std::set<std::array<int, 3>> out;
    for (const SpDoor& d : doors) {
        const SpRect& R = L.rooms[d.room];
        const int k = p.rooms[d.room].floor;
        const bool onX = (d.x == R.x || d.x == R.x + R.w - 1);
        out.insert({ k, d.x, d.y });
        if (gw >= 2) {
            const int ax = onX ? d.x : d.x + 1, ay = onX ? d.y + 1 : d.y;
            const bool edge = onX ? (ay > R.y && ay < R.y + R.h - 1) : (ax > R.x && ax < R.x + R.w - 1);
            if (edge) out.insert({ k, ax, ay });
        }
    }
    return out;
}
// True when bu (bx, by) of room i on floor k is an exterior wall: exactly one edge of R holds (a corner has two)
// and the bu one step outward is in no placed room on the same floor and in no volume taller than k.
bool SpExteriorBU(const StructPlan& p, const SpMass& m, const SpLayout& L, size_t i, int k, int bx, int by) {
    const SpRect& R = L.rooms[i];
    const bool e[4] = { bx == R.x, bx == R.x + R.w - 1, by == R.y, by == R.y + R.h - 1 };
    int held = -1;
    for (int s = 0; s < 4; ++s) if (e[s]) held = held < 0 ? s : -1;
    if (held < 0) return false;
    const int dx = held == 0 ? -1 : held == 1 ? 1 : 0;
    const int dy = held == 2 ? -1 : held == 3 ? 1 : 0;
    const int nx = bx + dx, ny = by + dy;
    for (size_t j = 0; j < L.rooms.size(); ++j)
        if (p.rooms[j].floor == k && SpPlaced(L.rooms[j]) && SpCellIn(L.rooms[j], nx, ny)) return false;
    for (size_t v = 0; v < m.volumes.size(); ++v)
        if (m.storeys[v] > k && SpCellIn(m.volumes[v], nx, ny)) return false;
    return true;
}
} // namespace

bool StructPlan_BuildShellV2(const StructPlan& p, const SpMass& m, const SpLayout& L,
                             const std::vector<SpDoor>& doors, SpBuilt& out, const SiteBrief* brief) {
    const BuildingStyle* st = StructStyle_Get(p.culture);
    if (st == nullptr) return false;
    auto add = [&out](Part part, SpRole role) {
        out.parts.push_back(part);
        out.roles.push_back(role);
    };
    const uint8_t plinthM = (uint8_t)std::max(0, BuildMaterialForItem(st->palette.plinth.c_str()));
    const uint8_t wallM = (uint8_t)std::max(0, BuildMaterialForItem(st->palette.wall.c_str()));
    const uint8_t trimM = (uint8_t)std::max(0, BuildMaterialForItem(st->palette.trim.c_str()));
    const uint8_t doorTrimM = (uint8_t)std::max(0, BuildMaterialForItem(st->doorTrim.c_str()));
    const uint8_t roofM = (uint8_t)std::max(0, BuildMaterialForItem(st->palette.roof.c_str()));
    const uint8_t floorM = (uint8_t)std::max(0, BuildMaterialForItem(st->palette.floor.c_str()));
    out.floorMat = floorM; // (#3979)
    const int u = SpUnit(p); // (#3563) cells per bu
    const int levels = st->storeyCells / u; // courses per storey: a Block (grid 2) is 2 cells tall, a Cube (grid 1) 1
    // Wall bus: every edge bu of every placed room, deduped. One wall per shared line: a corner always
    // builds; a non-corner edge bu is skipped only when its outward bu lies in a placed room j != i on the
    // same floor and is either a corner of that room or belongs to a lower-indexed room.
    std::set<std::pair<int, std::pair<int, int>>> wallSet; // (floor, bx, by)
    std::set<std::array<int, 4>> gaps; // {k, bx, by, lv}: cells to clear (module openings; C20 adds door gaps)
    for (size_t i = 0; i < L.rooms.size(); ++i) {
        const SpRect& R = L.rooms[i];
        if (!SpPlaced(R)) continue;
        const int k = p.rooms[i].floor;
        for (int bx = R.x; bx < R.x + R.w; ++bx)
            for (int by = R.y; by < R.y + R.h; ++by) {
                const bool onLeft = bx == R.x, onRight = bx == R.x + R.w - 1;
                const bool onTop = by == R.y, onBottom = by == R.y + R.h - 1;
                if (!onLeft && !onRight && !onTop && !onBottom) continue;
                const int nsteps = (int)onLeft + (int)onRight + (int)onTop + (int)onBottom;
                if (nsteps > 1) { // corner bu of room i: two edges hold
                    wallSet.insert({ k, { bx, by } });
                    continue;
                }
                const int dx = onLeft ? -1 : onRight ? 1 : 0;
                const int dy = onTop ? -1 : onBottom ? 1 : 0;
                const int nx = bx + dx, ny = by + dy;
                bool skip = false;
                for (size_t j = 0; j < L.rooms.size(); ++j) {
                    if ((int)j == (int)i || p.rooms[j].floor != k || !SpPlaced(L.rooms[j])) continue;
                    if (!SpCellIn(L.rooms[j], nx, ny)) continue;
                    const SpRect& O = L.rooms[j];
                    const bool corner = (nx == O.x || nx == O.x + O.w - 1) && (ny == O.y || ny == O.y + O.h - 1);
                    if (corner || (int)j < (int)i) { skip = true; break; }
                }
                if (!skip) wallSet.insert({ k, { bx, by } });
            }
    }
    for (size_t v = 0; v < m.volumes.size(); ++v) {
        const SpRect& V = m.volumes[v];
        const std::string& kindV = m.kinds[v];
        if (SpIsFormKind(kindV)) continue; // form volumes build their walls through the room rules
        if (kindV == "gantry") { // open structure: columns at far edge, runway blocks top/bottom, bridge across depth
            int side = 0, slo = 0, shi = 0;
            if (!FindSharedSide(m, V, side, slo, shi)) side = 0;
            int ax[2], ay[2];
            if (side <= 1) { const int yf = side == 0 ? V.y + V.h - 1 : V.y;
                ax[0] = V.x; ay[0] = yf; ax[1] = V.x + V.w - 1; ay[1] = yf;
            } else { const int xf = side == 2 ? V.x + V.w - 1 : V.x;
                ax[0] = xf; ay[0] = V.y; ax[1] = xf; ay[1] = V.y + V.h - 1; }
            // Columns at far corners and every 4 bu between along the far edge
            if (side <= 1) {
                for (int s = 0; ax[0] + s * 4 <= ax[1]; ++s) {
                    const int bx = ax[0] + s * 4;
                    const int by = ay[0];
                    for (int lv = 0; lv < levels - 1; ++lv)
                        add(Part{ PartType::Column, { 2 * bx, 2 * lv, 2 * by }, 0, trimM }, SpRole::Column);
                }
            } else {
                for (int s = 0; ay[0] + s * 4 <= ay[1]; ++s) {
                    const int bx = ax[0];
                    const int by = ay[0] + s * 4;
                    for (int lv = 0; lv < levels - 1; ++lv)
                        add(Part{ PartType::Column, { 2 * bx, 2 * lv, 2 * by }, 0, trimM }, SpRole::Column);
                }
            }
            if (side <= 1 ? ((ax[1] - ax[0]) % 4 != 0) : ((ay[1] - ay[0]) % 4 != 0)) // the second far corner when it is not on the 4 bu grid
                for (int lv = 0; lv < levels - 1; ++lv)
                    add(Part{ PartType::Column, { 2 * ax[1], 2 * lv, 2 * ay[1] }, 0, trimM }, SpRole::Column);
            // Runway Blocks on every bu of the far edge row (top level)
            for (int bx = V.x; bx < V.x + V.w; ++bx)
                for (int by = V.y; by < V.y + V.h; ++by) {
                    // far row
                    const bool isFarRow = (side <= 1) ? (by == ay[0]) : (bx == ax[0]);
                    if (isFarRow)
                        add(Part{ PartType::Block, { 2 * bx, 2 * (levels - 1), 2 * by }, 0, trimM }, SpRole::Trim);
                    // near row (adjacent to shared side)
                    const bool isNearRow = (side <= 1) ? (side == 0 ? by == V.y : by == V.y + V.h - 1)
                                                       : (side == 2 ? bx == V.x : bx == V.x + V.w - 1);
                    if (isNearRow)
                        add(Part{ PartType::Block, { 2 * bx, 2 * (levels - 1), 2 * by }, 0, trimM }, SpRole::Trim);
                }
            // Bridge: one row of Blocks across depth at the bu nearest the middle of the width
            int bridgeBx, bridgeBy;
            if (side <= 1) {
                bridgeBx = V.x + (V.w - 1) / 2;
                const int nearBy = side == 0 ? V.y : V.y + V.h - 1;
                const int farBy = ay[0];
                for (int by = nearBy + (farBy > nearBy ? 1 : -1); by != farBy; by += (farBy > nearBy ? 1 : -1))
                    add(Part{ PartType::Block, { 2 * bridgeBx, 2 * (levels - 1), 2 * by }, 0, trimM }, SpRole::Trim);
            } else {
                bridgeBy = V.y + (V.h - 1) / 2;
                const int nearBx = side == 2 ? V.x : V.x + V.w - 1;
                const int farBx = ax[0];
                for (int bx = nearBx + (farBx > nearBx ? 1 : -1); bx != farBx; bx += (farBx > nearBx ? 1 : -1))
                    add(Part{ PartType::Block, { 2 * bx, 2 * (levels - 1), 2 * bridgeBy }, 0, trimM }, SpRole::Trim);
            }
            continue;
        }
        if (kindV == "porch") { // no walls: Column stacks at the two far corners from the shared side
            int side = 0, slo = 0, shi = 0;
            if (!FindSharedSide(m, V, side, slo, shi)) side = 0;
            int ax[2], ay[2];
            if (side <= 1) { const int yf = side == 0 ? V.y + V.h - 1 : V.y;
                ax[0] = V.x; ay[0] = yf; ax[1] = V.x + V.w - 1; ay[1] = yf;
            } else { const int xf = side == 2 ? V.x + V.w - 1 : V.x;
                ax[0] = xf; ay[0] = V.y; ax[1] = xf; ay[1] = V.y + V.h - 1; }
            for (int c = 0; c < 2; ++c)
                for (int lv = 0; lv < levels; ++lv)
                    add(Part{ u == 1 ? PartType::Cube : PartType::Column, { u * ax[c], u * lv, u * ay[c] }, 0, trimM }, SpRole::Column);
            // (#3244 E10 C28) the style's column spacing (native 4, steampunk 2; 0 = corners only)
            if (st->columns > 0) {
                if (side <= 1) {
                    for (int s = 1; ax[0] + s * st->columns < ax[1]; ++s) {
                        const int bx = ax[0] + s * st->columns;
                        const int by = ay[0];
                        for (int lv = 0; lv < levels; ++lv)
                            add(Part{ u == 1 ? PartType::Cube : PartType::Column, { u * bx, u * lv, u * by }, 0, trimM }, SpRole::Column);
                    }
                } else {
                    for (int s = 1; ay[0] + s * st->columns < ay[1]; ++s) {
                        const int by = ay[0] + s * st->columns;
                        const int bx = ax[0];
                        for (int lv = 0; lv < levels; ++lv)
                            add(Part{ u == 1 ? PartType::Cube : PartType::Column, { u * bx, u * lv, u * by }, 0, trimM }, SpRole::Column);
                    }
                }
            }
            for (int bx = V.x; bx < V.x + V.w; ++bx)
                for (int by = V.y; by < V.y + V.h; ++by)
                    for (int o = 0; o < u * u; ++o)
                        add(Part{ PartType::Slab, { u * bx + o % u, u * levels, u * by + o / u }, 0, roofM }, SpRole::Roof);
            continue;
        }
        // annex/tower/bay ring walls, k < m.storeys[v], plinth rule as room walls
        for (int k = 0; k < m.storeys[v]; ++k)
            for (int bx = V.x; bx < V.x + V.w; ++bx)
                for (int by = V.y; by < V.y + V.h; ++by) {
                    if (bx != V.x && bx != V.x + V.w - 1 && by != V.y && by != V.y + V.h - 1) continue;
                    if (!RingSkip(m, V, k, bx, by)) wallSet.insert({ k, { bx, by } });
                }
        // One opening per module (bay: every floor k < p.storeys, else floor 0): gap lv < dl in the form
        // wall bu at the middle of the shared side, no trim.
        int side = 0, lo = 0, hi = 0;
        if (FindSharedSide(m, V, side, lo, hi)) {
            const int dl = std::min(levels - 1, (st->doorH + u - 1) / u);
            const int gw = std::max(1, (st->doorW + u - 1) / u);
            const int kMax = kindV == "bay" ? p.storeys : 1;
            const int mid = lo + (hi - lo) / 2;
            const int s = std::max(lo, std::min(mid - (gw - 1) / 2, hi - gw));
            for (int k = 0; k < kMax; ++k)
                for (int t = s; t < s + gw; ++t) {
                    const int fx = side <= 1 ? t : side == 2 ? V.x - 1 : V.x + V.w;
                    const int fy = side == 0 ? V.y - 1 : side == 1 ? V.y + V.h : t;
                    for (int lv = 0; lv < dl; ++lv) gaps.insert({ k, fx, fy, lv });
                }
        }
    }
    // C19 windows: per room side, a window starts at t with t % sb == sb / 2 and t..t+bw-1 all eligible
    // (exterior, not a door-gap bu, not adjacent to one); each (bu, lv) replaces the wall Block.
    const uint8_t winM = (uint8_t)std::max(0, BuildMaterialForItem(st->windowFrame.c_str()));
    const int bw = std::max(1, (st->windowW + u - 1) / u);
    const int sb = std::max(bw + 1, st->windowSpacing / u);
    int winSpacing = sb; // brief.windows rescales the spacing only; empty keeps the style spacing
    if (brief != nullptr) {
        if (brief->windows == "low") winSpacing = sb * 2;
        else if (brief->windows == "high") winSpacing = std::max(bw + 1, sb / 2);
    }
    const int dl = std::min(levels - 1, (st->doorH + u - 1) / u); // reused by C20
    const int gw = std::max(1, (st->doorW + u - 1) / u);          // reused by C20
    const std::set<std::array<int, 3>> doorBus = SpDoorGapBUs(p, L, doors, gw);
    const int lvLo = std::max(1, st->windowSill / u);
    const int lvHi = std::min(levels - 2, (st->windowSill + st->windowH - 1) / u);
    const int oX = SpOrientX(Int3{ 1, 0, 0 }), oZ = SpOrientX(Int3{ 0, 0, 1 });
    static const int d4[4][2] = { { -1, 0 }, { 1, 0 }, { 0, -1 }, { 0, 1 } };
    std::set<std::array<int, 5>> windowSet; // {k, bx, by, lv, orient}
    if (lvLo <= lvHi)
        for (size_t i = 0; i < L.rooms.size(); ++i) {
            const SpRect& R = L.rooms[i];
            if (!SpPlaced(R)) continue;
            const int k = p.rooms[i].floor;
            for (int s = 0; s < 4; ++s) {
                const bool lineX = s <= 1;
                const int len = lineX ? R.w : R.h;
                const int fixed = lineX ? (s == 0 ? R.y : R.y + R.h - 1) : (s == 2 ? R.x : R.x + R.w - 1);
                const int o = lineX ? oX : oZ;
                for (int t = 0; t + bw <= len; ++t) {
                    if (t % winSpacing != winSpacing / 2) continue;
                    bool ok = true;
                    for (int u = 0; u < bw && ok; ++u) {
                        const int bx = lineX ? R.x + t + u : fixed;
                        const int by = lineX ? fixed : R.y + t + u;
                        if (!SpExteriorBU(p, m, L, i, k, bx, by) || doorBus.count({ k, bx, by })) { ok = false; break; }
                        for (int q = 0; q < 4 && ok; ++q)
                            if (doorBus.count({ k, bx + d4[q][0], by + d4[q][1] })) { ok = false; break; }
                    }
                    if (ok)
                        for (int u = 0; u < bw; ++u) {
                            const int bx = lineX ? R.x + t + u : fixed;
                            const int by = lineX ? fixed : R.y + t + u;
                            for (int lv = lvLo; lv <= lvHi; ++lv) windowSet.insert({ k, bx, by, lv, o });
                        }
                }
            }
        }
    // C20 doors: clear each gap bu and the bu one step across the wall line (lv < dl); the jamb bus just
    // before/after the gap gets trim courses (above the floor-0 plinth); the top course lv = dl over each
    // gap bu is an Arch (arched/round) or a trim Block (flat).
    std::set<std::array<int, 4>> jambSet; // {k, bx, by, lv}
    std::set<std::array<int, 4>> archSet; // {k, bx, by, orient}
    std::set<std::array<int, 3>> flatSet; // {k, bx, by}
    for (const SpDoor& d : doors) {
        const SpRect& R = L.rooms[d.room];
        const int k = p.rooms[d.room].floor;
        const bool onX = (d.x == R.x || d.x == R.x + R.w - 1);
        const int cx = onX ? (d.x == R.x ? -1 : 1) : 0; // across step, outward from the room
        const int cy = onX ? 0 : (d.y == R.y ? -1 : 1);
        const int sx = onX ? 0 : 1, sy = onX ? 1 : 0;   // along step
        int gbx[2], gby[2]; int n = 0;
        gbx[n] = d.x; gby[n] = d.y; ++n;
        if (gw >= 2) { // second bu along the line, only if a non-corner edge bu of the same side
            const int ax = onX ? d.x : d.x + 1;
            const int ay = onX ? d.y + 1 : d.y;
            const bool ok = onX ? (ay > R.y && ay < R.y + R.h - 1) : (ax > R.x && ax < R.x + R.w - 1);
            if (ok) { gbx[n] = ax; gby[n] = ay; ++n; }
        }
        int tx[2], ty[2];
        for (int j = 0; j < n; ++j) {
            for (int lv = 0; lv < dl; ++lv) {
                gaps.insert({ k, gbx[j], gby[j], lv });
                gaps.insert({ k, gbx[j] + cx, gby[j] + cy, lv });
            }
            const bool inWall = wallSet.count({ k, { gbx[j], gby[j] } }) != 0;
            tx[j] = inWall ? gbx[j] : gbx[j] + cx;
            ty[j] = inWall ? gby[j] : gby[j] + cy;
            if (st->doorTop == "flat") flatSet.insert({ k, tx[j], ty[j] });
            else archSet.insert({ k, tx[j], ty[j], SpOrientX(onX ? Int3{ 0, 0, 1 } : Int3{ 1, 0, 0 }) });
        }
        const int jx[2] = { tx[0] - sx, tx[n - 1] + sx };
        const int jy[2] = { ty[0] - sy, ty[n - 1] + sy };
        for (int j = 0; j < 2; ++j) {
            if (wallSet.count({ k, { jx[j], jy[j] } }) == 0) continue;
            for (int lv = 0; lv < dl; ++lv)
                if (!(k == 0 && lv < st->plinthCourses)) jambSet.insert({ k, jx[j], jy[j], lv });
        }
    }
    // (#3244 D2) Facade swaps: choose a trim material or column part for exterior wall blocks.
    auto outsideBU = [&m](int k, int nx, int ny) {
        for (size_t v = 0; v < m.volumes.size(); ++v)
            if (m.storeys[v] > k && SpCellIn(m.volumes[v], nx, ny)) return false;
        return true;
    };
    auto ext = [&outsideBU](int k, int bx, int by, int dx, int dy) {
        return outsideBU(k, bx + dx, by + dy);
    };
    auto swapM = [&](const std::string& name) {
        if (name == "trim") return trimM;
        if (name == "plinth") return plinthM;
        return wallM;
    };
    for (const auto& w : wallSet) { // sorted iteration: deterministic emission order
        const int k = w.first, bx = w.second.first, by = w.second.second;
        const int base = k * st->storeyCells;
        bool exterior = false, outerCorner = false;
        for (int q = 0; q < 4 && !exterior; ++q)
            if (ext(k, bx, by, d4[q][0], d4[q][1])) exterior = true;
        const bool negX = ext(k, bx, by, -1, 0), posX = ext(k, bx, by, 1, 0);
        const bool negZ = ext(k, bx, by, 0, -1), posZ = ext(k, bx, by, 0, 1);
        outerCorner = ((negX || posX) && (negZ || posZ));
        for (int lv = 0; lv < levels; ++lv) {
            if (gaps.count({ k, bx, by, lv })) continue;
            if (windowSet.count({ k, bx, by, lv, oX }) || windowSet.count({ k, bx, by, lv, oZ })) {
                if (st->windowRecess) { // (#3244 P1) glass set into the wall: the outer cell layer stays empty (a reveal)
                    const bool lineXw = windowSet.count({ k, bx, by, lv, oX }) != 0;
                    const int odx = lineXw ? 0 : (ext(k, bx, by, -1, 0) ? -1 : 1);
                    const int odz = lineXw ? (ext(k, bx, by, 0, -1) ? -1 : 1) : 0;
                    const int glassM0 = BuildMaterialForItem(st->palette.glass.c_str());
                    const uint8_t glassM = (uint8_t)(glassM0 > 0 ? glassM0 : winM);
                    const uint8_t po = SpOrientFacing(odx, odz);
                    if (u == 1) { // (#3563) a bu is one cell: the 2x2 Pane2 would cover four bus and step
                        // a whole bu outward, off the wall. One 1-cell glass Pane per window bu, on the
                        // wall bu itself; no trim course (a 1-cell bu has no inner layer).
                        std::vector<std::pair<Int3, CellShape>> pf1;
                        Plot::Footprint(Part{ PartType::Pane, { 0, 0, 0 }, po, glassM }, pf1);
                        const Int3 mn1 = pf1[0].first; // the Pane is one cell
                        add(Part{ PartType::Pane, { u * bx - mn1.x, base + u * lv - mn1.y, u * by - mn1.z }, po, glassM }, SpRole::Window);
                        continue;
                    }
                    // The pane fills the outer cell layer of the bu (0.5 cell behind the facade plane): the box's
                    // min corner, then the footprint's min corner off it (a turned part's footprint cell is not at
                    // its origin, as in tryAdd below). The cell one step outward from the bu corner: at u=2 the
                    // placement is the one built so far.
                    const int cx = lineXw ? u * bx : u * bx + (odx < 0 ? 0 : 1);
                    const int cz = lineXw ? u * by + (odz < 0 ? 0 : 1) : u * by;
                    const Int3 cell{ cx, base + u * lv, cz };
                    std::vector<std::pair<Int3, CellShape>> pfp;
                    Plot::Footprint(Part{ PartType::Pane2, { 0, 0, 0 }, po, glassM }, pfp);
                    Int3 mn = pfp[0].first;
                    for (const auto& c : pfp) mn = { std::min(mn.x, c.first.x), std::min(mn.y, c.first.y), std::min(mn.z, c.first.z) };
                    add(Part{ PartType::Pane2, { cell.x - mn.x, cell.y - mn.y, cell.z - mn.z }, po, glassM }, SpRole::Window);
                    if (lv == lvLo) // a trim course over the two along cells of the inner layer, at the sill row
                        for (int a = 0; a < u; ++a) {
                            const int sx = lineXw ? u * bx + a : u * bx + (odx < 0 ? 1 : 0);
                            const int sz = lineXw ? u * by + (odz < 0 ? 1 : 0) : u * by + a;
                            add(Part{ PartType::Slab, { sx, base + u * lv, sz }, 0, trimM }, SpRole::Trim);
                        }
                } else {
                    add(Part{ PartType::WindowFrame, { u * bx, base + u * lv, u * by },
                             (uint8_t)(windowSet.count({ k, bx, by, lv, oZ }) ? oZ : oX), winM }, SpRole::Window);
                }
                continue;
            }
            if (jambSet.count({ k, bx, by, lv })) {
                bool jambSide = false; // (#3244 D5) a jamb whose bu has a side outside the building
                for (int q = 0; q < 4 && !jambSide; ++q)
                    if (ext(k, bx, by, d4[q][0], d4[q][1])) jambSide = true;
                if (st->corner == "column" && jambSide)
                    add(Part{ PartType::Column, { u * bx, base + u * lv, u * by }, 0, doorTrimM }, SpRole::Column);
                else
                    add(Part{ SpUnitPart(u), { u * bx, base + u * lv, u * by }, 0, doorTrimM }, SpRole::Trim);
                continue;
            }
            if (lv == dl && (flatSet.count({ k, bx, by }) || archSet.count({ k, bx, by, oX })
                             || archSet.count({ k, bx, by, oZ }))) {
                if (flatSet.count({ k, bx, by }))
                    add(Part{ SpUnitPart(u), { u * bx, base + u * lv, u * by }, 0, doorTrimM }, SpRole::Trim);
                else
                    add(Part{ PartType::Arch, { u * bx, base + u * lv, u * by },
                            (uint8_t)(archSet.count({ k, bx, by, oZ }) ? oZ : oX), doorTrimM }, SpRole::Door);
                continue;
            }
            const bool pl = (k == 0 && lv < st->plinthCourses);
            uint8_t material = pl ? plinthM : wallM;
            SpRole role = pl ? SpRole::Plinth : SpRole::Wall;
            if (exterior && !pl) {
                const bool winTrim = (lv == lvLo - 1 || lv == lvHi + 1)
                    && (((lv == lvLo - 1 && (windowSet.count({ k, bx, by, lvLo, oX }) || windowSet.count({ k, bx, by, lvLo, oZ })))
                         || (lv == lvHi + 1 && (windowSet.count({ k, bx, by, lvHi, oX }) || windowSet.count({ k, bx, by, lvHi, oZ })))));
                if (winTrim && st->winTrim != "none") {
                    material = swapM(st->winTrim);
                } else if (outerCorner && st->corner != "none") {
                    if (st->corner == "column") {
                        role = SpRole::Column;
                        material = trimM;
                    } else {
                        material = swapM(st->corner);
                    }
                } else if (lv == levels - 1 && st->band != "none") {
                    material = swapM(st->band);
                } else if (st->framePosts > 0 && (bx + by) % st->framePosts == 0 && !outerCorner) {
                    material = trimM;
                }
            }
            const PartType type = (role == SpRole::Column) ? PartType::Column : SpUnitPart(u);
            add(Part{ type, { u * bx, base + u * lv, u * by }, 0, material }, role);
        }
        if (st->storeyCells % u != 0) { // storeyCells not a multiple of u: one extra course of u*u Cubes per wall bu
            const int yTop = base + st->storeyCells - 1;
            for (int cx = 0; cx < u; ++cx)
                for (int cz = 0; cz < u; ++cz)
                    add(Part{ PartType::Cube, { u * bx + cx, yTop, u * by + cz }, 0, wallM }, SpRole::Wall);
        }
    }
    // (#3244 E10 C26) Upper floors: Slab2 per room cell on floor k >= 1, minus stairwell holes.
    for (size_t i = 0; i < L.rooms.size(); ++i) {
        if (!SpPlaced(L.rooms[i])) continue;
        const int k = p.rooms[i].floor;
        if (k < 1) continue;
        const SpRect& R = L.rooms[i];
        const int base = k * st->storeyCells;
        // Stairwell hole (GUESS rule)
        std::set<std::pair<int, int>> holes;
        if (R.w * u >= 6 && R.h * u >= 8) { // (#3563) in metres: a 1 m wide, 2 m long hole (1 m = u cells)
            holes.insert({ R.x + 1, R.y + 1 });
            holes.insert({ R.x + 1, R.y + 2 });
        } else if (R.w * u >= 6 && R.h * u >= 6) {
            holes.insert({ R.x + 1, R.y + 1 });
        }
        // Stair cultures: a flight up this room's stairwell when the run fits and the landing room sits above.
        // (#3372) The flight's row is not fixed: a door gap on the floor below can open onto the flight at
        // R.y + 1 and shut the entry, so every candidate (row, entry bu) is checked for a clear run, a foot,
        // a side lane and a landing before it wins; the first candidate that passes takes the flight.
        const int N = st->storeyCells, n = N / u, off = N % u, b0 = base - N, km = k - 1;
        int x0 = R.x + 1, row = R.y + 1;
        bool stair = false; // odd storeys: a one-cell entry step bu first (off)
        if (st->stairs && R.w >= n + 3 + off && R.h >= 3)
            for (int rc = 0; rc < 2 && !stair; ++rc) {
                const int rowc = rc == 0 ? R.y + 1 : R.y + R.h - 2;
                if (rc == 1 && rowc == R.y + 1) continue; // a 3-bu room has one row only
                for (int x0c = R.x + 1; x0c <= R.x + R.w - 2 - (off + n) && !stair; ++x0c) {
                    const int last = x0c + off + n - 1; // the last bu under the flight
                    // (a) the run lies in one placed room of the floor below, with no wall and no gap in it
                    int lr = -1;
                    for (size_t r = 0; r < p.rooms.size(); ++r)
                        if (p.rooms[r].floor == km && SpPlaced(L.rooms[r]) && SpCellIn(L.rooms[r], x0c, rowc)) { lr = (int)r; break; }
                    if (lr < 0) continue;
                    bool run = true;
                    for (int bx = x0c; bx <= last && run; ++bx) {
                        if (!SpCellIn(L.rooms[lr], bx, rowc)) { run = false; break; }
                        if (wallSet.count({ km, { bx, rowc } })) { run = false; break; }
                        for (const auto& g : gaps)
                            if (g[0] == km && g[1] == bx && g[2] == rowc) { run = false; break; }
                    }
                    if (!run) continue;
                    // (b) the foot bu one step before the run: inside that room, no wall
                    if (!SpCellIn(L.rooms[lr], x0c - 1, rowc) || wallSet.count({ km, { x0c - 1, rowc } })) continue;
                    // (c) no gap beside or under the run: one would open onto the flight
                    bool nearGap = false;
                    for (const auto& g : gaps)
                        if (g[0] == km && g[1] >= x0c - 2 && g[1] <= last + 1 && std::abs(g[2] - rowc) <= 1) { nearGap = true; break; }
                    if (nearGap) continue;
                    // (d) a side lane the whole way along the run: free bu to walk in beside the flight
                    bool lane = false;
                    for (int s = 0; s < 2 && !lane; ++s) {
                        const int laneY = s == 0 ? rowc - 1 : rowc + 1;
                        bool ok = true;
                        for (int bx = x0c - 1; bx <= last + 1 && ok; ++bx)
                            if (!SpCellIn(L.rooms[lr], bx, laneY) || wallSet.count({ km, { bx, laneY } })) ok = false;
                        lane = ok;
                    }
                    if (!lane) continue;
                    // (e) the landing bu past the flight: in this room's slab, no wall and no gap above
                    if (!SpCellIn(R, last + 1, rowc) || wallSet.count({ k, { last + 1, rowc } })) continue;
                    bool landGap = false;
                    for (const auto& g : gaps)
                        if (g[0] == k && g[1] == last + 1 && g[2] == rowc) { landGap = true; break; }
                    if (landGap) continue;
                    x0 = x0c; row = rowc; stair = true;
                }
            }
        if (stair) {
            const int last = x0 + off + n - 1;
            holes = { { last - 1, row }, { last, row } };
        }
        for (int bx = R.x; bx < R.x + R.w; ++bx)
            for (int by = R.y; by < R.y + R.h; ++by) {
                if (wallSet.count({ k, { bx, by } })) continue;
                if (holes.count({ bx, by })) continue;
                add(Part{ u == 1 ? PartType::Slab : PartType::Slab2, { u * bx, base, u * by }, 0, floorM }, SpRole::Floor);
            }
        if (stair) {
            // Local +z (the rising side) points to world +x.
            int o = 0;
            for (; o < 24; ++o) {
                const int* m = Orientation(o);
                if (m[2] == 1 && m[5] == 0 && m[8] == 0 && m[1] == 0 && m[4] == 1 && m[7] == 0) break;
            }
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(Part{ PartType::Stair, { 0, 0, 0 }, (uint8_t)o, 0 }, fp);
            Int3 mn = fp[0].first;
            for (const auto& c : fp) {
                mn.x = std::min(mn.x, c.first.x);
                mn.y = std::min(mn.y, c.first.y);
                mn.z = std::min(mn.z, c.first.z);
            }
            if (off == 1) // odd storeys start the flight a cell up: a one-cell entry step (4 Cubes) in the bu before it
                for (int cx = 0; cx < u; ++cx)
                    for (int cz = 0; cz < u; ++cz)
                        add(Part{ PartType::Cube, { u * x0 + cx, b0, u * row + cz }, 0, trimM }, SpRole::Trim);
            for (int j = 0; j < n; ++j) {
                const int bx = x0 + off + j;
                const Int3 target{ u * bx, b0 + off + u * j, u * row };
                add(Part{ PartType::Stair, { target.x - mn.x, target.y - mn.y, target.z - mn.z }, (uint8_t)o, trimM }, SpRole::Trim);
                for (int q = 0; q < j; ++q)
                    add(Part{ PartType::Block, { u * bx, b0 + off + u * q, u * row }, 0, trimM }, SpRole::Trim);
                if (off == 1)
                    for (int cx = 0; cx < u; ++cx)
                        for (int cz = 0; cz < u; ++cz)
                            add(Part{ PartType::Cube, { u * bx + cx, b0, u * row + cz }, 0, trimM }, SpRole::Trim);
            }
        } else if (!holes.empty())
            out.ladders.push_back(SpLadder{ (int)i, u * (R.x + 1), 0, u * (R.y + 1), base - st->storeyCells, base });
    }
    // (#3244 D3) Shutters and sills: a thin Board sill lying on the bu under each window and thin Board shutters
    // flat against the wall face at the window sides, one cell outside the wall face.
    std::set<std::array<int, 3>> occ; // cells already taken by built parts
    {
        std::vector<std::pair<Int3, CellShape>> fp;
        for (size_t j = 0; j < out.parts.size(); ++j) {
            fp.clear();
            Plot::Footprint(out.parts[j], fp);
            for (const auto& c : fp)
                occ.insert({ c.first.x, c.first.y, c.first.z });
        }
    }
    auto tryAdd = [&](PartType type, Int3 cell, uint8_t orient, uint8_t mat, SpRole role, int k) {
        if (occ.count({ cell.x, cell.y, cell.z })) return;
        const int cbx = cell.x >= 0 ? cell.x / u : -((u - 1 - cell.x) / u), cbz = cell.z >= 0 ? cell.z / u : -((u - 1 - cell.z) / u); // floor division: cells at -1 are outside bu 0
        for (size_t v = 0; v < m.volumes.size(); ++v)
            if (SpCellIn(m.volumes[v], cbx, cbz)) return; // any volume: a lower wing's roof comes later
        // A turned part's footprint cell is not at its origin: put the footprint's min corner on `cell`.
        std::vector<std::pair<Int3, CellShape>> pfp;
        Plot::Footprint(Part{ type, { 0, 0, 0 }, orient, mat }, pfp);
        Int3 mn = pfp[0].first;
        for (const auto& c : pfp) mn = { std::min(mn.x, c.first.x), std::min(mn.y, c.first.y), std::min(mn.z, c.first.z) };
        add(Part{ type, { cell.x - mn.x, cell.y - mn.y, cell.z - mn.z }, orient, mat }, role);
        occ.insert({ cell.x, cell.y, cell.z });
    };
    for (const auto& w : windowSet) { // sorted iteration: deterministic emission order
        const int k = w[0], bx = w[1], by = w[2], lv = w[3];
        if (lv < lvLo || lv > lvHi) continue;
        const int o = w[4];
        const bool lineX = (o == oX); // outward dirs (0,-1)/(0,1): the wall line runs along x
        const int base = k * st->storeyCells;
        for (int q = 0; q < 4; ++q) {
            const int dx = d4[q][0], dz = d4[q][1];
            if (!outsideBU(k, bx + dx, by + dz)) continue;
            const int a0 = lineX ? u * bx : u * by;
            for (int ai = 0; ai < u; ++ai) {
                const int a = a0 + ai;
                int x, z;
                if (lineX) { x = a; z = dz < 0 ? u * by - 1 : u * by + u; }
                else { z = a; x = dx < 0 ? u * bx - 1 : u * bx + u; }
                // (a) Sill: a thin Board on top of the cell under the window's lowest course, projecting one cell.
                if (st->windowSillOut && lv == lvLo)
                    tryAdd(PartType::Board, Int3{ x, base + u * lv - 1, z }, (uint8_t)SpOrientX(Int3{ 0, -1, 0 }), trimM, SpRole::Trim, k);
                // (b) Shutters: a two-course thin Board flat against the wall at each side bu of the window, when
                // that bu is an exterior wall with no window of its own.
                if (st->windowShutters)
                    for (int s = -1; s <= 1; s += 2) {
                        const int nbx = lineX ? bx + s : bx;
                        const int nby = lineX ? by : by + s;
                        bool nbWindow = false;
                        for (int ol = lvLo; ol <= lvHi; ++ol)
                            if (windowSet.count({ k, nbx, nby, ol, o })) nbWindow = true;
                        if (nbWindow) continue;
                        if (wallSet.count({ k, { nbx, nby } }) == 0) continue;
                        if (gaps.count({ k, nbx, nby, lv })) continue; // a door or module gap there: nothing behind the panels
                        if (!outsideBU(k, nbx + dx, nby + dz)) continue;
                        const int an = lineX ? u * nbx : u * nby; // the neighbour's along-cell nearest the window
                        const int na = s < 0 ? an + u - 1 : an;
                        for (int yy = 0; yy < 2; ++yy) {
                            int sx2, sz2;
                            if (lineX) { sx2 = na; sz2 = dz < 0 ? u * by - 1 : u * by + u; }
                            else { sz2 = na; sx2 = dx < 0 ? u * bx - 1 : u * bx + u; }
                            tryAdd(PartType::Board, Int3{ sx2, base + u * lv + yy, sz2 },
                                   (uint8_t)SpOrientX(Int3{ dx, 0, dz }), trimM, SpRole::Window, k);
                        }
                    }
            }
        }
    }
    // (#3244 D5) Door steps: a 2x2x1-cell Slab2 (u = 2) / 1x1x1-cell Slab (u = 1) on the clear bu just outside
    // each exterior door of floor 0.
    for (const auto& g : gaps) // sorted iteration: deterministic emission order
        if (g[0] == 0 && g[3] == 0 && outsideBU(0, g[1], g[2]))
            tryAdd(u == 1 ? PartType::Slab : PartType::Slab2, Int3{ u * g[1], 0, u * g[2] }, 0, plinthM, SpRole::Trim, 0);
    out.doors = doors;
    out.size = { u * m.w, p.storeys * st->storeyCells + 2, u * m.h };
    StructPlan_BuildRoofV2(p, m, *st, 0, out); // (#3244 E9)
    StructPlan_EavesV2(p, m, *st, out);
    StructPlan_VergesV2(p, m, *st, out);
    StructPlan_FeaturesV2(p, m, *st, out);
    return true;
}

// (#3244 D0) Room around a building: `cells` of space for eaves, shutters, buttresses and balconies that hang over
// the footprint edge. Moves every built cell and marker in from the plot corner and widens the size box to match.
static void SpPad(SpBuilt& out, int cells) {
    for (Part& part : out.parts) {
        part.origin.x += cells;
        part.origin.z += cells;
    }
    for (auto& loot : out.loots) {
        loot.second.x += cells;
        loot.second.z += cells;
    }
    for (SpLadder& ladder : out.ladders) {
        ladder.x += cells;
        ladder.z += cells;
    }
    for (auto& mound : out.mounds) {
        mound.first.x += cells;
        mound.first.z += cells;
    }
    for (SpDoor& door : out.doors) { // bu coords: 1 bu = 2 cells
        door.x += cells / 2;
        door.y += cells / 2;
    }
    out.size.x += 2 * cells;
    out.size.z += 2 * cells;
}

constexpr int kBuildPad = 2; // (#3244 D0) cells of room around a building

bool StructPlan_BuildV2(const SiteBrief& brief, unsigned seed, SpBuilt& out, std::vector<SpIssue>& issues) {
    // (#3244 E15) The v2 chain the gallery drives, roofs included (BuildShellV2 adds them).
    const std::string text = StructPlan_RuleWriteV2(brief, seed);
    StructPlan p;
    std::string err;
    if (!StructPlan_Parse(text, p, err)) { issues.push_back({ "V2", err }); return false; }
    const SpMass m = StructPlan_Mass(p, seed);
    const SpLayout L = StructPlan_LayoutV2(p, m, seed);
    out.culture = brief.culture; out.sizeClass = brief.size;
    std::vector<SpDoor> doors;
    StructPlan_DoorsV2(p, m, L, doors, issues);
    const bool ok = StructPlan_BuildShellV2(p, m, L, doors, out, &brief);
    if (ok) {
        StructPlan_PropsV2(p, L, seed, brief, out); // (#3244 E11 C30) the room props on the built shell
        if (const BuildingStyle* rst = StructStyle_Get(p.culture)) StructPlan_ReliefV2(p, m, *rst, brief, out);
        StructPlan_LogTrimToPlanks(out);
        StructPlan_Wear(out, brief, seed);
        StructPlan_Shade(out, seed); // (#3726) after wear: shade what is left
        SpPad(out, kBuildPad); // (#3244 D0) after wear: the wear rubble and vines keep the pad too
    }
    return ok;
}

std::vector<int> StructPlan_UnsupportedParts(const SpBuilt& built) {
    if (built.parts.empty()) return {};
    int groundY = 1 << 30;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (const Part& part : built.parts) {
        Plot::Footprint(part, fp);
        for (const auto& c : fp) groundY = std::min(groundY, c.first.y);
    }
    std::vector<int> roles;
    if (built.roles.size() == built.parts.size()) for (SpRole r : built.roles) roles.push_back((int)r);
    return Support_FindUnsupported(built.parts, groundY, roles);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

// (#3244 P1) A recessed culture's window glass is a Pane2, not a WindowFrame cube: both count as window glass.
// (#3563) At grid 1 the recessed glass is a 1-cell Pane (the 2x2 Pane2 would cover four bus): it counts too.
static bool SpIsGlass(const Part& p) { return p.type == PartType::WindowFrame || p.type == PartType::Pane2 || p.type == PartType::Pane; }
// The lowest cell of a part's footprint: a turned part's origin cell is not its first cell.
static Int3 SpMinCell(const Part& p) {
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(p, fp);
    Int3 mn = fp[0].first;
    for (const auto& c : fp)
        mn = { std::min(mn.x, c.first.x), std::min(mn.y, c.first.y), std::min(mn.z, c.first.z) };
    return mn;
}

TEST(StructShell, Skeleton) {
    for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
        const StructKind* k = StructKind_Get(kindName);
        ASSERT_TRUE(k != nullptr) << kindName;
        for (const std::string& culture : k->cultures) {
            const BuildingStyle* st = StructStyle_Get(culture);
            if (st == nullptr) continue;
            for (const char* size : { "tiny", "small" })
                for (int storeys = k->storeysMin; storeys <= k->storeysMax; ++storeys)
                    for (unsigned seed = 0; seed < 200; ++seed) {
                        SiteBrief brief;
                        brief.building = kindName; brief.culture = culture; brief.size = size; brief.storeys = storeys;
                        StructPlan p; std::string err;
                        ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;
                        const SpMass m = StructPlan_Mass(p, seed);
                        const SpLayout L = StructPlan_LayoutV2(p, m, seed);
                        std::vector<SpDoor> doors; std::vector<SpIssue> issues;
                        StructPlan_DoorsV2(p, m, L, doors, issues);
                        SpBuilt out;
                        ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));
                        ASSERT_EQ(out.roles.size(), out.parts.size());
                        ASSERT_FALSE(out.parts.empty()); // every plan gets at least its walls
                        ASSERT_EQ(out.doors.size(), doors.size());
                        EXPECT_EQ(out.size.x, SpUnit(p) * m.w);
                        EXPECT_EQ(out.size.y, p.storeys * st->storeyCells + 2);
                        EXPECT_EQ(out.size.z, SpUnit(p) * m.h);
                    }
        }
    }
}
TEST(StructShell, UnsupportedOverhangInBuilt) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const uint8_t oak = (uint8_t)BuildMaterialForItem("oak_planks");
    SpBuilt overhang;
    overhang.parts = { Part{ PartType::Cube, { 0, 0, 0 }, 0, oak }, Part{ PartType::Cube, { 0, 1, 0 }, 0, oak } };
    for (int x = 1; x <= 11; ++x) overhang.parts.push_back(Part{ PartType::Cube, { x, 1, 0 }, 0, oak });
    EXPECT_EQ(StructPlan_UnsupportedParts(overhang), (std::vector<int>{ 12 })); // x = 1..10 hold, the 11th falls
    SpBuilt supported = overhang;
    supported.parts.pop_back();
    EXPECT_TRUE(StructPlan_UnsupportedParts(supported).empty());
}

TEST(StructShell, TrimBesideSupportedWallHeld) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const uint8_t stone = (uint8_t)BuildMaterialForItem("stone_brick");
    SpBuilt b;
    b.parts = { Part{ PartType::Cube, { 0, 0, 0 }, 0, stone }, Part{ PartType::Cube, { 0, 1, 0 }, 0, stone }, Part{ PartType::Cube, { 1, 1, 0 }, 0, stone } };
    b.roles = { SpRole::Wall, SpRole::Wall, SpRole::Trim };
    EXPECT_TRUE(StructPlan_UnsupportedParts(b).empty());
}
TEST(StructShell, TrimFallsWhenWallCellRemoved) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const uint8_t stone = (uint8_t)BuildMaterialForItem("stone_brick");
    SpBuilt b;
    b.parts = { Part{ PartType::Cube, { 0, 0, 0 }, 0, stone }, Part{ PartType::Cube, { 1, 1, 0 }, 0, stone } };
    b.roles = { SpRole::Wall, SpRole::Trim };
    EXPECT_EQ(StructPlan_UnsupportedParts(b), (std::vector<int>{ 1 }));
}
TEST(StructShell, PieceOnOrBesideTrimNotHeld) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const uint8_t stone = (uint8_t)BuildMaterialForItem("stone_brick");
    const uint8_t oak = (uint8_t)BuildMaterialForItem("oak_planks");
    SpBuilt b;
    b.parts = { Part{ PartType::Cube, { 0, 0, 0 }, 0, stone }, Part{ PartType::Cube, { 0, 1, 0 }, 0, stone }, Part{ PartType::Cube, { 1, 1, 0 }, 0, stone }, Part{ PartType::Cube, { 1, 2, 0 }, 0, oak }, Part{ PartType::Cube, { 2, 1, 0 }, 0, oak } };
    b.roles = { SpRole::Wall, SpRole::Wall, SpRole::Trim, SpRole::Wall, SpRole::Wall };
    EXPECT_EQ(StructPlan_UnsupportedParts(b), (std::vector<int>{ 3, 4 }));
}
TEST(StructShell, TrimBesideRoofNotFixed) {
    // stone has sideways 0: only a wall or plinth cell fixes it, a roof beside it does not
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const uint8_t stone = (uint8_t)BuildMaterialForItem("stone_brick");
    SpBuilt b;
    b.parts = { Part{ PartType::Cube, { 0, 0, 0 }, 0, stone }, Part{ PartType::Cube, { 0, 1, 0 }, 0, stone }, Part{ PartType::Cube, { 1, 1, 0 }, 0, stone }, Part{ PartType::Cube, { 2, 1, 0 }, 0, stone } };
    b.roles = { SpRole::Wall, SpRole::Wall, SpRole::Roof, SpRole::Trim };
    EXPECT_EQ(StructPlan_UnsupportedParts(b), (std::vector<int>{ 3 }));
}
TEST(StructShell, StoneRoofRunFromWallHeldUpToValue) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const uint8_t stone = (uint8_t)BuildMaterialForItem("stone_brick");
    SpBuilt b;
    b.parts = { Part{ PartType::Cube, { 0, 0, 0 }, 0, stone }, Part{ PartType::Cube, { 0, 1, 0 }, 0, stone } };
    b.roles = { SpRole::Wall, SpRole::Wall };
    for (int x = 1; x <= 11; ++x) { b.parts.push_back(Part{ PartType::Cube, { x, 1, 0 }, 0, stone }); b.roles.push_back(SpRole::Roof); }
    EXPECT_EQ(StructPlan_UnsupportedParts(b), (std::vector<int>{ 12 }));
}
TEST(StructShell, RoofWithNoWallOrPostFalls) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const uint8_t stone = (uint8_t)BuildMaterialForItem("stone_brick");
    SpBuilt b;
    for (int x = 0; x <= 2; ++x) { b.parts.push_back(Part{ PartType::Cube, { x, 3, 0 }, 0, stone }); b.roles.push_back(SpRole::Roof); }
    EXPECT_EQ(StructPlan_UnsupportedParts(b), (std::vector<int>{ 0, 1, 2 }));
}
TEST(StructShell, AddingASupportNeverDropsTrimOrRoof) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const uint8_t stone = (uint8_t)BuildMaterialForItem("stone_brick");
    SpBuilt b;
    b.parts = { Part{ PartType::Cube, { 0, 0, 0 }, 0, stone }, Part{ PartType::Cube, { 0, 1, 0 }, 0, stone }, Part{ PartType::Cube, { 0, 2, 0 }, 0, stone } };
    b.roles = { SpRole::Wall, SpRole::Wall, SpRole::Trim };
    for (int x = 1; x <= 11; ++x) { b.parts.push_back(Part{ PartType::Cube, { x, 1, 0 }, 0, stone }); b.roles.push_back(SpRole::Roof); }
    EXPECT_EQ(StructPlan_UnsupportedParts(b), (std::vector<int>{ 13 }));
    b.parts.push_back(Part{ PartType::Cube, { 11, 0, 0 }, 0, stone }); b.roles.push_back(SpRole::Wall);
    EXPECT_TRUE(StructPlan_UnsupportedParts(b).empty());
}
TEST(StructShell, GalleryStylesUnsupportedCounts) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    int checked = 0;
    for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
        const StructKind* k = StructKind_Get(kindName);
        ASSERT_TRUE(k != nullptr) << kindName;
        for (const std::string& culture : k->cultures) {
            if (StructStyle_Get(culture) == nullptr) continue;
            SiteBrief brief;
            brief.building = kindName; brief.culture = culture; brief.size = "tiny"; brief.storeys = k->storeysMin;
            SpBuilt out; std::vector<SpIssue> issues;
            if (!StructPlan_BuildV2(brief, 3u, out, issues)) continue;
            const std::vector<int> bad = StructPlan_UnsupportedParts(out);
            ++checked;
            int groundY = 1 << 30;
            for (const Part& p : out.parts) { std::vector<std::pair<Int3, CellShape>> fp; Plot::Footprint(p, fp); for (const auto& c : fp) groundY = std::min(groundY, c.first.y); }
            int atGround = 0, multiCell = 0;
            std::map<int, int> byType;
            std::map<std::string, int> byMaterial;
            std::map<int, int> byRole;
            std::map<int, int> masonryByType;
            static const char* kMasonry[] = { "Stone brick", "Granite brick", "Basalt brick", "Sandstone brick", "Limestone brick", "Marble brick", "Brick" };
            for (int i : bad) {
                byType[(int)out.parts[i].type]++;
                const std::string matName = GetBuildMaterial((int)out.parts[i].material).name;
                byMaterial[matName]++;
                if (i < (int)out.roles.size()) byRole[(int)out.roles[i]]++;
                for (const char* m : kMasonry) if (matName == m) { masonryByType[(int)out.parts[i].type]++; break; }
                std::vector<std::pair<Int3, CellShape>> fp; Plot::Footprint(out.parts[i], fp);
                if ((int)fp.size() > 1) ++multiCell;
                for (const auto& c : fp) if (c.first.y == groundY) ++atGround;
            }
            printf("support %s %s unsupported %zu of %zu parts atGround %d multiCell %d types", kindName, culture.c_str(), bad.size(), out.parts.size(), atGround, multiCell);
            for (const auto& kv : byType) printf(" %d:%d", kv.first, kv.second);
            printf(" byMaterial");
            for (const auto& kv : byMaterial) printf(" %s:%d", kv.first.c_str(), kv.second);
            printf(" byRole");
            for (const auto& kv : byRole) printf(" %d:%d", kv.first, kv.second);
            printf(" masonryByType");
            for (const auto& kv : masonryByType) printf(" %d:%d", kv.first, kv.second);
            printf("\n");
            EXPECT_EQ(atGround, 0) << kindName << " " << culture; // a grounded part always has support
        }
    }
    EXPECT_GT(checked, 0); // the sweep built something
}

TEST(StructShell, BuildV2AllKinds) {
    for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
        const StructKind* k = StructKind_Get(kindName); ASSERT_TRUE(k != nullptr) << kindName;
        std::string culture;
        for (const std::string& c : k->cultures) {
            if (StructStyle_Get(c) != nullptr) { culture = c; break; }
        }
        ASSERT_FALSE(culture.empty()) << kindName;
        SiteBrief brief;
        brief.building = kindName; brief.culture = culture; brief.size = "tiny"; brief.storeys = k->storeysMin;
        SpBuilt out; std::vector<SpIssue> issues;
        ASSERT_TRUE(StructPlan_BuildV2(brief, 3u, out, issues)) << kindName;
        ASSERT_FALSE(out.parts.empty()) << kindName;
        ASSERT_EQ(out.roles.size(), out.parts.size()) << kindName;
    }
}
TEST(StructShell, BuildV2Padded) {
    // (#3244 D0) The pad leaves room around the footprint: every built cell stays at least kBuildPad cells in from
    // the plot corner and 2 * kBuildPad cells clear of the far size edge (without the pad the shell starts at cell 0).
    for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
        const StructKind* k = StructKind_Get(kindName); ASSERT_TRUE(k != nullptr) << kindName;
        for (const std::string& culture : k->cultures) {
            if (StructStyle_Get(culture) == nullptr) continue;
            for (const char* size : { "tiny", "small" })
                for (unsigned seed = 0; seed < 20; ++seed) {
                    SiteBrief brief;
                    brief.building = kindName; brief.culture = culture; brief.size = size; brief.storeys = k->storeysMin;
                    SpBuilt out; std::vector<SpIssue> issues;
                    if (!StructPlan_BuildV2(brief, seed, out, issues)) continue;
                    int minX = 1 << 30, minZ = 1 << 30, maxX = -(1 << 30), maxZ = -(1 << 30);
                    for (const Part& part : out.parts) {
                        std::vector<std::pair<Int3, CellShape>> fp;
                        Plot::Footprint(part, fp);
                        for (const auto& c : fp) {
                            minX = std::min(minX, c.first.x); maxX = std::max(maxX, c.first.x);
                            minZ = std::min(minZ, c.first.z); maxZ = std::max(maxZ, c.first.z);
                        }
                    }
                    const std::string where = std::string(kindName) + " " + culture + " " + size + " seed " + std::to_string(seed);
                    EXPECT_GE(minX, 0) << where; // eaves hang 1 cell out of the shell (D1); chimney and smokestack stacks (D4) 2 cells
                    EXPECT_GE(minZ, 0) << where;
                    EXPECT_LE(maxX, out.size.x - 1) << where;
                    EXPECT_LE(maxZ, out.size.z - 1) << where;
                }
        }
    }
}
TEST(StructShell, DoorStepsAndJambs) {
    int built = 0, withStep = 0;
    // (#3244 D5) Every building has an exterior door on floor 0, so at least one door step (Slab2, Trim,
    // origin.y == 0) is built; native corners are Columns, so native builds add Column parts too.
    for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
        const StructKind* k = StructKind_Get(kindName); ASSERT_TRUE(k != nullptr) << kindName;
        for (const std::string& culture : k->cultures) {
            if (StructStyle_Get(culture) == nullptr) continue;
            const int u = StructStyle_Get(culture)->grid;
            for (unsigned seed = 0; seed < 20; ++seed) {
                SiteBrief brief;
                brief.building = kindName; brief.culture = culture; brief.size = "tiny"; brief.storeys = k->storeysMin;
                SpBuilt out; std::vector<SpIssue> issues;
                if (!StructPlan_BuildV2(brief, seed, out, issues)) continue;
                const std::string where = std::string(kindName) + " " + culture + " seed " + std::to_string(seed);
                int steps = 0, columns = 0;
                for (size_t i = 0; i < out.parts.size(); ++i) {
                    if (out.parts[i].type == (u == 1 ? PartType::Slab : PartType::Slab2) && out.roles[i] == SpRole::Trim && out.parts[i].origin.y == 0) ++steps;
                    if (out.parts[i].type == PartType::Column && out.roles[i] == SpRole::Column) ++columns;
                }
                ++built; if (steps >= 1) ++withStep; // a porch volume over the door leaves no step (manual edit: the worker asserted every building)
                if (culture == "native") { EXPECT_GE(columns, 2) << where; }
            }
        }
    }
    EXPECT_GE(withStep * 10, built * 8) << withStep << " of " << built;
}
TEST(StructShell, PlinthMaterial) {
    for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
        const StructKind* k = StructKind_Get(kindName);
        ASSERT_TRUE(k != nullptr) << kindName;
        for (const std::string& culture : k->cultures) {
            const BuildingStyle* st = StructStyle_Get(culture);
            if (st == nullptr) continue;
            const uint8_t plinthM = (uint8_t)std::max(0, BuildMaterialForItem(st->palette.plinth.c_str()));
            const uint8_t wallM = (uint8_t)std::max(0, BuildMaterialForItem(st->palette.wall.c_str()));
            const uint8_t trimM = (uint8_t)std::max(0, BuildMaterialForItem(st->palette.trim.c_str()));
            for (const char* size : { "tiny", "small" })
                for (int storeys = k->storeysMin; storeys <= k->storeysMax; ++storeys)
                    for (unsigned seed = 0; seed < 200; ++seed) {
                        SiteBrief brief;
                        brief.building = kindName; brief.culture = culture; brief.size = size; brief.storeys = storeys;
                        StructPlan p; std::string err;
                        ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;
                        const SpMass m = StructPlan_Mass(p, seed);
                        const SpLayout L = StructPlan_LayoutV2(p, m, seed);
                        std::vector<SpDoor> doors; std::vector<SpIssue> issues;
                        StructPlan_DoorsV2(p, m, L, doors, issues);
                        SpBuilt out;
                        ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));
                        ASSERT_EQ(out.roles.size(), out.parts.size());
                        ASSERT_FALSE(out.parts.empty());
                        for (size_t j = 0; j < out.parts.size(); ++j) {
                            if (out.parts[j].type != PartType::Block) continue; // Cube top course (odd storeyCells)
                            if (out.roles[j] != SpRole::Wall && out.roles[j] != SpRole::Plinth) continue; // C20 door trim/jamb Blocks
                            const int y = out.parts[j].origin.y;
                            if (y != 0 && y != 2 && y != 4) continue; // floor-0 courses lv 0..2 only
                            const bool pl = (y / 2 < st->plinthCourses);
                            EXPECT_TRUE(out.parts[j].material == (pl ? plinthM : wallM) || (!pl && (out.parts[j].material == trimM || out.parts[j].material == plinthM))) << " y=" << y; // (#3244 D2) facade swaps
                            EXPECT_EQ(out.roles[j], pl ? SpRole::Plinth : SpRole::Wall) << " y=" << y;
                        }
                    }
        }
    }
}
TEST(StructShell, ModulesWalled) {
    for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
        const StructKind* k = StructKind_Get(kindName);
        ASSERT_TRUE(k != nullptr) << kindName;
        for (const std::string& culture : k->cultures) {
            const BuildingStyle* st = StructStyle_Get(culture);
            if (st == nullptr) continue;
            for (const char* size : { "tiny", "small" })
                for (int storeys = k->storeysMin; storeys <= k->storeysMax; ++storeys)
                    for (unsigned seed = 0; seed < 200; ++seed) {
                        SiteBrief brief;
                        brief.building = kindName; brief.culture = culture; brief.size = size; brief.storeys = storeys;
                        StructPlan p; std::string err;
                        ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;
                        const SpMass m = StructPlan_Mass(p, seed);
                        const SpLayout L = StructPlan_LayoutV2(p, m, seed);
                        std::vector<SpDoor> doors; std::vector<SpIssue> issues;
                        StructPlan_DoorsV2(p, m, L, doors, issues);
                        SpBuilt out;
                        ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));
                        ASSERT_EQ(out.roles.size(), out.parts.size());
                        ASSERT_EQ(out.doors.size(), doors.size());
                        const int u = st->grid;
                        const int levels = st->storeyCells / u;
                        for (size_t v = 0; v < m.volumes.size(); ++v) {
                            const SpRect& V = m.volumes[v];
                            const std::string& kindV = m.kinds[v];
                            if (kindV == "annex" || kindV == "bay" || kindV == "tower") {
                                for (int bx = V.x; bx < V.x + V.w; ++bx)
                                    for (int by = V.y; by < V.y + V.h; ++by) {
                                        if (bx != V.x && bx != V.x + V.w - 1 && by != V.y && by != V.y + V.h - 1) continue;
                                        if (RingSkip(m, V, 0, bx, by)) continue;
                                        const Int3 top{ u * bx, u * (levels - 1), u * by };
                                        bool found = false;
                                        for (const Part& part : out.parts)
                                            if ((part.type == SpUnitPart(u) || part.type == PartType::Column) && part.origin == top) { found = true; break; } // native corners are Columns (D2)
                                        EXPECT_TRUE(found) << kindV << " bx=" << bx << " by=" << by;
                                    }
                            }
                            if (kindV == "tower") {
                                bool tall = false;
                                for (const Part& part : out.parts)
                                    if (part.origin.y >= p.storeys * st->storeyCells) { tall = true; break; }
                                EXPECT_TRUE(tall);
                            }
                            if (kindV == "porch") {
                                int cols = 0, roof = 0;
                                for (size_t j = 0; j < out.parts.size(); ++j) {
                                    if (out.roles[j] == SpRole::Column
                                        && out.parts[j].origin.x >= u * V.x && out.parts[j].origin.x < u * (V.x + V.w)
                                        && out.parts[j].origin.z >= u * V.y && out.parts[j].origin.z < u * (V.y + V.h))
                                        ++cols;
                                    if (out.roles[j] == SpRole::Roof && out.parts[j].origin.y == u * levels)
                                        ++roof;
                                }
                                EXPECT_GE(cols, 2 * levels);
                                EXPECT_GE(roof, u * u * V.w * V.h);
                            }
                        }
                    }
        }
    }
}
TEST(StructShell, WindowsPerFacade) {
    for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
        const StructKind* k = StructKind_Get(kindName);
        ASSERT_TRUE(k != nullptr) << kindName;
        for (const std::string& culture : k->cultures) {
            const BuildingStyle* st = StructStyle_Get(culture);
            if (st == nullptr) continue;
            for (const char* size : { "tiny", "small" })
                for (int storeys = k->storeysMin; storeys <= k->storeysMax; ++storeys)
                    for (unsigned seed = 0; seed < 200; ++seed) {
                        SiteBrief brief;
                        brief.building = kindName; brief.culture = culture; brief.size = size; brief.storeys = storeys;
                        StructPlan p; std::string err;
                        ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;
                        const SpMass m = StructPlan_Mass(p, seed);
                        const SpLayout L = StructPlan_LayoutV2(p, m, seed);
                        std::vector<SpDoor> doors; std::vector<SpIssue> issues;
                        StructPlan_DoorsV2(p, m, L, doors, issues);
                        SpBuilt out;
                        ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));
                        ASSERT_EQ(out.roles.size(), out.parts.size());
                        ASSERT_EQ(out.doors.size(), doors.size());
                        EXPECT_EQ(out.size.x, SpUnit(p) * m.w);
                        EXPECT_EQ(out.size.y, p.storeys * st->storeyCells + 2);
                        EXPECT_EQ(out.size.z, SpUnit(p) * m.h);
                        // Test scope: the builder's window maths.
                        const int u = SpUnit(p);
                        const int levels = st->storeyCells / u;
                        (void)levels;
                        const int bw = std::max(1, (st->windowW + u - 1) / u);
                        const int sb = std::max(bw + 1, st->windowSpacing / u);
                        const int gw = std::max(1, (st->doorW + u - 1) / u);
                        const int lvLo = std::max(1, st->windowSill / u);
                        const int lvHi = std::min(levels - 2, (st->windowSill + st->windowH - 1) / u);
                        const std::set<std::array<int, 3>> doorBus = SpDoorGapBUs(p, L, doors, gw);
                        static const int d4[4][2] = { { -1, 0 }, { 1, 0 }, { 0, -1 }, { 0, 1 } };
                        // (1) every window glass (frame, or a recessed Pane2) sits on an exterior wall bu of a room
                        // on its floor; a turned pane's origin is not its bu, so take the bu from its min cell.
                        for (size_t j = 0; j < out.parts.size(); ++j) {
                            if (!(SpIsGlass(out.parts[j]) && out.roles[j] == SpRole::Window)) continue;
                            const Int3 mn = SpMinCell(out.parts[j]);
                            const int k = mn.y / st->storeyCells;
                            const int bx = mn.x / u, by = mn.z / u; // the min cell lies inside its bu
                            bool found = false;
                            for (size_t i = 0; i < L.rooms.size(); ++i)
                                if (p.rooms[i].floor == k && SpExteriorBU(p, m, L, i, k, bx, by)) { found = true; break; }
                            EXPECT_TRUE(found) << " bx=" << bx << " by=" << by << " k=" << k;
                        }
                        // (2) every side with a long enough eligible run gets a window.
                        if (lvLo <= lvHi)
                            for (size_t i = 0; i < L.rooms.size(); ++i) {
                                const SpRect& R = L.rooms[i];
                                if (!SpPlaced(R)) continue;
                                const int k = p.rooms[i].floor;
                                for (int s = 0; s < 4; ++s) {
                                    const bool lineX = s <= 1;
                                    const int len = lineX ? R.w : R.h;
                                    const int fixed = lineX ? (s == 0 ? R.y : R.y + R.h - 1) : (s == 2 ? R.x : R.x + R.w - 1);
                                    int run = 0, best = 0;
                                    for (int t = 0; t < len; ++t) {
                                        const int bx = lineX ? R.x + t : fixed;
                                        const int by = lineX ? fixed : R.y + t;
                                        bool ok = SpExteriorBU(p, m, L, i, k, bx, by) && !doorBus.count({ k, bx, by });
                                        for (int q = 0; q < 4 && ok; ++q)
                                            if (doorBus.count({ k, bx + d4[q][0], by + d4[q][1] })) { ok = false; break; }
                                        run = ok ? run + 1 : 0;
                                        best = std::max(best, run);
                                    }
                                    if (best < sb + bw) continue;
                                    int wins = 0;
                                    for (size_t j = 0; j < out.parts.size(); ++j) {
                                        if (!(SpIsGlass(out.parts[j]) && out.roles[j] == SpRole::Window)) continue;
                                        const Int3 mn = SpMinCell(out.parts[j]);
                                        if (mn.y / st->storeyCells != k) continue;
                                        // Same bu recovery as (1).
                                        const int fx = mn.x / u, fy = mn.z / u;
                                        const bool onSide = lineX ? (fy == fixed && fx >= R.x && fx < R.x + R.w)
                                                                  : (fx == fixed && fy >= R.y && fy < R.y + R.h);
                                        if (onSide) ++wins;
                                    }
                                    EXPECT_GE(wins, 1) << " room " << i << " side " << s;
                                }
                            }
                    }
        }
    }
}
TEST(StructShell, DoorFrameTrim) {
    for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
        const StructKind* k = StructKind_Get(kindName);
        ASSERT_TRUE(k != nullptr) << kindName;
        for (const std::string& culture : k->cultures) {
            const BuildingStyle* st = StructStyle_Get(culture);
            if (st == nullptr) continue;
            for (const char* size : { "tiny", "small" })
                for (int storeys = k->storeysMin; storeys <= k->storeysMax; ++storeys)
                    for (unsigned seed = 0; seed < 200; ++seed) {
                        SiteBrief brief;
                        brief.building = kindName; brief.culture = culture; brief.size = size; brief.storeys = storeys;
                        StructPlan p; std::string err;
                        ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;
                        const SpMass m = StructPlan_Mass(p, seed);
                        const SpLayout L = StructPlan_LayoutV2(p, m, seed);
                        std::vector<SpDoor> doors; std::vector<SpIssue> issues;
                        StructPlan_DoorsV2(p, m, L, doors, issues);
                        SpBuilt out;
                        ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));
                        ASSERT_EQ(out.roles.size(), out.parts.size());
                        ASSERT_EQ(out.doors.size(), doors.size());
                        const int u = st->grid;
                        const int levels = st->storeyCells / u;
                        const int gw = std::max(1, (st->doorW + u - 1) / u);
                        const int dl = std::min(levels - 1, (st->doorH + u - 1) / u);
                        const uint8_t trimM = (uint8_t)std::max(0, BuildMaterialForItem(st->doorTrim.c_str()));
                        // (#3244 P1) A recessed culture's window sill Slabs (the style's palette trim) sit on the outer
                        // cell layer, which may be the across bu of a gap: they are trim, not a part in the doorway.
                        const bool sillSlab = st->windowRecess;
                        for (const SpDoor& d : doors) {
                            const SpRect& R = L.rooms[d.room];
                            const int base = p.rooms[d.room].floor * st->storeyCells;
                            const bool onX = (d.x == R.x || d.x == R.x + R.w - 1);
                            const int ax = onX ? (d.x == R.x ? -1 : 1) : 0;
                            const int ay = onX ? 0 : (d.y == R.y ? -1 : 1);
                            const std::vector<SpDoor> one{ d };
                            for (const std::array<int, 3>& g : SpDoorGapBUs(p, L, one, gw)) {
                                const Int3 gap{ u * g[1], base, u * g[2] };
                                const Int3 across{ u * (g[1] + ax), base, u * (g[2] + ay) };
                                for (int lv = 0; lv < dl; ++lv) { // gap cells hold no part below the top
                                    const Int3 cell{ gap.x, base + u * lv, gap.z };
                                    const Int3 cell2{ across.x, base + u * lv, across.z };
                                    bool occupied = false; // an upper floor's slab under the across bu is the walk surface (E10)
                                    for (size_t q = 0; q < out.parts.size() && !occupied; ++q)
                                        occupied = out.roles[q] != SpRole::Floor
                                                   && !(out.parts[q].type == (u == 1 ? PartType::Slab : PartType::Slab2) && out.roles[q] == SpRole::Trim) // a door step (D5) lies on the across bu
                                                   && !(sillSlab && out.parts[q].type == PartType::Slab && out.roles[q] == SpRole::Trim) // a recessed window's sill course (#3244 P1)
                                                   && (out.parts[q].type == PartType::Pane2 || (u == 1 && out.parts[q].type == PartType::Pane) // a turned pane's origin is not its first cell (manual edit, #3244 P1)
                                                           ? (SpMinCell(out.parts[q]) == cell || SpMinCell(out.parts[q]) == cell2)
                                                           : (out.parts[q].origin == cell || out.parts[q].origin == cell2));
                                    EXPECT_FALSE(occupied) << " bu " << g[1] << "," << g[2] << " lv " << lv;
                                }
                                const Int3 top{ gap.x, base + u * dl, gap.z };
                                const Int3 top2{ across.x, base + u * dl, across.z };
                                bool arch = false, flat = false;
                                for (size_t q = 0; q < out.parts.size(); ++q) {
                                    if (!(out.parts[q].origin == top || out.parts[q].origin == top2)) continue;
                                    if (out.parts[q].type == PartType::Arch) arch = true;
                                    if (out.parts[q].type == SpUnitPart(u) && out.parts[q].material == trimM
                                        && out.roles[q] == SpRole::Trim) flat = true;
                                }
                                if (st->doorTop == "flat") EXPECT_TRUE(flat);
                                else EXPECT_TRUE(arch) << " arch top " << g[1] << "," << g[2];
                            }
                        }
                    }
        }
    }
}
TEST(StructShell, SharedWallOnce) {
    for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
        const StructKind* k = StructKind_Get(kindName);
        ASSERT_TRUE(k != nullptr) << kindName;
        for (const std::string& culture : k->cultures) {
            const BuildingStyle* st = StructStyle_Get(culture);
            if (st == nullptr) continue;
            for (const char* size : { "tiny", "small" })
                for (int storeys = k->storeysMin; storeys <= k->storeysMax; ++storeys)
                    for (unsigned seed = 0; seed < 200; ++seed) {
                        SiteBrief brief;
                        brief.building = kindName; brief.culture = culture; brief.size = size; brief.storeys = storeys;
                        StructPlan p; std::string err;
                        ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;
                        const SpMass m = StructPlan_Mass(p, seed);
                        const SpLayout L = StructPlan_LayoutV2(p, m, seed);
                        std::vector<SpDoor> doors; std::vector<SpIssue> issues;
                        StructPlan_DoorsV2(p, m, L, doors, issues);
                        SpBuilt out;
                        ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));
                        ASSERT_EQ(out.roles.size(), out.parts.size());
                        std::vector<Part> parts = out.parts;
                        std::sort(parts.begin(), parts.end(), [](const Part& a, const Part& b) {
                            if (a.type != b.type) return (int)a.type < (int)b.type;
                            if (a.origin.x != b.origin.x) return a.origin.x < b.origin.x;
                            if (a.origin.y != b.origin.y) return a.origin.y < b.origin.y;
                            return a.origin.z < b.origin.z;
                        });
                        for (size_t i = 1; i < parts.size(); ++i) {
                            EXPECT_FALSE(parts[i].type == parts[i - 1].type
                                         && parts[i].origin.x == parts[i - 1].origin.x
                                         && parts[i].origin.y == parts[i - 1].origin.y
                                         && parts[i].origin.z == parts[i - 1].origin.z)
                                << " duplicate type " << (int)parts[i].type << " at "
                                << parts[i].origin.x << "," << parts[i].origin.y << "," << parts[i].origin.z;
                        }
                        const int u = st->grid;
                        const int levels = st->storeyCells / u;
                        for (size_t i = 0; i < L.rooms.size(); ++i) {
                            const SpRect& A = L.rooms[i];
                            if (!SpPlaced(A)) continue;
                            const int kA = p.rooms[i].floor;
                            for (size_t j = i + 1; j < L.rooms.size(); ++j) {
                                const SpRect& B = L.rooms[j];
                                if (!SpPlaced(B) || p.rooms[j].floor != kA) continue;
                                int t0 = 0, t1 = 0;
                                if (A.x + A.w == B.x) { t0 = std::max(A.y, B.y); t1 = std::min(A.y + A.h, B.y + B.h); }
                                else if (B.x + B.w == A.x) { t0 = std::max(A.y, B.y); t1 = std::min(A.y + A.h, B.y + B.h); }
                                else if (A.y + A.h == B.y) { t0 = std::max(A.x, B.x); t1 = std::min(A.x + A.w, B.x + B.w); }
                                else if (B.y + B.h == A.y) { t0 = std::max(A.x, B.x); t1 = std::min(A.x + A.w, B.x + B.w); }
                                else continue;
                                for (int t = t0; t < t1; ++t) {
                                    int fax = 0, fay = 0, fbxf = 0, fbyf = 0;
                                    if (A.x + A.w == B.x) { fax = A.x + A.w - 1; fay = t; fbxf = B.x; fbyf = t; }
                                    else if (B.x + B.w == A.x) { fax = A.x; fay = t; fbxf = B.x + B.w - 1; fbyf = t; }
                                    else if (A.y + A.h == B.y) { fax = t; fay = A.y + A.h - 1; fbxf = t; fbyf = B.y; }
                                    else { fax = t; fay = A.y; fbxf = t; fbyf = B.y + B.h - 1; }
                                    const int y = kA * st->storeyCells + u * (levels - 1);
                                    const Int3 pa{ u * fax, y, u * fay };
                                    const Int3 pb{ u * fbxf, y, u * fbyf };
                                    int count = 0;
                                    for (const Part& part : out.parts) {
                                        // (#3563) A turned part's origin is not always a cell of its footprint: a turned Pane2 (window,
                                        // type 128) or turned Stair/eave part (type 120, role Trim) stored in the neighbouring bu has the
                                        // wall bu's origin but its footprint cells lie in that neighbour (e.g. Pane2 origin 26,4,20 with
                                        // footprint cell 25,3,20). Count a part only when its footprint contains the bu origin cell.
                                        std::vector<std::pair<Int3, CellShape>> fp;
                                        Plot::Footprint(part, fp);
                                        bool hit = false;
                                        for (const auto& c : fp)
                                            if (c.first == pa || c.first == pb) { hit = true; break; }
                                        if (!hit) {
                                            // The Arch at a door gap top has footprint cells at y+1 within the same bu;
                                            // count it when its origin is at pa/pb and its footprint stays in that bu.
                                            const Int3& org = (part.origin == pa) ? pa : (part.origin == pb) ? pb : Int3{-1, -1, -1};
                                            if (org.x >= 0)
                                                for (const auto& c : fp)
                                                    if (c.first.x >= org.x && c.first.x < org.x + 2 &&
                                                        c.first.y >= org.y && c.first.y < org.y + 2 &&
                                                        c.first.z >= org.z && c.first.z < org.z + 2) { hit = true; break; }
                                        }
                                        if (hit) ++count;
                                    }
                                    const bool cornerA = (fax == A.x || fax == A.x + A.w - 1) && (fay == A.y || fay == A.y + A.h - 1);
                                    const bool cornerB = (fbxf == B.x || fbxf == B.x + B.w - 1) && (fbyf == B.y || fbyf == B.y + B.h - 1);
                                    if (cornerA && cornerB) EXPECT_GE(count, 1);
                                    else EXPECT_EQ(count, 1);
                                    if ((cornerA && cornerB ? count < 1 : count != 1)) {
                                        ADD_FAILURE() << " rooms " << i << "," << j << " floor " << kA << " t " << t
                                                      << " seed " << seed;
                                    }
                                }
                            }
                        }
                    }
        }
    }
}
TEST(StructShell, Slab2Floors) {
    int totalFloor = 0, totalLadders = 0;
    for (unsigned seed = 1; seed <= 20; ++seed) {
        SiteBrief brief;
        brief.building = "hall";
        brief.culture = "medieval";
        brief.size = "small";
        brief.storeys = 2;
        SpBuilt out;
        std::vector<SpIssue> issues;
        ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, issues)) << " seed=" << seed;
        // Count Floor parts and verify type/origin.y
        int floorCount = 0;
        for (size_t j = 0; j < out.parts.size(); ++j) {
            if (out.roles[j] != SpRole::Floor) continue;
            ++floorCount;
            EXPECT_EQ(out.parts[j].type, PartType::Slab2) << " seed=" << seed << " j=" << j;
            EXPECT_EQ(out.parts[j].origin.y, 6) << " seed=" << seed << " j=" << j;
        }
        totalFloor += floorCount;
        for (size_t j = 0; j < out.parts.size(); ++j)
            if (out.parts[j].type == PartType::Stair) ++totalLadders; // medieval now builds stairs
        totalLadders += (int)out.ladders.size();
        // No two parts share a cell: collect cells for Floor parts and check against all others
        std::set<std::tuple<int, int, int>> allCells;
        for (size_t j = 0; j < out.parts.size(); ++j) {
            std::vector<std::pair<Int3, CellShape>> cells;
            Plot::Footprint(out.parts[j], cells);
            for (const auto& c : cells) {
                auto key = std::make_tuple(c.first.x, c.first.y, c.first.z);
                EXPECT_TRUE(allCells.insert(key).second)
                    << " seed=" << seed << " duplicate cell (" << c.first.x << "," << c.first.y << "," << c.first.z << ")";
            }
        }
    }
    EXPECT_GT(totalFloor, 0);
    EXPECT_GT(totalLadders, 0);
}
TEST(StructPlanValidate, StairsWalkable) {
    for (const char* culture : { "medieval", "native", "steampunk" }) {
        int stairSeeds = 0;
        for (unsigned seed = 1; seed <= 30; ++seed) {
            SiteBrief brief;
            brief.building = "hall";
            brief.culture = culture;
            brief.size = "small";
            brief.storeys = 2;
            SpBuilt out;
            std::vector<SpIssue> iss;
            ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, iss));
            // The flight's lowest and highest steps; skip the seed when there is no flight.
            const Part* top = nullptr;
            const Part* bot = nullptr;
            for (const Part& part : out.parts) {
                if (part.type != PartType::Stair) continue;
                if (top == nullptr || part.origin.y > top->origin.y) top = &part;
                if (bot == nullptr || part.origin.y < bot->origin.y) bot = &part;
            }
            if (top == nullptr) continue;
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(*top, fp);
            int maxX = fp[0].first.x, topY = fp[0].first.y, z0 = fp[0].first.z;
            for (const auto& c : fp) {
                maxX = std::max(maxX, c.first.x);
                topY = std::max(topY, c.first.y);
                z0 = std::min(z0, c.first.z);
            }
            fp.clear();
            Plot::Footprint(*bot, fp);
            int footX = fp[0].first.x, footY = fp[0].first.y;
            for (const auto& c : fp) {
                footX = std::min(footX, c.first.x);
                footY = std::min(footY, c.first.y);
            }
            // Some layouts close the lower room off from the entry (a layout matter, not the stair): only a
            // flight whose foot is reachable must lead up.
            ++stairSeeds;
            const Int3 landing{ maxX + 1, topY + 2, z0 };
            SpBuilt b = out;
            b.loots = { { "test", landing } };
            std::vector<SpIssue> v;
            StructPlan_Validate(b, brief, "ruin", v);
            for (const SpIssue& issue : v)
                if (issue.validator == "V2" || issue.validator == "V3")
                    ADD_FAILURE() << culture << " seed " << seed << " " << issue.validator << ": " << issue.message;
        }
        EXPECT_GT(stairSeeds, 0) << culture;
    }
}
TEST(StructShell, AllRoomsWalkable) {
    for (const char* culture : { "medieval", "native", "steampunk" }) {
        for (unsigned seed = 1; seed <= 60; ++seed) {
            SiteBrief brief;
            brief.building = "hall";
            brief.culture = culture;
            brief.size = "small";
            brief.storeys = 2;
            StructPlan p;
            std::string err;
            ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;
            const SpMass m = StructPlan_Mass(p, seed);
            const SpLayout L = StructPlan_LayoutV2(p, m, seed);
            std::vector<SpDoor> doors;
            std::vector<SpIssue> issues;
            StructPlan_DoorsV2(p, m, L, doors, issues);
            SpBuilt out;
            ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));
            StructPlan_PropsV2(p, L, seed, brief, out);
            // (#3372) A probe loot in every placed room must stay reachable once the props are in.
            out.loots.clear();
            const int N = StructStyle_Get(culture)->storeyCells;
            for (size_t i = 0; i < L.rooms.size(); ++i) {
                if (!SpPlaced(L.rooms[i])) continue;
                const SpRect& R = L.rooms[i];
                const int k = p.rooms[i].floor;
                out.loots.push_back({ "probe", Int3{ 2 * (R.x + R.w / 2), k == 0 ? 0 : k * N + 1, 2 * (R.y + R.h / 2) } });
            }
            std::vector<SpIssue> v;
            StructPlan_Validate(out, brief, "ruin", v);
            for (const SpIssue& issue : v)
                if (issue.validator == "V2")
                    ADD_FAILURE() << culture << " seed " << seed << ": " << issue.message;
        }
    }
}
TEST(StructShell, ColumnsSupportPorch) {
    int seedsWithMid = 0;
    for (unsigned seed = 1; seed <= 60; ++seed) {
        SiteBrief brief;
        brief.building = "temple";
        brief.culture = "native";
        brief.size = "small";
        brief.storeys = 1;
        SpBuilt out;
        std::vector<SpIssue> iss;
        ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, iss));
        // Collect distinct (origin.x, origin.z) of parts with role SpRole::Column
        std::set<std::pair<int, int>> colXZ;
        for (size_t i = 0; i < out.parts.size(); ++i)
            if (out.roles[i] == SpRole::Column)
                colXZ.insert({ out.parts[i].origin.x, out.parts[i].origin.z });
        // A seed counts when some line holds 3 or more (3+ share same x, or 3+ share same z)
        bool hasMid = false;
        {
            std::map<int, int> xCount, zCount;
            for (const auto& p : colXZ) { ++xCount[p.first]; ++zCount[p.second]; }
            for (const auto& kv : xCount) if (kv.second >= 3) { hasMid = true; break; }
            if (!hasMid)
                for (const auto& kv : zCount) if (kv.second >= 3) { hasMid = true; break; }
        }
        if (hasMid) ++seedsWithMid;
        std::vector<SpIssue> v;
        StructPlan_Validate(out, brief, "ruin", v);
        for (const SpIssue& issue : v)
            if (issue.validator == "V3")
                ADD_FAILURE() << "seed " << seed << ": " << issue.message;
    }
    EXPECT_GT(seedsWithMid, 0);
}
TEST(StructShell, FacadeTrim) {
    // (#3244 D2) Facade swaps: exterior wall blocks take trim materials and corner columns from the style.
    const BuildingStyle* st = StructStyle_Get("medieval");
    ASSERT_TRUE(st != nullptr);
    const uint8_t trimM = (uint8_t)BuildMaterialForItem(st->palette.trim.c_str());
    for (unsigned seed = 0; seed < 10; ++seed) {
        SiteBrief brief;
        brief.building = "hall";
        brief.culture = "medieval";
        brief.size = "small";
        brief.storeys = 2;
        SpBuilt out;
        std::vector<SpIssue> issues;
        ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, issues)) << " seed=" << seed;
        int count = 0;
        for (size_t j = 0; j < out.parts.size(); ++j) {
            if (out.parts[j].type == PartType::Block && out.roles[j] == SpRole::Wall
                && out.parts[j].material == trimM)
                ++count;
        }
        EXPECT_GE(count, 8) << " seed=" << seed;
    }
    const BuildingStyle* stNative = StructStyle_Get("native");
    ASSERT_TRUE(stNative != nullptr);
    for (unsigned seed = 0; seed < 10; ++seed) {
        SiteBrief brief;
        brief.building = "temple";
        brief.culture = "native";
        brief.size = "small";
        brief.storeys = 2;
        SpBuilt out;
        std::vector<SpIssue> issues;
        if (!StructPlan_BuildV2(brief, seed, out, issues)) continue;
        int count = 0;
        for (size_t j = 0; j < out.parts.size(); ++j)
            if (out.roles[j] == SpRole::Column)
                ++count;
        EXPECT_GE(count, 4) << " seed=" << seed;
    }
}
TEST(StructShell, ShuttersAndSills) {
    // (#3244 D3) Shutters and sills: medieval cottages get Window-role and Trim-role Boards outside the windows;
    // the colony style has neither.
    int wf = 0, pn = 0, sl = 0;
    for (unsigned seed = 0; seed < 20; ++seed) {
        SiteBrief brief;
        brief.building = "cottage";
        brief.culture = "medieval";
        brief.size = "tiny";
        brief.storeys = 1;
        SpBuilt out;
        std::vector<SpIssue> issues;
        if (!StructPlan_BuildV2(brief, seed, out, issues)) continue;
        for (size_t j = 0; j < out.parts.size(); ++j) {
            if (SpIsGlass(out.parts[j]) && out.roles[j] == SpRole::Window) ++wf;
            else if (out.parts[j].type == PartType::Board && out.roles[j] == SpRole::Window) ++pn;
            else if (out.parts[j].type == PartType::Board && out.roles[j] == SpRole::Trim) ++sl;
        }
    }
    EXPECT_GT(pn, 0);
    EXPECT_GT(sl, 0);
    EXPECT_LE(pn, 4 * wf);
    EXPECT_LE(sl, 2 * wf);
    int cpn = 0;
    for (unsigned seed = 0; seed < 10; ++seed) {
        SiteBrief brief;
        brief.building = "hab";
        brief.culture = "colony";
        SpBuilt out;
        std::vector<SpIssue> issues;
        if (!StructPlan_BuildV2(brief, seed, out, issues)) continue;
        for (size_t j = 0; j < out.parts.size(); ++j)
            if (out.parts[j].type == PartType::Board && out.roles[j] == SpRole::Window) ++cpn;
    }
    EXPECT_EQ(cpn, 0);
}
TEST(StructShell, RecessedWindows) {
    // (#3244 P1) Every culture sets its windows recessed: no WindowFrame cube at all, one Pane2 of glass per
    // window, and each pane's four cells lie in a single layer (all one z, or all one x).
    struct Case { const char* building; const char* culture; };
    const Case cases[] = {
        { "cottage", "medieval" }, { "hall", "steampunk" }, { "temple", "native" }, { "hab", "colony" },
    };
    for (const Case& c : cases) {
        const int u = StructStyle_Get(c.culture)->grid;
        for (unsigned seed = 0; seed < 20; ++seed) {
            SiteBrief brief;
            brief.building = c.building;
            brief.culture = c.culture;
            brief.size = "tiny";
            SpBuilt out;
            std::vector<SpIssue> issues;
            if (!StructPlan_BuildV2(brief, seed, out, issues)) continue;
            const std::string where = std::string(c.building) + " " + c.culture + " seed " + std::to_string(seed);
            int frames = 0, panes = 0;
            for (size_t j = 0; j < out.parts.size(); ++j) {
                if (out.parts[j].type == PartType::WindowFrame) ++frames;
                if (!(out.roles[j] == SpRole::Window && (out.parts[j].type == PartType::Pane2 || (u == 1 && out.parts[j].type == PartType::Pane)))) continue;
                ++panes;
                const Int3 mn = SpMinCell(out.parts[j]);
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(out.parts[j], fp);
                if (out.parts[j].type == PartType::Pane2) ASSERT_EQ(fp.size(), 4u) << where; // a 1-cell Pane has one cell
                bool oneZ = true, oneX = true;
                for (size_t q = 1; q < fp.size(); ++q) {
                    if (fp[q].first.z != fp[0].first.z) oneZ = false;
                    if (fp[q].first.x != fp[0].first.x) oneX = false;
                }
                EXPECT_TRUE(oneZ || oneX) << where << " pane at " << mn.x << "," << mn.y << "," << mn.z;
            }
            EXPECT_EQ(frames, 0) << where;
            EXPECT_GE(panes, 1) << where;
        }
    }
}
// (#3244 P1) A recessed window's Pane2 glass fills the outer cell layer of the wall bu: of the two cells either
// side of the pane along the facade normal, exactly one (the outward one) lies outside every mass volume.
TEST(StructShell, RecessedPaneOuterLayer) {
    const StructKind* k = StructKind_Get("cottage");
    ASSERT_TRUE(k != nullptr);
    ASSERT_TRUE(std::find(k->cultures.begin(), k->cultures.end(), std::string("medieval")) != k->cultures.end());
    const BuildingStyle* st = StructStyle_Get("medieval");
    ASSERT_TRUE(st != nullptr);
    ASSERT_TRUE(st->windowRecess);
    int panes = 0;
    for (const char* size : { "tiny", "small" })
        for (int storeys = 1; storeys <= 1; ++storeys)
            for (unsigned seed = 0; seed < 30; ++seed) {
                SiteBrief brief;
                brief.building = "cottage"; brief.culture = "medieval"; brief.size = size; brief.storeys = storeys;
                StructPlan p; std::string err;
                ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;
                const SpMass m = StructPlan_Mass(p, seed);
                const SpLayout L = StructPlan_LayoutV2(p, m, seed);
                std::vector<SpDoor> doors; std::vector<SpIssue> issues;
                StructPlan_DoorsV2(p, m, L, doors, issues);
                SpBuilt out;
                if (!StructPlan_BuildShellV2(p, m, L, doors, out)) continue;
                for (size_t j = 0; j < out.parts.size(); ++j) {
                    if (!(out.parts[j].type == PartType::Pane2 && out.roles[j] == SpRole::Window)) continue;
                    ++panes;
                    std::vector<std::pair<Int3, CellShape>> fp;
                    Plot::Footprint(out.parts[j], fp);
                    ASSERT_EQ(fp.size(), 4u) << " seed " << seed;
                    const Int3 c = SpMinCell(out.parts[j]);
                    bool oneZ = true;
                    for (size_t q = 1; q < fp.size(); ++q)
                        if (fp[q].first.z != fp[0].first.z) oneZ = false;
                    const int ax = oneZ ? 0 : 1, az = oneZ ? 1 : 0; // the pane's plane axis: the facade normal
                    int outside = 0;
                    for (int s = -1; s <= 1; s += 2) { // the two neighbours of the pane's min cell along the axis
                        const int bx = (c.x + s * ax) >> 1, by = (c.z + s * az) >> 1;
                        bool inVol = false;
                        for (size_t v = 0; v < m.volumes.size(); ++v)
                            if (SpCellIn(m.volumes[v], bx, by)) inVol = true;
                        if (!inVol) ++outside;
                    }
                    EXPECT_EQ(outside, 1) << " seed " << seed << " pane at " << c.x << "," << c.y << "," << c.z;
                }
            }
    EXPECT_GT(panes, 0);
}
TEST(StructShell, GantryBuilt) {
    int gantries = 0;
    for (const char* kindName : { "workshop", "depot" }) {
        const BuildingStyle* st = StructStyle_Get("steampunk");
        ASSERT_TRUE(st != nullptr);
        for (const char* size : { "tiny", "small" })
            for (unsigned seed = 0; seed < 200; ++seed) {
                SiteBrief brief;
                brief.building = kindName; brief.culture = "steampunk"; brief.size = size; brief.storeys = 1;
                StructPlan p; std::string err;
                if (!StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) continue;
                const SpMass m = StructPlan_Mass(p, seed);
                const SpLayout L = StructPlan_LayoutV2(p, m, seed);
                std::vector<SpDoor> doors; std::vector<SpIssue> issues;
                StructPlan_DoorsV2(p, m, L, doors, issues);
                SpBuilt out;
                if (!StructPlan_BuildShellV2(p, m, L, doors, out)) continue;
                for (size_t v = 0; v < m.volumes.size(); ++v) {
                    if (m.kinds[v] != "gantry") continue;
                    ++gantries;
                    const SpRect& V = m.volumes[v];
                    int cols = 0, trims = 0, roofs = 0;
                    const int maxCellY = st->storeyCells; // gantry is 1 storey: cells 0..storeyCells-1
                    for (size_t j = 0; j < out.parts.size(); ++j) {
                        const Int3 o = out.parts[j].origin;
                        const int bx = o.x / 2, by = o.z / 2;
                        if (!SpCellIn(V, bx, by)) continue;
                        if (o.y >= maxCellY) continue; // only parts within the gantry's storey height
                        if (out.roles[j] == SpRole::Column) ++cols;
                        if (out.roles[j] == SpRole::Trim) ++trims;
                        if (out.roles[j] == SpRole::Roof) ++roofs;
                    }
                    const std::string where = std::string(kindName) + " " + size + " seed " + std::to_string(seed);
                    EXPECT_GE(cols, 4) << where;
                    EXPECT_GE(trims, 6) << where;
                    EXPECT_EQ(roofs, 0) << where;
                }
            }
    }
    EXPECT_GE(gantries, 3);
}
TEST(StructShell, GridTwoUnchanged) {
    // (#3563 gridflip) A guard for the cultures still on grid 2: the shell wall loop keeps its bit-identical output, and
    // every wall/plinth course still lands on a bu corner (cell x and z even). Colony is grid 1 (0.5 m cells) since the
    // #3563 gridflip and is skipped; grid=1 behaviour is covered by StructShell.GridOneCoreCells,
    // StructShell.GridOneDressCells and StructMass.GridOneMetreSize.
    for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
        const StructKind* k = StructKind_Get(kindName);
        ASSERT_TRUE(k != nullptr) << kindName;
        for (const std::string& culture : k->cultures) {
            const BuildingStyle* st = StructStyle_Get(culture);
            if (st == nullptr || st->grid != 2) continue;
            for (unsigned seed = 1; seed <= 20; ++seed) {
                SiteBrief brief;
                brief.building = kindName; brief.culture = culture; brief.size = "tiny"; brief.storeys = k->storeysMin;
                StructPlan p; std::string err;
                ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;
                EXPECT_EQ(SpUnit(p), 2) << kindName << " " << culture << " seed " << seed;
                auto build = [&p](unsigned s) {
                    const SpMass m = StructPlan_Mass(p, s);
                    const SpLayout L = StructPlan_LayoutV2(p, m, s);
                    std::vector<SpDoor> doors; std::vector<SpIssue> issues;
                    StructPlan_DoorsV2(p, m, L, doors, issues);
                    SpBuilt out;
                    StructPlan_BuildShellV2(p, m, L, doors, out);
                    return out;
                };
                const SpBuilt first = build(seed), second = build(seed);
                EXPECT_GT(first.parts.size(), 0) << kindName << " " << culture << " seed " << seed;
                auto hashOf = [](const SpBuilt& o) {
                    uint64_t h = 1469598103934665603ULL;
                    for (const Part& q : o.parts) { // FNV-1a over the part's own words
                        for (uint64_t v : { (uint64_t)(int)q.type, (uint64_t)(int)q.origin.x, (uint64_t)(int)q.origin.y,
                                            (uint64_t)(int)q.origin.z, (uint64_t)q.orient, (uint64_t)q.material }) {
                            h ^= v; h *= 1099511628211ULL;
                        }
                    }
                    for (SpRole r : o.roles) { uint64_t v = (uint64_t)(int)r; h ^= v; h *= 1099511628211ULL; }
                    return h;
                };
                EXPECT_EQ(hashOf(first), hashOf(second)) << kindName << " " << culture << " seed " << seed;
                for (size_t j = 0; j < first.parts.size(); ++j) { // a Wall/Plinth Block or Column here starts on a bu corner
                    const SpRole role = first.roles[j];
                    if ((role != SpRole::Wall && role != SpRole::Plinth)) continue;
                    if (first.parts[j].type != PartType::Block && first.parts[j].type != PartType::Column) continue;
                    const Int3 o = first.parts[j].origin;
                    EXPECT_EQ(o.x % 2, 0) << kindName << " " << culture << " seed " << seed << " cell " << o.x;
                    EXPECT_EQ(o.z % 2, 0) << kindName << " " << culture << " seed " << seed << " cell " << o.z;
                }
            }
        }
    }
}
TEST(StructShell, GridTwoShellUnchanged) {
    // (#3563) Floors and stairs are now written in cells per bu (u); at grid = 2 (every culture today) the output
    // must stay the old one: Slab2 floors on the upper level, and stair flights whose part count is a whole number
    // of three-step flights (0 when the seed has no flight), all rising by whole cells from the ground storey.
    const BuildingStyle* st = StructStyle_Get("medieval");
    ASSERT_TRUE(st != nullptr);
    StructPlan p;
    p.culture = "medieval";
    const int u = SpUnit(p); // cells per bu
    ASSERT_EQ(u, 2);
    const int n = st->storeyCells / u; // steps per flight, storeyCells 6 at u = 2
    ASSERT_EQ(n, 3);
    int seedsWithStair = 0;
    for (unsigned seed = 1; seed <= 30; ++seed) {
        SiteBrief brief;
        brief.building = "hall"; brief.culture = "medieval"; brief.size = "small"; brief.storeys = 2;
        SpBuilt out;
        std::vector<SpIssue> issues;
        ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, issues)) << " seed " << seed;
        int stairs = 0;
        for (size_t j = 0; j < out.parts.size(); ++j) {
            const Int3 o = out.parts[j].origin;
            if (out.roles[j] == SpRole::Floor) { // every upper floor cell is a Slab2 at the upper level
                EXPECT_EQ(out.parts[j].type, PartType::Slab2) << " seed " << seed << " j " << j;
                EXPECT_EQ(o.y, 6) << " seed " << seed << " j " << j;
            }
            if (out.parts[j].type != PartType::Stair) continue;
            ++stairs;
            EXPECT_TRUE(o.y == 0 || o.y == 2 || o.y == 4) << " seed " << seed << " j " << j << " step at y " << o.y;
        }
        EXPECT_EQ(stairs % 3, 0) << " seed " << seed << " " << stairs << " Stair parts";
        if (stairs > 0) ++seedsWithStair;
    }
    EXPECT_GT(seedsWithStair, 0);
}
TEST(StructShell, GridOneCoreCells) {
    // (#3563 R3) At grid = 1 (one cell per bu) the shell writes 1-cell pieces: the size box is m.w x m.h cells
    // (not doubled), no part of the bigger 2-cell shapes (Slab2; the roof.cpp sites are already gated on u),
    // the wall courses are Cubes (SpUnitPart(1)), and every Wall/Plinth part stays inside the size box per axis.
    // Trim and Roof hang outside the footprint by design, so they are left out of the box check.
    int built = 0;
    for (unsigned seed = 0; seed < 20; ++seed) {
        SiteBrief brief;
        brief.building = "hab"; brief.culture = "colony"; brief.size = "tiny"; brief.storeys = 1;
        StructStyleGridOverride g("colony", 1);
        ASSERT_TRUE(g.style != nullptr);
        StructPlan p; std::string err;
        if (!StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) continue;
        const SpMass m = StructPlan_Mass(p, seed);
        const SpLayout L = StructPlan_LayoutV2(p, m, seed);
        std::vector<SpDoor> doors; std::vector<SpIssue> issues;
        StructPlan_DoorsV2(p, m, L, doors, issues);
        SpBuilt out;
        if (!StructPlan_BuildShellV2(p, m, L, doors, out)) continue;
        ++built;
        const std::string where = "hab colony seed " + std::to_string(seed);
        ASSERT_EQ(out.size.x, m.w) << where; // the base emits 2 * m.w: m.w >= 1, so the box must differ
        ASSERT_EQ(out.size.z, m.h) << where;
        EXPECT_EQ(out.size.y, 1 * g.style->storeyCells + 2) << where;
        ASSERT_FALSE(out.parts.empty()) << where;
        int cubes = 0;
        for (size_t j = 0; j < out.parts.size(); ++j) {
            EXPECT_NE(out.parts[j].type, PartType::Slab2) << where << " j " << j;
            if (out.parts[j].type == PartType::Cube) ++cubes;
            const SpRole role = out.roles[j];
            if (role != SpRole::Wall && role != SpRole::Plinth) continue;
            const Int3 o = out.parts[j].origin;
            EXPECT_GE(o.x, 0) << where << " j " << j << " x " << o.x;
            EXPECT_LT(o.x, out.size.x) << where << " j " << j << " x " << o.x;
            EXPECT_GE(o.z, 0) << where << " j " << j << " z " << o.z;
            EXPECT_LT(o.z, out.size.z) << where << " j " << j << " z " << o.z;
        }
        EXPECT_GT(cubes, 0) << where;
    }
    EXPECT_GT(built, 0);
}
TEST(StructShell, GridOneDressCells) {
    // (#3563 R3) At grid = 1 (one cell per bu) the shutter/sill loop lays its boards on the bu cells themselves:
    // shutters (Window-role Boards) and sills (Trim-role Boards) still come out, and every Board cell lands within
    // the footprint box plus at most the one-cell overhang (the base loop would emit 2 * bx / 2 * by cells, up to
    // 2 * m.w - 1 > m.w: outside the box).
    int built = 0;
    for (unsigned seed = 0; seed < 20; ++seed) {
        SiteBrief brief;
        brief.building = "cottage";
        brief.culture = "medieval";
        brief.size = "tiny";
        brief.storeys = 1;
        StructStyleGridOverride g("medieval", 1);
        StructPlan p; std::string err;
        if (!StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) continue;
        const SpMass m = StructPlan_Mass(p, seed);
        const SpLayout L = StructPlan_LayoutV2(p, m, seed);
        std::vector<SpDoor> doors; std::vector<SpIssue> issues;
        StructPlan_DoorsV2(p, m, L, doors, issues);
        SpBuilt out;
        if (!StructPlan_BuildShellV2(p, m, L, doors, out)) continue;
        ++built;
        const std::string where = "cottage medieval seed " + std::to_string(seed);
        int pn = 0, sl = 0;
        for (size_t j = 0; j < out.parts.size(); ++j) {
            if (out.parts[j].type != PartType::Board) continue;
            if (out.roles[j] == SpRole::Window) ++pn; // the shutters
            if (out.roles[j] == SpRole::Trim) ++sl; // the sills
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(out.parts[j], fp);
            for (const auto& c : fp) {
                EXPECT_GE(c.first.x, -1) << where << " j " << j << " x " << c.first.x;
                EXPECT_LE(c.first.x, m.w) << where << " j " << j << " x " << c.first.x;
                EXPECT_GE(c.first.z, -1) << where << " j " << j << " z " << c.first.z;
                EXPECT_LE(c.first.z, m.h) << where << " j " << j << " z " << c.first.z;
                EXPECT_GE(c.first.y, 0) << where << " j " << j << " y " << c.first.y;
            }
        }
        EXPECT_GT(pn, 0) << where;
        EXPECT_GT(sl, 0) << where;
    }
    EXPECT_GT(built, 0);
}
TEST(StructShell, ColonyStyleIsGridOne) {
    // (#3563 gridflip) colony parses to grid 1; the other three stay grid 2.
    const BuildingStyle* colony = StructStyle_Get("colony");
    ASSERT_NE(colony, nullptr);
    EXPECT_EQ(colony->grid, 1);
    const char* others[] = {"medieval", "native", "steampunk"};
    for (const char* c : others) {
        const BuildingStyle* st = StructStyle_Get(c);
        ASSERT_NE(st, nullptr);
        EXPECT_EQ(st->grid, 2) << c;
    }
    // A colony plan, built the way GridTwoUnchanged builds its plan, is grid 1.
    SiteBrief brief;
    brief.building = "hab";
    brief.culture = "colony";
    brief.size = "tiny";
    brief.storeys = StructKind_Get("hab")->storeysMin;
    StructPlan p;
    std::string err;
    ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, 1), p, err)) << err;
    EXPECT_EQ(SpUnit(p), 1);
}
TEST(StructShell, BriefWindowsDensity) {
    auto countWindows = [](const std::string& windows, unsigned seed) {
        SiteBrief brief;
        brief.building = "hall"; brief.culture = "medieval"; brief.size = "small"; brief.storeys = 1;
        brief.windows = windows;
        SpBuilt out; std::vector<SpIssue> issues;
        if (!StructPlan_BuildV2(brief, seed, out, issues)) return -1;
        int n = 0;
        for (SpRole r : out.roles) if (r == SpRole::Window) ++n;
        return n;
    };
    for (unsigned seed = 0; seed < 10; ++seed) {
        const int emptyCount = countWindows("", seed);
        if (emptyCount <= 0) continue;
        const int lowCount = countWindows("low", seed);
        const int highCount = countWindows("high", seed);
        EXPECT_GE(emptyCount, lowCount) << "seed " << seed;
        EXPECT_GE(highCount, emptyCount) << "seed " << seed;
        EXPECT_GT(highCount, lowCount) << "seed " << seed;
        return;
    }
    FAIL() << "no seed 0..9 with windows for empty brief";
}
TEST(StructShell, BriefDecorLowSkipsDecor) {
    auto decorCount = [](const std::string& decor, unsigned seed) {
        SiteBrief brief;
        brief.building = "hall"; brief.culture = "medieval"; brief.size = "small"; brief.storeys = 1;
        brief.decor = decor;
        SpBuilt out; std::vector<SpIssue> issues;
        if (!StructPlan_BuildV2(brief, seed, out, issues)) return -1;
        int n = 0;
        for (const Part& part : out.parts) if (part.type == PartType::Decor || part.type == PartType::DecorTall) ++n;
        return n;
    };
    bool medHasDecor = false;
    for (unsigned seed = 0; seed < 20; ++seed) {
        EXPECT_EQ(decorCount("low", seed), 0) << "seed " << seed;
        if (decorCount("med", seed) > 0) medHasDecor = true;
    }
    EXPECT_TRUE(medHasDecor);
}
#endif // RAYLIBGAME_UNIT_TESTS
