#ifndef STACK_KARST_H
#define STACK_KARST_H

// (#2516 new stack) Karst core: water table, soluble bodies and flow trees. Header-only, no carving, no layer changes;
// nothing reads it yet. Integer math, fixed orders, no threads, no hash.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <queue>
#include <vector>
#include "rock.h"
#include "frame.h"

namespace stack {

struct KarstGrid { int w = 0, d = 0, cell = 25; std::vector<int32_t> h, area, lake, down; std::vector<Column> col; }; // h mm, area 1000 m2, lake mm, down (dy+1)*3+dx+1 or -1; d rows

// Cost factors are guesses (Planner 15431 point 5): make them settings, not constants.
struct KarstSettings {
    int rise = 40, riseSol = 5;          // mm per m, insoluble / soluble (under25)
    int deepMm = 60000;                  // table never more than this below ground
    int factorFull = 3, factorPartial = 6, factorHard = 12; // by solubility at the roof
    int factorFaultDiv = 3;              // inside a fault zone: a third of the solubility factor
    int factorRise = 4;                  // where the table would rise on the way to the outlet
    int deepBelowMm = 100000;            // mm below the water-table cap scanned for a soluble roof
    int openMm = 2000;                   // cap - roofZ at most this: the passage can reach the surface
    int springMm = 5000;                 // h - roofZ at most this for a spring outlet
};

inline bool KarstSoluble(const KarstGrid& g, size_t c) { return RockSoluble(g.col[c], g.h[c]) >= 500; } // at the bed, for holders and sinks

inline bool KarstHolder(const KarstGrid& g, size_t c) {
    // A holder keeps surface water: sea, lake, big area, or a small insoluble stream. Soluble small streams never hold.
    if (g.h[c] <= 0 || g.lake[c] > 1000 || g.area[c] >= 2000) return true;
    return g.area[c] >= 500 && !KarstSoluble(g, c);
}

struct KarstResult {
    std::vector<int32_t> table, parent, body;
    std::vector<int64_t> flow;
    std::vector<int> entries, outlets;
    int bodies = 0;
    int64_t inMilli = 0, outMilli = 0, passageMm = 0, longestMm = 0;
    int64_t ownMilli = 0, leftMilli = 0; // sum of own water; water left at stream ends. own == in + left, or water was counted twice
    int zeroPassageEntries = 0;          // entries that are themselves an outlet: 0 m passage
    int refusedOutlets = 0;              // outlets refused by rule A (level above an entry's ground)
    int refusalRounds = 0;               // search rounds rule A needed
    int edgeAboveGround = 0;             // entries still draining to a box-edge outlet above their ground
    int solubleNodes = 0;
    std::vector<int32_t> roofZ, spanBot; // mm; -1 = no soluble metre in the scan; span: contiguous soluble run below roofZ
    int passableNodes = 0, underPressureNodes = 0;
    int32_t deepestRoofZ = -1;
    std::vector<int32_t> widthMm, heightMm, floorZ; // per flow-carrying node; floorZ = roofZ - heightMm, -1 where no size
    std::vector<char> chamber, fault, underPressure; // chamber cause or neighbour; fault zone; roof below the cap
};

inline KarstResult BuildKarst(const KarstGrid& g, const KarstSettings& s = KarstSettings{}, bool reverseBodies = false) {
    KarstResult r;
    const int w = g.w, hgt = g.d;
    if (w <= 0 || hgt <= 0) return r;
    const size_t n = (size_t)w * hgt;
    if (g.h.size() < n || g.area.size() < n || g.lake.size() < n || g.col.size() < n) return r;
    auto idx = [&](int x, int y) { return (size_t)y * w + x; };
    auto distM = [&](int dx, int dy) { return (dx != 0 && dy != 0) ? g.cell * 1414 / 1000 : g.cell; }; // m

    std::vector<char> holder(n);
    for (size_t c = 0; c < n; ++c) holder[c] = KarstHolder(g, c);

    // Water table (under25's rule): LOWEST of holder level PLUS rise * distance, Dijkstra lowest first,
    // at most ground + lake, at least h - deepMm. Unreached = INT32_MAX / 2.
    constexpr int32_t kUnreached = std::numeric_limits<int32_t>::max() / 2;
    r.table.assign(n, kUnreached);
    using Node = std::pair<int64_t, size_t>; // (table value, cell), lowest first
    std::priority_queue<Node, std::vector<Node>, std::greater<Node>> pq;
    // Sea holders: lake is 0, so h + lake would seed at the sea floor; the table starts at 0 there.
    for (size_t c = 0; c < n; ++c) if (holder[c]) { r.table[c] = std::max(0, g.h[c] + g.lake[c]); pq.push({r.table[c], c}); }
    std::vector<char> done(n, 0);
    while (!pq.empty()) {
        const auto [val, c] = pq.top(); pq.pop();
        if (done[c] || val != r.table[c]) continue;
        done[c] = 1;
        const int x = (int)(c % (size_t)w), y = (int)(c / (size_t)w);
        for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
            if (!dx && !dy) continue;
            const int nx = x + dx, ny = y + dy;
            if (nx < 0 || ny < 0 || nx >= w || ny >= hgt) continue;
            const size_t t = idx(nx, ny);
            const int rise = RockSoluble(g.col[t], g.h[t] - 10000) >= 500 ? s.riseSol : s.rise; // mm/m, as under25
            int64_t cand = val + (int64_t)rise * distM(dx, dy);
            cand = std::max<int64_t>(cand, (int64_t)g.h[t] - s.deepMm);
            cand = std::min<int64_t>(cand, std::max<int64_t>(0, (int64_t)g.h[t] + g.lake[t])); // sea cap: 0, not the sea floor
            if (cand < r.table[t]) { r.table[t] = (int32_t)cand; pq.push({cand, t}); }
        }
    }
    auto solubleAtTable = [&](size_t c) { return RockSoluble(g.col[c], r.table[c] >= kUnreached ? g.h[c] : std::min(r.table[c], g.h[c])) >= 500; };
    std::vector<char> soluble(n);
    for (size_t c = 0; c < n; ++c) { soluble[c] = solubleAtTable(c); if (soluble[c]) ++r.solubleNodes; }

    // Roof: first soluble metre at or below the water-table cap, scanned down in 1 m steps; the span is
    // the contiguous soluble run around it, so bodies join only where their spans overlap.
    r.roofZ.assign(n, -1); r.spanBot.assign(n, -1);
    std::vector<char> hasRoof(n, 0); // roofs can be negative heights, so -1 in roofZ is not a safe "found" test
    for (size_t c = 0; c < n; ++c) {
        int32_t cap = (r.table[c] >= kUnreached) ? g.h[c] : r.table[c];
        cap = std::min(cap, g.h[c]); // never above the bed
        const int32_t floorZ = cap - s.deepBelowMm;
        int32_t roof = 0; bool found = false;
        for (int32_t z = cap; z >= floorZ; z -= 1000)
            if (RockSoluble(g.col[c], z) >= 500) { roof = z; found = true; break; }
        if (!found) continue;
        hasRoof[c] = 1;
        // roof is the first soluble metre from the cap down, so nothing soluble lies above it: the span top is the roof.
        int32_t bot = roof;
        while (bot - 1000 >= floorZ && RockSoluble(g.col[c], bot - 1000) >= 500) bot -= 1000;
        r.roofZ[c] = roof; r.spanBot[c] = bot;
        ++r.passableNodes;
        if (roof < cap) ++r.underPressureNodes; // roof below the cap: the passage is under pressure
        if (r.passableNodes == 1 || roof < r.deepestRoofZ) r.deepestRoofZ = roof;
    }

    // Entries by one walk down the streams (rivers25.down, (dy+1)*3+dx+1 or -1; dx = down%3-1, dy = down/3-1,
    // as in fine_erosion.h). A sink candidate is a soluble (at the bed) stream node over the table that is not
    // a holder. own[c] is the water that joins at c itself; left[c] carries it downstream until a candidate
    // sinks it. A candidate sinks all of left[c] into the entry upstream that sank, or becomes a new entry
    // when at least 500 sinks there; below that the water goes on downstream. Every unit of own water is
    // then sunk once or left at a stream end: ownMilli == inMilli + leftMilli.
    std::vector<char> candidate(n, 0);
    for (size_t c = 0; c < n; ++c)
        if (g.area[c] >= 500 && KarstSoluble(g, c) && !holder[c] && r.table[c] < kUnreached && g.h[c] > r.table[c] + 1000)
            candidate[c] = 1;
    auto receiver = [&](size_t c) -> int64_t { // -1: no down, or the receiver lies outside the grid
        if (c >= g.down.size() || g.down[c] < 0) return -1;
        const int nx = (int)(c % (size_t)w) + g.down[c] % 3 - 1, ny = (int)(c / (size_t)w) + g.down[c] / 3 - 1;
        return (nx < 0 || ny < 0 || nx >= w || ny >= hgt) ? -1 : (int64_t)idx(nx, ny);
    };
    std::vector<std::vector<size_t>> upstream(n);
    for (size_t c = 0; c < n; ++c) { const int64_t t = receiver(c); if (t >= 0) upstream[(size_t)t].push_back(c); }
    std::vector<int64_t> own(n, 0), left(n, 0), headFlow(n, 0);
    std::vector<char> sank(n, 0);
    std::vector<int64_t> sunkAmt(n, 0);
    std::vector<int> entryId(n, -1);
    for (size_t c = 0; c < n; ++c) {
        int64_t upArea = 0;
        for (size_t u : upstream[c]) upArea += g.area[u];
        own[c] = std::max<int64_t>(0, g.area[c] - upArea);
        r.ownMilli += own[c];
    }
    // Upstream-first order (Kahn on the down tree); any cycle left over is processed last, in index order.
    std::vector<int> pending(n);
    for (size_t c = 0; c < n; ++c) pending[c] = (int)upstream[c].size();
    std::queue<size_t> ready;
    for (size_t c = 0; c < n; ++c) if (pending[c] == 0) ready.push(c);
    std::vector<char> doneWalk(n, 0);
    auto walkNode = [&](size_t c) {
        int64_t carry = own[c];
        for (size_t u : upstream[c]) carry += left[u];
        left[c] = carry;
        if (candidate[c] && carry > 0) {
            int entry = -1; // an upstream candidate that sank: the new water belongs to its entry
            int64_t bestSunk = -1;
            for (size_t u : upstream[c]) if (sank[u] && (sunkAmt[u] > bestSunk || (sunkAmt[u] == bestSunk && entryId[u] < entry))) { entry = entryId[u]; bestSunk = sunkAmt[u]; }
            if (entry >= 0) {
                headFlow[(size_t)entry] += carry; sank[c] = 1; sunkAmt[c] = carry; entryId[c] = entry; left[c] = 0;
            } else if (carry >= 500) {
                headFlow[c] += carry; sank[c] = 1; sunkAmt[c] = carry; entryId[c] = (int)c; left[c] = 0; r.entries.push_back((int)c);
            }
        }
        doneWalk[c] = 1;
    };
    while (!ready.empty()) {
        const size_t c = ready.front(); ready.pop();
        if (doneWalk[c]) continue;
        walkNode(c);
        const int64_t t = receiver(c);
        if (t >= 0 && --pending[(size_t)t] == 0) ready.push((size_t)t);
    }
    for (size_t c = 0; c < n; ++c) if (!doneWalk[c]) walkNode(c);
    for (size_t c = 0; c < n; ++c) if (receiver(c) < 0) r.leftMilli += left[c];
    std::sort(r.entries.begin(), r.entries.end());

    // Bodies: 4-connected nodes with a roof (bodyNode = hasRoof && !holder), joined only where
    // their spans overlap. Scanned in index order (reverseBodies scans from the end; the result
    // must be the same either way).
    auto bodyNode = [&](size_t c) { return hasRoof[c] && !holder[c]; };
    r.body.assign(n, -1);
    for (int si = 0; si < (int)n; ++si) {
        const size_t startCell = reverseBodies ? n - 1 - (size_t)si : (size_t)si;
        if (!bodyNode(startCell) || r.body[startCell] >= 0) continue;
        std::queue<size_t> q; q.push(startCell); r.body[startCell] = r.bodies;
        while (!q.empty()) {
            const size_t c = q.front(); q.pop();
            const int x = (int)(c % (size_t)w), y = (int)(c / (size_t)w);
            for (const auto [dx, dy] : { std::pair{1, 0}, {-1, 0}, {0, 1}, {0, -1} }) {
                const int nx = x + dx, ny = y + dy;
                if (nx < 0 || ny < 0 || nx >= w || ny >= hgt) continue;
                const size_t t = idx(nx, ny);
                if (bodyNode(t) && r.body[t] < 0 && r.roofZ[c] >= r.spanBot[t] && r.roofZ[t] >= r.spanBot[c]) { r.body[t] = r.bodies; q.push(t); }
            }
        }
        ++r.bodies;
    }

    // Base-level water components (sea, lake, big river), 8-connected. One outlet per body per such
    // component it touches: the lowest-h body node adjacent to it. No contact: lowest edge node.
    auto baseLevel = [&](size_t c) { return g.h[c] <= 0 || g.lake[c] > 1000 || g.area[c] >= 2000; };
    std::vector<int> waterId(n, -1);
    for (size_t startCell = 0; startCell < n; ++startCell) if (baseLevel(startCell) && waterId[startCell] < 0) {
        std::queue<size_t> q; q.push(startCell); waterId[startCell] = (int)startCell;
        while (!q.empty()) {
            const size_t c = q.front(); q.pop();
            const int x = (int)(c % (size_t)w), y = (int)(c / (size_t)w);
            for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
                if (!dx && !dy) continue;
                const int nx = x + dx, ny = y + dy;
                if (nx < 0 || ny < 0 || nx >= w || ny >= hgt) continue;
                const size_t t = idx(nx, ny);
                if (baseLevel(t) && waterId[t] < 0) { waterId[t] = (int)startCell; q.push(t); }
            }
        }
    }
    // Collect each body's nodes once, in index order, so the outlet scans below go over the body's own
    // nodes only (not all n per body). Index order preserves the first-lowest tie-breaks.
    std::vector<std::vector<size_t>> bodyNodes(r.bodies);
    for (size_t c = 0; c < n; ++c) if (r.body[c] >= 0) bodyNodes[(size_t)r.body[c]].push_back(c);
    for (int b = 0; b < r.bodies; ++b) {
        std::vector<int> touched;
        for (size_t c : bodyNodes[(size_t)b]) {
            const int x = (int)(c % (size_t)w), y = (int)(c / (size_t)w);
            for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
                if (!dx && !dy) continue;
                const int nx = x + dx, ny = y + dy;
                if (nx < 0 || ny < 0 || nx >= w || ny >= hgt) continue;
                const int wid = waterId[idx(nx, ny)];
                if (wid >= 0 && std::find(touched.begin(), touched.end(), wid) == touched.end()) touched.push_back(wid);
            }
        }
        std::sort(touched.begin(), touched.end());
        // OPEN: the roof is close enough to the cap that water can reach the surface there.
        auto capOf = [&](size_t c) { return (r.table[c] < kUnreached ? std::min(r.table[c], g.h[c]) : g.h[c]); };
        auto openNode = [&](size_t c) { return hasRoof[c] && capOf(c) - r.roofZ[c] <= s.openMm; };
        auto adjacentTo = [&](size_t c, int wid) {
            const int x = (int)(c % (size_t)w), y = (int)(c / (size_t)w);
            for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
                if (!dx && !dy) continue;
                const int nx = x + dx, ny = y + dy;
                if (nx < 0 || ny < 0 || nx >= w || ny >= hgt) continue;
                if (waterId[idx(nx, ny)] == wid) return true;
            }
            return false;
        };
        int found = 0;
        for (int wid : touched) { // lowest-h OPEN node beside that water; no open node = no outlet there
            int best = -1;
            for (size_t c : bodyNodes[(size_t)b])
                if (openNode(c) && adjacentTo(c, wid) && (best < 0 || g.h[c] < g.h[best])) best = (int)c;
            if (best >= 0) { r.outlets.push_back(best); ++found; }
        }
        if (found > 0) continue;
        // No water outlet: pass 0 edge of the box; then pass 1 spring for every body without a
        // water outlet and without an edge node: the lowest-h OPEN node with the roof within
        // springMm of the ground. Otherwise the body has no outlet.
        int best = -1;
        for (size_t c : bodyNodes[(size_t)b]) {
            const int x = (int)(c % (size_t)w), y = (int)(c / (size_t)w);
            if ((x == 0 || y == 0 || x == w - 1 || y == hgt - 1) && (best < 0 || g.h[c] < g.h[best])) best = (int)c;
        }
        if (best >= 0) { r.outlets.push_back(best); continue; }
        for (size_t c : bodyNodes[(size_t)b])
            if (openNode(c) && g.h[c] - r.roofZ[c] <= s.springMm && (best < 0 || g.h[c] < g.h[best])) best = (int)c;
        if (best >= 0) r.outlets.push_back(best);
    }
    std::sort(r.outlets.begin(), r.outlets.end());
    r.outlets.erase(std::unique(r.outlets.begin(), r.outlets.end()), r.outlets.end());

    // Dijkstra from the outlets, whole numbers, ties by index. Cost = length * factor of the target:
    // solubility at the roof, fault zone, and factorRise where the table rises toward the outlet.
    // Diagonal steps may not cut a holder's corner. Banned outlets are not seeds; rule A re-runs
    // this with more banned outlets until no entry drains to an outlet above its ground.
    std::vector<int64_t> cost(n);
    std::vector<size_t> order;
    // Rule A re-runs only the search-connected components of refused outlets; everything
    // outside the scope keeps its cost and parent, byte for byte.
    auto dijkstra = [&](const std::vector<char>& banned, const std::vector<size_t>& seeds, const std::vector<char>& inScope) {
        std::priority_queue<std::pair<int64_t, size_t>, std::vector<std::pair<int64_t, size_t>>, std::greater<>> pq2;
        for (const size_t o : seeds) if (!banned[o]) { r.parent[o] = -1; cost[o] = 0; pq2.push({0, o}); }
        while (!pq2.empty()) {
            const auto [cv, c] = pq2.top(); pq2.pop();
            if (cv != cost[c]) continue;
            const int x = (int)(c % (size_t)w), y = (int)(c / (size_t)w);
            for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
                if (!dx && !dy) continue;
                const int nx = x + dx, ny = y + dy;
                if (nx < 0 || ny < 0 || nx >= w || ny >= hgt) continue;
                const size_t t = idx(nx, ny);
                if (!inScope[t]) continue;
                if (!(r.roofZ[c] >= r.spanBot[t] && r.roofZ[t] >= r.spanBot[c])) continue; // spans must overlap to pass between nodes
                if (dx && dy && (holder[idx(x + dx, y)] || holder[idx(x, y + dy)])) continue;
                int factor;
                if (g.col[t].faultw > 0 && std::abs(g.col[t].fault) < 225) { // fault zone: a third of the solubility factor
                    const int32_t sol = RockSoluble(g.col[t], r.roofZ[t]);
                    factor = (sol >= 1000 ? s.factorFull : sol >= 700 ? s.factorPartial : s.factorHard) / s.factorFaultDiv;
                } else { const int32_t sol = RockSoluble(g.col[t], r.roofZ[t]);
                       factor = sol >= 1000 ? s.factorFull : sol >= 700 ? s.factorPartial : s.factorHard; }
                if (r.table[t] < kUnreached && r.table[c] < kUnreached && r.table[c] > r.table[t]) factor *= s.factorRise; // c nearer the outlet: table rises t -> c
                const int32_t capT = (r.table[t] < kUnreached ? std::min(r.table[t], g.h[t]) : g.h[t]);
                const int32_t depthM = (capT - r.roofZ[t]) / 1000; // whole metres the roof lies below the cap
                // divide last: factor * (100 + depthM) / 100 floored first would erase the depth cost in good rock
                const int64_t nc = cv + (int64_t)distM(dx, dy) * factor * (100 + depthM) / 100;
                if (nc < cost[t]) { cost[t] = nc; r.parent[t] = (int32_t)c; pq2.push({nc, t}); }
            }
        }
    };
    auto runSearchAll = [&](const std::vector<char>& banned) {
        r.parent.assign(n, -2);
        cost.assign(n, std::numeric_limits<int64_t>::max());
        std::vector<char> inScope(n, 0);
        for (size_t c = 0; c < n; ++c) inScope[c] = r.body[c] >= 0;
        std::vector<size_t> seeds;
        for (const int o : r.outlets) seeds.push_back((size_t)o);
        dijkstra(banned, seeds, inScope);
    };
    // Re-search only the search-connected component(s) of the given outlets: the search walks
    // diagonally (bodies are only 4-connected), so a refusal can reach a neighbouring body.
    // Connectivity uses the search's own edge test, so the scope is exactly what a full
    // re-search could reach from those outlets.
    auto runSearchScope = [&](const std::vector<char>& banned, const std::vector<int>& roots) {
        std::vector<char> inScope(n, 0);
        std::queue<size_t> q;
        for (const int root : roots) if (r.body[(size_t)root] >= 0 && !inScope[(size_t)root]) { inScope[(size_t)root] = 1; q.push((size_t)root); }
        while (!q.empty()) {
            const size_t c = q.front(); q.pop();
            const int x = (int)(c % (size_t)w), y = (int)(c / (size_t)w);
            for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
                if (!dx && !dy) continue;
                const int nx = x + dx, ny = y + dy;
                if (nx < 0 || ny < 0 || nx >= w || ny >= hgt) continue;
                const size_t t = idx(nx, ny);
                if (inScope[t] || r.body[t] < 0) continue;
                if (!(r.roofZ[c] >= r.spanBot[t] && r.roofZ[t] >= r.spanBot[c])) continue;
                if (dx && dy && (holder[idx(x + dx, y)] || holder[idx(x, y + dy)])) continue;
                inScope[t] = 1; q.push(t);
            }
        }
        for (size_t c = 0; c < n; ++c) if (inScope[c]) { r.parent[c] = -2; cost[c] = std::numeric_limits<int64_t>::max(); }
        std::vector<size_t> seeds;
        for (const int o : r.outlets) if (inScope[(size_t)o]) seeds.push_back((size_t)o);
        dijkstra(banned, seeds, inScope);
    };
    // Parents have strictly lower cost, so cost order is a valid parent-before-child order.
    auto rebuildOrder = [&]() {
        order.clear();
        for (size_t c = 0; c < n; ++c) if (r.parent[c] != -2) order.push_back(c);
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return cost[a] < cost[b] || (cost[a] == cost[b] && a < b); });
    };
    auto levelOf = [&](size_t c) { return (r.table[c] < kUnreached ? std::min(r.table[c], g.h[c]) : g.h[c]); };
    auto isEdge = [&](size_t c) { const int x = (int)(c % (size_t)w), y = (int)(c / (size_t)w); return x == 0 || y == 0 || x == w - 1 || y == hgt - 1; };
    std::vector<char> outletIs(n, 0);
    for (const int o : r.outlets) outletIs[(size_t)o] = 1;
    std::vector<char> banned(n, 0);
    runSearchAll(banned);
    for (;;) {
        // Rule A: an entry with flow whose outlet's level is above the entry's ground cannot be real
        // (an open system spills at the entry first). Per round, per body, refuse only the HIGHEST
        // such outlet (tie: lower index); search again. Edge outlets are never refused.
        std::vector<int> refuse;
        for (int b = 0; b < r.bodies; ++b) {
            int bestOutlet = -1; int32_t bestLevel = 0;
            for (const int e : r.entries) {
                if (headFlow[(size_t)e] <= 0 || r.body[(size_t)e] != b) continue;
                int root = e;
                while (r.parent[(size_t)root] >= 0) root = r.parent[(size_t)root];
                if (!outletIs[(size_t)root] || banned[(size_t)root] || isEdge((size_t)root)) continue;
                if (levelOf((size_t)root) > g.h[(size_t)e] && (bestOutlet < 0 || levelOf((size_t)root) > bestLevel || (levelOf((size_t)root) == bestLevel && root < bestOutlet))) { bestOutlet = root; bestLevel = levelOf((size_t)root); }
            }
            if (bestOutlet >= 0) refuse.push_back(bestOutlet);
        }
        if (refuse.empty()) break;
        ++r.refusalRounds;
        for (const int o : refuse) { banned[(size_t)o] = 1; ++r.refusedOutlets; }
        runSearchScope(banned, refuse); // only the components with a refusal; the rest keep their result
    }
    rebuildOrder();
    for (const int e : r.entries) {
        if (headFlow[(size_t)e] <= 0) continue;
        int root = e;
        while (r.parent[(size_t)root] >= 0) root = r.parent[(size_t)root];
        if (outletIs[(size_t)root] && isEdge((size_t)root) && levelOf((size_t)root) > g.h[(size_t)e]) ++r.edgeAboveGround;
    }

    // No-z sink entries: candidate sinks with no soluble roof are their own outlet (zero passage);
    // not body nodes, so no neighbour can parent into them, and they are not Dijkstra seeds.
    std::vector<int> noZEntries;
    for (const int e : r.entries)
        if (e >= 0 && (size_t)e < n && candidate[(size_t)e] && !hasRoof[(size_t)e]) { r.parent[(size_t)e] = -1; noZEntries.push_back(e); }
    // Any other entry the search never reached (its body has no outlet): own outlet, zero passage, counted in and out.
    for (const int e : r.entries)
        if (e >= 0 && (size_t)e < n && r.parent[(size_t)e] == -2) { r.parent[(size_t)e] = -1; noZEntries.push_back(e); }

    for (const int e : r.entries) if (e >= 0 && (size_t)e < r.parent.size() && r.parent[(size_t)e] == -1) ++r.zeroPassageEntries;

    // Flow: entries add their chain's sunk water, each node passes its flow to its parent.
    // Passage length counts only edges that carry flow.
    r.flow.assign(n, 0);
    for (const int e : r.entries) { r.flow[e] += headFlow[e]; r.inMilli += headFlow[e]; }
    std::vector<int64_t> pathMm(n, 0);
    for (const size_t c : order) { // parents come before children, so pathMm[parent] is ready
        if (r.parent[c] < 0) continue;
        const size_t p = (size_t)r.parent[c];
        pathMm[c] = pathMm[p] + (int64_t)distM((int)(c % (size_t)w) - (int)(p % (size_t)w), (int)(c / (size_t)w) - (int)(p / (size_t)w)) * 1000;
    }
    for (size_t i = order.size(); i-- > 0;) { // children before parents, so flow is ready to pass up
        const size_t c = order[i];
        if (r.parent[c] >= 0) r.flow[(size_t)r.parent[c]] += r.flow[c];
    }
    // Passage and longest only after flow has passed up: before that only entries carry flow.
    for (const size_t c : order) if (r.parent[c] >= 0 && r.flow[c] > 0) {
        const size_t p = (size_t)r.parent[c];
        r.passageMm += (int64_t)distM((int)(c % (size_t)w) - (int)(p % (size_t)w), (int)(c / (size_t)w) - (int)(p / (size_t)w)) * 1000;
        r.longestMm = std::max(r.longestMm, pathMm[c]);
    }
    if (r.passageMm < r.longestMm) printf("karst: fault: passage %lld mm shorter than longest passage %lld mm\n", (long long)r.passageMm, (long long)r.longestMm);
    for (const int o : r.outlets) r.outMilli += r.flow[o];
    for (const int e : noZEntries) r.outMilli += r.flow[(size_t)e]; // no-z entries exit at themselves, after flow has passed up

    // Sizes: integer square root of the flow, then the span cap wins over the 2000 mm minimum.
    // The passage occupies [floorZ, roofZ]; the no-z placeholder [cap - 2 m, cap] is exempt.
    r.widthMm.assign(n, 0); r.heightMm.assign(n, 0); r.floorZ.assign(n, -1);
    r.chamber.assign(n, 0); r.fault.assign(n, 0); r.underPressure.assign(n, 0);
    std::vector<char> isNoZ(n, 0);
    for (const int e : noZEntries) if (e >= 0 && (size_t)e < n) isNoZ[(size_t)e] = 1;
    auto capOf = [&](size_t c) { return (r.table[c] < kUnreached ? std::min(r.table[c], g.h[c]) : g.h[c]); };
    for (size_t c = 0; c < n; ++c) {
        r.fault[c] = (g.col[c].faultw > 0 && std::abs(g.col[c].fault) < 225) ? 1 : 0;
        if (hasRoof[c] && r.flow[c] > 0) r.underPressure[c] = (r.roofZ[c] < capOf(c)) ? 1 : 0;
    }
    // Chamber causes: a join (two children with flow, smaller at least a third of the larger), or a fault zone.
    std::vector<std::vector<size_t>> children(n);
    for (size_t c = 0; c < n; ++c) if (r.parent[c] >= 0 && r.flow[c] > 0) children[(size_t)r.parent[c]].push_back(c);
    std::vector<char> cause(n, 0);
    for (size_t c = 0; c < n; ++c) {
        if (r.fault[c] && r.flow[c] > 0) cause[c] = 1;
        if (children[c].size() >= 2) {
            int64_t small = -1, large = -1;
            for (const size_t ch : children[c]) { if (r.flow[ch] <= 0) continue; if (large < 0 || r.flow[ch] > large) { small = large; large = r.flow[ch]; } else if (small < 0 || r.flow[ch] > small) small = r.flow[ch]; }
            if (small >= 0 && large > 0 && small * 3 >= large) cause[c] = 1;
        }
    }
    for (size_t c = 0; c < n; ++c) if (cause[c]) {
        r.chamber[c] = 1;
        if (r.parent[c] >= 0) r.chamber[(size_t)r.parent[c]] = 1; // one node up the chain
        for (const size_t ch : children[c]) r.chamber[ch] = 1;    // one node down the chain
    }
    auto isqrt = [](int64_t v) { int64_t x = 0; while ((x + 1) * (x + 1) <= v) ++x; return x; };
    for (size_t c = 0; c < n; ++c) if (r.flow[c] > 0) {
        int32_t width = (int32_t)std::min<int64_t>(30000, 1000 + 174 * isqrt(r.flow[c]));
        if (isNoZ[c]) { // placeholder: [cap - 2 m, cap], height 2000, no cap, no widening
            r.widthMm[c] = width; r.heightMm[c] = 2000; r.floorZ[c] = capOf(c) - 2000; continue;
        }
        if (!hasRoof[c]) continue;
        int32_t height = width * 7 / 10;
        if (r.chamber[c]) { width = (int32_t)std::min<int64_t>(30000, (int64_t)width * 3 / 2); height = height * 3 / 2; }
        const int32_t thickness = r.roofZ[c] - r.spanBot[c]; // height limit: roof minus the lower end of the span
        const int32_t uncapped = std::max<int32_t>(height, 2000);
        const int32_t capped = std::min(uncapped, thickness);
        if (capped < uncapped && capped > 0) // span thinner than wanted: widen to keep the area
            width = (int32_t)std::min<int64_t>(30000, (int64_t)width * uncapped / capped);
        r.widthMm[c] = width; r.heightMm[c] = capped; r.floorZ[c] = r.roofZ[c] - capped;
    }
    return r;
}

// Build the KarstGrid over the height field's rectangle intersected with the box, in global node indices.
inline bool KarstFillGrid(const Result& r, const Box& box, KarstGrid& g) {
    const Field* hf = nullptr;
    if (auto it = r.fields.find("rivers25.height"); it != r.fields.end()) hf = &it->second;
    else if (r.newest.count("height") || r.fields.count("height")) hf = &r.at("height");
    const Field* af = nullptr;
    if (auto it = r.fields.find("rivers25.area"); it != r.fields.end()) af = &it->second;
    else if (r.newest.count("area") || r.fields.count("area")) af = &r.at("area");
    const Field* lf = nullptr;
    if (auto it = r.fields.find("rivers25.lake"); it != r.fields.end()) lf = &it->second;
    else if (r.newest.count("lake") || r.fields.count("lake")) lf = &r.at("lake");
    const Field* df = nullptr; // down is optional: no down, every candidate is its own entry head
    if (auto it = r.fields.find("rivers25.down"); it != r.fields.end()) df = &it->second;
    else if (r.fields.count("down")) df = &r.at("down");
    if (!hf || !af || !lf) return false;
    if (af->cell != hf->cell || lf->cell != hf->cell || (df && df->cell != hf->cell)) return false; // h, area, lake, down share the grid's cell
    auto ceilDiv = [](int64_t a, int64_t b) { return -FloorDiv(-a, b); };
    const int64_t i0 = std::max<int64_t>(hf->i0, ceilDiv(box.x0, hf->cell));
    const int64_t i1 = std::min<int64_t>(hf->i0 + hf->w - 1, FloorDiv(box.x1, hf->cell));
    const int64_t j0 = std::max<int64_t>(hf->j0, ceilDiv(box.y0, hf->cell));
    const int64_t j1 = std::min<int64_t>(hf->j0 + hf->h - 1, FloorDiv(box.y1, hf->cell));
    if (i1 < i0 || j1 < j0) return false;
    g.w = (int)(i1 - i0 + 1); g.d = (int)(j1 - j0 + 1); g.cell = hf->cell;
    const size_t n = (size_t)g.w * g.d;
    g.h.resize(n); g.area.resize(n); g.lake.resize(n); g.down.assign(n, -1); g.col.resize(n);
    const Field* colf[kColumnFields];
    for (int k = 0; k < kColumnFields; ++k) colf[k] = &r.at(kColumnName[k]);
    for (int y = 0; y < g.d; ++y)
        for (int x = 0; x < g.w; ++x) {
            const int64_t i = i0 + x, j = j0 + y;
            const size_t c = (size_t)y * g.w + x;
            g.h[c] = hf->at(i, j); g.area[c] = af->at(i, j); g.lake[c] = lf->at(i, j);
            if (df) g.down[c] = df->at(i, j);
            Column col{};
            int32_t* f[] = { &col.bed, &col.granite, &col.basalt, &col.karst, &col.seq, &col.fault, &col.faultw };
            for (int k = 0; k < kColumnFields; ++k) *f[k] = colf[k]->spline(i * hf->cell, j * hf->cell); // rock columns are 400 m nodes, the grid is 25 m
            g.col[c] = col;
        }
    return true;
}

inline KarstResult KarstFromResult(const Result& r, const Box& box, double* seconds) {
    KarstGrid g;
    KarstResult k;
    if (KarstFillGrid(r, box, g)) {
        const auto t0 = std::chrono::steady_clock::now(); // time BuildKarst only
        k = BuildKarst(g);
        if (seconds) *seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    } else if (seconds) *seconds = 0.0;
    return k;
}

inline void KarstPrint(const KarstResult& k, const KarstGrid& g, uint64_t seed, double seconds) {
    const size_t nodes = (size_t)g.w * g.d;
    const int solublePermille = nodes ? (int)(k.solubleNodes * 1000 / nodes) : 0;
    const double passageKm = k.passageMm / 1e6; // mm -> km
    const double areaKm2 = (double)g.w * g.cell * (double)g.d * g.cell / 1e6; // m2 -> km2
    const double passagePerKm2 = areaKm2 > 0 ? passageKm / areaKm2 : 0;
    int largestBody = 0;
    if (k.bodies > 0 && k.body.size() == nodes) {
        std::vector<int> count(k.bodies, 0);
        for (int32_t b : k.body) if (b >= 0) ++count[b];
        for (int c : count) largestBody = std::max(largestBody, c);
    }
    const size_t bytes = g.h.size() * sizeof(int32_t) + g.area.size() * sizeof(int32_t) + g.lake.size() * sizeof(int32_t)
        + g.col.size() * sizeof(Column);
    printf("karst: seed %llu\n", (unsigned long long)seed);
    size_t outletsWithFlow = 0;
    for (int o : k.outlets) if (o >= 0 && (size_t)o < k.flow.size() && k.flow[o] > 0) ++outletsWithFlow;
    printf("karst: entries %zu\n", k.entries.size());
    printf("karst: refused outlets %d in %d rounds, edge outlets above ground %d\n", k.refusedOutlets, k.refusalRounds, k.edgeAboveGround);
    printf("karst: outlets %zu (%zu carry flow)\n", k.outlets.size(), outletsWithFlow);
    printf("karst: bodies %d\n", k.bodies);
    printf("karst: soluble %d permille\n", solublePermille);
    printf("karst: passable %d nodes, under pressure %d permille\n", k.passableNodes, k.passableNodes ? (int)(k.underPressureNodes * 1000 / k.passableNodes) : 0);
    printf("karst: deepest roof %lld mm\n", (long long)k.deepestRoofZ);
    printf("karst: passage %.3f km\n", passageKm);
    printf("karst: passage per km2 %.6f\n", passagePerKm2);
    printf("karst: longest passage %.3f km\n", k.longestMm / 1e6);
    printf("karst: largest body %d nodes (%.2f ha)\n", largestBody, largestBody * (double)g.cell * g.cell / 10000.0);
    printf("karst: entries on outlet (0 m passage) %d\n", k.zeroPassageEntries);
    { // entries with no outlet at all: own outlet, zero passage. Share of passage km under pressure.
        std::vector<char> isOutlet(nodes, 0);
        for (int o : k.outlets) if (o >= 0 && (size_t)o < nodes) isOutlet[(size_t)o] = 1;
        int noOutlet = 0; int64_t noOutletFlow = 0;
        for (int e : k.entries) if (e >= 0 && (size_t)e < k.parent.size() && k.parent[(size_t)e] == -1 && !isOutlet[(size_t)e]) { ++noOutlet; noOutletFlow += k.flow[(size_t)e]; }
        int64_t upMm = 0;
        for (size_t c = 0; c < k.parent.size() && c < nodes; ++c) if (k.parent[c] >= 0 && k.flow[c] > 0 && c < k.underPressure.size() && k.underPressure[c]) {
            const size_t p = (size_t)k.parent[c];
            upMm += (c % (size_t)g.w != p % (size_t)g.w && c / (size_t)g.w != p / (size_t)g.w) ? (int64_t)g.cell * 1414 / 1000 * 1000 : (int64_t)g.cell * 1000;
        }
        printf("karst: entries without outlet %d, water without outlet %d permille\n", noOutlet, k.inMilli ? (int)(noOutletFlow * 1000 / k.inMilli) : 0);
        printf("karst: passage under pressure %d permille of km\n", k.passageMm ? (int)(upMm * 1000 / k.passageMm) : 0);
    }
    int windingOver4 = 0; double largestRatio = 0.0; // entry-to-outlet path length over the straight line between them
    for (int e : k.entries) if (e >= 0 && (size_t)e < k.parent.size()) {
        int64_t pathM = 0; int outlet = e;
        for (int c = e; k.parent[(size_t)c] >= 0; c = k.parent[(size_t)c]) {
            const int p = k.parent[(size_t)c];
            pathM += (c % g.w != p % g.w && c / g.w != p / g.w) ? g.cell * 1414 / 1000 : g.cell;
            outlet = p;
        }
        const double straight = std::hypot((double)(e % g.w - outlet % g.w), (double)(e / g.w - outlet / g.w)) * g.cell;
        if (straight > 0) { const double ratio = (double)pathM / straight; largestRatio = std::max(largestRatio, ratio); if (ratio > 4.0) ++windingOver4; }
    }
    printf("karst: passages over 4x straight line %d, largest ratio %.2f\n", windingOver4, largestRatio);
    printf("karst: own %lld milli-m3/s, left at stream ends %lld\n", (long long)k.ownMilli, (long long)k.leftMilli);
    printf("karst: in %lld milli-m3/s\n", (long long)k.inMilli);
    printf("karst: out %lld milli-m3/s\n", (long long)k.outMilli);
    printf("karst: flow %s\n", k.inMilli == k.outMilli ? "balanced" : "unbalanced");
    printf("karst: grid %lld KB\n", (long long)(bytes / 1024));
    printf("karst: seconds %.3f\n", seconds);
}

inline void KarstMap(const Result& r, const Box& box, const KarstGrid& g, const KarstResult& k, const std::string& path) {
    (void)r; (void)box;
    if (g.w <= 0 || g.d <= 0) return;
    const int side = std::max(g.w, g.d);
    const int step = (side + 1599) / 1600; // ceil(side / 1600 px)
    const int pw = (g.w + step - 1) / step, ph = (g.d + step - 1) / step;
    std::vector<uint8_t> rgb((size_t)pw * ph * 3);
    int64_t maxFlow = 0;
    for (int64_t v : k.flow) maxFlow = std::max(maxFlow, v);
    const double logScale = std::log10((double)maxFlow + 1.0);
    std::vector<char> isOutlet(g.h.size(), 0);
    for (int o : k.outlets) if (o >= 0 && (size_t)o < isOutlet.size() && (size_t)o < k.flow.size() && k.flow[o] > 0) isOutlet[o] = 1; // only outlets that carry flow
    auto setPx = [&](int x, int y, uint8_t cr, uint8_t cg, uint8_t cb) {
        if (x < 0 || y < 0 || x >= pw || y >= ph) return;
        uint8_t* p = &rgb[((size_t)y * pw + x) * 3]; p[0] = cr; p[1] = cg; p[2] = cb;
    };
    auto atH = [&](int x, int y) { return g.h[(size_t)std::clamp(y, 0, g.d - 1) * g.w + std::clamp(x, 0, g.w - 1)]; };
    for (int y = 0; y < ph; ++y)
        for (int x = 0; x < pw; ++x) {
            const int gx = std::min(x * step, g.w - 1), gy = std::min(g.d - 1 - y * step, g.d - 1);
            const size_t c = (size_t)gy * g.w + gx;
            // Shaded relief by true slope, light from the north-west, kept soft: slope is mm over two cells.
            const int slopeX = atH(gx + 1, gy) - atH(gx - 1, gy), slopeY = atH(gx, gy - 1) - atH(gx, gy + 1);
            const uint8_t grey = (uint8_t)std::clamp(160.0 + (slopeY - slopeX) * 0.004, 120.0, 200.0);
            uint8_t cr = grey, cg = grey, cb = grey;
            if (c < g.col.size() && KarstSoluble(g, c)) { cr = (uint8_t)((cr + 200) / 2); cg = (uint8_t)((cg + 180) / 2); cb = (uint8_t)((cb + 60) / 2); } // light tint over relief
            if (g.area[c] >= 2000 || g.lake[c] > 1000) { cr = 30; cg = 90; cb = 200; }
            setPx(x, y, cr, cg, cb);
        }
    // Passages: only edges that carry flow, one colour, 1 to 3 px wide by discharge.
    auto pxOf = [&](int c, int& px, int& py) { px = (c % g.w) / step; py = (g.d - 1 - c / g.w) / step; };
    for (size_t c = 0; c < k.parent.size() && c < k.flow.size(); ++c) {
        if (k.parent[c] < 0 || k.flow[c] <= 0) continue;
        int x0, y0, x1, y1; pxOf((int)c, x0, y0); pxOf(k.parent[c], x1, y1);
        const double ft = logScale > 0 ? std::log10((double)k.flow[c] + 1.0) / logScale : 0.0;
        const int width = ft < 0.34 ? 1 : ft < 0.67 ? 2 : 3;
        const int steps = std::max(std::abs(x1 - x0), std::abs(y1 - y0));
        for (int s = 0; s <= steps; ++s) {
            const int px = x0 + (steps ? (x1 - x0) * s / steps : 0), py = y0 + (steps ? (y1 - y0) * s / steps : 0);
            for (int dy = 0; dy < width; ++dy) for (int dx = 0; dx < width; ++dx) setPx(px + dx - width / 2, py + dy - width / 2, 255, 0, 0);
        }
    }
    auto marker = [&](int c, uint8_t cr, uint8_t cg, uint8_t cb) {
        const int px = (c % g.w) / step, py = (g.d - 1 - c / g.w) / step;
        for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) setPx(px + dx, py + dy, cr, cg, cb);
    };
    for (int e : k.entries) if (e >= 0 && (size_t)e < g.h.size()) marker(e, 255, 255, 255);
    size_t outletMarkers = 0;
    for (int o : k.outlets) if (o >= 0 && (size_t)o < isOutlet.size() && isOutlet[o]) { marker(o, 0, 255, 255); ++outletMarkers; }
    printf("karst: outlet markers drawn %zu\n", outletMarkers);
    WritePng(path, pw, ph, rgb);
}

inline void KarstReport(const Result& r, const Box& box, uint64_t seed, const std::string& dir) {
    auto has = [&](const char* name) {
        return r.fields.count(std::string("rivers25.") + name) || r.newest.count(name) || r.fields.count(name);
    };
    if (!has("height") || !has("area") || !has("lake")) return;
    KarstGrid g;
    if (!KarstFillGrid(r, box, g)) return;
    const auto t0 = std::chrono::steady_clock::now();
    const KarstResult k = BuildKarst(g);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    KarstPrint(k, g, seed, seconds);
    if (!dir.empty()) KarstMap(r, box, g, k, dir + "/karst.png");
}

} // namespace stack

#endif
