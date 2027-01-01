#ifndef STACK_KARST_H
#define STACK_KARST_H

// (#2516 new stack) Karst core: water table, soluble bodies and flow trees. Header-only, no carving, no layer changes;
// nothing reads it yet. Integer math, fixed orders, no threads, no hash.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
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

struct KarstWaterContact { bool found = false; int rockCell = -1, waterCell = -1; int32_t runTop = 0, bed = 0; int depthMm = 0; bool meets = false; }; // print only: best rock/water contact for a component

inline KarstWaterContact KarstBestWaterContact(const KarstGrid& g, const std::vector<int>& waterId, const std::vector<size_t>& comp, const std::vector<size_t>& nodeCell, const std::vector<int32_t>& nodeTop) { // nodeTop indexed by node id; all heights mm
    KarstWaterContact best;
    const size_t n = (size_t)g.w * (size_t)g.d;
    if (g.w <= 0 || g.d <= 0 || waterId.size() < n || g.h.size() < n) return best;
    for (const size_t nd : comp) if (nd >= nodeCell.size() || nd >= nodeTop.size()) return best; // node id out of range: no trustworthy contact
    int64_t bestDiff = 0; bool have = false;
    for (const size_t nd : comp) {
        const size_t c = nodeCell[nd];
        if (c >= n) continue;
        const int x = (int)(c % (size_t)g.w), y = (int)(c / (size_t)g.w);
        for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
            const int nx = x + dx, ny = y + dy;
            if (nx < 0 || ny < 0 || nx >= g.w || ny >= g.d) continue;
            const size_t t = (size_t)ny * (size_t)g.w + (size_t)nx;
            if (waterId[t] < 0) continue;
            const int32_t bed = g.h[t], runTop = nodeTop[nd];
            const int64_t diff = (int64_t)runTop - (int64_t)bed;
            if (!have || diff > bestDiff) { have = true; bestDiff = diff; best.rockCell = (int)c; best.waterCell = (int)t; best.runTop = runTop; best.bed = bed; }
        }
    }
    if (!have) return best;
    best.found = true;
    best.depthMm = best.bed - best.runTop;
    best.meets = best.runTop >= best.bed; // 0 tolerance
    return best;
}

struct KarstResult {
    struct Node { // one (column, run); parent is a node id: -1 outlet, -2 unreached. top/bot are the run's mm
        int32_t cell = -1, run = -1, top = -1, bot = -1, parent = -2;
        int64_t flow = 0;
        int32_t widthMm = 0, heightMm = 0, floorZ = -1; // floorZ = top - heightMm, -1 where no size
        char chamber = 0, fault = 0, underPressure = 0;
        bool operator==(const Node& o) const {
            return cell == o.cell && run == o.run && top == o.top && bot == o.bot && parent == o.parent && flow == o.flow
                && widthMm == o.widthMm && heightMm == o.heightMm && floorZ == o.floorZ
                && chamber == o.chamber && fault == o.fault && underPressure == o.underPressure;
        }
    };
    std::vector<int32_t> table, body; // per cell; body: the body of the cell's first run
    std::vector<int64_t> flow;        // per cell: sum over the column's runs, for the print only; nothing may follow it
    std::vector<Node> nodes;          // ordered by (column, run)
    std::vector<int> entryNode;       // per entries index: node id, or -1 when the entry has no run
    std::vector<int> entries, outlets; // outlets: per cell, for the report
    int bodies = 0;
    int64_t inMilli = 0, outMilli = 0, passageMm = 0, longestMm = 0;
    int64_t ownMilli = 0, leftMilli = 0; // sum of own water; water left at stream ends. own == in + left, or water was counted twice
    int zeroPassageEntries = 0;          // entries that are themselves an outlet (parent -1 or -2) or have no run: 0 m passage
    int refusedOutlets = 0;              // outlets refused by rule A (level above an entry's ground)
    int refusalRounds = 0;               // search rounds rule A needed
    int edgeAboveGround = 0;             // entries still draining to a box-edge outlet above their ground
    std::vector<char> bodyRefused;       // per body: rule A refused at least one outlet for it
    int solubleNodes = 0;
    int passableNodes = 0, underPressureNodes = 0; // nodes with a run / run top below the cell cap
    int32_t deepestRoofZ = -1;           // lowest node top
};

inline KarstResult BuildKarst(const KarstGrid& g, const KarstSettings& s = KarstSettings{}, bool reverseBodies = false, bool fullSearch = false) { // fullSearch: re-run the whole search after every refusal (test only; default is the scoped re-search)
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

    // Runs: a node is (column, run). Every contiguous soluble run in the scan depth (1 m steps from the
    // cap down) is a node, top first; the result reports per node, never projected back to cells.
    struct Run { int32_t top, bot; };
    std::vector<std::vector<Run>> runs(n);
    std::vector<int32_t> capArr(n);
    for (size_t c = 0; c < n; ++c) {
        int32_t cap = (r.table[c] >= kUnreached) ? g.h[c] : r.table[c];
        capArr[c] = std::min(cap, g.h[c]); // never above the bed
        const int32_t floorZ = capArr[c] - s.deepBelowMm;
        bool inRun = false; int32_t runTop = 0;
        for (int32_t z = capArr[c]; z >= floorZ; z -= 1000) {
            if (RockSoluble(g.col[c], z) >= 500) { if (!inRun) { inRun = true; runTop = z; } }
            else if (inRun) { inRun = false; runs[c].push_back({ runTop, z + 1000 }); }
        }
        if (inRun) runs[c].push_back({ runTop, floorZ }); // run reaches the scan floor
    }
    // Node ids are ordered by (column, run), so a lower id is the lower (column, run) tie-break.
    std::vector<int> nodeOffset(n + 1, 0);
    for (size_t c = 0; c < n; ++c) nodeOffset[c + 1] = nodeOffset[c] + (int)runs[c].size();
    const int totalNodes = nodeOffset[n];
    std::vector<size_t> nodeCell(totalNodes); std::vector<int> nodeRun(totalNodes);
    for (size_t c = 0; c < n; ++c) for (int ri = 0; ri < (int)runs[c].size(); ++ri) { nodeCell[nodeOffset[c] + ri] = c; nodeRun[nodeOffset[c] + ri] = ri; }
    auto nodeId = [&](size_t c, int ri) { return nodeOffset[c] + ri; };
    // Entry run: the run holding the cap, else the first run below it.
    std::vector<int> entryRun(n, -1);
    for (size_t c = 0; c < n; ++c) for (int ri = 0; ri < (int)runs[c].size(); ++ri)
        if (runs[c][ri].bot <= capArr[c] && capArr[c] <= runs[c][ri].top) { entryRun[c] = ri; break; }
    for (size_t c = 0; c < n; ++c) if (entryRun[c] < 0) for (int ri = 0; ri < (int)runs[c].size(); ++ri)
        if (runs[c][ri].top < capArr[c]) { entryRun[c] = ri; break; }
    std::vector<char> hasRoof(n, 0); // a column has at least one run
    for (size_t c = 0; c < n; ++c) hasRoof[c] = !runs[c].empty();
    r.passableNodes = totalNodes;
    for (size_t nd = 0; nd < (size_t)totalNodes; ++nd) {
        const Run& run = runs[nodeCell[nd]][nodeRun[nd]];
        if (run.top < capArr[nodeCell[nd]]) ++r.underPressureNodes; // run top below the cap: under pressure
        if (nd == 0 || run.top < r.deepestRoofZ) r.deepestRoofZ = run.top;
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

    // Bodies: 4-connected nodes (runs in non-holder columns), joined only where their runs overlap
    // in height. Runs of the same column never join directly. Scanned in (column, run) order
    // (reverseBodies scans from the end; the result must be the same either way).
    auto runsOverlap = [&](size_t a, size_t b) {
        const Run& ra = runs[nodeCell[a]][nodeRun[a]]; const Run& rb = runs[nodeCell[b]][nodeRun[b]];
        return ra.bot <= rb.top && rb.bot <= ra.top;
    };
    std::vector<int32_t> nodeBody(totalNodes, -1);
    for (int si = 0; si < totalNodes; ++si) {
        const size_t startNode = reverseBodies ? (size_t)totalNodes - 1 - (size_t)si : (size_t)si;
        if (holder[nodeCell[startNode]] || nodeBody[startNode] >= 0) continue;
        std::queue<size_t> q; q.push(startNode); nodeBody[startNode] = r.bodies;
        while (!q.empty()) {
            const size_t nd = q.front(); q.pop();
            const size_t c = nodeCell[nd];
            const int x = (int)(c % (size_t)w), y = (int)(c / (size_t)w);
            for (const auto [dx, dy] : { std::pair{1, 0}, {-1, 0}, {0, 1}, {0, -1} }) {
                const int nx = x + dx, ny = y + dy;
                if (nx < 0 || ny < 0 || nx >= w || ny >= hgt) continue;
                const size_t t = idx(nx, ny);
                for (int ri = 0; ri < (int)runs[t].size(); ++ri) {
                    const size_t m = nodeId(t, ri);
                    if (!holder[t] && nodeBody[m] < 0 && runsOverlap(nd, m)) { nodeBody[m] = r.bodies; q.push(m); }
                }
            }
        }
        ++r.bodies;
    }
    r.body.assign(n, -1); // per cell: the body of its first run
    for (size_t c = 0; c < n; ++c) if (!runs[c].empty()) r.body[c] = nodeBody[nodeOffset[c]];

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
    // Collect each body's nodes once, in (column, run) order, so the outlet scans below go over the
    // body's own nodes only. Order preserves the first-lowest tie-breaks.
    std::vector<std::vector<size_t>> bodyNodes(r.bodies);
    for (size_t nd = 0; nd < (size_t)totalNodes; ++nd) if (nodeBody[nd] >= 0) bodyNodes[(size_t)nodeBody[nd]].push_back(nd);
    std::vector<char> outletIsNode(totalNodes, 0);
    std::vector<size_t> outletNodes;
    auto capOf = [&](size_t c) { return (r.table[c] < kUnreached ? std::min(r.table[c], g.h[c]) : g.h[c]); };
    auto openNode = [&](size_t nd) { return capArr[nodeCell[nd]] - runs[nodeCell[nd]][nodeRun[nd]].top <= s.openMm; }; // per run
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
    for (int b = 0; b < r.bodies; ++b) {
        std::vector<int> touched;
        for (size_t nd : bodyNodes[(size_t)b]) {
            const size_t c = nodeCell[nd];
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
        int found = 0;
        for (int wid : touched) { // lowest-h OPEN node beside that water; no open node = no outlet there
            int best = -1;
            for (size_t nd : bodyNodes[(size_t)b])
                if (openNode(nd) && adjacentTo(nodeCell[nd], wid) && (best < 0 || g.h[nodeCell[nd]] < g.h[nodeCell[(size_t)best]])) best = (int)nd;
            if (best >= 0) { outletNodes.push_back((size_t)best); outletIsNode[(size_t)best] = 1; ++found; }
        }
        if (found > 0) continue;
        // No water outlet: pass 0 edge of the box; then pass 1 spring for every body without a
        // water outlet and without an edge node: the lowest-h OPEN node with its run's roof within
        // springMm of the ground. Otherwise the body has no outlet.
        int best = -1;
        for (size_t nd : bodyNodes[(size_t)b]) {
            const size_t c = nodeCell[nd];
            const int x = (int)(c % (size_t)w), y = (int)(c / (size_t)w);
            if ((x == 0 || y == 0 || x == w - 1 || y == hgt - 1) && (best < 0 || g.h[c] < g.h[nodeCell[(size_t)best]])) best = (int)nd;
        }
        if (best >= 0) { outletNodes.push_back((size_t)best); outletIsNode[(size_t)best] = 1; continue; }
        for (size_t nd : bodyNodes[(size_t)b])
            if (openNode(nd) && g.h[nodeCell[nd]] - runs[nodeCell[nd]][nodeRun[nd]].top <= s.springMm && (best < 0 || g.h[nodeCell[nd]] < g.h[nodeCell[(size_t)best]])) best = (int)nd;
        if (best >= 0) { outletNodes.push_back((size_t)best); outletIsNode[(size_t)best] = 1; }
    }
    // One outlet per (body, water) can pick the same node twice; dedupe before the report, the
    // search seeds and the out sum use it, so its flow is counted once.
    std::sort(outletNodes.begin(), outletNodes.end());
    outletNodes.erase(std::unique(outletNodes.begin(), outletNodes.end()), outletNodes.end());
    for (size_t nd : outletNodes) r.outlets.push_back((int)nodeCell[nd]); // per cell, for the report
    std::sort(r.outlets.begin(), r.outlets.end());
    r.outlets.erase(std::unique(r.outlets.begin(), r.outlets.end()), r.outlets.end());

    // Dijkstra over (column, run) nodes from the outlet nodes, whole numbers, ties by (column, run).
    // Cost = length * factor of the target run: solubility at its roof, fault zone, and factorRise
    // where the table rises toward the outlet. Diagonal steps may not cut a holder's corner. Banned
    // outlets are not seeds; rule A re-runs this with more banned outlets until no entry drains to
    // an outlet above its ground.
    std::vector<int64_t> nodeCost(totalNodes);
    std::vector<int32_t> nodeParent(totalNodes, -2);
    auto edgeOk = [&](size_t a, size_t b, int dx, int dy) { // a -> b: runs overlap, diagonal corner not a holder
        if (!runsOverlap(a, b)) return false;
        const size_t c = nodeCell[a];
        return !(dx && dy && (holder[idx((int)(c % (size_t)w) + dx, (int)(c / (size_t)w))] || holder[idx((int)(c % (size_t)w), (int)(c / (size_t)w) + dy)]));
    };
    auto dijkstra = [&](const std::vector<char>& banned, const std::vector<size_t>& seeds, const std::vector<char>& inScope) {
        using Item = std::tuple<int64_t, size_t, int>; // (cost, column, run)
        std::priority_queue<Item, std::vector<Item>, std::greater<>> pq2;
        for (const size_t o : seeds) if (!banned[o]) { nodeParent[o] = -1; nodeCost[o] = 0; pq2.emplace(0, nodeCell[o], nodeRun[o]); }
        while (!pq2.empty()) {
            const auto [cv, c, ri] = pq2.top(); pq2.pop();
            const size_t nd = nodeId(c, ri);
            if (cv != nodeCost[nd]) continue;
            const int x = (int)(c % (size_t)w), y = (int)(c / (size_t)w);
            for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
                if (!dx && !dy) continue;
                const int nx = x + dx, ny = y + dy;
                if (nx < 0 || ny < 0 || nx >= w || ny >= hgt) continue;
                const size_t t = idx(nx, ny);
                for (int rj = 0; rj < (int)runs[t].size(); ++rj) {
                    const size_t m = nodeId(t, rj);
                    if (!inScope[m] || !edgeOk(nd, m, dx, dy)) continue;
                    const int32_t roofT = runs[t][rj].top;
                    int factor;
                    if (g.col[t].faultw > 0 && std::abs(g.col[t].fault) < 225) { // fault zone: a third of the solubility factor
                        const int32_t sol = RockSoluble(g.col[t], roofT);
                        factor = (sol >= 1000 ? s.factorFull : sol >= 700 ? s.factorPartial : s.factorHard) / s.factorFaultDiv;
                    } else { const int32_t sol = RockSoluble(g.col[t], roofT);
                           factor = sol >= 1000 ? s.factorFull : sol >= 700 ? s.factorPartial : s.factorHard; }
                    if (r.table[t] < kUnreached && r.table[c] < kUnreached && r.table[c] > r.table[t]) factor *= s.factorRise; // c nearer the outlet: table rises t -> c
                    const int32_t depthM = (capArr[t] - roofT) / 1000; // whole metres the run's roof lies below the cap
                    // divide last: factor * (100 + depthM) / 100 floored first would erase the depth cost in good rock
                    const int64_t nc = cv + (int64_t)distM(dx, dy) * factor * (100 + depthM) / 100;
                    if (nc < nodeCost[m]) { nodeCost[m] = nc; nodeParent[m] = (int32_t)nd; pq2.emplace(nc, t, rj); }
                }
            }
        }
    };
    auto runSearchAll = [&](const std::vector<char>& banned) {
        nodeParent.assign(totalNodes, -2);
        nodeCost.assign(totalNodes, std::numeric_limits<int64_t>::max());
        std::vector<char> inScope(totalNodes, 0);
        for (size_t nd = 0; nd < (size_t)totalNodes; ++nd) inScope[nd] = nodeBody[nd] >= 0;
        dijkstra(banned, outletNodes, inScope);
    };
    // Re-search only the search-connected component(s) of the given outlet nodes: the search walks
    // diagonally (bodies are only 4-connected), so a refusal can reach a neighbouring body.
    // Connectivity uses the search's own edge test, so the scope is exactly what a full
    // re-search could reach from those outlets.
    auto runSearchScope = [&](const std::vector<char>& banned, const std::vector<size_t>& roots) {
        std::vector<char> inScope(totalNodes, 0);
        std::queue<size_t> q;
        for (const size_t root : roots) if (nodeBody[root] >= 0 && !inScope[root]) { inScope[root] = 1; q.push(root); }
        while (!q.empty()) {
            const size_t nd = q.front(); q.pop();
            const size_t c = nodeCell[nd];
            const int x = (int)(c % (size_t)w), y = (int)(c / (size_t)w);
            for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
                if (!dx && !dy) continue;
                const int nx = x + dx, ny = y + dy;
                if (nx < 0 || ny < 0 || nx >= w || ny >= hgt) continue;
                const size_t t = idx(nx, ny);
                for (int rj = 0; rj < (int)runs[t].size(); ++rj) {
                    const size_t m = nodeId(t, rj);
                    if (inScope[m] || nodeBody[m] < 0 || !edgeOk(nd, m, dx, dy)) continue;
                    inScope[m] = 1; q.push(m);
                }
            }
        }
        for (size_t nd = 0; nd < (size_t)totalNodes; ++nd) if (inScope[nd]) { nodeParent[nd] = -2; nodeCost[nd] = std::numeric_limits<int64_t>::max(); }
        std::vector<size_t> seeds;
        for (const size_t o : outletNodes) if (inScope[o]) seeds.push_back(o);
        dijkstra(banned, seeds, inScope);
    };
    auto levelOf = [&](size_t c) { return (r.table[c] < kUnreached ? std::min(r.table[c], g.h[c]) : g.h[c]); };
    auto isEdge = [&](size_t c) { const int x = (int)(c % (size_t)w), y = (int)(c / (size_t)w); return x == 0 || y == 0 || x == w - 1 || y == hgt - 1; };
    auto entryNode = [&](int e) { return runs[(size_t)e].empty() ? (size_t)-1 : nodeId((size_t)e, entryRun[(size_t)e]); };
    r.bodyRefused.assign((size_t)std::max(0, r.bodies), 0);
    std::vector<char> banned(totalNodes, 0);
    runSearchAll(banned);
    for (;;) {
        // Rule A: an entry with flow whose outlet's level is above the entry's ground cannot be real
        // (an open system spills at the entry first). Per round, per body, refuse only the HIGHEST
        // such outlet (tie: lower (column, run)); search again. Edge outlets are never refused.
        std::vector<size_t> refuse;
        for (int b = 0; b < r.bodies; ++b) {
            int32_t bestOutlet = -1; int32_t bestLevel = 0;
            for (const int e : r.entries) {
                if (headFlow[(size_t)e] <= 0 || entryRun[(size_t)e] < 0 || nodeBody[entryNode(e)] != b) continue;
                int32_t root = (int32_t)entryNode(e);
                while (nodeParent[(size_t)root] >= 0) root = nodeParent[(size_t)root];
                if (nodeParent[(size_t)root] != -1 || !outletIsNode[(size_t)root] || banned[(size_t)root] || isEdge(nodeCell[(size_t)root])) continue;
                if (levelOf(nodeCell[(size_t)root]) > g.h[(size_t)e] && (bestOutlet < 0 || levelOf(nodeCell[(size_t)root]) > bestLevel || (levelOf(nodeCell[(size_t)root]) == bestLevel && root < bestOutlet))) { bestOutlet = root; bestLevel = levelOf(nodeCell[(size_t)root]); }
            }
            if (bestOutlet >= 0) { refuse.push_back((size_t)bestOutlet); if ((size_t)b < r.bodyRefused.size()) r.bodyRefused[(size_t)b] = 1; }
        }
        if (refuse.empty()) break;
        ++r.refusalRounds;
        for (const size_t o : refuse) { banned[o] = 1; ++r.refusedOutlets; }
        if (fullSearch) runSearchAll(banned); else runSearchScope(banned, refuse); // only the components with a refusal; the rest keep their result
    }
    for (const int e : r.entries) {
        if (headFlow[(size_t)e] <= 0 || entryRun[(size_t)e] < 0) continue;
        int32_t root = (int32_t)entryNode(e);
        while (nodeParent[(size_t)root] >= 0) root = nodeParent[(size_t)root];
        if (nodeParent[(size_t)root] == -1 && outletIsNode[(size_t)root] && isEdge(nodeCell[(size_t)root]) && levelOf(nodeCell[(size_t)root]) > g.h[(size_t)e]) ++r.edgeAboveGround;
    }

    // Flow over nodes: entries add their chain's sunk water to their entry run, each node passes
    // its flow to its parent. Passage length counts only edges that carry flow.
    std::vector<int64_t> nodeFlow(totalNodes, 0);
    std::vector<int64_t> directFlow(n, 0); // entries with no run at all: water exits at themselves
    for (const int e : r.entries) {
        r.inMilli += headFlow[e];
        if (entryRun[(size_t)e] >= 0) nodeFlow[entryNode(e)] += headFlow[e]; else directFlow[(size_t)e] += headFlow[e];
    }
    std::vector<size_t> order;
    for (size_t nd = 0; nd < (size_t)totalNodes; ++nd) if (nodeParent[nd] != -2) order.push_back(nd);
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return nodeCost[a] < nodeCost[b] || (nodeCost[a] == nodeCost[b] && a < b); }); // parents have strictly lower cost
    std::vector<int64_t> nodePathMm(totalNodes, 0);
    for (const size_t nd : order) { // parents come before children, so nodePathMm[parent] is ready
        if (nodeParent[nd] < 0) continue;
        const size_t p = (size_t)nodeParent[nd];
        nodePathMm[nd] = nodePathMm[p] + (int64_t)distM((int)(nodeCell[nd] % (size_t)w) - (int)(nodeCell[p] % (size_t)w), (int)(nodeCell[nd] / (size_t)w) - (int)(nodeCell[p] / (size_t)w)) * 1000;
    }
    for (size_t i = order.size(); i-- > 0;) { // children before parents, so flow is ready to pass up
        const size_t nd = order[i];
        if (nodeParent[nd] >= 0) nodeFlow[(size_t)nodeParent[nd]] += nodeFlow[nd];
    }
    for (const size_t nd : order) if (nodeParent[nd] >= 0 && nodeFlow[nd] > 0) {
        const size_t p = (size_t)nodeParent[nd];
        r.passageMm += (int64_t)distM((int)(nodeCell[nd] % (size_t)w) - (int)(nodeCell[p] % (size_t)w), (int)(nodeCell[nd] / (size_t)w) - (int)(nodeCell[p] / (size_t)w)) * 1000;
        r.longestMm = std::max(r.longestMm, nodePathMm[nd]);
    }
    if (r.passageMm < r.longestMm) printf("karst: fault: passage %lld mm shorter than longest passage %lld mm\n", (long long)r.passageMm, (long long)r.longestMm);
    for (const size_t o : outletNodes) if (!banned[o]) r.outMilli += nodeFlow[o]; // refused outlets are not exits, even on the final path
    // Result per node: parent, flow and sizes stay on the (column, run) they belong to.
    // Per-cell flow is only the sum over the column's runs, for the print.
    r.flow.assign(n, 0);
    for (size_t c = 0; c < n; ++c) {
        r.flow[c] = directFlow[c];
        for (int ri = 0; ri < (int)runs[c].size(); ++ri) r.flow[c] += nodeFlow[nodeId(c, ri)];
    }
    r.nodes.resize((size_t)totalNodes);
    for (size_t nd = 0; nd < (size_t)totalNodes; ++nd) {
        auto& nd_ = r.nodes[nd];
        nd_.cell = (int32_t)nodeCell[nd]; nd_.run = nodeRun[nd];
        nd_.top = runs[nodeCell[nd]][nodeRun[nd]].top; nd_.bot = runs[nodeCell[nd]][nodeRun[nd]].bot;
        nd_.parent = nodeParent[nd]; nd_.flow = nodeFlow[nd];
        const size_t c = nodeCell[nd];
        nd_.fault = (g.col[c].faultw > 0 && std::abs(g.col[c].fault) < 225) ? 1 : 0;
        nd_.underPressure = (nd_.top < capOf(c)) ? 1 : 0;
    }
    r.entryNode.clear();
    for (const int e : r.entries) r.entryNode.push_back(e >= 0 && (size_t)e < n && entryRun[(size_t)e] >= 0 ? (int)nodeId((size_t)e, entryRun[(size_t)e]) : -1);
    // No-z sink entries: candidate sinks with no soluble roof are their own outlet (zero passage);
    // not body nodes, so no neighbour can parent into them, and they are not Dijkstra seeds.
    std::vector<int> noZEntries;
    for (const int e : r.entries)
        if (e >= 0 && (size_t)e < n && candidate[(size_t)e] && !hasRoof[(size_t)e]) noZEntries.push_back(e);
    // Any other entry the search never reached (its body has no outlet): own outlet, zero passage, counted in and out.
    for (const int e : r.entries)
        if (e >= 0 && (size_t)e < n && entryRun[(size_t)e] >= 0 && nodeParent[entryNode(e)] == -2) noZEntries.push_back(e);
    for (const int e : noZEntries) r.outMilli += headFlow[(size_t)e]; // only this entry's own water exits here; r.flow[e] sums other runs of the column too
    for (size_t i = 0; i < r.entries.size(); ++i)
        if (r.entryNode[i] < 0 || r.nodes[(size_t)r.entryNode[i]].parent < 0) ++r.zeroPassageEntries; // no run, own outlet (-1) or never reached (-2)

    // (#2516, board 16326 point 3) KARST_ENTRIES=1: one line per entry without outlet, with the facts for why. Read only.
    if (getenv("KARST_ENTRIES")) {
        auto wx = [&](size_t c) { return (int)(c % (size_t)w) * g.cell; };
        auto wz = [&](size_t c) { return (int)(c / (size_t)w) * g.cell; };
        std::vector<int32_t> nodeTop(totalNodes);
        for (size_t nd = 0; nd < (size_t)totalNodes; ++nd) nodeTop[nd] = runs[nodeCell[nd]][nodeRun[nd]].top;
        int ksubMeet = 0, ksubContact = 0; // print only: entries with a water contact / whose best runTop reaches its bed
        for (const int e : r.entries) {
            const size_t ec = (size_t)e;
            const bool noRun = entryRun[ec] < 0;
            if (!noRun && nodeParent[entryNode(e)] != -2) continue;
            const int32_t cap = capArr[ec];
            printf("kentry: x %d z %d flow %lld norun %d h %d table %d cap %d edgeM %d", wx(ec), wz(ec), (long long)headFlow[ec], noRun ? 1 : 0, g.h[ec], r.table[ec], cap,
                   std::min({ wx(ec), wz(ec), (w - 1) * g.cell - wx(ec), (hgt - 1) * g.cell - wz(ec) }));
            // nearest active outlet node (a seed of the search), by plan distance
            int64_t bestD = -1; size_t bestO = 0;
            for (const size_t o : outletNodes) if (!banned[o]) {
                const int64_t dx = wx(nodeCell[o]) - wx(ec), dz = wz(nodeCell[o]) - wz(ec), d = dx * dx + dz * dz;
                if (bestD < 0 || d < bestD) { bestD = d; bestO = o; }
            }
            if (bestD >= 0) printf(" nearX %d nearZ %d nearM %d nearFlow %lld nearTop %d", wx(nodeCell[bestO]), wz(nodeCell[bestO]), (int)std::lround(std::sqrt((double)bestD)), (long long)nodeFlow[bestO], runs[nodeCell[bestO]][nodeRun[bestO]].top);
            if (noRun) { // no soluble metre in cap - deepBelow .. cap: look above the cap and further down
                int32_t above = INT32_MIN, below = INT32_MIN;
                for (int32_t z = g.h[ec]; z > cap; z -= 1000) if (RockSoluble(g.col[ec], z) >= 500) { above = z; break; }
                for (int32_t z = cap - s.deepBelowMm - 1000; z >= cap - 1000000; z -= 1000) if (RockSoluble(g.col[ec], z) >= 500) { below = z; break; }
                printf(" solAboveCapTop %d solBelowScanTop %d\n", above, below);
                continue;
            }
            // the nodes the search could reach the entry from (its own edge test)
            std::vector<char> in(totalNodes, 0);
            std::vector<size_t> comp{ entryNode(e) }; in[comp[0]] = 1;
            for (size_t q = 0; q < comp.size(); ++q) {
                const size_t nd = comp[q], c = nodeCell[nd];
                const int x = (int)(c % (size_t)w), y = (int)(c / (size_t)w);
                for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
                    const int nx = x + dx, ny = y + dy;
                    if ((!dx && !dy) || nx < 0 || ny < 0 || nx >= w || ny >= hgt) continue;
                    const size_t t = idx(nx, ny);
                    for (int rj = 0; rj < (int)runs[t].size(); ++rj) {
                        const size_t m = nodeId(t, rj);
                        if (in[m] || nodeBody[m] < 0 || !edgeOk(nd, m, dx, dy)) continue;
                        in[m] = 1; comp.push_back(m);
                    }
                }
            }
            int edgeNodes = 0, waterNodes = 0, waterOpen = 0, springNodes = 0, made = 0, ban = 0;
            int32_t minOpenDepth = INT32_MAX;
            for (const size_t nd : comp) {
                const size_t c = nodeCell[nd];
                const int x = (int)(c % (size_t)w), y = (int)(c / (size_t)w);
                if (isEdge(c)) ++edgeNodes;
                bool wat = false;
                for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
                    const int nx = x + dx, ny = y + dy;
                    if ((dx || dy) && nx >= 0 && ny >= 0 && nx < w && ny < hgt && waterId[idx(nx, ny)] >= 0) wat = true;
                }
                if (wat) { ++waterNodes; if (openNode(nd)) ++waterOpen; }
                if (openNode(nd)) {
                    const int32_t dep = g.h[c] - runs[c][nodeRun[nd]].top;
                    minOpenDepth = std::min(minOpenDepth, dep);
                    if (dep <= s.springMm) ++springNodes;
                }
                if (outletIsNode[nd]) { ++made; if (banned[nd]) ++ban; }
            }
            printf(" body %d compNodes %zu edgeNodes %d waterNodes %d waterOpenNodes %d springNodes %d minOpenDepth %d outletsMade %d refused %d\n",
                   nodeBody[entryNode(e)], comp.size(), edgeNodes, waterNodes, waterOpen, springNodes, minOpenDepth, made, ban);
            {
                const KarstWaterContact contact = KarstBestWaterContact(g, waterId, comp, nodeCell, nodeTop);
                if (!contact.found) printf("ksub: entry %d %d no water contact\n", wx(ec), wz(ec));
                else {
                    ++ksubContact; if (contact.meets) ++ksubMeet;
                    printf("ksub: entry %d %d rock %d %d water %d %d runTop %d bed %d depth %d meets %d\n", wx(ec), wz(ec), wx((size_t)contact.rockCell), wz((size_t)contact.rockCell), wx((size_t)contact.waterCell), wz((size_t)contact.waterCell), contact.runTop, contact.bed, contact.depthMm, contact.meets ? 1 : 0);
                }
            }
            for (const size_t nd : comp) if (outletIsNode[nd] && banned[nd])
                printf("krefused: entry %d %d outlet %d %d level %d entryGround %d aboveBy %d edge %d\n", wx(ec), wz(ec), wx(nodeCell[nd]), wz(nodeCell[nd]), levelOf(nodeCell[nd]), g.h[ec], levelOf(nodeCell[nd]) - g.h[ec], isEdge(nodeCell[nd]) ? 1 : 0);
        }
        printf("ksub: total %d with contact, %d meet runTop >= bed\n", ksubContact, ksubMeet);
    }
    // Chamber causes: a join (two children with flow, smaller at least a third of the larger), or a fault zone.
    std::vector<std::vector<size_t>> children((size_t)totalNodes);
    for (size_t nd = 0; nd < (size_t)totalNodes; ++nd) if (r.nodes[nd].parent >= 0 && r.nodes[nd].flow > 0)
        children[(size_t)r.nodes[nd].parent].push_back(nd);
    std::vector<char> cause((size_t)totalNodes, 0);
    for (size_t nd = 0; nd < (size_t)totalNodes; ++nd) {
        if (r.nodes[nd].fault && r.nodes[nd].flow > 0) cause[nd] = 1;
        if (children[nd].size() >= 2) {
            int64_t small = -1, large = -1;
            for (const size_t ch : children[nd]) { if (r.nodes[ch].flow <= 0) continue; if (large < 0 || r.nodes[ch].flow > large) { small = large; large = r.nodes[ch].flow; } else if (small < 0 || r.nodes[ch].flow > small) small = r.nodes[ch].flow; }
            if (small >= 0 && large > 0 && small * 3 >= large) cause[nd] = 1;
        }
    }
    for (size_t nd = 0; nd < (size_t)totalNodes; ++nd) if (cause[nd]) {
        r.nodes[nd].chamber = 1;
        if (r.nodes[nd].parent >= 0) r.nodes[(size_t)r.nodes[nd].parent].chamber = 1; // one node up the chain
        for (const size_t ch : children[nd]) r.nodes[ch].chamber = 1;               // one node down the chain
    }
    // Sizes: integer square root of the node's flow, then its own run's thickness caps the height.
    auto isqrt = [](int64_t v) { int64_t x = 0; while ((x + 1) * (x + 1) <= v) ++x; return x; };
    for (auto& nd_ : r.nodes) if (nd_.flow > 0) {
        int32_t width = (int32_t)std::min<int64_t>(30000, 1000 + 174 * isqrt(nd_.flow));
        int32_t height = width * 7 / 10;
        if (nd_.chamber) { width = (int32_t)std::min<int64_t>(30000, (int64_t)width * 3 / 2); height = height * 3 / 2; }
        const int32_t thickness = nd_.top - nd_.bot;
        const int32_t uncapped = std::max<int32_t>(height, 2000);
        const int32_t capped = std::min(uncapped, thickness);
        if (capped < uncapped && capped > 0) // run thinner than wanted: widen to keep the area
            width = (int32_t)std::min<int64_t>(30000, (int64_t)width * uncapped / capped);
        nd_.widthMm = width; nd_.heightMm = capped; nd_.floorZ = nd_.top - capped;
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
        int noOutlet = 0; int64_t noOutletFlow = 0;
        for (size_t i = 0; i < k.entries.size(); ++i) {
            const int en = i < k.entryNode.size() ? k.entryNode[i] : -1;
            if (en < 0) { ++noOutlet; if (k.entries[i] >= 0 && (size_t)k.entries[i] < k.flow.size()) noOutletFlow += k.flow[(size_t)k.entries[i]]; }
            else if (k.nodes[(size_t)en].parent == -2) { ++noOutlet; noOutletFlow += k.nodes[(size_t)en].flow; } // has a run, never reached
        }
        int64_t upMm = 0;
        for (const auto& nd_ : k.nodes) if (nd_.parent >= 0 && nd_.flow > 0 && nd_.underPressure) {
            const auto& p = k.nodes[(size_t)nd_.parent];
            upMm += (nd_.cell % (int)g.w != p.cell % (int)g.w && nd_.cell / (int)g.w != p.cell / (int)g.w) ? (int64_t)g.cell * 1414 / 1000 * 1000 : (int64_t)g.cell * 1000;
        }
        printf("karst: entries without outlet %d, water without outlet %d permille\n", noOutlet, k.inMilli ? (int)(noOutletFlow * 1000 / k.inMilli) : 0);
        printf("karst: passage under pressure %d permille of km\n", k.passageMm ? (int)(upMm * 1000 / k.passageMm) : 0);
    }
    int windingOver4 = 0; double largestRatio = 0.0; // entry-to-outlet path length over the straight line between them; node parents have strictly lower cost, so no cycle
    auto entryPath = [&](int e, size_t i, int64_t& pathM, int& outlet) {
        pathM = 0; outlet = e;
        if (i >= k.entryNode.size() || k.entryNode[i] < 0) return; // no run: own outlet, 0 m
        for (int nd_ = k.entryNode[i]; nd_ >= 0 && nd_ < (int)k.nodes.size() && k.nodes[(size_t)nd_].parent >= 0; nd_ = k.nodes[(size_t)nd_].parent) {
            const int p = k.nodes[(size_t)nd_].parent;
            pathM += (k.nodes[(size_t)nd_].cell % (int)g.w != k.nodes[(size_t)p].cell % (int)g.w && k.nodes[(size_t)nd_].cell / (int)g.w != k.nodes[(size_t)p].cell / (int)g.w) ? g.cell * 1414 / 1000 : g.cell;
            outlet = k.nodes[(size_t)p].cell;
        }
    };
    for (size_t i = 0; i < k.entries.size(); ++i) {
        int64_t pathM; int outlet; entryPath(k.entries[i], i, pathM, outlet);
        const double straight = std::hypot((double)(k.entries[i] % (int)g.w - outlet % (int)g.w), (double)(k.entries[i] / (int)g.w - outlet / (int)g.w)) * g.cell;
        if (straight > 0) { const double ratio = (double)pathM / straight; largestRatio = std::max(largestRatio, ratio); if (ratio > 4.0) ++windingOver4; }
    }
    printf("karst: passages over 4x straight line %d, largest ratio %.2f\n", windingOver4, largestRatio); // parents have strictly lower cost, so a parent chain cannot cycle
    { // Three longest relative detours: entry, outlet, straight line, passage, and whether rule A refused an outlet for the entry's body.
        struct Top { double ratio; int e, outlet; double straight, pathM; };
        std::vector<Top> tops;
        for (size_t i = 0; i < k.entries.size(); ++i) {
            int64_t pathM; int outlet; entryPath(k.entries[i], i, pathM, outlet);
            const double straight = std::hypot((double)(k.entries[i] % (int)g.w - outlet % (int)g.w), (double)(k.entries[i] / (int)g.w - outlet / (int)g.w)) * g.cell;
            if (straight > 0) tops.push_back({(double)pathM / straight, k.entries[i], outlet, straight, (double)pathM});
        }
        std::sort(tops.begin(), tops.end(), [](const Top& a, const Top& b) { return a.ratio > b.ratio; });
        for (size_t i = 0; i < tops.size() && i < 3; ++i) {
            const Top& t = tops[i];
            const int b = (size_t)t.e < k.body.size() ? k.body[(size_t)t.e] : -1;
            const bool refused = b >= 0 && (size_t)b < k.bodyRefused.size() && k.bodyRefused[(size_t)b];
            printf("karst: top winding %zu: entry (%d,%d) outlet (%d,%d) straight %.0f m passage %.0f m ratio %.2f %s\n",
                   i + 1, t.e % g.w, t.e / g.w, t.outlet % g.w, t.outlet / g.w, t.straight, t.pathM, t.ratio,
                   refused ? "near outlet refused for this body" : "no refusal for this body (beds cut)");
        }
    }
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
    for (const auto& nd_ : k.nodes) maxFlow = std::max(maxFlow, nd_.flow);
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
    // Passages: only node edges that carry flow, one colour, 1 to 3 px wide by discharge.
    auto pxOf = [&](int c, int& px, int& py) { px = (c % g.w) / step; py = (g.d - 1 - c / g.w) / step; };
    for (const auto& nd_ : k.nodes) {
        if (nd_.parent < 0 || nd_.flow <= 0) continue;
        int x0, y0, x1, y1; pxOf(nd_.cell, x0, y0); pxOf(k.nodes[(size_t)nd_.parent].cell, x1, y1);
        const double ft = logScale > 0 ? std::log10((double)nd_.flow + 1.0) / logScale : 0.0;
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

// (#2516, board 16227) KARST_DUMP=<file>: the nodes that carry flow and the outlets, with the run's final ground. Read only.
inline void KarstDump(const Result& r, const KarstGrid& g, const KarstResult& k, const char* path) {
    FILE* f = fopen(path, "w");
    if (!f) return;
    const Field& h = r.at("height");
    fprintf(f, "# final height field %s; x y top bot floorZ width flow parent px py h25 final waterFinal water25 (m, mm, milli)\n", r.newest.count("height") ? r.newest.at("height").c_str() : "height");
    auto base = [&](size_t c) { return g.h[c] <= 0 || g.lake[c] > 1000 || g.area[c] >= 2000; };
    for (const auto& n : k.nodes) {
        if (n.flow <= 0 && n.parent != -1) continue;
        const int x = n.cell % g.w, y = n.cell / g.w;
        int px = -1, py = -1;
        if (n.parent >= 0) { const int pc = k.nodes[(size_t)n.parent].cell; px = pc % g.w * g.cell; py = pc / g.w * g.cell; }
        int32_t wf = INT32_MAX, w25 = INT32_MAX; // lowest ground of the water cells beside an outlet
        if (n.parent == -1) for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
            const int nx = x + dx, ny = y + dy;
            if (nx < 0 || ny < 0 || nx >= g.w || ny >= g.d || !base((size_t)ny * g.w + nx)) continue;
            wf = std::min(wf, h.sample((int64_t)nx * g.cell, (int64_t)ny * g.cell)); w25 = std::min(w25, g.h[(size_t)ny * g.w + nx]);
        }
        fprintf(f, "%d %d %d %d %d %d %lld %d %d %d %d %d %d %d\n", x * g.cell, y * g.cell, n.top, n.bot, n.floorZ, n.widthMm, (long long)n.flow, n.parent, px, py,
                g.h[(size_t)n.cell], h.sample((int64_t)x * g.cell, (int64_t)y * g.cell), wf, w25);
    }
    // KARST_AT=<an earlier dump>: this run's ground at that dump's places.
    if (const char* at = getenv("KARST_AT")) if (FILE* in = fopen(at, "r")) {
        char line[512];
        while (fgets(line, sizeof line, in)) {
            int x, y;
            if (line[0] == '#' || sscanf(line, "%d %d", &x, &y) != 2) continue;
            fprintf(f, "@ %d %d %d %d\n", x, y, g.h[(size_t)(y / g.cell) * g.w + x / g.cell], h.sample(x, y));
        }
        fclose(in);
    }
    fclose(f);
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
    if (const char* d = getenv("KARST_DUMP")) KarstDump(r, g, k, d);
    if (!dir.empty()) KarstMap(r, box, g, k, dir + "/karst.png");
}

} // namespace stack

#endif
