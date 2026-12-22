// #2530 (research R1): cliff retreat as a front in the bake. A resistant cap bed over weak rock fails from the foot of the
// scarp and moves back: fronts start at fall lips and at incised channel walls and move outward over the 50 m flow cells,
// faster in soft rock under a thin cap, farther for more drainage. Behind the front the ground is at the floor it started
// from: amphitheatres at falls, valleys wider than their rivers. The face moves back at full height: a front only enters
// ground that stands about as high over its floor as the ground it came from, so a crest stops it. The bake stores only the cells reached (distance behind
// the cliff line, floor height); the step itself is drawn at sample time (retreatAt), so it is sharp on the 50 m grid.
#include "erosion.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <chrono>
#include <queue>
#include <thread>
#include "detmath.h"

bool CliffRetreatOn() { const char* e = getenv("RAYLIBGAME_CLIFF_RETREAT"); return e && e[0] == '1'; }

namespace {
    constexpr float kLipDrop = 6.0f;      // m a channel cell stands over its receiver: a fall lip (GUESS)
    constexpr float kWallRise = 12.0f;    // m a neighbour stands over the channel: an incised wall (GUESS)
    constexpr float kMinDrop = 6.0f;      // m over the floor, or there is no cliff to retreat
    constexpr float kMaxDrop = 60.0f;     // m: higher ground stops the front (the reference's walls are 35-45 m)
    constexpr float kReach0 = 35.0f;      // m of retreat at 0.1 km^2 of drainage, x (area)^0.25, unit speed (GUESS)
    constexpr float kMaxReach = 300.0f;   // m
    constexpr float kWallShare = 0.6f;    // an incised wall's reach over a fall lip's
    constexpr float kHold = 0.9f;         // the front needs this share of the highest face behind it (less 1 m)
    constexpr float kRiverArea = 5.0e5f;  // m^2: a channel that carries (or nearly) a river keeps its banks
    constexpr float kBrink = 10.0f;       // m: the line's reach past a cell whose next ground is lower (of 25: inside the crest)
}

void PlanetErosion::computeRetreat(const StrataFn& strata, int threads) {
    const auto t0 = std::chrono::steady_clock::now();
    retreat.clear();
    if (PlanetErosion_Aborted() || nf <= 0 || !strata) return;
    const int G = 6 * nf * nf;
    const float scale = heightScale > 0.0f ? heightScale : 1.0f; // strata are laid in simulation heights

    // No front into water or beside it: filled cells and the two rings round them, and round the ponds.
    std::vector<uint8_t> keep((size_t)G, 0);
    for (int g = 0; g < G; ++g) if (wet[g] >= 85 * 2) keep[g] = 1;
    for (const Pond& p : pondList) {
        const int g = flowCellOf(p.dir);
        int nb[8], nb2[8];
        keep[g] = 1;
        flowNeighbours(g, nb);
        for (int a : nb) if (a >= 0) { keep[a] = 1; flowNeighbours(a, nb2); for (int b : nb2) if (b >= 0) keep[b] = 1; }
    }

    // The cap over a floor in one column: the lowest resistant bed whose top stands kMinDrop or more over the floor and
    // whose base is under the ground h. speed: how fast that scarp moves back.
    auto capIn = [&](const StrataColumn& col, float h, float floorH, float& speed) {
        if (col.province == 1) return false; // granite cores keep the bake's shape (as cliffFace)
        float z = (floorH + kMinDrop) / scale;
        for (int k = 0; k < 24 && z * scale < h; ++k) {
            const StrataBed b = Strata_BedAt(col, z, seed);
            const float base = z - b.frac * b.thick, top = base + b.thick;
            if (b.hard && Strata_RockAt(col, z, seed) != RockType::Soft) {
                const float weak = Strata_Erodibility(Strata_RockAt(col, base - 1.0f, seed));
                speed = std::clamp(weak, 0.3f, 1.5f) * std::clamp(20.0f / std::max(1.0f, b.thick * scale), 0.5f, 1.5f);
                return true;
            }
            z = top + 0.1f;
        }
        return false;
    };

    // The fronts' starts, per channel cell (each reads only the bake: thread order cannot change them, #605).
    struct Seed { float reach, floor; };
    std::vector<Seed> seeds((size_t)G, Seed{ 0.0f, 0.0f });
    const int T = std::max(1, threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < T; ++t) pool.emplace_back([&, t] {
        int nb[8];
        for (int g = t; g < G; g += T) {
            const float area = flowArea(g);
            if (area <= 0.0f || keep[g]) continue;
            const float h = flowHeight(g);
            const int r = flowReceiver(g);
            const float fall = r >= 0 ? h - flowHeight(r) : 0.0f;
            const bool lip = fall >= kLipDrop && fall <= kMaxDrop; // a higher step is not one bed's face
            const float floorH = lip ? flowHeight(r) : h;
            if (floorH < 2.0f) continue;
            flowNeighbours(g, nb);
            int high = -1; float rise = 0.0f;
            for (int o : nb) if (o >= 0 && flowArea(o) <= 0.0f && flowHeight(o) - floorH > rise) { rise = flowHeight(o) - floorH; high = o; }
            if (high < 0 || (!lip && rise < kWallRise)) continue;
            float speed = 1.0f;
            const float hh = flowHeight(high);
            if (!capIn(strata(flowDir(high), hh / scale), hh, floorH, speed)) continue;
            const float reach = (getenv("RT_REACH") ? (float)atof(getenv("RT_REACH")) : kReach0) * det::Powf(area / kFlowArea0, 0.25f) * (lip ? 1.0f : kWallShare);
            seeds[g] = { std::min(reach, kMaxReach), floorH };
        }
    });
    for (auto& th : pool) th.join();

    // The front (serial, a total order on (value, cell): deterministic). value < 0: behind the cliff line. Each cell
    // measures from the start it was reached from, so a lone start makes a round bay and not an octagon.
    struct Node { float value, start, floor, speed, high; int from; };
    std::vector<int32_t> slot((size_t)G, -1);
    std::vector<Node> nodes;
    std::vector<int> cells;
    std::priority_queue<std::pair<float, int>, std::vector<std::pair<float, int>>, std::greater<std::pair<float, int>>> heap;
    auto set = [&](int g, const Node& nd) {
        if (slot[g] < 0) { slot[g] = (int32_t)nodes.size(); nodes.push_back(nd); cells.push_back(g); }
        else if (nd.value < nodes[slot[g]].value) nodes[slot[g]] = nd;
        else return;
        heap.push({ nd.value, g });
    };
    for (int g = 0; g < G; ++g) if (seeds[g].reach > 0.0f) set(g, { -seeds[g].reach, -seeds[g].reach, seeds[g].floor, 1.0f, kMinDrop, g });
    std::vector<uint8_t> done((size_t)G, 0);
    // A cell's column is looked up once (it is asked for by up to 8 neighbours; the biome rules behind it are the cost).
    std::vector<int32_t> colSlot((size_t)G, -1);
    std::vector<StrataColumn> cols;
    int nb[8];
    while (!heap.empty() && !PlanetErosion_Aborted()) {
        const float value = heap.top().first;
        const int g = heap.top().second;
        heap.pop();
        if (done[g]) continue;
        const Node at = nodes[slot[g]];
        if (value > at.value) continue;
        done[g] = 1;
        if (at.value >= 0.0f) continue; // ahead of the line: it places the line, the front stops
        const Vector3 src = flowDir(at.from);
        flowNeighbours(g, nb);
        for (int o : nb) {
            if (o < 0 || done[o] || keep[o]) continue;
            const float h = flowHeight(o), drop = h - at.floor;
            if (drop < std::max(kMinDrop, getenv("RT_NORIM") ? 0.0f : kHold * at.high - 1.0f) || drop > kMaxDrop) continue; // lower ground: the rim would come down
            if (flowArea(o) > 0.0f) continue; // a stream over the head keeps its ground and falls over the line
            // Its banks too: ground beside a river standing over the floor. Lowered, the river's level went down with it
            // (rivers.cpp holds levels under their banks) and the fall was lost.
            bool bank = false;
            int around[8];
            flowNeighbours(o, around);
            for (int c : around) if (c >= 0 && flowArea(c) >= kRiverArea && flowHeight(c) - at.floor > kLipDrop) bank = true;
            if (bank && !getenv("RT_NOBANK")) continue;
            float speed = 1.0f;
            if (colSlot[o] < 0) { colSlot[o] = (int32_t)cols.size(); cols.push_back(strata(flowDir(o), h / scale)); }
            if (!capIn(cols[colSlot[o]], h, at.floor, speed)) continue;
            const float dist = Vector3Distance(flowDir(o), src) * R;
            set(o, { at.start + dist / speed, at.start, at.floor, speed, std::max(at.high, drop), at.from });
        }
    }

    std::sort(cells.begin(), cells.end());
    retreat.reserve(cells.size());
    for (int g : cells) {
        const Node& nd = nodes[slot[g]];
        float d = std::min(-nd.value * nd.speed, 30000.0f);
        if (d <= -25.0f) continue; // no more than a cell without a record reads
        // A lip cell (a channel over its floor) keeps its ground: the river's step stays at the head of the bay.
        if (flowArea(g) > 0.0f && flowHeight(g) - nd.floor > 1.0f && !getenv("RT_LIP")) continue;
        // The line is drawn between this cell and a neighbour with no record, at d / (d + 25) of the way: where that
        // neighbour is lower ground the face would land on it, under the old rim.
        if (d > kBrink) {
            flowNeighbours(g, nb);
            const float own = flowHeight(g) - nd.floor;
            for (int o : nb) if (o >= 0 && slot[o] < 0 && flowArea(o) <= 0.0f && flowHeight(o) - nd.floor < kHold * own) d = kBrink;
        }
        retreat.push_back({ g, (int16_t)lroundf(d), (int16_t)std::clamp((int)lroundf(nd.floor * 10.0f), -32768, 32767) });
    }
    retreatSeconds = std::chrono::duration<float>(std::chrono::steady_clock::now() - t0).count();
}
