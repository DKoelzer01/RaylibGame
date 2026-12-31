#ifndef STACK_EXPORT_H
#define STACK_EXPORT_H

// (#2516) stacksim --export <file> [--export-box <x m> <y m> <side m>]: build the stack and write what the game's preview world
// reads (bakedpreview_format.h). Reads fields by NAME only (height, area, lake, wear, the rock column, table/spring/cavez/
// caver, gaplo/gaphi), so a changed layer needs no change here. What is decided here and not by a layer is all in this file:
// water levels, the joined passage with its entrance, the clean-up of cavities, and the walk's places.
#include <algorithm>
#include <climits>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <queue>
#include <set>
#include <tuple>
#include "../bakedpreview_format.h"
#include "tool.h"

namespace stack {

struct ExportOptions {
    std::string path;
    int64_t worldKm = 24, innerSide = 4000;
    int64_t fineX = 11200, fineY = 6100, fineSide = 1600; // the fine box's middle (m) and side
    uint64_t seed = 42;
    int threads = 6;
    int64_t fallX = 0, fallY = 0, lakeX = 0, lakeY = 0; // --export-walk (m, from --find-window): 0: no walk
    int64_t riverX = 0, riverY = 0; // --export-river (m): the reach nearest to here moves (river=1, fine_erosion.h); 0: the still river
    bool cavities = false; // --export-cavities: layer 7's cavities too (see the export's log line for why not by default)
};

struct OutGrid {
    bakedfile::Grid g{};
    std::vector<int32_t> h, water, bed;
    std::vector<uint8_t> seq;
    std::vector<int8_t> massive;
};

// Priority flood per pond group: the lowest level a pond-water node can spill
// to (mm), capped at its own water level; INT32_MAX elsewhere. The flood runs
// over the group's bounding box widened by marginSteps plus one ring of
// surrounding ground, seeded from that ring, sea-level ground, and rivers
// (except rivers wholly ringed by one pond group, which have no outlet).
inline std::vector<int32_t> PondFillPerNode(const std::vector<int32_t>& h, const std::vector<int32_t>& water,
    const std::vector<uint8_t>& pondWater, const std::vector<int32_t>& pondGroup,
    const std::vector<uint8_t>& riverWater, int n, int marginSteps) {
    std::vector<int32_t> out;
    if (n <= 0 || (int)h.size() < n * n) return out;
    const size_t N = (size_t)n * n;
    out.assign(N, INT32_MAX);
    auto at = [&](int i, int j) -> size_t { return (size_t)j * (size_t)n + (size_t)i; };
    // Bounding box of each pond group's pond-water nodes.
    std::map<int32_t, std::array<int, 4>> boxes;
    std::set<int32_t> boxSeen; // a box at (0,0) is all zeros, so "seen" cannot be told from the box itself
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            const size_t k = at(i, j);
            if (k >= pondWater.size() || !pondWater[k] || k >= pondGroup.size()) continue;
            auto& b = boxes[pondGroup[k]];
            if (!boxSeen.count(pondGroup[k])) { boxSeen.insert(pondGroup[k]); b = { i, j, i, j }; }
            else { b[0] = std::min(b[0], i); b[1] = std::min(b[1], j); b[2] = std::max(b[2], i); b[3] = std::max(b[3], j); }
        }
    // River components (4-neighbours) ringed entirely by one pond group have no outlet.
    std::vector<uint8_t> riverOutlet(riverWater.size(), 1);
    {
        std::vector<uint8_t> seen(riverWater.size(), 0);
        const int di[4] = { 1, -1, 0, 0 }, dj[4] = { 0, 0, 1, -1 };
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
                const size_t k = at(i, j);
                if (k >= riverWater.size() || !riverWater[k] || seen[k]) continue;
                std::vector<size_t> comp; std::vector<size_t> stack{ k }; seen[k] = 1;
                while (!stack.empty()) {
                    const size_t c = stack.back(); stack.pop_back(); comp.push_back(c);
                    const int ci = (int)(c % (size_t)n), cj = (int)(c / (size_t)n);
                    for (int d = 0; d < 4; ++d) {
                        const int ni = ci + di[d], nj = cj + dj[d];
                        if (ni < 0 || nj < 0 || ni >= n || nj >= n) continue;
                        const size_t m = at(ni, nj);
                        if (m < riverWater.size() && riverWater[m] && !seen[m]) { seen[m] = 1; stack.push_back(m); }
                    }
                }
                bool enclosed = true; int32_t commonGid = 0; bool haveGid = false;
                for (const size_t c : comp)
                    for (int d = 0; d < 4; ++d) {
                        const int ni = (int)(c % (size_t)n) + di[d], nj = (int)(c / (size_t)n) + dj[d];
                        if (ni < 0 || nj < 0 || ni >= n || nj >= n) { enclosed = false; continue; }
                        const size_t m = at(ni, nj);
                        if (m < riverWater.size() && riverWater[m]) continue; // same component
                        if (m >= pondWater.size() || !pondWater[m] || m >= pondGroup.size()) { enclosed = false; continue; }
                        if (!haveGid) { commonGid = pondGroup[m]; haveGid = true; }
                        else if (pondGroup[m] != commonGid) enclosed = false;
                    }
                if (enclosed && haveGid) for (const size_t c : comp) riverOutlet[c] = 0;
            }
    }
    for (const auto& [gid, b] : boxes) {
        (void)gid;
        const int pad = std::max(0, marginSteps) + 1;
        const int i0 = std::max(0, b[0] - pad), j0 = std::max(0, b[1] - pad);
        const int i1 = std::min(n - 1, b[2] + pad), j1 = std::min(n - 1, b[3] + pad);
        const int w = i1 - i0 + 1; // fill is sized to this box, not the whole grid
        auto atL = [&](int i, int j) -> size_t { return (size_t)(j - j0) * (size_t)w + (size_t)(i - i0); };
        std::vector<int32_t> fill((size_t)w * (size_t)(j1 - j0 + 1), INT32_MAX);
        using Item = std::pair<int32_t, size_t>;
        std::priority_queue<Item, std::vector<Item>, std::greater<Item>> heap;
        auto seed = [&](size_t k, size_t lk, int32_t v) {
            if (v < fill[lk]) { fill[lk] = v; heap.push({ v, k }); }
        };
        for (int j = j0; j <= j1; ++j)
            for (int i = i0; i <= i1; ++i) {
                const size_t k = at(i, j);
                if (k >= pondWater.size() || pondWater[k]) continue;
                // An outlet river's water level governs its seed, not the ring/sea ground height.
                if (k < riverWater.size() && riverWater[k] && riverOutlet[k])
                    seed(k, atL(i, j), (k < water.size() && water[k] != bakedfile::kNoLevel) ? water[k] : h[k]);
                else {
                    if (i == i0 || i == i1 || j == j0 || j == j1) seed(k, atL(i, j), h[k]);
                    if (h[k] <= 0) seed(k, atL(i, j), h[k]);
                }
            }
        while (!heap.empty()) {
            const auto [v, k] = heap.top(); heap.pop();
            const int i = (int)(k % (size_t)n), j = (int)(k / (size_t)n);
            if (v != fill[atL(i, j)]) continue;
            for (int dj2 = -1; dj2 <= 1; ++dj2)
                for (int di2 = -1; di2 <= 1; ++di2) {
                    if (!di2 && !dj2) continue;
                    const int ni = i + di2, nj = j + dj2;
                    if (ni < i0 || ni > i1 || nj < j0 || nj > j1) continue;
                    const size_t m = at(ni, nj);
                    int32_t cand = std::max(v, h[m]);
                    if (m < pondWater.size() && pondWater[m] && m < pondGroup.size() && pondGroup[m] == gid
                        && m < water.size() && water[m] != bakedfile::kNoLevel)
                        cand = std::min(cand, water[m]);
                    if (cand < fill[atL(ni, nj)]) { fill[atL(ni, nj)] = cand; heap.push({ cand, m }); }
                }
        }
        for (int j = j0; j <= j1; ++j)
            for (int i = i0; i <= i1; ++i) {
                const size_t k = at(i, j);
                if (k < pondWater.size() && pondWater[k] && k < pondGroup.size() && pondGroup[k] == gid && fill[atL(i, j)] != INT32_MAX)
                    out[k] = fill[atL(i, j)];
            }
    }
    return out;
}

inline bool PondGroupTouchesBorder(const std::vector<uint8_t>& pondWater, const std::vector<int32_t>& pondGroup, int32_t gid, int n) {
    if (n <= 0) return false;
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            const size_t k = (size_t)j * (size_t)n + (size_t)i;
            if (k < pondWater.size() && pondWater[k] && k < pondGroup.size() && pondGroup[k] == gid
                && (i == 0 || j == 0 || i == n - 1 || j == n - 1)) return true;
        }
    return false;
}

inline OutGrid SampleGrid(const Result& r, int64_t x0, int64_t y0, int cell, int64_t side) {
    OutGrid o;
    const int n = (int)(side / cell) + 1;
    o.g = { (int32_t)x0, (int32_t)y0, cell, n, n };
    const size_t N = (size_t)n * n;
    o.h.resize(N); o.water.assign(N, bakedfile::kNoLevel); o.bed.resize(N); o.seq.resize(N); o.massive.resize(N);
    const Field &h = r.at("height"), &area = r.at("area"), &lake = r.at("lake"), &wet = r.fields.at("rivers25.height");
    const Field* wear = r.fields.count("weather5.wear") ? &r.fields.at("weather5.wear") : nullptr; // (the river bed's cut)
    const Field* creek = r.newest.count("creek") ? &r.at("creek") : nullptr;
    // the river on its laid course (meanders and all, layers_course.h): the area tree still runs down the old line there
    const Field* course = r.fields.count("course10.water") ? &r.fields.at("course10.water") : nullptr;
    const Field* still = r.fields.count("course10.still") ? &r.fields.at("course10.still") : nullptr;
    const Field *bed = &r.at("bed"), *gr = &r.at("granite"), *ba = &r.at("basalt"), *ka = &r.at("karst"), *sq = &r.at("seq");
    // One level for each lake (connected 25 m nodes over 0.5 m deep): the median of its nodes' levels. Node by node the
    // levels differ by metres and the water stood as tilted sheets.
    std::map<std::pair<int64_t, int64_t>, int32_t> pond;
    std::map<std::pair<int64_t, int64_t>, int32_t> pondGid;
    std::map<int32_t, int32_t> groupCount; // 25 m nodes per pond group
    std::map<int32_t, std::vector<std::pair<int64_t, int64_t>>> groupNodes; // print-only: the group's 25 m nodes (world coords), for cross-grid matching
    std::map<int32_t, bool> groupCut; // any node of the group outside the box
    {
        const int64_t i0 = x0 / 25 - 1, j0 = y0 / 25 - 1, i1 = (x0 + side) / 25 + 1, j1 = (y0 + side) / 25 + 1;
        auto deepAt = [&](int64_t i, int64_t j) { return i >= i0 && j >= j0 && i <= i1 && j <= j1 && lake.sample(i * 25, j * 25) > 500; };
        int32_t nextGid = 0;
        for (int64_t j = j0; j <= j1; ++j)
            for (int64_t i = i0; i <= i1; ++i) {
                if (!deepAt(i, j) || pond.count({ i, j })) continue;
                const int32_t gid = nextGid++;
                std::vector<std::pair<int64_t, int64_t>> q{ { i, j } };
                std::vector<int32_t> levels;
                pond[{ i, j }] = 0;
                pondGid[{ i, j }] = gid;
                for (size_t at = 0; at < q.size(); ++at) {
                    const auto [a, b] = q[at];
                    levels.push_back(wet.sample(a * 25, b * 25) + lake.sample(a * 25, b * 25));
                    for (const auto& [c, d] : { std::pair{ a - 1, b }, std::pair{ a + 1, b }, std::pair{ a, b - 1 }, std::pair{ a, b + 1 } })
                        if (deepAt(c, d) && !pond.count({ c, d })) { pond[{ c, d }] = 0; pondGid[{ c, d }] = gid; q.push_back({ c, d }); }
                }
                std::nth_element(levels.begin(), levels.begin() + levels.size() / 2, levels.end());
                for (const auto& node : q) {
                    pond[node] = levels[levels.size() / 2];
                    groupNodes[gid].push_back({ node.first * 25, node.second * 25 });
                    ++groupCount[gid];
                    if (node.first * 25 < x0 || node.first * 25 > x0 + side || node.second * 25 < y0 || node.second * 25 > y0 + side) groupCut[gid] = true;
                }
            }
    }
    const char* v = getenv("RAYLIBGAME_POND_FILL");
    const bool pondFill = v && v[0] == '1';
    std::vector<int32_t> pondLevelAt(N, bakedfile::kNoLevel), pondGroup(N, -1);
    std::vector<uint8_t> pondWater(N, 0), riverWater(N, 0);
    std::vector<int> src(N, 0); // print-only source of the level that set o.water: 1 still, 2 moved level, 3 moved stream, 4 river z+cut/2, 5 pond fill, 6 old pond rule, 7 carried, 8 join, 9 creek, 10 pond (OFF)
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            const size_t k = (size_t)j * n + i;
            const int64_t x = x0 + (int64_t)i * cell, y = y0 + (int64_t)j * cell;
            const int32_t z = h.sample(x, y);
            o.h[k] = z;
            const Column c{ bed->spline(x, y), gr->spline(x, y), ba->spline(x, y), ka->spline(x, y), sq->spline(x, y) };
            o.bed[k] = c.bed; o.seq[k] = (uint8_t)Sequences::Step(c.seq);
            const int m = Massive(c, z); // (at the ground: granite widens downwards)
            o.massive[k] = (int8_t)(m < 0 ? -1 : m + 1); // the game's RockType is the stack's + 1
            if (z <= 0) continue; // the sea is the game's own
            { // in or beside a lake and under its level: the lake's water, and no other source over it
                int32_t level = bakedfile::kNoLevel;
                int32_t gid = -1;
                const int64_t ci = (x + 12) / 25, cj = (y + 12) / 25;
                for (int v = -1; v <= 1; ++v)
                    for (int u = -1; u <= 1; ++u)
                        if (const auto it = pond.find({ ci + u, cj + v }); it != pond.end() && it->second > level) { level = it->second; gid = pondGid[{ ci + u, cj + v }]; }
                if (level != bakedfile::kNoLevel && level > z) {
                    pondLevelAt[k] = level; pondGroup[k] = gid; pondWater[k] = 1; // tracked in both modes for the pond-grid table
                    if (!pondFill) { o.water[k] = level; src[k] = 10; continue; }
                }
            }
            if (still) { const int32_t level = still->sample(x, y); if (level > z && still->at(x / still->cell, y / still->cell) > 0 && level > o.water[k]) { o.water[k] = level; src[k] = 1; } }
            if (const int64_t q = Moved().find(FloorDiv(x + 5, 10), FloorDiv(y + 5, 10)); q >= 0 && course) { // the moved reach's box
                if (const int32_t level = Moved().level[q]; level != INT32_MIN) { if (level > z && level > o.water[k]) { o.water[k] = level; src[k] = 2; } continue; }
                // side streams: the pass's own level. By the weathering's cut (below) they broke up: it follows the 25 m flow, not the channel
                if (const int32_t level = Moved().stream[q]; level != INT32_MIN) { if (level > z && level > o.water[k]) { o.water[k] = level; src[k] = 3; } continue; }
                if (Moved().water[q] >= 0) continue; // the reach left the drawn channel here
            }
            if (course ? course->sample(x, y) < 0 : area.sample(x, y) >= 2000) { // old still water half way up the bed the weathering cut
                const int32_t cut = wear ? std::max(0, -wear->sample(x, y)) : 800;
                if (cut > 300 && z + cut / 2 > o.water[k]) { o.water[k] = z + cut / 2; src[k] = 4; }
            }
        }
    // Groups whose pond-water nodes touch the grid border, worked out once over the border nodes only.
    std::set<int32_t> borderGids;
    for (int t = 0; t < n; ++t) {
        for (const size_t k : { (size_t)t, (size_t)t * (size_t)n, (size_t)(n - 1) + (size_t)t * (size_t)n, (size_t)(n - 1) * (size_t)n + (size_t)t })
            if (k < pondWater.size() && pondWater[k] && k < pondGroup.size()) borderGids.insert(pondGroup[k]);
    }
    if (pondFill) {
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
                const size_t k = (size_t)j * n + i;
                const int64_t x = x0 + (int64_t)i * cell, y = y0 + (int64_t)j * cell;
                const int64_t q = Moved().find(FloorDiv(x + 5, 10), FloorDiv(y + 5, 10));
                const bool isRiver = (course && course->sample(x, y) < 0)
                    || (q >= 0 && (Moved().level[q] != INT32_MIN || Moved().stream[q] != INT32_MIN));
                riverWater[k] = isRiver ? 1 : 0;
            }
        const std::vector<int32_t> fill = PondFillPerNode(o.h, o.water, pondWater, pondGroup, riverWater, n, std::max(1, (int)(200 / cell)));
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
                const size_t k = (size_t)j * n + i;
                if (!pondWater[k]) continue;
                const int32_t gid = pondGroup[k];
                if (groupCount[gid] >= Lakes::kNodes || groupCut[gid] || borderGids.count(gid)) {
                    if (pondLevelAt[k] > o.h[k]) { o.water[k] = pondLevelAt[k]; src[k] = 6; } // pond wins (old rule)
                } else {
                    const int32_t level = std::min(pondLevelAt[k], fill[k]);
                    if (level > o.h[k] && level > o.water[k]) { o.water[k] = level; src[k] = 5; }
                }
            }
    }
    for (int pass = 0; pass < 3; ++pass) { // carry each level a few nodes out: the ground then makes the shore, not a node's edge
        const std::vector<int32_t> was = o.water;
        for (int j = 1; j + 1 < n; ++j)
            for (int i = 1; i + 1 < n; ++i) {
                const size_t k = (size_t)j * n + i;
                if (was[k] != bakedfile::kNoLevel) continue;
                int32_t level = bakedfile::kNoLevel;
                for (size_t m : { k - 1, k + 1, k - n, k + n })
                    if (was[m] != bakedfile::kNoLevel && (level == bakedfile::kNoLevel || was[m] < level)) level = was[m];
                if (level != bakedfile::kNoLevel && o.h[k] > level - 1500) { o.water[k] = level; src[k] = 7; }
            }
    }
    // A side stream steps from node to node of 10 m, often over a corner, and the ground between can stand over the lower node's level but
    // under the upper one's: the water runs down over it. So on the line between two such nodes: the level between theirs, else the upper.
    // Ground over both levels stays dry: that is the ground's sill, not the drawing's.
    if (course && cell < 10)
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
                const size_t k = (size_t)j * n + i;
                const int64_t x = x0 + (int64_t)i * cell, y = y0 + (int64_t)j * cell, I = FloorDiv(x, 10), J = FloorDiv(y, 10), u = x - I * 10, v = y - J * 10;
                if (o.h[k] <= 0 || o.water[k] > o.h[k] || (!u && !v)) continue;
                auto join = [&](int64_t i1, int64_t j1, int64_t i2, int64_t j2, int64_t part) { // part: 0 .. 10 from the first node to the second
                    const int64_t p = Moved().find(i1, j1), q = Moved().find(i2, j2);
                    if (p < 0 || q < 0 || (Moved().stream[p] == INT32_MIN && Moved().stream[q] == INT32_MIN)) return;
                    const int32_t a = std::max(Moved().level[p], Moved().stream[p]), b = std::max(Moved().level[q], Moved().stream[q]);
                    if (a == INT32_MIN || b == INT32_MIN) return;
                    const int32_t between = (int32_t)(a + ((int64_t)b - a) * part / 10), level = between > o.h[k] ? between : std::max(a, b);
                    if (level > o.h[k] && level > o.water[k]) { o.water[k] = level; src[k] = 8; }
                };
                if (!v) join(I, J, I + 1, J, u);
                else if (!u) join(I, J, I, J + 1, v);
                else {
                    if (u == v) join(I, J, I + 1, J + 1, u);
                    if (u + v == 10) join(I + 1, J, I, J + 1, v);
                }
            }
    // the creeks under 1 km2 at their own width (layers_creek.h): a shallow film, not carried out
    if (creek && cell <= 2)
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
                const size_t k = (size_t)j * n + i;
                const int64_t x = x0 + (int64_t)i * cell, y = y0 + (int64_t)j * cell;
                if (o.water[k] == bakedfile::kNoLevel && o.h[k] > 0 && area.sample(x, y) < 1000 && creek->sample(x, y) < 0) { o.water[k] = o.h[k] + 150; src[k] = 9; }
            }
    const char* pv = getenv("RAYLIBGAME_POND_GRID");
    const bool pondGrid = pv && pv[0] == '1';
    if (pondGrid) { // print-only: reads the final grid, never mutates it
        if (!pondFill) // OFF mode: riverWater as in pass 2, read-only (course/Moved only), for the table
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i) {
                    const size_t k = (size_t)j * n + i;
                    const int64_t x = x0 + (int64_t)i * cell, y = y0 + (int64_t)j * cell;
                    const int64_t q = Moved().find(FloorDiv(x + 5, 10), FloorDiv(y + 5, 10));
                    riverWater[k] = ((course && course->sample(x, y) < 0)
                        || (q >= 0 && (Moved().level[q] != INT32_MIN || Moved().stream[q] != INT32_MIN))) ? 1 : 0;
                }
        auto wet = [&](size_t k) { return o.water[k] != bakedfile::kNoLevel && o.water[k] > o.h[k]; };
        int64_t dry100 = 0, dry500 = 0, dry1000 = 0, dry2000 = 0, dry5000 = 0, rv500 = 0, rv1000 = 0, rv2000 = 0;
        int64_t pondNodes = 0, driedNodes = 0;
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
                const size_t k = (size_t)j * n + i;
                if (!pondWater[k]) continue;
                ++pondNodes;
                if (!wet(k) && pondLevelAt[k] > o.h[k]) ++driedNodes;
                if (!wet(k)) continue;
                for (const auto& [di, dj] : { std::pair{ 1, 0 }, std::pair{ -1, 0 }, std::pair{ 0, 1 }, std::pair{ 0, -1 } }) {
                    const int ni = i + di, nj = j + dj;
                    if (ni < 0 || nj < 0 || ni >= n || nj >= n) continue;
                    const size_t m = (size_t)nj * n + ni;
                    if (wet(m)) {
                        if (riverWater[m]) {
                            const int64_t d = std::llabs((int64_t)o.water[k] - o.water[m]);
                            if (d > 500) ++rv500; if (d > 1000) ++rv1000; if (d > 2000) ++rv2000;
                        }
                    } else if (o.h[m] < o.water[k]) { // dry neighbour under the pond level
                        const int64_t d = (int64_t)o.water[k] - o.h[m]; // mm
                        if (d > 100) ++dry100; if (d > 500) ++dry500; if (d > 1000) ++dry1000; if (d > 2000) ++dry2000; if (d > 5000) ++dry5000;
                    }
                }
            }
        std::map<int32_t, int64_t> groupPondNodes, groupDried, groupWet;
        for (size_t k = 0; k < N; ++k)
            if (pondWater[k]) {
                ++groupPondNodes[pondGroup[k]];
                if (wet(k)) ++groupWet[pondGroup[k]];
                else if (pondLevelAt[k] > o.h[k]) ++groupDried[pondGroup[k]];
            }
        int64_t eligible = 0, big = 0, edgeCut = 0, vanished = 0;
        for (const auto& [gid, count] : groupCount) {
            const bool cut = groupCut.count(gid) && groupCut[gid];
            const bool border = borderGids.count(gid) != 0;
            if (cut || border) ++edgeCut;
            else if (count >= Lakes::kNodes) ++big;
            else {
                ++eligible;
                if (groupPondNodes[gid] && !groupWet[gid]) ++vanished;
            }
        }
        printf("pond grid: cell=%d x0=%lld y0=%lld side=%lld pondFill=%s\n", cell, (long long)x0, (long long)y0, (long long)side, pondFill ? "on" : "off");
        printf("pond grid: dry sides >100mm=%lld >500mm=%lld >1000mm=%lld >2000mm=%lld >5000mm=%lld\n", (long long)dry100, (long long)dry500, (long long)dry1000, (long long)dry2000, (long long)dry5000);
        printf("pond grid: pond-vs-river sides >500mm=%lld >1000mm=%lld >2000mm=%lld\n", (long long)rv500, (long long)rv1000, (long long)rv2000);
        printf("pond grid: eligible=%lld big-lake=%lld edge-cut=%lld pond-water nodes=%lld dried nodes=%lld vanished groups=%lld\n", (long long)eligible, (long long)big, (long long)edgeCut, (long long)pondNodes, (long long)driedNodes, (long long)vanished);
        if (pondFill) { // dry sides by the wet node's source (1 still, 2 moved level, 3 moved stream, 4 river, 5 fill, 6 old pond, 7 carried, 8 join, 9 creek)
            int64_t dryBySrc[11] = {}, dryBySrcPondDry[11] = {}, wetBySrc[11] = {}, dryInBySrc[11] = {}, dryOutBySrc[11] = {}, wetInBySrc[11] = {}, wetOutBySrc[11] = {};
            int64_t over1500 = 0, pondHigher = 0, riverHigher = 0;
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i) {
                    const size_t k = (size_t)j * n + i;
                    if (!wet(k)) continue;
                    const int s = src[k] < 0 || src[k] > 10 ? 0 : src[k];
                    ++wetBySrc[s];
                    if (pondWater[k]) ++wetInBySrc[s]; else ++wetOutBySrc[s];
                    for (const auto& [di, dj] : { std::pair{ 1, 0 }, std::pair{ -1, 0 }, std::pair{ 0, 1 }, std::pair{ 0, -1 } }) {
                        const int ni = i + di, nj = j + dj;
                        if (ni < 0 || nj < 0 || ni >= n || nj >= n) continue;
                        const size_t m = (size_t)nj * n + ni;
                        if (wet(m)) {
                            if (pondWater[k] && riverWater[m] && std::llabs((int64_t)o.water[k] - o.water[m]) > 500)
                                (o.water[k] > o.water[m] ? pondHigher : riverHigher)++;
                        } else if (o.h[m] < o.water[k] && (int64_t)o.water[k] - o.h[m] > 100) {
                            ++dryBySrc[s];
                            if (pondWater[m]) ++dryBySrcPondDry[s];
                            if (pondWater[k]) ++dryInBySrc[s]; else ++dryOutBySrc[s];
                            if ((int64_t)o.water[k] - o.h[m] > 1500) ++over1500;
                        }
                    }
                }
            printf("pond grid src: dry>100 by source (1 still,2 moved-level,3 moved-stream,4 river,5 fill,6 old-pond,7 carried,8 join,9 creek,10 pond-off):");
            for (int s = 0; s <= 10; ++s) printf(" %d:%lld", s, (long long)dryBySrc[s]);
            printf("\npond grid src: dry>100 by source, dry node is pond-water:");
            for (int s = 0; s <= 10; ++s) printf(" %d:%lld", s, (long long)dryBySrcPondDry[s]);
            printf("\npond grid src: wet by source:");
            for (int s = 0; s <= 10; ++s) printf(" %d:%lld", s, (long long)wetBySrc[s]);
            printf("\npond grid src: dry>100 in-pond (wet node pond-water) / out-of-pond, per source:");
            for (int s = 0; s <= 10; ++s) printf(" %d:%lld/%lld", s, (long long)dryInBySrc[s], (long long)dryOutBySrc[s]);
            printf("\npond grid src: wet in-pond / out-of-pond, per source:");
            for (int s = 0; s <= 10; ++s) printf(" %d:%lld/%lld", s, (long long)wetInBySrc[s], (long long)wetOutBySrc[s]);
            printf("\npond grid src: dry sides >1500mm=%lld pond-vs-river >500mm pond higher=%lld river higher=%lld\n", (long long)over1500, (long long)pondHigher, (long long)riverHigher);
        }
        for (const auto& [gid, count] : groupCount) {
            if (count >= Lakes::kNodes || (groupCut.count(gid) && groupCut[gid]) || borderGids.count(gid)) continue;
            // median pond level: the pond map's level for this group (25 m nodes share it per group construction, recompute median of pondLevelAt over its pond-water nodes)
            std::vector<int32_t> levels;
            for (size_t k = 0; k < N; ++k)
                if (pondWater[k] && pondGroup[k] == gid && pondLevelAt[k] != bakedfile::kNoLevel) levels.push_back(pondLevelAt[k]);
            std::sort(levels.begin(), levels.end());
            const int32_t median = levels.empty() ? bakedfile::kNoLevel : levels[levels.size() / 2];
            std::string places;
            for (const auto& p : groupNodes[gid]) { if (!places.empty()) places += ";"; places += std::to_string(p.first) + "," + std::to_string(p.second); }
            printf("pond grid: gid=%d count25m=%lld median=%d pond-water nodes=%lld dried=%lld places=%s\n", gid, (long long)count, median, (long long)groupPondNodes[gid], (long long)groupDried[gid], places.c_str());
        }
    }
    return o;
}

// (board 14135) Sides of 10 m from a river's node to a dry one over 0.1 m under the river's level: there the water would end upright.
// The moved river: its nodes by the pass, the dry ones as the pass has them, also where the level is carried out over them below. The rivers
// that stayed (course10's channel, at the level written) and the other water in the moved reach's box (`stream`: side rivers and drawn channels)
// are counted apart, and there only nodes dry in the file.
struct UprightSides {
    size_t rivers = 0, sides = 0, bad = 0; int32_t most = 0; int64_t x = 0, y = 0; // x, y: of the worst dry node, m
    void add(int32_t under, int64_t px, int64_t py) { ++sides; if (under <= 100) return; ++bad; if (under > most) { most = under; x = px; y = py; } }
};
// Sides of 10 m between two nodes wet in the file (a river's, or one its level was carried to), not both still water or sea: how far the water's level steps there (x, y: the upper node of the highest
// step, m). Counted apart from the sides to a dry node; no limit is set yet, so it only warns.
struct WaterSteps {
    static constexpr int32_t kOver[6] = { 100, 500, 1000, 2000, 5000, 10000 }; // mm
    size_t sides = 0, over[6] = {}; int32_t most = 0; int64_t x = 0, y = 0;
    void add(int32_t step, int64_t px, int64_t py) { ++sides; for (int k = 0; k < 6; ++k) over[k] += step > kOver[k]; if (step > most) { most = step; x = px; y = py; } }
};
// Which nodes at or under 0 m are the sea's: low ground as large, inside the grid, as the river pass asks of a sea (FineErosion::kPit
// nodes of 10 m). A smaller hollow is ground like any other, also at the grid's edge: the inner box cuts the one at seed 1234's river end.
inline std::vector<uint8_t> SeaNodes(const OutGrid& g) {
    const int w = g.g.w, h = g.g.h; std::vector<uint8_t> sea(g.h.size(), 0), seen(g.h.size(), 0);
    std::vector<int32_t> low;
    for (size_t k = 0; k < g.h.size(); ++k) {
        if (seen[k] || g.h[k] > 0) continue;
        low.assign(1, (int32_t)k); seen[k] = 1;
        for (size_t at = 0; at < low.size(); ++at) {
            const int x = low[at] % w, y = low[at] / w;
            for (int v = std::max(0, y - 1); v <= std::min(h - 1, y + 1); ++v)
                for (int u = std::max(0, x - 1); u <= std::min(w - 1, x + 1); ++u)
                    if (const int32_t o = v * w + u; !seen[o] && g.h[o] <= 0) { seen[o] = 1; low.push_back(o); }
        }
        if ((int64_t)low.size() * g.g.cell * g.g.cell >= (int64_t)FineErosion::kPit * 100) for (const int32_t o : low) sea[o] = 1;
    }
    return sea;
}
// steps: wet to wet; falls: those between two nodes of the moved river, its own falls, left out of steps; corner: wet to wet
// touching a node the corner rule wore down, counted on their own line, not folded into steps.
inline void CountUpright(const Result& r, const OutGrid& g, UprightSides& moved, UprightSides& stayed, UprightSides& streams, WaterSteps& steps, WaterSteps& falls, WaterSteps& ownStep, WaterSteps& oldStep, WaterSteps& otherWater) {
    const Field* course = r.fields.count("course10.water") ? &r.fields.at("course10.water") : nullptr;
    const int s = 10 / g.g.cell; if (g.g.cell > 5 || !course) return;
    enum { kDry, kMoved, kStayed, kStream, kWet };
    const std::vector<uint8_t> sea = SeaNodes(g);
    auto what = [&](int i, int j, int32_t& level) {
        const size_t k = (size_t)j * g.g.w + i; const int64_t x = g.g.x0 + (int64_t)i * g.g.cell, y = g.g.y0 + (int64_t)j * g.g.cell, q = Moved().find(x / 10, y / 10);
        level = g.water[k];
        if (g.h[k] <= 0) { if (!sea[k]) return kDry; level = 0; return kWet; }
        if (q >= 0 && Moved().level[q] != INT32_MIN) { level = Moved().level[q]; return kMoved; }
        if (q >= 0 && (Moved().stream[q] != INT32_MIN || Moved().water[q] >= 0)) return Moved().stream[q] == INT32_MIN ? kDry : level != bakedfile::kNoLevel && level > g.h[k] ? kStream : kWet;
        return course->sample(x, y) >= 0 ? kDry : level != bakedfile::kNoLevel && level > g.h[k] ? kStayed : kWet;
    };
    // The moved river's level at the nearest point of its line to the dry node, not the level of the node beside it: on a fall the
    // water really stands lower there (checked against the grid by low8, 15602). Fallback: the node's own level.
    auto nearestLevel = [&](int64_t rx, int64_t ry, int64_t dx, int64_t dy, int32_t fallback) {
        const int n = (int)Moved().lineZ.size(); if (n < 2) return fallback;
        auto proj = [&](int k, int64_t px, int64_t py, int64_t& u, int64_t& len2) {
            const int64_t vx = Moved().lineX[k + 1] - Moved().lineX[k], vy = Moved().lineY[k + 1] - Moved().lineY[k];
            len2 = std::max<int64_t>(1, vx * vx + vy * vy); u = std::clamp<int64_t>((px - Moved().lineX[k]) * vx + (py - Moved().lineY[k]) * vy, 0, len2);
        };
        auto dist2 = [&](int k, int64_t px, int64_t py) { int64_t u, len2; proj(k, px, py, u, len2);
            const int64_t qx = px - Moved().lineX[k] - (Moved().lineX[k + 1] - Moved().lineX[k]) * u / len2, qy = py - Moved().lineY[k] - (Moved().lineY[k + 1] - Moved().lineY[k]) * u / len2;
            return qx * qx + qy * qy; };
        int s0 = 0; for (int k = 1; k + 1 < n; ++k) if (dist2(k, rx, ry) < dist2(s0, rx, ry)) s0 = k;
        int best = s0; int64_t bestD = dist2(s0, dx, dy);
        for (const int dir : { -1, 1 }) { int cur = s0; while (cur + dir >= 0 && cur + dir + 1 < n && dist2(cur + dir, dx, dy) <= dist2(cur, dx, dy)) cur += dir;
            if (dist2(cur, dx, dy) < bestD) { best = cur; bestD = dist2(cur, dx, dy); } }
        int64_t u, len2; proj(best, dx, dy, u, len2);
        return (int32_t)(Moved().lineZ[best] + (int64_t)(Moved().lineZ[best + 1] - Moved().lineZ[best]) * u / len2);
    };
    for (int j = s; j + s < g.g.h; j += s) for (int i = s; i + s < g.g.w; i += s) {
        int32_t level = 0, other = 0; const int is = what(i, j, level); if (is != kMoved && is != kStayed && is != kStream) continue;
        UprightSides& to = is == kMoved ? moved : is == kStayed ? stayed : streams; ++to.rivers;
        for (const auto& [u, v] : { std::pair{ s, 0 }, std::pair{ -s, 0 }, std::pair{ 0, s }, std::pair{ 0, -s } })
            if (what(i + u, j + v, other) == kDry && (is == kMoved || other == bakedfile::kNoLevel || other <= g.h[(size_t)(j + v) * g.g.w + i + u])) {
                const int32_t z = g.h[(size_t)(j + v) * g.g.w + i + u]; // at or under 0 beside water at the sea's level: the sea's level shows there, no side
                const int32_t use = is == kMoved ? nearestLevel(g.g.x0 + (int64_t)i * g.g.cell, g.g.y0 + (int64_t)j * g.g.cell, g.g.x0 + (int64_t)(i + u) * g.g.cell, g.g.y0 + (int64_t)(j + v) * g.g.cell, level) : level;
                to.add(z <= 0 && use <= 100 ? 0 : use - z, g.g.x0 + (int64_t)(i + u) * g.g.cell, g.g.y0 + (int64_t)(j + v) * g.g.cell);
            }
    }
    // wet in the file: a node dry by the pass with a level carried over it too (the corner rule's and the carry's water)
    auto wet = [&](int is, int i, int j, int32_t level) { const size_t k = (size_t)j * g.g.w + i; return is == kMoved || is == kStayed || is == kStream || (is == kWet && g.h[k] <= 0) || (level != bakedfile::kNoLevel && level > g.h[k]); };
    for (int j = s; j + s < g.g.h; j += s) for (int i = s; i + s < g.g.w; i += s)
        for (const auto& [u, v] : { std::pair{ s, 0 }, std::pair{ 0, s } }) {
            if (i + u + s >= g.g.w || j + v + s >= g.g.h) continue;
            int32_t a = 0, b = 0; const int p = what(i, j, a), q = what(i + u, j + v, b);
            if (!wet(p, i, j, a) || !wet(q, i + u, j + v, b) || (p == kWet && q == kWet)) continue;
            const bool first = a >= b;
            auto wornAt = [&](int ii, int jj) { const int64_t qq = Moved().find((g.g.x0 + (int64_t)ii * g.g.cell) / 10, (g.g.y0 + (int64_t)jj * g.g.cell) / 10); return qq >= 0 && qq < (int64_t)Moved().worn.size() && Moved().worn[qq]; };
            const bool atCorner = wornAt(i, j) || wornAt(i + u, j + v);
            WaterSteps* cornerClass = nullptr; // board 15028: 1 the stream's own step (the other end is c or r), 2 an old step one node wider, 3 other water
            if (atCorner && !(p == kMoved && q == kMoved)) {
                auto unpack = [](int64_t v) { return std::pair<int64_t, int64_t>{ v >> 32, (int32_t)(uint32_t)v }; }; // y is stored as int32_t in the low bits: node coords can be negative
                auto highestSide = [&](int64_t nx, int64_t ny) { // highest wet-to-wet side of a 10 m node, to a node that is not worn
                    int32_t best = 0; const int ci = (int)((nx * 10 - g.g.x0) / g.g.cell), cj = (int)((ny * 10 - g.g.y0) / g.g.cell);
                    if (ci < 0 || cj < 0 || ci >= g.g.w || cj >= g.g.h) return 0;
                    int32_t la = 0; const int pa = what(ci, cj, la);
                    for (const auto& [du, dv] : { std::pair{ s, 0 }, std::pair{ -s, 0 }, std::pair{ 0, s }, std::pair{ 0, -s } }) {
                        if (ci + du < 0 || cj + dv < 0 || ci + du >= g.g.w || cj + dv >= g.g.h || wornAt(ci + du, cj + dv)) continue;
                        int32_t lb = 0; const int pb = what(ci + du, cj + dv, lb);
                        if (wet(pa, ci, cj, la) && wet(pb, ci + du, cj + dv, lb) && !(pa == kWet && pb == kWet)) best = std::max(best, std::abs(la - lb));
                    }
                    return best;
                };
                int32_t best = 0; bool noStep = false;
                for (const auto& [wi, wj, oi, oj] : { std::array{ i, j, i + u, j + v }, std::array{ i + u, j + v, i, j } }) { // both ends: own step if it is so for either
                    if (!wornAt(wi, wj)) continue;
                    const int64_t qq = Moved().find((g.g.x0 + (int64_t)wi * g.g.cell) / 10, (g.g.y0 + (int64_t)wj * g.g.cell) / 10);
                    const int64_t ox = (g.g.x0 + (int64_t)oi * g.g.cell) / 10, oy = (g.g.y0 + (int64_t)oj * g.g.cell) / 10;
                    const int64_t cv = qq >= 0 && qq < (int64_t)Moved().cornerC.size() ? Moved().cornerC[qq] : -1;
                    const int64_t rv = qq >= 0 && qq < (int64_t)Moved().cornerR.size() ? Moved().cornerR[qq] : -1;
                    if (cv == -1 || rv == -1) { noStep = true; continue; } // no step recorded for this end: not proof of the stream's own step
                    const auto cp = unpack(cv), rp = unpack(rv);
                    if ((ox == cp.first && oy == cp.second) || (ox == rp.first && oy == rp.second)) { cornerClass = &ownStep; break; }
                    best = std::max({ best, highestSide(cp.first, cp.second), highestSide(rp.first, rp.second) });
                }
                if (!cornerClass) cornerClass = noStep ? &otherWater : best >= std::abs(a - b) - 100 ? &oldStep : &otherWater;
            }
            if (const char* show = getenv("RAYLIBGAME_WET_STEPS"); show && show[0] && std::abs(a - b) > 1000) {
                printf("wet-step: upper %lld %lld, step %.2f m, kinds %d %d, heights %.2f %.2f, corner %d\n",
                       (long long)g.g.x0 + (int64_t)(first ? i : i + u) * g.g.cell, (long long)g.g.y0 + (int64_t)(first ? j : j + v) * g.g.cell,
                       std::abs(a - b) / 1000.0, p, q, g.h[(size_t)j * g.g.w + i] / 1000.0, g.h[(size_t)(j + v) * g.g.w + i + u] / 1000.0, (int)atCorner);
                if (atCorner) {
                    printf("corner-side: (%lld %lld) level %lld kind %d height %.2f worn %d, (%lld %lld) level %lld kind %d height %.2f worn %d\n",
                           (long long)g.g.x0 + (int64_t)i * g.g.cell, (long long)g.g.y0 + (int64_t)j * g.g.cell, (long long)a, (int)p, g.h[(size_t)j * g.g.w + i] / 1000.0, (int)wornAt(i, j),
                           (long long)g.g.x0 + (int64_t)(i + u) * g.g.cell, (long long)g.g.y0 + (int64_t)(j + v) * g.g.cell, (long long)b, (int)q, g.h[(size_t)(j + v) * g.g.w + i + u] / 1000.0, (int)wornAt(i + u, j + v));
                    const int wi = wornAt(i, j) ? i : i + u, wj = wornAt(i, j) ? j : j + v;
                    for (const auto& [du, dv] : { std::pair{ s, 0 }, std::pair{ -s, 0 }, std::pair{ 0, s }, std::pair{ 0, -s } }) {
                        if (wi + du < 0 || wj + dv < 0 || wi + du >= g.g.w || wj + dv >= g.g.h) continue;
                        int32_t lv = 0; const int kk = what(wi + du, wj + dv, lv);
                        printf("  worn neighbour (%lld %lld): level %lld kind %d\n",
                               (long long)g.g.x0 + (int64_t)(wi + du) * g.g.cell, (long long)g.g.y0 + (int64_t)(wj + dv) * g.g.cell, (long long)lv, (int)kk);
                    }
                }
            }
            (p == kMoved && q == kMoved ? falls : cornerClass ? *cornerClass : steps).add(std::abs(a - b), g.g.x0 + (int64_t)(first ? i : i + u) * g.g.cell, g.g.y0 + (int64_t)(first ? j : j + v) * g.g.cell);
        }
}

// The most such sides the side streams may have, by seed, river and box, as measured on 2026-12-28 (#2516). What is left is the river pass's own low
// ground (falls, flats by the sea), not the weathering's cut. Lower a number when it is cured; never raise one to get a file. -1: this box was not measured.
inline int64_t StreamCeiling(const ExportOptions& o) {
    struct Row { uint64_t seed; int64_t riverX, riverY, fineX, fineY, most; };
    // seed 7, box 9000 9000: 40, re-recorded 2026-12-30 from 37 (#2516, Planner's decision):
    // the 12-28 row was already passed by the frame join on 5c1032ed3 (39); the wear floor on
    // 2b4975cfe brings 3 new places (0.15 / 0.33 / 0.40 m) and takes 2 away (0.14 / 0.21 m).
    for (const Row& r : { Row{ 42, 17500, 17000, 17100, 18500, 163 }, { 42, 16300, 4750, 16300, 7000, 166 }, { 2024, 6025, 15575, 6420, 16550, 33 },
                          { 1234, 12720, 17620, 12720, 17000, 18 }, { 7, 10350, 6670, 9000, 9000, 40 }, { 3, 13050, 18300, 13050, 17000, 18 } })
        if (r.seed == o.seed && r.riverX == o.riverX && r.riverY == o.riverY && r.fineX == o.fineX && r.fineY == o.fineY && o.fineSide == 1800 && o.innerSide == 4000 && o.worldKm == 24) return r.most;
    return -1;
}

// Layer 7's cavities, cleaned: small patches go; a column standing alone among cavities (a pillar in front of an undercut)
// takes their cavity; a roof that no uncut ground carries (a floating piece) keeps its column whole.
inline std::vector<bakedfile::Gap> CleanGaps(const Field& lo, const Field& hi, const OutGrid& fine, std::string& log) {
    const int n = fine.g.w;
    const size_t N = (size_t)n * n;
    std::vector<int32_t> a(N, 0), b(N, 0);
    size_t raw = 0;
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            const size_t k = (size_t)j * n + i;
            const int64_t I = fine.g.x0 / 2 + i, J = fine.g.y0 / 2 + j;
            const int32_t l = lo.at(I, J), u = std::min(hi.at(I, J), fine.h[k] - 500);
            if (lo.at(I, J) != 0 && u - l >= 1000) { a[k] = l; b[k] = u; ++raw; }
        }
    auto has = [&](size_t k) { return b[k] > a[k]; };
    auto each = [&](size_t k, auto&& fn) {
        const int i = (int)(k % n), j = (int)(k / n);
        for (int v = -1; v <= 1; ++v) for (int u = -1; u <= 1; ++u)
            if ((u || v) && i + u >= 0 && j + v >= 0 && i + u < n && j + v < n) fn((size_t)(j + v) * n + i + u);
    };
    size_t pillars = 0, small = 0, floating = 0;
    for (int pass = 0; pass < 2; ++pass) {
        std::vector<int32_t> a2 = a, b2 = b;
        for (size_t k = 0; k < N; ++k) {
            if (has(k)) continue;
            int c = 0; int64_t sl = 0, su = 0;
            each(k, [&](size_t o) { if (has(o)) { ++c; sl += a[o]; su += b[o]; } });
            if (c < 5) continue;
            const int32_t l = (int32_t)(sl / c), u = std::min((int32_t)(su / c), fine.h[k] - 500);
            if (u - l >= 1000) { a2[k] = l; b2[k] = u; ++pillars; }
        }
        a.swap(a2); b.swap(b2);
    }
    std::vector<int32_t> mark(N, 0), q;
    for (size_t k = 0; k < N; ++k) { // patches under 6 columns
        if (!has(k) || mark[k]) continue;
        q.assign(1, (int32_t)k); mark[k] = 1;
        for (size_t at = 0; at < q.size(); ++at) each(q[at], [&](size_t o) { if (has(o) && !mark[o]) { mark[o] = 1; q.push_back((int32_t)o); } });
        if (q.size() < 6) for (int32_t o : q) { a[o] = b[o] = 0; ++small; }
    }
    // a roof is carried where it meets, sideways, ground without a cavity or a carried roof at its height
    std::vector<uint8_t> held(N, 0);
    q.clear();
    for (size_t k = 0; k < N; ++k) if (!has(k)) { held[k] = 1; q.push_back((int32_t)k); }
    for (size_t at = 0; at < q.size(); ++at) {
        const size_t c = q[at];
        each(c, [&](size_t o) {
            if (held[o] || !has(o)) return;
            const int32_t roofLow = b[o], roofTop = fine.h[o];
            const int32_t top = fine.h[c], bottom = has(c) ? b[c] : INT32_MIN;
            if (top > roofLow && bottom < roofTop) { held[o] = 1; q.push_back((int32_t)o); }
        });
    }
    std::vector<bakedfile::Gap> out;
    size_t tall = 0;
    for (size_t k = 0; k < N; ++k) {
        if (!has(k)) continue;
        if (!held[k]) { ++floating; continue; }
        tall += b[k] - a[k] >= 2000;
        out.push_back({ (int32_t)(k % n), (int32_t)(k / n), a[k], b[k] });
    }
    char line[256];
    snprintf(line, sizeof line, "export: cavities %zu columns from layer 7; +%zu pillar columns opened, -%zu in small patches, -%zu under floating roofs; %zu kept, %zu at least 2 m high\n",
             raw, pillars, small, floating, out.size(), tall);
    log += line;
    return out;
}

// (#2516) The passage's form is baked, not made at load: 0.5 m samples of its air and of the loose rock at its mouth.
inline double Lattice(int x, int y, int z) { // 0 .. 1
    uint32_t h = (uint32_t)x * 0x8DA6B343u ^ (uint32_t)y * 0xD8163841u ^ (uint32_t)z * 0xCB1AB31Fu;
    h = (h ^ (h >> 15)) * 0x2C1B3C6Du; h = (h ^ (h >> 12)) * 0x297A2D39u;
    return (h ^ (h >> 15)) / 4294967295.0;
}
inline double Noise(double x, double y, double z) { // -1 .. 1, one cell per unit
    const int i = (int)std::floor(x), j = (int)std::floor(y), k = (int)std::floor(z);
    auto ease = [](double t) { return t * t * (3 - 2 * t); };
    const double tx = ease(x - i), ty = ease(y - j), tz = ease(z - k);
    double v = 0;
    for (int c = 0; c < 8; ++c)
        v += Lattice(i + (c & 1), j + ((c >> 1) & 1), k + (c >> 2)) * ((c & 1) ? tx : 1 - tx) * (((c >> 1) & 1) ? ty : 1 - ty) * ((c >> 2) ? tz : 1 - tz);
    return 2 * v - 1;
}
// How wide the passage is in the bed at height z of the fine grid's column: wide in soft and soluble rock, narrow (a ledge)
// at the hard beds. Game RockType numbers for the massive rocks.
inline double BedWidth(const OutGrid& fine, double x, double y, double z) {
    const int n = fine.g.w;
    const size_t k = (size_t)std::clamp((int)std::lround((y - fine.g.y0) / fine.g.cell), 0, fine.g.h - 1) * n
                     + std::clamp((int)std::lround((x - fine.g.x0) / fine.g.cell), 0, n - 1);
    static const double massive[7] = { 1.3, 0.8, 0.8, 0.95, 1.25, 1.0, 1.15 };
    if (fine.massive[k] >= 0) return massive[fine.massive[k] % 7];
    const int64_t tall = (int64_t)Sequences::TALL * 1000, at = (int64_t)(z * 1000) - fine.bed[k];
    const int hard = Beds().hard[std::min<int>(fine.seq[k], Sequences::STEPS - 1)][(at - FloorDiv(at, tall) * tall) / 1000];
    return std::clamp(1.45 - hard * 0.0008, 0.7, 1.35);
}

struct RoutePoint { double x, y, z, s, w, h; }; // z: the floor; w, h: the passage's width and height here
inline std::vector<bakedfile::Brick> BakeBricks(const std::vector<RoutePoint>& route, double mouthS, const OutGrid& fine,
                                                const Field& h, std::string& log) {
    constexpr double step = bakedfile::kBrickStep;
    struct Cell { float air, solid; };
    std::map<std::tuple<int, int, int>, std::vector<Cell>> bricks;
    auto node = [&](int u, int v, int w) -> Cell& {
        auto& b = bricks[{ u >> 3, v >> 3, w >> 3 }];
        if (b.empty()) b.assign(512, { -8.0f, -8.0f });
        return b[((w & 7) * 8 + (v & 7)) * 8 + (u & 7)];
    };
    auto ground = [&](double x, double y) { return h.sample((int64_t)std::lround(x), (int64_t)std::lround(y)) / 1000.0; };
    // the air: the union of the cross-sections along the route
    for (const RoutePoint& p : route) {
        const double reach = p.w * 0.5 * 1.35 + 3.0;
        const double mouth = std::max(0.0, 1.0 - std::abs(p.s - mouthS) / 9.0);
        for (int w = (int)std::floor((p.z - 2) / step); w <= (int)std::ceil((p.z + p.h + 2.5) / step); ++w) {
            const double z = w * step, up = z - p.z;
            // the column's beds, and bedding planes a metre or two apart inside a thick one: ledges
            const double wide = BedWidth(fine, p.x, p.y, z) * (1 + 0.45 * Noise(z / 1.3, p.x / 40, p.y / 40));
            const double a = std::clamp(p.w * 0.5 * wide, 1.0, 3.3) + 2.0 * mouth, top = p.h - 0.42 * p.h;
            for (int v = (int)std::floor((p.y - reach) / step); v <= (int)std::ceil((p.y + reach) / step); ++v)
                for (int u = (int)std::floor((p.x - reach) / step); u <= (int)std::ceil((p.x + reach) / step); ++u) {
                    const double lat = std::hypot(u * step - p.x, v * step - p.y), rise = up - 0.42 * p.h;
                    const double q = std::hypot(lat / a, rise / (rise > 0 ? top : 0.42 * p.h + 0.7));
                    const float d = (float)((1 - q) * std::min(a, top));
                    if (d < -3.0f) continue;
                    Cell& c = node(u, v, w);
                    // rubble on the floor and an old stream bed winding across it
                    const double x = u * step, y = v * step;
                    const double bed = 0.4 * Noise(p.s / 17.0, 3.3, 0.5), across = (x - p.x) * 0.71 + (y - p.y) * 0.71;
                    const double floor = 0.16 * Noise(x / 1.3, y / 1.3, 7.7) + 0.08 - 0.35 * std::max(0.0, 1 - std::abs(across - bed * a) / 0.9);
                    // uneven walls: 2.2 m and 1.1 m forms, rougher at the mouth
                    double rough = 0.9 * Noise(x / 2.2, y / 2.2, z / 2.2) + 0.45 * Noise(x / 1.2, y / 1.2, z / 1.2 + 31);
                    rough += mouth * 2.6 * Noise(x / 2.8 + 11, y / 2.8, z / 2.8);
                    float air = (float)std::min(d + rough, up - floor);
                    if (lat <= 0.8 && up > 0.45 && up < 2.3) air = std::max(air, 0.6f); // a body always fits
                    c.air = std::max(c.air, air);
                }
        }
    }
    // fallen blocks round the mouth, partly sunk into the slope, none in the walking line
    struct Block { double x, y, z, hx, hy, hz, turn; };
    std::vector<Block> blocks;
    for (int k = 0; k < 400 && blocks.size() < 18; ++k) {
        const double s = mouthS - 11 + 13 * Lattice(k, 1, 91);
        size_t i = 0;
        while (i + 1 < route.size() && route[i].s < s) ++i;
        const RoutePoint &p = route[i], &q = route[std::min(i + 1, route.size() - 1)], &o = route[i ? i - 1 : 0];
        const double dx = q.x - o.x, dy = q.y - o.y, dl = std::max(0.01, std::hypot(dx, dy));
        const double size = 0.45 + 0.85 * Lattice(k, 2, 91), side = Lattice(k, 3, 91) < 0.5 ? -1 : 1;
        const double off = side * (1.3 + size + 2.2 * Lattice(k, 4, 91));
        Block b{ p.x - dy / dl * off, p.y + dx / dl * off, 0, size, size * (0.6 + 0.6 * Lattice(k, 5, 91)), size * (0.45 + 0.4 * Lattice(k, 6, 91)), 3.14159 * Lattice(k, 7, 91) };
        // It rests on the lowest ground under it: held at the floor's height over a slope that falls away, it hung in the air.
        const double r0 = std::max(b.hx, b.hy);
        double low = ground(b.x, b.y);
        for (const auto& [u, v] : { std::pair{ -r0, -r0 }, std::pair{ r0, -r0 }, std::pair{ -r0, r0 }, std::pair{ r0, r0 } })
            low = std::min(low, ground(b.x + u, b.y + v));
        if (low < p.z - 2.5 || low > p.z + 1.2) continue; // not on the opening's lip or the slope beside it
        b.z = low + b.hz * 0.35;
        blocks.push_back(b);
        const double r = std::max(b.hx, b.hy) * 1.5 + 1;
        for (int w = (int)std::floor((b.z - b.hz - 1) / step); w <= (int)std::ceil((b.z + b.hz + 1) / step); ++w)
            for (int v = (int)std::floor((b.y - r) / step); v <= (int)std::ceil((b.y + r) / step); ++v)
                for (int u = (int)std::floor((b.x - r) / step); u <= (int)std::ceil((b.x + r) / step); ++u) {
                    const double x = u * step - b.x, y = v * step - b.y, z = w * step - b.z;
                    const double a = x * std::cos(b.turn) + y * std::sin(b.turn), c = y * std::cos(b.turn) - x * std::sin(b.turn);
                    const double d = std::min({ b.hx - std::abs(a), b.hy - std::abs(c), b.hz - std::abs(z + 0.25 * a) })
                                     + 0.25 * Noise(u * step / 0.9, v * step / 0.9, w * step / 0.9);
                    if (d < -1.5) continue;
                    node(u, v, w).solid = std::max(node(u, v, w).solid, (float)d);
                }
    }
    for (const RoutePoint& p : route) // the walking line stays free of them
        for (int w = (int)std::ceil((p.z + 0.45) / step); w * step < p.z + 2.6; ++w)
            for (int v = (int)std::floor((p.y - 1.2) / step); v <= (int)std::ceil((p.y + 1.2) / step); ++v)
                for (int u = (int)std::floor((p.x - 1.2) / step); u <= (int)std::ceil((p.x + 1.2) / step); ++u)
                    if (std::hypot(u * step - p.x, v * step - p.y) <= 1.2) node(u, v, w).solid = -8.0f;
    std::vector<bakedfile::Brick> out;
    auto pack = [](float v) { return (int8_t)std::clamp((int)std::lround(v * 16), -127, 127); };
    for (const auto& [at, cells] : bricks) {
        bool any = false;
        for (const Cell& c : cells) any |= c.air > -2.0f || c.solid > -1.0f;
        if (!any) continue;
        bakedfile::Brick b{};
        std::tie(b.x, b.y, b.z) = at;
        for (int k = 0; k < 512; ++k) { b.air[k] = pack(cells[k].air); b.solid[k] = pack(cells[k].solid); }
        out.push_back(b);
    }
    char line[160];
    snprintf(line, sizeof line, "export: passage detail: %zu bricks of 4 m (0.5 m samples, %.1f MB), %zu fallen blocks at the mouth\n",
             out.size(), out.size() * sizeof(bakedfile::Brick) / 1048576.0, blocks.size());
    log += line;
    return out;
}

// One walkable tube from a spring to an entrance on a steep face, led along layer 5's passage flags where it can be.
struct Passage { std::vector<bakedfile::Segment> segs; std::vector<bakedfile::Point> points; std::vector<bakedfile::Brick> bricks; };
inline bakedfile::Point MakePoint(const char* name, double x, double y, double z, double lx, double ly, double lz) {
    bakedfile::Point p{};
    snprintf(p.name, sizeof p.name, "%s", name);
    p.x = (float)x; p.y = (float)y; p.z = (float)z; p.lx = (float)lx; p.ly = (float)ly; p.lz = (float)lz;
    return p;
}
inline Passage JoinPassage(const Result& r, const Field& h, const ExportOptions& o, const OutGrid& fine, std::string& log) {
    Passage out;
    const Field &spring = r.at("spring"), &cavez = r.at("cavez"), &caver = r.at("caver"), &area = r.at("area");
    const int64_t half = o.fineSide / 2 - 50, C = 25;
    const int64_t i0 = (o.fineX - half) / C, j0 = (o.fineY - half) / C;
    const int n = (int)(2 * half / C) + 1;
    const size_t N = (size_t)n * n;
    auto X = [&](size_t k) { return (i0 + (int64_t)(k % n)) * C; };
    auto Y = [&](size_t k) { return (j0 + (int64_t)(k / n)) * C; };
    std::vector<double> z(N); std::vector<uint8_t> flag(N), steep(N), isSpring(N);
    for (size_t k = 0; k < N; ++k) {
        z[k] = h.sample(X(k), Y(k)) / 1000.0;
        flag[k] = caver.at(X(k) / C, Y(k) / C) > 0;
        isSpring[k] = spring.at(X(k) / C, Y(k) / C) > 0;
        const double gx = (h.sample(X(k) + 10, Y(k)) - h.sample(X(k) - 10, Y(k))) / 20000.0, gy = (h.sample(X(k), Y(k) + 10) - h.sample(X(k), Y(k) - 10)) / 20000.0;
        steep[k] = std::hypot(gx, gy) > 0.7;
    }
    { // where layer 5 has springs, for choosing a walk
        std::string at; int count = 0;
        for (int64_t y = 2000; y <= o.worldKm * 1000 - 2000; y += C)
            for (int64_t x = 2000; x <= o.worldKm * 1000 - 2000; x += C)
                if (spring.at(x / C, y / C) > 0 && ++count <= 300) { char t[32]; snprintf(t, sizeof t, " %lld,%lld", (long long)x, (long long)y); at += t; }
        log += "export: " + std::to_string(count) + " springs:" + at + "\n";
    }
    std::vector<size_t> springs;
    for (size_t k = 0; k < N; ++k) if (isSpring[k] && z[k] > 1) springs.push_back(k);
    bool ruled = false;
    if (springs.empty()) { // no spring of layer 5 here: the lowest dry node beside a river stands for one (reported)
        size_t best = N; double low = 1e18;
        for (size_t k = 0; k < N; ++k) if (z[k] > 1 && area.sample(X(k), Y(k)) >= 500 && z[k] < low) { low = z[k]; best = k; }
        if (best < N) { springs.push_back(best); ruled = true; }
    }
    // the best pair: from each spring a least-cost tree (flagged nodes cheap), then the entrance on a face with the most flags
    double bestScore = -1e18; std::vector<size_t> bestPath;
    for (size_t s : springs) {
        std::vector<double> cost(N, 1e18); std::vector<size_t> from(N, N);
        std::priority_queue<std::pair<double, size_t>, std::vector<std::pair<double, size_t>>, std::greater<>> q;
        cost[s] = 0; q.push({ 0, s });
        while (!q.empty()) {
            const auto [c, k] = q.top(); q.pop();
            if (c > cost[k]) continue;
            const int i = (int)(k % n), j = (int)(k / n);
            for (int v = -1; v <= 1; ++v) for (int u = -1; u <= 1; ++u) {
                if ((!u && !v) || i + u < 0 || j + v < 0 || i + u >= n || j + v >= n) continue;
                const size_t m = (size_t)(j + v) * n + i + u;
                const double step = (u && v ? 1.414 : 1.0) * (flag[m] ? 1.0 : 6.0) * (z[m] < z[s] + 4 ? 8.0 : 1.0);
                if (c + step < cost[m]) { cost[m] = c + step; from[m] = k; q.push({ c + step, m }); }
            }
        }
        for (size_t e = 0; e < N; ++e) {
            if (!steep[e] || cost[e] > 1e17 || z[e] < z[s] + 1) continue;
            std::vector<size_t> path;
            for (size_t k = e; k != N; k = from[k]) path.push_back(k); // entrance .. spring
            const double len = (path.size() - 1) * (double)C;
            if (len < 120 || len > 700 || (z[e] - z[s]) / len > 0.3) continue;
            const size_t in = path[1];
            if (z[in] < z[e] + 5) continue; // the tube must go INTO the face there
            size_t flagged = 0, thin = 0;
            for (size_t i = 1; i + 1 < path.size(); ++i) {
                flagged += flag[path[i]];
                const double fl = z[e] + (z[s] - z[e]) * i / (path.size() - 1);
                thin += z[path[i]] < fl + 6;
            }
            const double score = 2.0 * flagged / path.size() - 2.0 * thin / path.size() - std::abs(len - 250) / 1000;
            if (score > bestScore) { bestScore = score; bestPath = path; }
        }
    }
    if (bestPath.empty()) { log += "export: NO PASSAGE: no spring and steep face in the fine box can be joined\n"; return out; }
    // floor: an even grade from the entrance to the spring, kept under the ground, never steeper than 1 in 2
    struct V { double x, y, z, r; };
    std::vector<V> v;
    const size_t P = bestPath.size();
    size_t flagged = 0;
    for (size_t i = 0; i < P; ++i) {
        const size_t k = bestPath[i];
        double fl = z[bestPath[0]] + (z[bestPath[P - 1]] - z[bestPath[0]]) * i / (P - 1);
        if (i > 0 && i + 1 < P) fl = std::min(fl, z[k] - 5.5);
        flagged += flag[k];
        const double rad = flag[k] ? std::min(4.0, std::max(2.0, caver.at(X(k) / C, Y(k) / C) / 1000.0)) : 2.0;
        v.push_back({ (double)X(k), (double)Y(k), fl - 0.3, rad });
    }
    for (size_t i = 2; i < P; ++i) v[i - 1].z = std::clamp(v[i - 1].z, v[i - 2].z - 0.5 * C, v[i - 2].z + 0.5 * C);
    for (int pass = 0; pass < 2; ++pass) { // Chaikin: no 45 degree corners
        std::vector<V> w{ v.front() };
        for (size_t i = 0; i + 1 < v.size(); ++i)
            for (double t : { 0.25, 0.75 })
                w.push_back({ v[i].x + (v[i + 1].x - v[i].x) * t, v[i].y + (v[i + 1].y - v[i].y) * t, v[i].z + (v[i + 1].z - v[i].z) * t, v[i].r + (v[i + 1].r - v[i].r) * t });
        w.push_back(v.back());
        v.swap(w);
    }
    // 8 m out of the face and past the spring, level, so both ends are open
    auto beyond = [](const V& a, const V& b) { const double d = std::max(1.0, std::hypot(a.x - b.x, a.y - b.y)); return V{ a.x + (a.x - b.x) / d * 8, a.y + (a.y - b.y) / d * 8, a.z, a.r }; };
    v.insert(v.begin(), beyond(v[0], v[1]));
    v.push_back(beyond(v[v.size() - 1], v[v.size() - 2]));
    // every 0.5 m, with bends, its width and height, and one widening
    double total = 0;
    for (size_t i = 0; i + 1 < v.size(); ++i) total += std::hypot(v[i + 1].x - v[i].x, v[i + 1].y - v[i].y);
    std::vector<RoutePoint> route;
    double done = 0;
    for (size_t i = 0; i + 1 < v.size(); ++i) {
        const double dx = v[i + 1].x - v[i].x, dy = v[i + 1].y - v[i].y, len = std::hypot(dx, dy);
        if (len < 1e-6) continue;
        for (double at = route.empty() ? 0.0 : std::ceil(done * 2) / 2 - done; at < len; at += 0.5) {
            const double t = at / len, sAt = done + at;
            const double taper = std::clamp((std::min(sAt, total - sAt) - 10.0) / 30.0, 0.0, 1.0);
            const double bend = taper * 6.0 * std::sin(sAt * 6.28319 / 120.0 + 1.0);
            const double wide = std::exp(-std::pow((sAt - 0.55 * total) / 9.0, 2));
            const double w = std::min(6.0, 3.3 + 1.3 * Noise(sAt / 17.0, 0.5, 0.5) + 2.2 * wide);
            const double high = std::min(5.5, 3.2 + 1.0 * Noise(sAt / 23.0, 9.5, 0.5) + 1.0 * wide);
            route.push_back({ v[i].x + dx * t - dy / len * bend, v[i].y + dy * t + dx / len * bend, v[i].z + (v[i + 1].z - v[i].z) * t, sAt, w, high });
        }
        done += len;
    }
    double length = 0, cover = 0, narrow = 9, broad = 0; size_t open = 0;
    double mouthS = -1;
    for (const RoutePoint& p : route) {
        const double c = h.sample((int64_t)p.x, (int64_t)p.y) / 1000.0 - p.z;
        cover += c; open += c < p.h; narrow = std::min(narrow, p.w); broad = std::max(broad, p.w);
        if (mouthS < 0 && c > 2.5) mouthS = p.s;
    }
    for (size_t i = 0; i + 8 < route.size() + 7; i += 8) { // the route, every 4 m
        const RoutePoint &a = route[i], &b = route[std::min(i + 8, route.size() - 1)];
        if (&a == &b) break;
        out.segs.push_back({ (float)a.x, (float)a.y, (float)a.z, (float)b.x, (float)b.y, (float)b.z, 1.0f });
        length += std::hypot(b.x - a.x, b.y - a.y);
    }
    out.bricks = BakeBricks(route, std::max(0.0, mouthS), fine, h, log);
    auto near = [&](double sAt) -> const RoutePoint& { size_t i = 0; while (i + 1 < route.size() && route[i].s < sAt) ++i; return route[i]; };
    const double end = route.back().s, m = std::max(0.0, mouthS);
    const RoutePoint &e = near(m), &in = near(m + 12), &outOf = near(m - 12), &sp = near(end - 9), &sIn = near(end - 25), &mid = near(0.55 * end - 14), &midN = near(0.55 * end);
    auto stand = [&](double x, double y) { return std::max(e.z, h.sample((int64_t)x, (int64_t)y) / 1000.0) + 0.3; };
    out.points.push_back(MakePoint("entrance", outOf.x, outOf.y, stand(outOf.x, outOf.y), e.x, e.y, e.z + 1.8));
    out.points.push_back(MakePoint("mouth", route[(size_t)std::max(0.0, (m - 5) * 2)].x, route[(size_t)std::max(0.0, (m - 5) * 2)].y, near(m - 5).z + 0.1, in.x, in.y, in.z + 1.6));
    out.points.push_back(MakePoint("passage", mid.x, mid.y, mid.z + 0.1, midN.x, midN.y, midN.z + 1.6));
    out.points.push_back(MakePoint("spring", sp.x, sp.y, sp.z + 0.1, sIn.x, sIn.y, sIn.z + 1.6));
    char line[320];
    snprintf(line, sizeof line, "export: passage %.0f m, %.1f-%.1f m wide (times the bed's factor); %zu of %zu route nodes flagged by layer 5, the rest joined by rule; entrance placed by rule on a steep face at %.0f %.0f (%.0f m); spring at %.0f %.0f (%.0f m, %s); mean rock cover %.0f m, %.0f m of it open to the sky\n",
             length, narrow, broad, flagged, P, e.x, e.y, e.z, sp.x, sp.y, sp.z, ruled ? "BY RULE: layer 5 has none here" : "layer 5's", cover / route.size(), open * 0.5);
    log += line;
    return out;
}

// (#2516) stacksim --find-window: which 4 km window of a world has a long river, a fall, a lake and steep hills near each
// other. Reads the 25 m run only (the export's first run); prints the best windows with where each thing is.
inline bool FindWindows(const ExportOptions& o) {
    ExtraOn().ice = ExtraOn().under = ExtraOn().weather = true;
    ExtraOn().rock3d = ExtraOn().fine = ExtraOn().creek = false;
    const int64_t world = o.worldKm * 1000;
    Config c;
    c.world = c.area = { 0, 0, world, world };
    c.seed = o.seed; c.threads = o.threads;
    const Result r = Run(ThinStack(), c);
    if (!r.ok) { printf("find: %s\n", r.error.c_str()); return false; }
    const Field &h = r.at("height"), &area = r.at("area"), &lake = r.at("lake");
    const int n = (int)(world / 25) + 1;
    const size_t N = (size_t)n * n;
    std::vector<int32_t> z(N), a(N), deep(N), drop(N, 0);
    std::vector<uint8_t> steep(N, 0);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            const size_t k = (size_t)j * n + i;
            z[k] = h.sample(i * 25, j * 25); a[k] = area.at(i, j); deep[k] = lake.sample(i * 25, j * 25);
        }
    for (int j = 4; j < n - 4; ++j)
        for (int i = 4; i < n - 4; ++i) {
            const size_t k = (size_t)j * n + i;
            steep[k] = std::hypot(z[k + 1] - z[k - 1], z[k + n] - z[k - n]) / 50000.0 > 0.7;
            if (a[k] < 2000 || z[k] <= 0 || deep[k] > 500) continue;
            for (int v = -4; v <= 4; ++v)
                for (int u = -4; u <= 4; ++u) { // down the river, within 100 m
                    const size_t m = k + (int64_t)v * n + u;
                    if (u * u + v * v <= 16 && a[m] >= a[k]) drop[k] = std::max(drop[k], z[k] - z[m]);
                }
        }
    // lakes: connected nodes over 1 m deep above the sea
    struct Lake { int i, j, nodes; int32_t depth; };
    std::vector<Lake> lakes;
    std::vector<uint8_t> seen(N, 0);
    for (size_t s = 0; s < N; ++s) {
        if (seen[s] || deep[s] <= 1000 || z[s] <= 0) continue;
        std::vector<size_t> q{ s }; seen[s] = 1;
        int64_t si = 0, sj = 0; int32_t most = 0;
        for (size_t at = 0; at < q.size(); ++at) {
            const size_t k = q[at];
            si += k % n; sj += k / n; most = std::max(most, deep[k]);
            for (int64_t m : { (int64_t)k - 1, (int64_t)k + 1, (int64_t)k - n, (int64_t)k + n })
                if (m >= 0 && m < (int64_t)N && !seen[m] && deep[m] > 1000 && z[m] > 0) { seen[m] = 1; q.push_back((size_t)m); }
        }
        if (q.size() >= 8) lakes.push_back({ (int)(si / (int64_t)q.size()), (int)(sj / (int64_t)q.size()), (int)q.size(), most });
    }
    struct Win { double score; int x, y; int64_t river; int32_t fall; int fx, fy; Lake lake; double steep, relief; int apart; };
    std::vector<Win> wins;
    const int W = 160; // 4 km
    for (int y = 40; y + W < n - 40; y += 20)
        for (int x = 40; x + W < n - 40; x += 20) {
            Win w{ 0, x * 25, y * 25, 0, 0, 0, 0, {}, 0, 0, 0 };
            int64_t st = 0, sea = 0; int32_t lo = INT32_MAX, hi = INT32_MIN;
            for (int j = y; j < y + W; ++j)
                for (int i = x; i < x + W; ++i) {
                    const size_t k = (size_t)j * n + i;
                    st += steep[k]; sea += z[k] <= 0; lo = std::min(lo, z[k]); hi = std::max(hi, z[k]);
                    w.river += a[k] >= 5000 && z[k] > 0;
                }
            if (w.river * 25 < 3000 || sea > W * W / 10) continue;
            // a lake and a fall close together, both 300 m inside the window
            auto in = [&](int i, int j) { return i >= x + 12 && i < x + W - 12 && j >= y + 12 && j < y + W - 12; };
            double pair = -1e18;
            for (const Lake& l : lakes) {
                if (!in(l.i, l.j)) continue;
                for (int j = std::max(y + 12, l.j - 48); j < std::min(y + W - 12, l.j + 48); ++j)
                    for (int i = std::max(x + 12, l.i - 48); i < std::min(x + W - 12, l.i + 48); ++i) {
                        const size_t k = (size_t)j * n + i;
                        if (drop[k] < 12000) continue;
                        const double apart = std::hypot(i - l.i, j - l.j) * 25;
                        const double v = std::min(1.0, drop[k] / 40000.0) + std::min(1.0, l.nodes / 60.0) + (a[k] >= 5000 ? 1.0 : 0.0) - apart / 2000;
                        if (v > pair) { pair = v; w.fall = drop[k]; w.fx = i * 25; w.fy = j * 25; w.lake = l; w.apart = (int)apart; }
                    }
            }
            if (pair < -1e17) continue;
            w.steep = (double)st / (W * W); w.relief = (hi - lo) / 1000.0;
            w.score = pair + std::min(1.0, w.river * 25 / 6000.0) + std::min(1.0, w.steep / 0.2);
            wins.push_back(w);
        }
    std::sort(wins.begin(), wins.end(), [](const Win& p, const Win& q) { return p.score > q.score; });
    printf("find: seed %llu: %zu lakes, %zu windows\n", (unsigned long long)o.seed, lakes.size(), wins.size());
    std::vector<Win> shown;
    for (const Win& w : wins) {
        bool apart = true;
        for (const Win& s : shown) apart &= std::hypot(w.x - s.x, w.y - s.y) > 3000;
        if (!apart) continue;
        printf("find: seed %llu score %.2f window %d %d river %lld m, fall %.0f m in 100 m at %d %d, lake %.2f ha %.1f m deep at %d %d (%d m apart), steep %.0f%%, relief %.0f m\n",
               (unsigned long long)o.seed, w.score, w.x, w.y, (long long)(w.river * 25), w.fall / 1000.0, w.fx, w.fy, w.lake.nodes * 625 / 10000.0, w.lake.depth / 1000.0,
               w.lake.i * 25, w.lake.j * 25, w.apart, 100 * w.steep, w.relief);
        shown.push_back(w);
        if (shown.size() >= 3) break;
    }
    return true;
}

// The walk (--export-walk): from the river's bank to the fall, the lake and the highest ground near both, as places
// "valley" (the start), "steep" (the steep reach: still water, no fall yet), "lake", "hill" and route points "w000".. every 12 m, laid on the fine grid by a least-cost
// search (gentle ground, out of the water).
inline void Walk(const ExportOptions& o, const OutGrid& fine, std::vector<bakedfile::Point>& points, std::string& log) {
    const int n = (fine.g.w - 1) / 2 + 1; // 4 m nodes
    const size_t N = (size_t)n * n;
    const double x0 = fine.g.x0, y0 = fine.g.y0;
    std::vector<double> z(N), wet(N, 0);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            const size_t k = (size_t)j * n + i, f = (size_t)(2 * j) * fine.g.w + 2 * i;
            z[k] = fine.h[f] / 1000.0;
            // the game reads a level from any wet corner: the highest within 4 m over this ground is what a player meets
            for (int v = -2; v <= 2; ++v)
                for (int u = -2; u <= 2; ++u) {
                    const int a = 2 * i + u, b = 2 * j + v;
                    if (a < 0 || b < 0 || a >= fine.g.w || b >= fine.g.h) continue;
                    const int32_t level = fine.water[(size_t)b * fine.g.w + a];
                    if (level != bakedfile::kNoLevel && level > fine.h[f] - 300) wet[k] = std::max(wet[k], std::max(0.1, (level - fine.h[f]) / 1000.0));
                }
        }
    auto X = [&](size_t k) { return x0 + 4.0 * (k % n); };
    auto Y = [&](size_t k) { return y0 + 4.0 * (k / n); };
    auto search = [&](size_t from, std::vector<double>& cost, std::vector<size_t>& back) {
        cost.assign(N, 1e18); back.assign(N, N);
        std::priority_queue<std::pair<double, size_t>, std::vector<std::pair<double, size_t>>, std::greater<>> q;
        cost[from] = 0; q.push({ 0, from });
        while (!q.empty()) {
            const auto [c, k] = q.top(); q.pop();
            if (c > cost[k]) continue;
            const int i = (int)(k % n), j = (int)(k / n);
            for (int v = -1; v <= 1; ++v) for (int u = -1; u <= 1; ++u) {
                if ((!u && !v) || i + u < 2 || j + v < 2 || i + u >= n - 2 || j + v >= n - 2) continue;
                const size_t m = (size_t)(j + v) * n + i + u;
                const double ds = (u && v ? 5.66 : 4.0), g = std::abs(z[m] - z[k]) / ds;
                const double gx = (z[m + 1] - z[m - 1]) / 8, gy = (z[m + n] - z[m - n]) / 8, side = std::hypot(gx, gy);
                if (g > 1.0) continue;
                const double step = ds * (1 + 10 * g * g + (side > 0.7 ? 8 * (side - 0.7) : 0.0)) * (wet[m] > 0.8 ? 60.0 : wet[m] > 0 ? 8.0 : 1.0);
                if (c + step < cost[m]) { cost[m] = c + step; back[m] = k; q.push({ c + step, m }); }
            }
        }
    };
    // a dry node between r0 and r1 m of (px, py) that `score` likes best and that the walk reaches from `from`
    auto stand = [&](size_t from, double px, double py, double r0, double r1, auto&& score) {
        std::vector<double> cost; std::vector<size_t> back;
        search(from, cost, back);
        size_t best = N; double most = -1e18;
        for (size_t k = 0; k < N; ++k) {
            const double d = std::hypot(X(k) - px, Y(k) - py);
            if (d < r0 || d > r1 || wet[k] > 0 || cost[k] > 1e17) continue;
            const double v = score(k, d) - cost[k] / 2000;
            if (v > most) { most = v; best = k; }
        }
        return best;
    };
    auto ground = [&](double x, double y) {
        const int i = std::clamp((int)std::lround((x - x0) / 4), 0, n - 1), j = std::clamp((int)std::lround((y - y0) / 4), 0, n - 1);
        return z[(size_t)j * n + i];
    };
    if (points.empty()) return;
    const bakedfile::Point v = points.front(); // "valley": the start, by the river
    size_t start = (size_t)std::clamp((int)std::lround((v.y - y0) / 4), 2, n - 3) * n + std::clamp((int)std::lround((v.x - x0) / 4), 2, n - 3);
    auto slope = [&](size_t k) { return std::hypot(z[k + 1] - z[k - 1], z[k + n] - z[k - n]) / 8; };
    { // the start: the gentlest dry ground within 150 m of the river's place
        double best = 1e18; size_t at = N;
        for (size_t k = 0; k < N; ++k) {
            const double d = std::hypot(X(k) - v.x, Y(k) - v.y);
            if (d > 150 || wet[k] > 0 || slope(k) + d / 600 >= best) continue;
            best = slope(k) + d / 600; at = k;
        }
        if (at < N) start = at;
    }
    const double fx = (double)o.fallX, fy = (double)o.fallY, lx = (double)o.lakeX, ly = (double)o.lakeY;
    const double foot = ground(fx, fy);
    // the fall from below if there is such ground (else the lowest within reach), the lake from a little over it
    const size_t atFall = stand(start, fx, fy, 25, 90, [&](size_t k, double d) { return -std::abs(z[k] - (foot - 12)) / 8 - d / 200; });
    if (atFall == N) { log += "export: NO WALK: no dry ground reaches the steep reach\n"; return; }
    const int32_t lakeAt = fine.water[(size_t)std::clamp((int)std::lround((ly - y0) / 2), 0, fine.g.h - 1) * fine.g.w + std::clamp((int)std::lround((lx - x0) / 2), 0, fine.g.w - 1)];
    const double level = lakeAt == bakedfile::kNoLevel ? ground(lx, ly) : lakeAt / 1000.0;
    if (lakeAt == bakedfile::kNoLevel) log += "export: walk: the fine box has NO WATER at the lake's place\n";
    const size_t atLake = stand(atFall, lx, ly, 10, 250, [&](size_t k, double d) { return -d / 40 - std::abs(z[k] - level - 3) / 4 - slope(k) * 3; });
    if (atLake == N) { log += "export: NO WALK: no dry ground reaches the lake\n"; return; }
    const size_t atHill = stand(atLake, (fx + lx) / 2, (fy + ly) / 2, 100, 500, [&](size_t k, double d) { return z[k] / 25 - d / 1000; });
    if (atHill == N) { log += "export: NO WALK: no hill in reach\n"; return; }
    points.push_back(MakePoint("steep", X(atFall), Y(atFall), z[atFall] + 0.2, fx, fy, ground(fx, fy) + 3));
    points.push_back(MakePoint("lake", X(atLake), Y(atLake), z[atLake] + 0.2, lx, ly, level));
    points.push_back(MakePoint("hill", X(atHill), Y(atHill), z[atHill] + 0.2, lx, ly, level));
    std::vector<size_t> walk{ start };
    const size_t stops[3] = { atFall, atLake, atHill };
    for (size_t to : stops) {
        std::vector<double> cost; std::vector<size_t> back;
        search(walk.back(), cost, back);
        std::vector<size_t> leg;
        for (size_t k = to; k != N && k != walk.back(); k = back[k]) leg.push_back(k);
        walk.insert(walk.end(), leg.rbegin(), leg.rend());
    }
    if (walk.size() > 16) { // the start looks on along the walk
        const size_t on = walk[15];
        points.front() = MakePoint("valley", X(start), Y(start), z[start] + 0.2, X(on), Y(on), z[on] + 1.6);
    }
    double length = 0, gone = 0, up = 0, water = 0;
    for (size_t i = 1; i < walk.size(); ++i) length += std::hypot(X(walk[i]) - X(walk[i - 1]), Y(walk[i]) - Y(walk[i - 1]));
    const double every = std::max(12.0, length / 220);
    int count = 0;
    for (size_t i = 1; i < walk.size(); ++i) {
        const double d = std::hypot(X(walk[i]) - X(walk[i - 1]), Y(walk[i]) - Y(walk[i - 1]));
        gone += d; up += std::max(0.0, z[walk[i]] - z[walk[i - 1]]); water += wet[walk[i]] > 0 ? d : 0;
        if (gone >= every || i + 1 == walk.size()) {
            gone = 0;
            char name[16]; snprintf(name, sizeof name, "w%03d", count++);
            points.push_back(MakePoint(name, X(walk[i]), Y(walk[i]), z[walk[i]], X(walk[i]), Y(walk[i]), z[walk[i]]));
        }
    }
    char line[360];
    snprintf(line, sizeof line, "export: walk %.0f m, %.0f m of climb, %.0f m through water: start %.0f %.0f (%.0f m), steep reach %.0f %.0f (%.0f m), lake %.0f %.0f (%.0f m), hill %.0f %.0f (%.0f m); %d route points\n",
             length, up, water, X(start), Y(start), z[start], X(atFall), Y(atFall), z[atFall], X(atLake), Y(atLake), z[atLake], X(atHill), Y(atHill), z[atHill], count);
    log += line;
}

// The reach nearest to --export-river, worked as stacksim --erode --fine-set river=1 does, on the finished world run `r`.
inline bool MoveReach(const Result& r, const Config& c, const ExportOptions& o, std::vector<std::pair<int64_t, int64_t>>& line) { // line: m
    MovingSettings mv; mv.atX = o.riverX; mv.atY = o.riverY;
    FineErosion m; m.s.river = 1; m.s.name = "export river";
    GameRiverPass(mv, m.s);
    MovingRiver find; find.s = mv;
    if (!find.find(r)) { printf("export: no reach fits\n"); return false; }
    int64_t x0 = INT64_MAX, y0 = INT64_MAX, x1 = INT64_MIN, y1 = INT64_MIN;
    for (const auto& [i, j] : find.chain) { x0 = std::min(x0, i * 25); x1 = std::max(x1, i * 25); y0 = std::min(y0, j * 25); y1 = std::max(y1, j * 25); }
    x0 = std::max(c.world.x0, x0 - 2000) / 10; y0 = std::max(c.world.y0, y0 - 2000) / 10; x1 = std::min(c.world.x1, x1 + 2000) / 10; y1 = std::min(c.world.y1, y1 + 2000) / 10;
    FineInputs in = FineInputs::Of(r, c); in.move = &mv;
    if (!m.load(in, x0, y0, (int)(x1 - x0) + 1, (int)(y1 - y0) + 1, c.seed, c.threads)) return false;
    m.run();
    for (size_t k = 0; k + 1 < m.river.line.size(); ++k) if (m.river.line[k + 1].z > m.river.line[k].z) { printf("export: the river's level rises\n"); return false; }
    std::vector<int32_t> level(m.h.size(), INT32_MIN), water = m.water();
    for (const auto& a : m.left) if (a.type == FineErosion::kOut) level[a.g] = a.level;
    const std::vector<int32_t> stream = StreamLevels(m, *in.Wa);
    MovedReach v; v.i0 = x0; v.j0 = y0; v.w = m.bw; v.h = m.bh;
    std::vector<uint8_t> isWorn(m.h.size(), 0); for (const int32_t e : m.worn.at) isWorn[e] = 1;
    auto nodeCoord = [&](int32_t g) { return std::pair<int64_t, int64_t>{ x0 + (g % m.W - m.bx), y0 + (g / m.W - m.by) }; }; // fine grid index to 10 m node coords
    auto pack = [](int64_t x, int64_t y) { return (x << 32) | (uint32_t)y; };
    std::vector<int64_t> cornerC(m.h.size(), -1), cornerR(m.h.size(), -1);
    for (const auto& [e, c, r] : m.worn.stepAt) { const auto pc = nodeCoord(c), pr = nodeCoord(r); cornerC[e] = pack(pc.first, pc.second); cornerR[e] = pack(pr.first, pr.second); }
    const Field& still = r.fields.at("fine10.height");
    size_t differ = 0, rim = 0, wet = 0; int32_t low = 0, high = 0;
    // The river's bed is kept over 0 where its water stands over it: ground at or under 0 is the sea to all who read it, and the game drew the sea's level
    // in the middle of the river, up to 2.6 m under its own (seeds 2024 and 3).
    for (int y = 0; y < m.bh; ++y) for (int x = 0; x < m.bw; ++x) {
        const size_t g = (size_t)(m.by + y) * m.W + m.bx + x; const int32_t bed = level[g] > 200 && m.h[g] < 100 ? 100 : m.h[g], d = bed - still.at(x0 + x, y0 + y);
        v.height.push_back(bed); v.sed.push_back(m.sed[g]); v.flow.push_back(m.area[g]); v.water.push_back(water[g]); v.level.push_back(level[g]); v.stream.push_back(stream[g]); v.worn.push_back(isWorn[g]); v.cornerC.push_back(cornerC[g]); v.cornerR.push_back(cornerR[g]);
        differ += d != 0; wet += level[g] != INT32_MIN; low = std::min(low, d); high = std::max(high, d);
        rim += d != 0 && (x < 3 || y < 3 || x >= m.bw - 3 || y >= m.bh - 3);
    }
    int32_t deepest = 3000; for (const auto& s : WeatherLayer().settings) if (std::string(s.name) == "bed_mm") deepest = s.value;
    CutReachBed(m, r.fields.at("rivers25.area"), c.seed, deepest, v);
    size_t inner = 0, fine = 0; // how much of it lies in the two boxes of detail
    for (int y = 0; y < m.bh; ++y) for (int x = 0; x < m.bw; ++x) {
        if (v.height[(size_t)y * v.w + x] == still.at(x0 + x, y0 + y)) continue;
        const int64_t e = std::max(std::abs((x0 + x) * 10 - o.fineX), std::abs((y0 + y) * 10 - o.fineY));
        inner += e <= o.innerSide / 2; fine += e <= o.fineSide / 2;
    }
    printf("export: river=1 (over %d, lip %d), box %lld %lld to %lld %lld m: %zu nodes of 10 m differ from the still river (%.1f m lower to %.1f m higher), %zu under the river, %zu on the box's rim; %zu in the inner box, %zu in the fine box\n",
           mv.over, mv.lip, (long long)x0 * 10, (long long)y0 * 10, (long long)x1 * 10, (long long)y1 * 10, differ, -low / 1000.0, high / 1000.0, wet, rim, inner, fine);
    printf("export: corners of the side rivers' diagonal steps: %zu nodes worn down, by at most %.2f m, %zu steps left as they were (%zu own/wet node, %zu lake, %zu dry ground beside, %zu low bank of a higher node, %zu other water); the steepest side beside one %.2f (before %.2f), at %lld %lld\n", m.worn.nodes, m.worn.most / 1000.0, m.worn.stay, m.worn.stayOwn, m.worn.stayLake, m.worn.stayDry, m.worn.stayBank, m.worn.otherWater, m.worn.steep / 1000.0, m.worn.was / 1000.0, (long long)m.worn.x, (long long)m.worn.y);
    for (const auto& p : m.river.line) { line.push_back({ p.x / MovingRiver::U, p.y / MovingRiver::U }); v.lineX.push_back(p.x / MovingRiver::U); v.lineY.push_back(p.y / MovingRiver::U); v.lineZ.push_back(p.z); }
    Moved() = std::move(v);
    return true;
}

inline bool Export(const ExportOptions& o) {
    // Three runs: the world at 25 m without the creeks (5 m nodes over 24 km cost too much), the inner box with them, and the
    // fine box with the valley pass, the ledges and the creeks at 2 m and layer 7.
    ExtraOn().ice = ExtraOn().under = ExtraOn().weather = true;
    ExtraOn().rock3d = ExtraOn().fine = ExtraOn().creek = false;
    const auto t0 = std::chrono::steady_clock::now();
    const int64_t world = o.worldKm * 1000;
    Config c;
    c.world = c.area = { 0, 0, world, world };
    c.seed = o.seed; c.threads = o.threads;
    auto secs = [](std::chrono::steady_clock::time_point since) { return std::chrono::duration<double>(std::chrono::steady_clock::now() - since).count(); };
    std::vector<std::pair<int64_t, int64_t>> line; // the moved river's
    if (o.riverX) {
        const Result still = Run(ThinStack(), c);
        if (!still.ok || !MoveReach(still, c, o, line)) { printf("export: %s\n", still.ok ? "no moved river" : still.error.c_str()); return false; }
    }
    const Result r = Run(ThinStack(), c);
    const double worldSecs = secs(t0);
    const auto t1 = std::chrono::steady_clock::now();
    if (!r.ok) { printf("export: %s\n", r.error.c_str()); return false; }
    const int64_t innerX = (o.fineX - o.innerSide / 2) / 10 * 10, innerY = (o.fineY - o.innerSide / 2) / 10 * 10;
    Config in = c;
    in.area = { innerX, innerY, innerX + o.innerSide, innerY + o.innerSide };
    ExtraOn().creek = true;
    const Result ri = Run(ThinStack(), in);
    const double innerSecs = secs(t1);
    const auto t2 = std::chrono::steady_clock::now();
    if (!ri.ok) { printf("export: %s\n", ri.error.c_str()); return false; }
    ExtraOn().fine = ExtraOn().rock3d = true;
    Config f = c;
    const int64_t half = o.fineSide / 2, fx0 = (o.fineX - half) / 10 * 10, fy0 = (o.fineY - half) / 10 * 10;
    f.area = { fx0, fy0, fx0 + o.fineSide, fy0 + o.fineSide };
    const Result rf = Run(ThinStack(), f);
    printf("export: time: world %lld km %.1f s, inner %lld m at 5 m %.1f s, fine %lld m at 2 m %.1f s\n", (long long)o.worldKm, worldSecs, (long long)o.innerSide, innerSecs, (long long)o.fineSide, secs(t2));
    if (!rf.ok) { printf("export: %s\n", rf.error.c_str()); return false; }

    std::string log;
    std::vector<OutGrid> grids;
    grids.push_back(SampleGrid(r, 0, 0, 25, world));
    grids.push_back(SampleGrid(ri, innerX, innerY, 5, o.innerSide));
    grids.push_back(SampleGrid(rf, fx0, fy0, 2, o.fineSide));
    const OutGrid& fine = grids.back();
    { // always on: a file with such a moved river, or with more such sides of its streams than measured, is not written
        UprightSides moved, stayed, streams; WaterSteps steps, falls, ownStep, oldStep, otherWater; CountUpright(ri, grids[1], moved, stayed, streams, steps, falls, ownStep, oldStep, otherWater); CountUpright(rf, grids[2], moved, stayed, streams, steps, falls, ownStep, oldStep, otherWater);
        for (const auto& [name, w] : { std::pair{ "water steps beside rivers", &steps }, std::pair{ "water steps at worn corners: the stream's own step", &ownStep }, std::pair{ "water steps at worn corners: an old step, one node wider", &oldStep }, std::pair{ "water steps at worn corners: other water", &otherWater }, std::pair{ "the moved river's own falls (left out of the steps)", &falls } })
            printf("export: %s: %zu sides of 10 m between wet nodes, over 0.1/0.5/1/2/5/10 m: %zu/%zu/%zu/%zu/%zu/%zu (most %.2f m, at %lld %lld)\n", name, w->sides, w->over[0], w->over[1], w->over[2], w->over[3], w->over[4], w->over[5], w->most / 1000.0, (long long)w->x, (long long)w->y);
        if (steps.over[0]) printf("export: WARNING: the water's surface steps over 0.1 m between two wet nodes at %zu places (no limit set yet)\n", steps.over[0]);
        for (const auto& [name, u] : { std::pair{ "the moved river", moved }, std::pair{ "rivers that stayed", stayed }, std::pair{ "side streams of the moved river", streams } })
            printf("export: %s: %zu nodes of 10 m, %zu sides to a dry node, %zu of them over 0.1 m under the river's level (most %.2f m, at %lld %lld)\n", name, u.rivers, u.sides, u.bad, u.most / 1000.0, (long long)u.x, (long long)u.y);
        // The rivers that stayed only warn: every world has such sides there (their level is a guess from the weathering's cut).
        if (stayed.bad) printf("export: WARNING: rivers that stayed end upright beside lower dry ground at %zu places\n", stayed.bad);
        const int64_t most = StreamCeiling(o);
        if (streams.bad) printf("export: WARNING: side streams end upright beside lower dry ground at %zu places (ceiling %s)\n", streams.bad, most < 0 ? "not measured for this box" : std::to_string(most).c_str());
        if (most >= 0 && (int64_t)streams.bad > most) { printf("export: FAILED: side streams end upright at more places than this seed's ceiling (%zu, ceiling %lld); no file written\n", streams.bad, (long long)most); return false; }
        if (moved.bad) { printf("export: FAILED: the moved river's water would end upright beside lower dry ground at %zu places; no file written\n", moved.bad); return false; }
    }
    // Layer 7's cavities are one [lo, hi) per 2 m column, lo and hi a metre or more apart between neighbours, the roof down to
    // 0.5 m: in the game dark slits, thin sheets and no undercut to stand under. Left out unless asked for.
    const std::vector<bakedfile::Gap> gaps = o.cavities ? CleanGaps(rf.at("gaplo"), rf.at("gaphi"), fine, log) : std::vector<bakedfile::Gap>{};
    if (!o.cavities) log += "export: cavities of layer 7 left out (--export-cavities writes them)\n";
    Passage pass = JoinPassage(r, rf.at("height"), o, fine, log);
    // the walk's other places: by the biggest river in the fine box, and in front of the tallest wide cavity
    const Field &area = r.at("area"), &h = rf.at("height");
    auto ground = [&](double x, double y) { return h.sample((int64_t)x, (int64_t)y) / 1000.0; };
    {
        int64_t bx = o.fineX, by = o.fineY; int32_t most = 0;
        for (int64_t y = fy0 + 100; y <= fy0 + o.fineSide - 100; y += 25)
            for (int64_t x = fx0 + 100; x <= fx0 + o.fineSide - 100; x += 25)
                if (area.at(x / 25, y / 25) > most) { most = area.at(x / 25, y / 25); bx = x; by = y; }
        int64_t sx = bx, sy = by, tx = bx, ty = by;
        auto dry = [&](int64_t x, int64_t y) { // no water within 6 m, in the fine grid as it is written
            const int i = (int)((x - fine.g.x0) / fine.g.cell), j = (int)((y - fine.g.y0) / fine.g.cell);
            for (int v = -3; v <= 3; ++v)
                for (int u = -3; u <= 3; ++u)
                    if (i + u >= 0 && j + v >= 0 && i + u < fine.g.w && j + v < fine.g.h && fine.water[(size_t)(j + v) * fine.g.w + i + u] != bakedfile::kNoLevel) return false;
            return true;
        };
        for (int d = 10; d <= 160; d += 5) // the nearest dry ground, and a look on along the river
            for (int a = 0; a < 16 && sx == bx && sy == by; ++a) {
                const int64_t x = bx + (int64_t)std::lround(d * std::cos(a * 0.3927)), y = by + (int64_t)std::lround(d * std::sin(a * 0.3927));
                if (h.sample(x, y) > h.sample(bx, by) + 1200 && dry(x, y)) { sx = x; sy = y; tx = bx - (y - by) * 4; ty = by + (x - bx) * 4; }
            }
        pass.points.insert(pass.points.begin(), MakePoint("valley", sx, sy, ground(sx, sy), tx, ty, ground(tx, ty) + 10));
        char line[128]; snprintf(line, sizeof line, "export: largest river in the fine box %.0f km2 at %lld %lld\n", most / 1000.0, (long long)bx, (long long)by); log += line;
    }
    { // the undercuts: along an open edge, at least 3 m (2 columns) of rock overhead, 2 m clear, for 10 m and more
        const int n = fine.g.w;
        std::vector<int32_t> lo((size_t)n * n, 0), hi((size_t)n * n, 0);
        for (const bakedfile::Gap& g : gaps) { lo[(size_t)g.j * n + g.i] = g.lo; hi[(size_t)g.j * n + g.i] = g.hi; }
        auto clear = [&](size_t k) { return hi[k] - lo[k] >= 2000; };
        struct Cut { int i, j, di, dj, length, depth; };
        std::vector<Cut> cuts;
        size_t standing = 0, edges = 0;
        std::vector<uint8_t> used((size_t)n * n, 0);
        static const int side[4][2] = { { 1, 0 }, { -1, 0 }, { 0, 1 }, { 0, -1 } };
        for (const auto& d : side) { // d: from the open air into the rock
            std::vector<uint8_t> deep((size_t)n * n, 0);
            for (int j = 8; j < n - 8; ++j)
                for (int i = 8; i < n - 8; ++i) {
                    const size_t k = (size_t)j * n + i, open = (size_t)(j - d[1]) * n + i - d[0];
                    if (!clear(k) || clear(open) || fine.h[open] > lo[k] + 600) continue;
                    ++edges;
                    int depth = 1;
                    while (depth < 6) {
                        const size_t m = (size_t)(j + d[1] * depth) * n + i + d[0] * depth;
                        if (!clear(m) || std::abs(lo[m] - lo[k]) > 1000) break;
                        ++depth;
                    }
                    deep[k] = (uint8_t)depth;
                    standing += depth >= 2;
                }
            const int ax = d[1] ? 1 : 0, ay = d[0] ? 1 : 0; // along the face
            for (int j = 8; j < n - 8; ++j)
                for (int i = 8; i < n - 8; ++i) {
                    if (deep[(size_t)j * n + i] < 2) continue;
                    int len = 0, most = 0;
                    int a = i, b = j;
                    for (; a < n - 8 && b < n - 8; a += ax, b += ay, ++len) { // the edge may step one column in or out
                        size_t found = 0; bool got = false;
                        for (int off : { 0, 1, -1 }) {
                            const size_t k = (size_t)(b + d[1] * off) * n + a + d[0] * off;
                            if (deep[k] >= 2) { found = k; got = true; break; }
                        }
                        if (!got || used[found]) break;
                        used[found] = 1;
                        most = std::max<int>(most, deep[found]);
                    }
                    if (len >= 5) cuts.push_back({ i + ax * (len / 2), j + ay * (len / 2), d[0], d[1], len * 2, most * 2 });
                }
        }
        std::sort(cuts.begin(), cuts.end(), [](const Cut& a, const Cut& b) { return a.length * a.depth > b.length * b.depth; });
        char line[200];
        snprintf(line, sizeof line, "export: undercuts (>= 3 m deep, >= 2 m clear, >= 10 m long): %zu; open edge columns with that depth and height %zu of %zu; %zu gap columns at least 2 m high\n",
                 cuts.size(), standing, edges, (size_t)std::count_if(gaps.begin(), gaps.end(), [](const bakedfile::Gap& g) { return g.hi - g.lo >= 2000; }));
        log += line;
        int put = 0;
        std::vector<Cut> shown;
        for (const Cut& c : cuts) {
            bool apart = true;
            for (const Cut& s : shown) apart &= std::hypot(c.i - s.i, c.j - s.j) > 25;
            if (!apart || put >= 3) continue;
            // the column of the run's middle that is deep on this side
            int i = c.i, j = c.j;
            for (int off : { 0, 1, -1, 2, -2 }) if (clear((size_t)(c.j + c.dj * off) * n + c.i + c.di * off)) { i = c.i + c.di * off; j = c.j + c.dj * off; break; }
            const size_t k = (size_t)j * n + i;
            const double x = fine.g.x0 + i * 2.0, y = fine.g.y0 + j * 2.0, z = lo[k] / 1000.0;
            const double ax = c.dj ? 1 : 0, ay = c.di ? 1 : 0;
            // standing under the roof at the edge, looking along the undercut; and a look at it from 14 m out
            const char* name = put == 0 ? "under" : put == 1 ? "under2" : "under3";
            pass.points.push_back(MakePoint(name, x - ax * 5, y - ay * 5, z + 0.1, x + ax * 7 + c.di * 1.0, y + ay * 7 + c.dj * 1.0, z + 1.5));
            if (put == 0) {
                const double ox = x - c.di * 14.0, oy = y - c.dj * 14.0;
                pass.points.push_back(MakePoint("face", ox, oy, ground(ox, oy) + 0.3, x, y, z + 1));
            }
            snprintf(line, sizeof line, "export: %s: %d m long, up to %d m deep, roof %.1f m, at %.0f %.0f\n", name, c.length, c.depth, (hi[k] - lo[k]) / 1000.0, x, y);
            log += line;
            shown.push_back(c);
            ++put;
        }
    }

    { // a valley side between the draws at 2 m, for judging the ground at eye height: the nearest such place to the valley point
        const Field* draw = rf.newest.count("draw") ? &rf.at("draw") : nullptr;
        const Field* gully = rf.newest.count("gully") ? &rf.at("gully") : nullptr;
        const bakedfile::Point valley = pass.points.front();
        double best = 1e18, bx = 0, by = 0, ux = 0, uy = 0;
        for (int64_t y = fy0 + 100; y <= fy0 + o.fineSide - 100; y += 6)
            for (int64_t x = fx0 + 100; x <= fx0 + o.fineSide - 100; x += 6) {
                const double gx = ground(x + 8, y) - ground(x - 8, y), gy = ground(x, y + 8) - ground(x, y - 8), slope = std::hypot(gx, gy) / 16;
                const double d = std::hypot(x - valley.x, y - valley.y);
                if (slope < 0.3 || slope > 0.55 || d >= best || d < 60) continue;
                bool cut = area.sample(x, y) >= 1000;
                for (int v = -10; v <= 10 && !cut; v += 4)
                    for (int u = -10; u <= 10 && !cut; u += 4)
                        cut = (draw && draw->sample(x + u, y + v) > 150) || (gully && gully->sample(x + u, y + v) > 300);
                if (cut) continue;
                best = d; bx = (double)x; by = (double)y; ux = gx / (slope * 16); uy = gy / (slope * 16);
            }
        if (best < 1e18) { // along the slope, and up it
            pass.points.push_back(MakePoint("slope", bx, by, ground(bx, by) + 0.2, bx - uy * 12, by + ux * 12, ground(bx - uy * 12, by + ux * 12) + 0.8));
            pass.points.push_back(MakePoint("slopeup", bx, by, ground(bx, by) + 0.2, bx + ux * 10, by + uy * 10, ground(bx + ux * 10, by + uy * 10) + 0.5));
            log += "export: a slope between draws at " + std::to_string((int)bx) + " " + std::to_string((int)by) + "\n";
        } else log += "export: no uncut valley side found in the fine box\n";
    }

    if (o.fallX) Walk(o, fine, pass.points, log);
    if (!line.empty()) { // "river": gentle dry ground beside the moved river, the place nearest to the fine box, looking down the river
        const OutGrid& g = grids[1]; const int n = g.g.w, c5 = g.g.cell;
        auto at = [&](int64_t x, int64_t y) -> int64_t { const int64_t i = (x - g.g.x0) / c5, j = (y - g.g.y0) / c5; return i < 8 || j < 8 || i >= n - 8 || j >= n - 8 ? -1 : j * n + i; };
        double best = 1e18; int64_t px = 0, py = 0, qx = 0, qy = 0; float pz = 0, qz = 0;
        for (size_t k = 20; k + 20 < line.size(); ++k) {
            const auto [x, y] = line[k]; const int64_t to = at(line[k + 10].first, line[k + 10].second);
            if (at(x, y) < 0 || to < 0 || g.water[(size_t)at(x, y)] == bakedfile::kNoLevel) continue;
            const int32_t level = g.water[(size_t)at(x, y)];
            for (int v = -8; v <= 8; ++v) for (int u = -8; u <= 8; ++u) {
                const int64_t a = at(x + u * c5, y + v * c5);
                if (u * u + v * v < 16 || a < 0 || g.water[(size_t)a] != bakedfile::kNoLevel || g.h[(size_t)a] < level + 1000 || g.h[(size_t)a] > level + 8000) continue;
                const double slope = std::hypot(g.h[a + 1] - g.h[a - 1], g.h[a + n] - g.h[a - n]) / (2000.0 * c5);
                const double score = slope * 1000 + std::hypot((double)(x - o.fineX), (double)(y - o.fineY));
                if (score >= best) continue;
                best = score; px = x + u * c5; py = y + v * c5; pz = g.h[(size_t)a] / 1000.0f; qx = line[k + 10].first; qy = line[k + 10].second; qz = g.h[(size_t)to] / 1000.0f;
            }
        }
        if (best < 1e18) pass.points.push_back(MakePoint("river", (double)px, (double)py, pz + 0.2, (double)qx, (double)qy, qz));
        else log += "export: no place to stand beside the moved river\n";
    }

    bakedfile::Header head;
    head.seed = o.seed; head.originX = (int32_t)o.fineX; head.originY = (int32_t)o.fineY;
    head.seqSteps = Sequences::STEPS; head.seqTall = Sequences::TALL;
    head.grids = (int32_t)grids.size(); head.gaps = (int32_t)gaps.size(); head.segments = (int32_t)pass.segs.size(); head.points = (int32_t)pass.points.size(); head.bricks = (int32_t)pass.bricks.size();
    FILE* out = fopen(o.path.c_str(), "wb");
    if (!out) { printf("export: cannot write %s\n", o.path.c_str()); return false; }
    bool written = true;
    auto put = [&](const void* p, size_t size) { if (size && written) written = fwrite(p, 1, size, out) == size; };
    put(&head, sizeof head);
    for (int s = 0; s < Sequences::STEPS; ++s) {
        uint8_t row[Sequences::TALL];
        for (int y = 0; y < Sequences::TALL; ++y) row[y] = (uint8_t)(Beds().type[s][y] + 1);
        put(row, sizeof row);
    }
    for (const OutGrid& g : grids) {
        put(&g.g, sizeof g.g);
        put(g.h.data(), g.h.size() * 4); put(g.water.data(), g.water.size() * 4); put(g.bed.data(), g.bed.size() * 4);
        put(g.seq.data(), g.seq.size()); put(g.massive.data(), g.massive.size());
    }
    put(gaps.data(), gaps.size() * sizeof(bakedfile::Gap));
    put(pass.segs.data(), pass.segs.size() * sizeof(bakedfile::Segment));
    put(pass.points.data(), pass.points.size() * sizeof(bakedfile::Point));
    put(pass.bricks.data(), pass.bricks.size() * sizeof(bakedfile::Brick));
    const long bytes = ftell(out);
    written = fclose(out) == 0 && written;
    printf("%s", log.c_str());
    if (!written) { printf("export: could not write all of %s\n", o.path.c_str()); return false; }
    for (const bakedfile::Point& p : pass.points) if (p.name[0] != 'w') printf("export: point %s %.0f %.0f %.1f\n", p.name, p.x, p.y, p.z);
    printf("export: %s, %.1f MB, seed %llu, world %lld km, inner %lld m at 5 m, fine %lld m at 2 m round %lld %lld, %.1f s\n", o.path.c_str(), bytes / 1048576.0,
           (unsigned long long)o.seed, (long long)o.worldKm, (long long)o.innerSide, (long long)o.fineSide, (long long)o.fineX, (long long)o.fineY,
           std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    return true;
}

} // namespace stack

#endif // STACK_EXPORT_H
