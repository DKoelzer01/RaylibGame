// caves/walk-to-mantle (#2070 step 6, the acceptance walk): can a player walk from a way into the caves on the ground down
// through the shallow, middle and deep bands toward the bottom of the caves (20 m above the mantle)? The cave graph near
// the start (caveSpansNear: every band's passages, chambers and the connectors between them, whose ends are the bands'
// own vertices) as nodes at the segments' ends and edges a 1.7 m capsule can use: not rubble, roomy enough, no steeper
// than a walkable slope; a node inside another passage's bore joins it too (crossings). Dijkstra from every entrance on
// the ground to the deepest node it reaches; then the capsule's clearance every 1 m along that path, sampled from the
// generated ground (solid >= ISO_LEVEL); then looks along the way for a person to judge.
// Seed 42 (2026-11-30): before the karst sinks' descents the walk stopped 37 m down; with them, 729 m (206 m above the
// mantle). The check is the deep band; the gap to the mantle and the capsule's pinches are reported.
#include "depthtable.h"
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <map>
#include <queue>
#include <string>
#include <tuple>
#include <vector>

namespace {
constexpr float kMinRadius = 1.2f;  // m: a passage of radius 1.2 at 0.75 height is 1.8 m tall: the capsule stands (GUESS)
constexpr float kMaxSlope = 0.70f;  // rise over run: 35 degrees, the walkable limit #2070 asks for
constexpr float kCapsuleR = 0.35f;  // m, the capsule's radius
constexpr float kCapsuleH = 1.7f;   // m, its height
struct State {
    std::vector<Vector3> path; // body-local, mouth to the deepest node
    std::vector<size_t> looks; // indexes into path
} S;
using Key = std::tuple<uint32_t, uint32_t, uint32_t>;
Key KeyOf(Vector3 v) { Key k; memcpy(&std::get<0>(k), &v.x, 4); memcpy(&std::get<1>(k), &v.y, 4); memcpy(&std::get<2>(k), &v.z, 4); return k; }
}

SCENARIO("caves/walk-to-mantle") {
    s.tags = { "caves" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_CAMERA_LIGHT", "1" } };
    s.timeout = 400.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("the walk", 120.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const Vector3 home = f.findSpawnDir(c.body->seed);
        const float toMantle = f.radius - f.mantleRadiusValue();
        auto depth = [&](Vector3 p) { return f.radius + f.elevation(Vector3Normalize(p)) - Vector3Length(p); };
        // A cube round the column from the ground to the mantle under the start, 1.2 km out to each side at least.
        const float half = std::max(1200.0f, 0.5f * toMantle + 100.0f);
        const Vector3 mid = Vector3Scale(home, f.radius - 0.5f * toMantle);
        std::vector<PlanetField::CaveSpan> spans;
        f.caveSpansNear(Vector3SubtractValue(mid, half), Vector3AddValue(mid, half), spans);
        std::vector<PlanetField::CaveEntrance> mouths;
        f.caveEntrancesNear(Vector3SubtractValue(mid, half), Vector3AddValue(mid, half), mouths);

        std::map<Key, int> index;
        std::vector<Vector3> nodes;
        std::vector<std::vector<std::pair<int, float>>> adj;
        auto node = [&](Vector3 p) {
            auto [it, fresh] = index.emplace(KeyOf(p), (int)nodes.size());
            if (fresh) { nodes.push_back(p); adj.emplace_back(); }
            return it->second;
        };
        struct Walkable { const PlanetField::CaveSpan* sp; int a, b; };
        std::vector<Walkable> walk;
        int edges = 0, tooTight = 0, tooSteep = 0;
        for (const auto& sp : spans) {
            if (sp.kind == 2) continue; // rubble is solid
            const float len = Vector3Distance(sp.a, sp.b);
            const float rise = fabsf(Vector3Length(sp.b) - Vector3Length(sp.a));
            const float run = sqrtf(std::max(len * len - rise * rise, 1e-6f));
            if (std::min(sp.ra, sp.rb) < kMinRadius) { ++tooTight; continue; }
            if (rise / run > kMaxSlope && sp.kind != 3) { ++tooSteep; continue; } // (a chamber's span is its room, not a slope)
            const int a = node(sp.a), b = node(sp.b);
            adj[a].push_back({ b, len }); adj[b].push_back({ a, len });
            walk.push_back({ &sp, a, b });
            ++edges;
        }
        // Passages that cross or open into each other share no vertex: a node inside another walkable span's bore (1 m
        // inside its wall) joins that span's ends. A 32 m grid over the spans' boxes finds them.
        int crossings = 0;
        {
            constexpr float kGrid = 32.0f;
            auto cellOf = [&](Vector3 p) { return std::make_tuple((int)floorf(p.x / kGrid), (int)floorf(p.y / kGrid), (int)floorf(p.z / kGrid)); };
            std::map<std::tuple<int, int, int>, std::vector<int>> grid;
            for (size_t w = 0; w < walk.size(); ++w) {
                const auto& sp = *walk[w].sp;
                const float r = std::max(sp.ra, sp.rb);
                const auto [x0, y0, z0] = cellOf(Vector3SubtractValue(Vector3Min(sp.a, sp.b), r));
                const auto [x1, y1, z1] = cellOf(Vector3AddValue(Vector3Max(sp.a, sp.b), r));
                for (int z = z0; z <= z1; ++z)
                    for (int y = y0; y <= y1; ++y)
                        for (int x = x0; x <= x1; ++x) grid[{ x, y, z }].push_back((int)w);
            }
            for (size_t n = 0; n < nodes.size(); ++n) {
                const auto it = grid.find(cellOf(nodes[n]));
                if (it == grid.end()) continue;
                for (int w : it->second) {
                    const auto& e = walk[(size_t)w];
                    if (e.a == (int)n || e.b == (int)n) continue;
                    const Vector3 ab = Vector3Subtract(e.sp->b, e.sp->a);
                    const float t = std::clamp(Vector3DotProduct(Vector3Subtract(nodes[n], e.sp->a), ab) / std::max(Vector3DotProduct(ab, ab), 1e-6f), 0.0f, 1.0f);
                    const Vector3 onAxis = Vector3Add(e.sp->a, Vector3Scale(ab, t));
                    if (Vector3Distance(nodes[n], onAxis) > e.sp->ra + (e.sp->rb - e.sp->ra) * t - 1.0f) continue;
                    for (int end : { e.a, e.b }) {
                        const float d = Vector3Distance(nodes[n], nodes[(size_t)end]);
                        adj[n].push_back({ end, d }); adj[(size_t)end].push_back({ (int)n, d });
                    }
                    ++crossings;
                }
            }
        }
        c.metric("crossings (a node inside another passage)", (float)crossings);
        { // The connected pieces of the cave graph: how many, and how near the ground the one that reaches deepest comes.
            std::vector<int> comp(nodes.size(), -1);
            std::vector<std::pair<float, float>> span; // per piece: shallowest, deepest
            std::vector<int> size;
            for (size_t s0 = 0; s0 < nodes.size(); ++s0) {
                if (comp[s0] >= 0) continue;
                const int id = (int)span.size();
                span.push_back({ 1e30f, -1e30f }); size.push_back(0);
                std::vector<int> stack{ (int)s0 }; comp[s0] = id;
                while (!stack.empty()) {
                    const int u = stack.back(); stack.pop_back();
                    const float d = depth(nodes[(size_t)u]);
                    span[(size_t)id].first = std::min(span[(size_t)id].first, d); span[(size_t)id].second = std::max(span[(size_t)id].second, d);
                    ++size[(size_t)id];
                    for (const auto& [v, w] : adj[(size_t)u]) if (comp[(size_t)v] < 0) { comp[(size_t)v] = id; stack.push_back(v); }
                }
            }
            int big = 0, deepId = 0, biggest = 0;
            for (size_t k = 0; k < span.size(); ++k) {
                big += size[k] >= 20;
                biggest = std::max(biggest, size[k]);
                if (span[k].second > span[(size_t)deepId].second) deepId = (int)k;
            }
            c.metric("graph pieces (20+ nodes)", (float)big);
            c.metric("largest piece (nodes)", (float)biggest);
            c.metric("deepest piece: nodes", (float)size[(size_t)deepId]);
            c.metric("deepest piece: shallowest node (m under the ground)", span[(size_t)deepId].first, "m");
            c.metric("deepest piece: deepest node (m under the ground)", span[(size_t)deepId].second, "m");
        }
        c.metric("cave spans in the box", (float)spans.size());
        c.metric("walkable edges", (float)edges);
        c.metric("spans too tight for the capsule", (float)tooTight);
        c.metric("spans too steep to walk", (float)tooSteep);

        // The walk starts at every node near a hillside mouth or resurgence (entrances a person walks into: a karst sink
        // is a drop) and at every node within 4 m of the ground (a passage open to the surface). Multi-source Dijkstra.
        std::vector<float> dist(nodes.size(), 1e30f);
        std::vector<int> prev(nodes.size(), -1);
        using QE = std::pair<float, int>;
        std::priority_queue<QE, std::vector<QE>, std::greater<QE>> q;
        int starts = 0, byKind[4] = {};
        auto start = [&](size_t i) { if (dist[i] > 0.0f) { dist[i] = 0.0f; q.push({ 0.0f, (int)i }); ++starts; } };
        // Each entrance enters at its nearest node (within 60 m): a hillside mouth or resurgence walks in; a karst sink is a
        // shaft, so its node is a climb down (the drop is reported).
        float worstDrop = 0.0f;
        for (const auto& m : mouths) {
            if (depth(m.at) > 5.0f) continue; // (the deeper bands' own sink and mouth records are buried: no way in from the ground)
            ++byKind[std::clamp(m.kind, 0, 3)];
            int best = -1;
            for (size_t i = 0; i < nodes.size(); ++i)
                if (best < 0 || Vector3Distance(nodes[i], m.at) < Vector3Distance(nodes[best], m.at)) best = (int)i;
            if (best >= 0 && Vector3Distance(nodes[best], m.at) < 60.0f) {
                start((size_t)best);
                if (m.kind == 1) worstDrop = std::max(worstDrop, Vector3Length(m.at) - Vector3Length(nodes[best]));
            }
        }
        c.metric("deepest karst-sink drop to its passage (m)", worstDrop, "m");
        {
            Vector3 at{}, out{};
            const bool any = f.nearestCaveMouth(home, 2000.0f, at, out, 0);
            c.metric("nearest hillside mouth from the start (m, -1 none within 2 km)", any ? f.radius * Vector3Length(Vector3Subtract(Vector3Normalize(at), home)) : -1.0f, "m");
        }
        float shallowest = 1e30f;
        for (size_t i = 0; i < nodes.size(); ++i) {
            shallowest = std::min(shallowest, depth(nodes[i]));
            if (depth(nodes[i]) < 4.0f) start(i);
        }
        c.metric("shallowest cave node (m under the ground)", shallowest, "m");
        c.metric("entrances in the box: hillside", (float)byKind[0]);
        c.metric("entrances in the box: karst sink", (float)byKind[1]);
        c.metric("entrances in the box: resurgence", (float)byKind[2]);
        while (!q.empty()) {
            const auto [d, u] = q.top(); q.pop();
            if (d > dist[u]) continue;
            for (const auto& [v, w] : adj[u])
                if (d + w < dist[v]) { dist[v] = d + w; prev[v] = u; q.push({ dist[v], v }); }
        }
        int deepest = -1;
        float reachable = 0.0f;
        for (size_t i = 0; i < nodes.size(); ++i)
            if (dist[i] < 1e29f) { reachable += 1.0f; if (deepest < 0 || depth(nodes[i]) > depth(nodes[deepest])) deepest = (int)i; }
        c.metric("walk start nodes (at a mouth or the ground)", (float)starts);
        c.metric("nodes reachable on foot", reachable);
        if (deepest < 0) { c.check("a cave mouth leads somewhere on foot", false); return true; }
        for (int u = deepest; u >= 0; u = prev[u]) S.path.push_back(nodes[u]);
        std::reverse(S.path.begin(), S.path.end());
        const Vector3 bottom = S.path.back();
        const float gap = Vector3Length(bottom) - f.mantleRadiusValue();
        c.metric("deepest point reached on foot (m under the ground)", depth(bottom), "m", false);
        c.metric("above the mantle there (m)", gap, "m");
        c.metric("ground to mantle under it (m)", depth(bottom) + gap, "m");
        c.metric("walk length (m along the passages)", dist[deepest], "m");
        c.metric("walk distance from the start (m)", f.radius * Vector3Length(Vector3Subtract(Vector3Normalize(S.path.front()), home)), "m");

        // The capsule along the path: every 1 m, find the floor under the axis and check a 1.7 m column of 0.35 m radius above
        // it is open (the axis and four points round it at three heights). Two blocked samples in a row block the walk.
        int samples = 0, blockedSamples = 0, blockedStretches = 0, run = 0;
        float steepest = 0.0f;
        for (size_t i = 0; i + 1 < S.path.size(); ++i) {
            const Vector3 a = S.path[i], b = S.path[i + 1];
            const float len = Vector3Distance(a, b);
            const float rise = fabsf(Vector3Length(b) - Vector3Length(a));
            steepest = std::max(steepest, rise / sqrtf(std::max(len * len - rise * rise, 1e-6f)));
            for (float t = 0.0f; t < len; t += 1.0f) {
                const Vector3 p = Vector3Lerp(a, b, t / len), up = Vector3Normalize(p);
                Vector3 side = Vector3CrossProduct(up, Vector3Subtract(b, a));
                side = Vector3Length(side) > 1e-4f ? Vector3Normalize(side) : Vector3Perpendicular(up);
                const Vector3 fwd = Vector3CrossProduct(side, up);
                float down = 0.0f;
                while (down < 6.0f && f.baseDensity(Vector3Subtract(p, Vector3Scale(up, down))) < ISO_LEVEL) down += 0.1f;
                const Vector3 floor = Vector3Subtract(p, Vector3Scale(up, down));
                bool open = true;
                for (float h : { kCapsuleR + 0.15f, 0.5f * kCapsuleH, kCapsuleH - kCapsuleR })
                    for (int k = 0; k < 5 && open; ++k) {
                        const Vector3 off = k == 0 ? Vector3{} : Vector3Scale(k < 3 ? side : fwd, (k & 1) ? kCapsuleR : -kCapsuleR);
                        open = f.baseDensity(Vector3Add(Vector3Add(floor, Vector3Scale(up, h)), off)) < ISO_LEVEL;
                    }
                ++samples;
                if (!open) {
                    ++blockedSamples;
                    if (++run == 2) {
                        ++blockedStretches;
                        printf("scenario: capsule blocked at %.1f m under the ground (path node %zu of %zu)\n", depth(p), i, S.path.size() - 1);
                    }
                } else run = 0;
            }
        }
        c.metric("capsule samples along the walk", (float)samples);
        c.metric("capsule samples blocked (share)", samples ? (float)blockedSamples / (float)samples : 0.0f);
        c.metric("blocked stretches (2 m+)", (float)blockedStretches);
        c.metric("steepest edge on the walk (rise/run)", steepest);
        c.check("the walk reaches the deep band", depth(bottom) >= kDepth.deep);

        // Looks: the mouth, the first node in the middle band, the first in the deep band, the bottom.
        size_t mid1 = 0, deep1 = 0;
        for (size_t i = 0; i < S.path.size(); ++i) {
            if (!mid1 && depth(S.path[i]) >= kDepth.middle) mid1 = i;
            if (!deep1 && depth(S.path[i]) >= kDepth.deep) deep1 = i;
        }
        { // TEMP #2517: rock types along the walk by band
            int cnt[3][(int)RockType::Count] = {};
            for (size_t i = 0; i < S.path.size(); ++i) {
                const int band = i >= deep1 && deep1 ? 2 : i >= mid1 && mid1 ? 1 : 0;
                ++cnt[band][(int)f.rockTypeAt(S.path[i])];
            }
            for (int b = 0; b < 3; ++b) { printf("scenario: TEMP band %d rock:", b); for (int r = 0; r < (int)RockType::Count; ++r) printf(" %d", cnt[b][r]); printf("\n"); }
            for (int k : { 0, 1, 2, 3 }) { const size_t i = k == 0 ? 0 : k == 1 ? mid1 : k == 2 ? deep1 : S.path.size() - 1; printf("scenario: TEMP look %d depth %.0f rock %d\n", k, depth(S.path[i]), (int)f.rockTypeAt(S.path[i])); }
        }
        S.looks = { 0, mid1, deep1, S.path.size() - 1 };
        for (auto& l : S.looks) l = std::min(l, S.path.size() - 2); // each look faces the next node
        return true;
    });
    for (int k = 0; k < 4; ++k) {
        s.step("look " + std::to_string(k), 40.0, [k](ScenarioCtx& c) {
            if (S.path.size() < 2) return true;
            const size_t i = S.looks[(size_t)k];
            const Vector3 up = Vector3Normalize(S.path[i]);
            const Vector3 eye = Vector3Add(S.path[i], Vector3Scale(up, 0.5f));
            c.camera(eye, Vector3Add(S.path[i + 1], Vector3Scale(up, 0.5f)), up);
            if (c.t < 0.05) c.cue();
            c.waitingFor("the passage's terrain built (an idle world)");
            if (c.t < 3.0 || !WorldIdle()) return false;
            static const char* kName[4] = { "at the mouth", "into the middle band", "into the deep band", "the bottom" };
            c.grab(kName[k]);
            return true;
        });
    }
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("a walk from a cave mouth to the bottom of the caves (#2070 step 6): for a person to judge"); return true; });
}
