#include "rivers.h"
#include "devriver.h"
#include "envflag.h"
#include "erosion.h"
#include "riversolve.h"
#include "detmath.h"
#include "utils/cputhreads.h"
#include "utils/logger.h"
#include <atomic>
#include <unordered_map>

#include <raymath.h>
#include <algorithm>
#include <map>
#include <set>
#include <array>
#include <cmath>
#include <queue>
#include <thread>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>

int gRiverThreadsForTest = 0;
bool gOpenWaterReverseForTest = false;

namespace {
    // (#4052) One thread count for every river pass, capped by RAYLIBGAME_CPU_THREADS via CpuThreads().
    static int RiverThreads() { return gRiverThreadsForTest > 0 ? gRiverThreadsForTest : std::max(1, std::min(16, CpuThreads())); }
    const Vector3 kN[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    const Vector3 kU[6] = { { 0, 1, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { 0, 0, 1 }, { 1, 0, 0 }, { 1, 0, 0 } };
    const Vector3 kV[6] = { { 0, 0, 1 }, { 0, 0, -1 }, { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 } };

    constexpr float kDrop = 0.8f;         // water below the smooth land at a river node
    constexpr float kFallMin = 2.0f;      // m: a piece dropping more than this is a waterfall (#540)
    constexpr float kMinLevel = 0.3f;     // at the sea

    uint32_t Hash(uint32_t x, uint32_t seed) {
        uint32_t h = x * 2654435761u ^ seed * 0x9e3779b9u;
        h ^= h >> 16; h *= 0x7feb352du; h ^= h >> 15; h *= 0x846ca68bu; h ^= h >> 16;
        return h;
    }

    // (#2524) Valleys from the shapes stored at each piece's nodes. RAYLIBGAME_RIVER_CORRIDOR_STORED=0: from the noise at
    // the sample, as before (A/B; the node pass reads it too, so it is part of the river cache key).
    bool StoredCorridors() {
        static const bool on = !(getenv("RAYLIBGAME_RIVER_CORRIDOR_STORED") && getenv("RAYLIBGAME_RIVER_CORRIDOR_STORED")[0] == '0');
        return on;
    }
    PlanetErosion::ValleyShape ShapeAt(const PlanetErosion::ValleyShape& a, const PlanetErosion::ValleyShape& b, float t) {
        return { a.rim + (b.rim - a.rim) * t, a.depth + (b.depth - a.depth) * t, a.floorShare + (b.floorShare - a.floorShare) * t, a.wallExp + (b.wallExp - a.wallExp) * t };
    }

    // (#2525) The long profile's step: every node of a drainage tree (parent[k]: the node k drains to, -1 at a mouth; topo:
    // sources first) moves once toward the level it drains to, outlets first, by the implicit stream-power form
    // L = (L + f x L[parent]) / (1 + f) (unconditionally stable; f = erodibility x sqrt(discharge) x time / link length).
    // Levels only go down: by at most maxCut[k], never under floorL[k] nor under the node's receiver. Mouths keep theirs.
    // Levels that fell downstream before still do after.
    void GradeProfile(const std::vector<int>& topo, const std::vector<int>& parent, const std::vector<float>& f,
                      const std::vector<float>& maxCut, const std::vector<float>& floorL, std::vector<float>& L) {
        for (int i = (int)topo.size() - 1; i >= 0; --i) {
            const int k = topo[i], p = parent[k];
            if (p < 0 || maxCut[k] <= 0.0f) continue;
            const float graded = (L[k] + f[k] * L[p]) / (1.0f + f[k]);
            L[k] = std::min(L[k], std::max({ graded, L[k] - maxCut[k], floorL[k], L[p] }));
        }
    }

    // (#4042) Kahn topo on the parent graph (nodeParent[k]: node k drains to, -1: sea), sources first;
    // complete=false when a cycle left nodes unordered - the caller WARNs, never a silent partial order.
    std::vector<int> KahnTopo(int M, const std::vector<int>& nodeParent, bool& complete) {
        std::vector<int> indeg(M, 0);
        for (int k = 0; k < M; ++k) if (nodeParent[k] >= 0) ++indeg[nodeParent[k]];
        std::vector<int> topo; topo.reserve(M);
        for (int k = 0; k < M; ++k) if (indeg[k] == 0) topo.push_back(k);
        for (size_t i = 0; i < topo.size(); ++i) { const int p = nodeParent[topo[i]]; if (p >= 0 && --indeg[p] == 0) topo.push_back(p); }
        complete = topo.size() == (size_t)M;
        return topo;
    }

    // (#4042) Nodes from k up the parent graph to the sea or a timed node (toSea >= 0); capped at M so a cycle terminates.
    std::vector<int> UpToSea(int k, int M, const std::vector<int>& nodeParent, const std::vector<float>& toSea) {
        std::vector<int> chain;
        for (int x = k; x >= 0 && toSea[x] < 0.0f && (int)chain.size() < M; x = nodeParent[x]) chain.push_back(x);
        return chain;
    }
    // (#4042) Nodes from best down the parent graph to the sea; capped at M+1 entries.
    std::vector<int> DownToSea(int best, int M, const std::vector<int>& nodeParent) {
        std::vector<int> chain;
        for (int x = best; x >= 0 && (int)chain.size() <= M; x = nodeParent[x]) chain.push_back(x);
        return chain;
    }

    // (#4042) initBackSlopes' graph: upstream nodes in CSR (first/kids) plus position (a), half length, level (la), lake flag.
    struct BackSlopeGraph { std::vector<int> first, kids; std::vector<Vector3> a; std::vector<float> halfLen, la; std::vector<char> inLake; };

    int BackSlopeWalk(int root, const Vector3& rootA, const Vector3& axis, float rootLa, float kUp, const BackSlopeGraph& g, std::vector<float>& backSlope) {
        std::vector<char> visited(g.first.size() - 1, 0);
        std::vector<std::pair<int, float>> stack;
        stack.assign(1, { root, 0.0f });
        visited[root] = 1;
        int pops = 0;
        const int cap = 2 * (int)g.first.size() + 8;
        while (!stack.empty() && pops < cap) {
            const auto [x, up] = stack.back();
            stack.pop_back();
            ++pops;
            for (int e = g.first[x]; e < g.first[x + 1]; ++e) {
                const int c = g.kids[e];
                if (g.inLake[c]) continue;
                const Vector3 back = Vector3Subtract(rootA, g.a[c]);
                const float behind = std::max(Vector3DotProduct(back, axis), 0.3f * Vector3Length(back));
                if (behind > 1.0f) backSlope[root] = std::max(backSlope[root], (g.la[c] - rootLa) / behind);
                const float next = up + 2.0f * g.halfLen[c];
                if (next < kUp && !visited[c]) { visited[c] = 1; stack.push_back({ c, next }); }
            }
        }
        return pops;
    }

    float SegDist(Vector3 p, Vector3 a, Vector3 b, float& t) {
        const Vector3 ab = Vector3Subtract(b, a);
        const float l2 = Vector3DotProduct(ab, ab);
        t = l2 > 0.0f ? std::clamp(Vector3DotProduct(Vector3Subtract(p, a), ab) / l2, 0.0f, 1.0f) : 0.0f;
        return Vector3Distance(p, Vector3Add(a, Vector3Scale(ab, t)));
    }

    Vector3 CatmullRom(Vector3 p0, Vector3 p1, Vector3 p2, Vector3 p3, float t) {
        const float t2 = t * t, t3 = t2 * t;
        Vector3 r = Vector3Scale(p1, 2.0f);
        r = Vector3Add(r, Vector3Scale(Vector3Subtract(p2, p0), t));
        r = Vector3Add(r, Vector3Scale(Vector3Add(Vector3Subtract(Vector3Scale(p0, 2.0f), Vector3Scale(p1, 5.0f)), Vector3Subtract(Vector3Scale(p2, 4.0f), p3)), t2));
        r = Vector3Add(r, Vector3Scale(Vector3Add(Vector3Subtract(Vector3Scale(p1, 3.0f), p0), Vector3Subtract(p3, Vector3Scale(p2, 3.0f))), t3));
        return Vector3Scale(r, 0.5f);
    }
}

int RiverNetwork::cellOf(Vector3 d) const {
    int face = 0; float best = -2.0f;
    for (int f = 0; f < 6; ++f) { const float v = Vector3DotProduct(d, kN[f]); if (v > best) { best = v; face = f; } }
    const float da = 0.5f * PI / n;
    const float a = det::Atanf(Vector3DotProduct(d, kU[face]) / best), b = det::Atanf(Vector3DotProduct(d, kV[face]) / best);
    const int i = std::clamp((int)floorf((a + 0.25f * PI) / da), 0, n - 1), j = std::clamp((int)floorf((b + 0.25f * PI) / da), 0, n - 1);
    return (face * n + i) * n + j;
}

Vector3 RiverNetwork::centre(int c) const {
    const int face = c / (n * n), i = (c / n) % n, j = c % n;
    const float da = 0.5f * PI / n;
    const float a = -0.25f * PI + (i + 0.5f) * da, b = -0.25f * PI + (j + 0.5f) * da;
    return Vector3Normalize(Vector3Add(kN[face], Vector3Add(Vector3Scale(kU[face], det::Tanf(a)), Vector3Scale(kV[face], det::Tanf(b)))));
}

void RiverNetwork::neighbours(int c, int out[8]) const {
    const int face = c / (n * n), i = (c / n) % n, j = c % n;
    const float da = 0.5f * PI / n;
    int k = 0;
    for (int di = -1; di <= 1; ++di)
        for (int dj = -1; dj <= 1; ++dj) {
            if (di == 0 && dj == 0) continue;
            const float a = -0.25f * PI + (i + di + 0.5f) * da, b = -0.25f * PI + (j + dj + 0.5f) * da;
            const Vector3 d = Vector3Normalize(Vector3Add(kN[face], Vector3Add(Vector3Scale(kU[face], det::Tanf(a)), Vector3Scale(kV[face], det::Tanf(b)))));
            const int m = cellOf(d);
            out[k++] = m == c ? -1 : m;
        }
}

RiverNetwork::RiverNetwork(float radius, unsigned int seed, const std::function<float(Vector3)>& height, const Params& params) {
    R = radius;
    n = std::max(4, (int)ceilf(0.5f * PI * R / params.cell));
    cell = 0.5f * PI * R / n;
    const float riverCells = params.riverArea / (cell * cell); // cells draining here before a river starts
    auto tStage = std::chrono::steady_clock::now();
    const bool timeStages = EnvFlag("RAYLIBGAME_RIVER_TIMING");
    auto stage = [&](const char* what) { if (!timeStages) return; const auto t = std::chrono::steady_clock::now(); printf("rivers: before %s: %.2f s\n", what, std::chrono::duration<float>(t - tStage).count()); tStage = t; };
    const int N = 6 * n * n;
    st.cells = N; st.cellSize = cell;
    h.assign(N, 0.0f);
    {   // Heights on worker threads (the land function is pure).
        const int T = RiverThreads();
        std::vector<std::thread> pool;
        for (int t = 0; t < T; ++t)
            pool.emplace_back([&, t] { for (int c = t; c < N; c += T) h[c] = height(centre(c)); });
        for (auto& th : pool) th.join();
    }
    // The 8 neighbours of every cell, once, on threads: neighbours() costs trigonometry per call, and the flood and
    // the lake distances below called it ~20 M times (2.9 s of a 3.6 s build on the 200 m grid, #359).
    std::vector<int> nbTable((size_t)N * 8);
    {
        const int T = RiverThreads();
        std::vector<std::thread> pool;
        for (int t = 0; t < T; ++t)
            pool.emplace_back([&, t] { for (int c = t; c < N; c += T) neighbours(c, &nbTable[(size_t)c * 8]); });
        for (auto& th : pool) th.join();
    }
    auto nbOf = [&nbTable](int c, int out[8]) { std::copy_n(&nbTable[(size_t)c * 8], 8, out); };
    stage("heights + neighbours");
    // Priority flood from the sea: each cell drains to the cell that reached it; depressions fill to
    // their spill level (+1 cm per cell so every filled cell still drains).
    F.assign(N, 0.0f);
    parent.assign(N, -1);
    std::vector<unsigned char> seen(N, 0);
    std::vector<int> order;
    order.reserve(N);
    using QE = std::pair<float, int>;
    std::priority_queue<QE, std::vector<QE>, std::greater<QE>> q;
    // The sea, and the polar ice shelves (frozen sea raised a couple of metres): rivers end there.
    for (int c = 0; c < N; ++c) if (h[c] < 0.0f || (fabsf(centre(c).y) > 0.86f && h[c] < 3.0f)) h[c] = std::min(h[c], -0.01f);
    for (int c = 0; c < N; ++c) if (h[c] < 0.0f) { F[c] = h[c]; seen[c] = 1; q.push({ h[c], c }); }
    if (q.empty()) { int lo = 0; for (int c = 1; c < N; ++c) if (h[c] < h[lo]) lo = c; F[lo] = h[lo]; seen[lo] = 1; q.push({ h[lo], lo }); }
    int nb[8];
    while (!q.empty()) {
        const int c = q.top().second; q.pop();
        order.push_back(c);
        nbOf(c, nb);
        for (int k = 0; k < 8; ++k) {
            const int m = nb[k];
            if (m < 0 || seen[m]) continue;
            seen[m] = 1;
            F[m] = std::max(h[m], F[c] + 0.01f);
            parent[m] = c;
            q.push({ F[m], m });
        }
    }
    stage("flood");
    // Flow: each land cell adds itself, downstream.
    acc.assign(N, 0.0f);
    for (int c = 0; c < N; ++c) if (h[c] >= 0.0f) acc[c] = 1.0f;
    for (int k = (int)order.size() - 1; k >= 0; --k) { const int c = order[k]; if (parent[c] >= 0) acc[parent[c]] += acc[c]; }
    river.assign(N, 0);
    lake.assign(N, 0);
    lakeIdOf.assign(N, -1); lakes.clear();
    lakeLevel.assign(N, 0.0f);
    for (int c = 0; c < N; ++c) {
        if (h[c] < 0.0f) continue;
        ++st.landCells;
        if (acc[c] >= riverCells) { river[c] = 1; ++st.riverCells; }
    }
    stage("flow");
    // Lakes: each basin the flood filled (connected filled land cells) that is deep enough. Its
    // level is one value over the whole basin, and is held 3 m under the land just outside it (the
    // basin's edges, and kLakeMargin beyond them): the flood saw only cell centres, and between
    // them the real ground can fall lower, which stood the lake above its surroundings on walls.
    {
        std::vector<int> group(N, -1), cells;
        std::vector<unsigned char> filled(N, 0);
        for (int c = 0; c < N; ++c) filled[c] = h[c] >= 0.0f && F[c] - h[c] > 0.05f;
        for (int s = 0; s < N; ++s) {
            if (!filled[s] || group[s] >= 0) continue;
            cells.clear();
            cells.push_back(s);
            group[s] = s;
            float level = F[s], lowest = h[s];
            for (size_t i = 0; i < cells.size(); ++i) {
                const int c = cells[i];
                level = std::min(level, F[c]);
                lowest = std::min(lowest, h[c]);
                nbOf(c, nb);
                for (int k = 0; k < 8; ++k)
                    if (nb[k] >= 0 && filled[nb[k]] && group[nb[k]] < 0) { group[nb[k]] = s; cells.push_back(nb[k]); }
            }
            if (level - lowest <= params.lakeDepth || level <= 1.0f) continue; // a shallow dip: no lake
            // The land just outside: on each edge to a cell outside the basin, and kLakeMargin beyond.
            float rim = 1e30f;
            for (int c : cells) {
                nbOf(c, nb);
                const Vector3 pc = Vector3Scale(centre(c), R);
                for (int k = 0; k < 8; ++k) {
                    const int m = nb[k];
                    if (m < 0 || group[m] == s) continue;
                    const Vector3 pm = Vector3Scale(centre(m), R);
                    const Vector3 cm = Vector3Subtract(pm, pc);
                    const float len = Vector3Length(cm);
                    if (len < 1.0f) continue;
                    const bool diagonal = len > 1.25f * cell;
                    const Vector3 side = Vector3Normalize(Vector3CrossProduct(pc, cm));
                    for (float out : { 0.5f * cell, 0.5f * cell + kLakeMargin }) {
                        const Vector3 base = Vector3Add(pc, Vector3Scale(cm, (diagonal ? out * 1.41f : out) / len));
                        for (float s2 : { -0.5f, -0.25f, 0.0f, 0.25f, 0.5f }) {
                            if (diagonal && s2 != 0.0f) continue;
                            rim = std::min(rim, height(Vector3Normalize(Vector3Add(base, Vector3Scale(side, s2 * cell)))));
                        }
                    }
                }
            }
            level = std::min(level, rim - 3.0f);
            if (level - lowest <= params.lakeDepth || level <= 1.0f) continue;
            {   // The lake's id and extent (#360: small ones are drainable).
                Vector3 sum{ 0, 0, 0 };
                for (int c : cells) sum = Vector3Add(sum, centre(c));
                LakeInfo li; li.dir = Vector3Normalize(sum); li.level = level; li.depth = level - lowest; li.cells = (int)cells.size();
                for (int c : cells) li.r = std::max(li.r, Vector3Distance(li.dir, centre(c)) * R + 0.75f * cell);
                for (int c : cells) { lake[c] = 1; lakeLevel[c] = level; lakeIdOf[c] = (int)lakes.size(); ++st.lakeCells; }
                lakes.push_back(li);
            }
        }
    }
    stage("lakes");
    // Steps from each cell to the nearest lake cell (breadth first), for cheap "lake near" tests.
    lakeSteps.assign(N, 255);
    {
        std::vector<int> frontier, next;
        for (int c = 0; c < N; ++c) if (lake[c]) { lakeSteps[c] = 0; frontier.push_back(c); }
        for (int d = 1; d < 255 && !frontier.empty(); ++d) {
            next.clear();
            for (int c : frontier) {
                nbOf(c, nb);
                for (int k = 0; k < 8; ++k) if (nb[k] >= 0 && lakeSteps[nb[k]] == 255) { lakeSteps[nb[k]] = (unsigned char)d; next.push_back(nb[k]); }
            }
            frontier.swap(next);
        }
    }
    stage("lake distances");
    // The largest tributary of each node (the curves pass through it).
    mainChild.assign(N, -1);
    for (int c = 0; c < N; ++c) {
        if (!river[c]) continue;
        const int p = parent[c];
        if (p >= 0 && (mainChild[p] < 0 || acc[c] > acc[mainChild[p]])) mainChild[p] = c;
    }
    // Curves: each link c -> parent as K pieces, Catmull-Rom through the neighbouring nodes plus a meander that
    // vanishes at the nodes (so links join up). The points first: the levels below sample the ground along them.
    constexpr int K = 8;
    std::vector<int> curveOf(N, -1);
    std::vector<Vector3> curvePts;
    for (int c = 0; c < N; ++c) {
        if (!river[c] || parent[c] < 0) continue;
        const int p = parent[c];
        const bool sea = !river[p];
        const Vector3 P1 = Vector3Scale(centre(c), R), P2 = Vector3Scale(centre(p), R);
        const Vector3 P0 = mainChild[c] >= 0 ? Vector3Scale(centre(mainChild[c]), R) : Vector3Add(P1, Vector3Subtract(P1, P2));
        const Vector3 P3 = !sea && parent[p] >= 0 ? Vector3Scale(centre(parent[p]), R) : Vector3Add(P2, Vector3Subtract(P2, P1));
        const float segLen = Vector3Distance(P1, P2);
        const uint32_t hs = Hash((uint32_t)c, seed);
        const float amp = ((hs >> 8) * (1.0f / 16777216.0f) * 2.0f - 1.0f) * std::min(params.meander * segLen, 70.0f);
        curveOf[c] = (int)curvePts.size();
        curvePts.push_back(P1);
        for (int k = 1; k <= K; ++k) {
            const float t = (float)k / K;
            Vector3 q2 = CatmullRom(P0, P1, P2, P3, t);
            const Vector3 up = Vector3Normalize(q2);
            const Vector3 tan = Vector3Subtract(CatmullRom(P0, P1, P2, P3, std::min(1.0f, t + 0.01f)), CatmullRom(P0, P1, P2, P3, std::max(0.0f, t - 0.01f)));
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, tan));
            q2 = Vector3Add(q2, Vector3Scale(side, amp * det::Sinf(PI * t)));
            curvePts.push_back(Vector3Scale(Vector3Normalize(q2), R));
        }
    }
    stage("curves");
    // The fine ground along each link (#359): with no bank fill, a level above it would stand on nothing.
    std::vector<float> fineMin(N, 1e30f), pointGround; // pointGround: the fine ground at each curve point (#190)
    if (params.fineHeight) pointGround.assign(curvePts.size(), 1e30f);
    if (params.fineHeight) {
        std::vector<int> links;
        for (int c = 0; c < N; ++c) if (curveOf[c] >= 0) links.push_back(c);
        const int T = RiverThreads();
        std::vector<std::thread> pool;
        for (int t = 0; t < T; ++t)
            pool.emplace_back([&, t] {
                for (size_t i = t; i < links.size(); i += T) {
                    const int c = links[i];
                    float m = 1e30f;
                    for (int k = 0; k <= K; ++k) { const float g = params.fineHeight(Vector3Normalize(curvePts[curveOf[c] + k])); pointGround[curveOf[c] + k] = g; m = std::min(m, g); }
                    fineMin[c] = m;
                }
            });
        for (auto& th : pool) th.join();
    }
    stage("fine ground");
    // Levels: a running minimum downstream (children before parents in reverse flood order).
    L.assign(N, 0.0f); hw.assign(N, 0.0f); dep.assign(N, 0.0f);
    // A floor: no river runs below the next lake downstream (it must arrive at the lake's surface).
    // The floor only falls going downstream (a lake's level is above anything it drains to), and so
    // does the running minimum, so their maximum does too.
    std::vector<float> floorLevel(N, kMinLevel);
    for (int c : order) {
        const float below = parent[c] >= 0 ? floorLevel[parent[c]] : kMinLevel;
        floorLevel[c] = lake[c] ? std::max(lakeLevel[c], below) : below;
    }
    std::vector<float> minChild(N, 1e30f);
    for (int k = (int)order.size() - 1; k >= 0; --k) {
        const int c = order[k];
        if (!river[c]) continue;
        // The fine ground lowers a level by at most 8 m: a ravine or deep gully crossing the link (90 m) dragged the
        // level down, the running minimum carried it on and the valley carving dug a canyon to it (#359). Over such a
        // notch the water spans it.
        const float fineCap = std::min(F[c], std::max(fineMin[c], F[c] - 8.0f));
        L[c] = std::max(floorLevel[c], std::min(lake[c] ? lakeLevel[c] : fineCap - kDrop, minChild[c]));
        const float s = sqrtf(acc[c] * cell * cell / 7.06e6f); // widths by drained area (m^2): as before for the same river
        hw[c] = std::min(3.0f + 2.5f * s, 45.0f);
        dep[c] = std::min(1.2f + 0.6f * s, 6.0f);
        if (parent[c] >= 0) minChild[parent[c]] = std::min(minChild[parent[c]], L[c]);
        if (h[c] > 700.0f) ++st.riverCellsAbove700;
        if (mainChild[c] < 0) st.highestSource = std::max(st.highestSource, h[c]);
    }
    // The level at each curve point: interpolated along the link, and with the fine ground (#190) at the sea where the
    // ground there is already under it (the coarse cells put the mouth offshore of the real coast, so a river stood
    // 1.2 m over the sea at the shoreline: the flowing water overfilled and never settled). Upstream first, a running
    // minimum within each link and from its children, so the level never rises downstream.
    // With the fine ground (the bake, #540): the level follows the ground, not a straight line between the nodes - that
    // stood as a wall of water where the ground fell faster than the line (a cliff) and cut a trench where it rose. Each
    // point takes the highest ground over itself and the next kAhead points (~50 m) less kDrop: a notch narrower than that
    // is spanned (a gully crossing would otherwise drag the river down, #359), while past a cliff, where the ground stays
    // low, the level drops - a waterfall, the river going on at the ground below it.
    constexpr int kAhead = 2;
    static const bool stepped = !(getenv("RAYLIBGAME_RIVER_STEPS") && getenv("RAYLIBGAME_RIVER_STEPS")[0] == '0'); // 0: the old straight levels (A/B)
    std::vector<float> pointLevel(curvePts.size(), 0.0f), endCap(N, 1e30f);
    for (int k = (int)order.size() - 1; k >= 0; --k) {
        const int c = order[k];
        if (curveOf[c] < 0) continue;
        const int p = parent[c];
        const float la = L[c], lb = !river[p] ? kMinLevel : L[p];
        const bool follow = stepped && !pointGround.empty() && !lake[c];
        auto groundAt = [&](int i) { // point i of this link; past its end, on into the parent's curve
            if (i <= K) return pointGround[curveOf[c] + i];
            if (river[p] && curveOf[p] >= 0) return pointGround[curveOf[p] + std::min(i - K, K)];
            return pointGround[curveOf[c] + K];
        };
        float run = endCap[c];
        for (int i = 0; i <= K; ++i) {
            float lv = la + (lb - la) * (float)i / K;
            if (follow) {
                float ahead = -1e30f;
                for (int j = 0; j <= kAhead; ++j) ahead = std::max(ahead, groundAt(i + j));
                lv = std::max(floorLevel[c], ahead - kDrop);
            }
            // Only at a real coast: the link's cell is lowland by the sea (inland, ground under 0 m is a ravine, a gully
            // or a basin, and dropping the river there cut a canyon), and never under the next lake downstream.
            if (!pointGround.empty() && pointGround[curveOf[c] + i] < 0.0f && h[c] < 3.0f) lv = std::max(floorLevel[c], std::min(lv, kMinLevel));
            run = std::min(run, lv);
            pointLevel[curveOf[c] + i] = run;
        }
        endCap[p] = std::min(endCap[p], run);
    }
    // Every link ends at the level its parent starts with (#540): a tributary following its own ground arrived above the
    // main river at the confluence (the surface rose there walking downstream); now it falls into it, as a hanging valley.
    if (stepped)
        for (int c = 0; c < N; ++c) {
            const int p = parent[c];
            if (curveOf[c] >= 0 && p >= 0 && river[p] && curveOf[p] >= 0)
                pointLevel[curveOf[c] + K] = std::min(pointLevel[curveOf[c] + K], pointLevel[curveOf[p]]);
        }
    for (int c = 0; c < N; ++c) {
        if (curveOf[c] < 0) continue;
        const int p = parent[c];
        const bool sea = !river[p];
        if (sea) ++st.mouths;
        const float wa = hw[c], wb = sea ? hw[c] * 1.2f : hw[p];
        const float da = dep[c], db = sea ? dep[c] : dep[p];
        // The reach's slope over the whole link (~200 m; its falls included): how fast it runs (#595: the bed material).
        const float linkLen = std::max(1.0f, Vector3Distance(curvePts[curveOf[c]], curvePts[curveOf[c] + K]));
        const float reachSlope = std::max(0.0f, pointLevel[curveOf[c]] - pointLevel[curveOf[c] + K]) / linkLen;
        for (int k = 1; k <= K; ++k) {
            const float t = (float)k / K, t0 = (float)(k - 1) / K;
            const Vector3 a = curvePts[curveOf[c] + k - 1], b = curvePts[curveOf[c] + k];
            pieces.push_back({ a, b, pointLevel[curveOf[c] + k - 1], pointLevel[curveOf[c] + k], wa + (wb - wa) * t0, wa + (wb - wa) * t, da + (db - da) * t0, da + (db - da) * t });
            Piece& pc = pieces.back();
            pc.mid = Vector3Scale(Vector3Add(a, b), 0.5f); pc.halfLen = 0.5f * Vector3Distance(a, b);
            pc.reachSlope = reachSlope;
            // A waterfall (#540): the level holds to the cliff's edge - where the ground first falls under it - and drops
            // there, not in a ramp of water standing out over the drop.
            if (stepped && params.fineHeight && pc.la - pc.lb > kFallMin) {
                auto ground = [&](float u) { return params.fineHeight(Vector3Normalize(Vector3Lerp(a, b, u))); };
                float lo = 0.0f, hi = 1.0f;
                for (int s = 1; s <= 8; ++s) if (ground(s / 8.0f) < pc.la) { hi = s / 8.0f; lo = (s - 1) / 8.0f; break; }
                if (hi < 1.0f) for (int it = 0; it < 5; ++it) { const float m = 0.5f * (lo + hi); (ground(m) < pc.la ? hi : lo) = m; }
                pc.fallT = hi;
            }
        }
    }
    stage("levels + pieces");
    // Index: each piece in every cell within the carving reach of it (one ring of 420 m cells; two of 200 m ones).
    index.assign(N, {});
    reachM = params.maxReach;
    const int rings = std::max(1, (int)ceilf(reachM / cell));
    std::vector<int> near, frontier, next;
    for (int i = 0; i < (int)pieces.size(); ++i) {
        const Vector3 mid = Vector3Scale(Vector3Add(pieces[i].a, pieces[i].b), 0.5f);
        near.assign(1, cellOf(Vector3Normalize(mid)));
        frontier = near;
        for (int r = 0; r < rings; ++r) {
            next.clear();
            for (int c : frontier) { nbOf(c, nb); for (int k = 0; k < 8; ++k) if (nb[k] >= 0 && std::find(near.begin(), near.end(), nb[k]) == near.end()) { near.push_back(nb[k]); next.push_back(nb[k]); } }
            frontier.swap(next);
        }
        for (int c : near) index[c].push_back(i);
    }
    for (auto& v : index) { std::sort(v.begin(), v.end()); v.erase(std::unique(v.begin(), v.end()), v.end()); }
    stage("index");
    // The longest river (source to sea), for stats and tests.
    std::vector<float> len(N, 0.0f);
    for (int k = (int)order.size() - 1; k >= 0; --k) { const int c = order[k]; if (river[c] && parent[c] >= 0) len[parent[c]] = std::max(len[parent[c]], len[c] + cell); }
    for (int c = 0; c < N; ++c) if (river[c]) st.longestKm = std::max(st.longestKm, (len[c] + cell) / 1000.0f);
}

static thread_local bool tNatural = false; // a NaturalScope is open on this thread (#656)
RiverNetwork::NaturalScope::NaturalScope() : prev(tNatural) { tNatural = true; }
RiverNetwork::NaturalScope::~NaturalScope() { tNatural = prev; }

RiverNetwork::Hit RiverNetwork::nearest(Vector3 dir, float reach) const {
    Hit hit;
    const auto& list = index[cellOf(dir)];
    if (list.empty()) return hit;
    const Vector3 p = Vector3Scale(dir, R);
    // The nearest piece - unless the point lies inside more than one channel (a tributary running beside the main river
    // in one canyon, two reaches across a bend): then the lowest of those levels, as the higher water would spill into the
    // lower one (on the strata's cliff bands the nearest one rose 8 m walking down the longest river).
    // Only a piece's span counts for that: a point in its round end cap (past a joint) belongs to the neighbour whose span
    // holds it. With valley-wide rivers a 19 m cap reached up the next piece and its joint level stood as a step across
    // the water (#637). Caps still hold points no span does (the outside of a bend, a head, a mouth).
    Hit inside, insideCap;
    inside.level = insideCap.level = 1e30f;
    // (#2875) A cap's joint end: a lower cap must not steal a span result whose piece ends at that joint.
    Vector3 spanEnds[32];
    int nSpanEnds = 0;
    bool spanEndsFull = false;
    Vector3 capEnd{};
    bool capEndValid = false;
    auto fill = [&](Hit& h, const Piece& pc, float d, float t, int i) {
        h.dist = d;
        h.level = pc.fallT < 0.0f ? pc.la + (pc.lb - pc.la) * t : t < pc.fallT ? pc.la : pc.lb; // a waterfall steps (#540)
        h.halfWidth = pc.wa + (pc.wb - pc.wa) * t;
        h.depth = pc.da + (pc.db - pc.da) * t;
        h.down = Vector3Normalize(pc.la >= pc.lb ? Vector3Subtract(pc.b, pc.a) : Vector3Subtract(pc.a, pc.b)); // levels fall downstream
        h.slope = pc.reachSlope;
        h.piece = i;
        // Less flow than its natural (#656): a lower, narrower river; none, the water at its bed (drawn as nothing: a dry bed).
        if (flowAny.load(std::memory_order_relaxed) && flowCur && !tNatural) {
            const float f = flowCur[i].load(std::memory_order_relaxed) / 1024.0f;
            if (f < 0.999f) { h.level -= h.depth * (1.0f - det::Powf(std::max(f, 0.0f), 0.4f)) + 0.3f * (1.0f - std::min(1.0f, f * 10.0f)); h.halfWidth *= sqrtf(std::max(f, 0.0f)); h.depth *= det::Powf(std::max(f, 0.0f), 0.4f); }
        }
    };
    for (int i : list) {
        const Piece& pc = pieces[i];
        // Bounding sphere first: no closer than its surface (most pieces in a cell are far away). A piece can hold the
        // point within its half width (45 m at most) even when another is nearer.
        const float dc = Vector3Distance(p, pc.mid) - pc.halfLen;
        if (dc >= std::max(hit.dist, 46.0f)) continue;
        float t;
        const float d = SegDist(p, pc.a, pc.b, t);
        if (d < hit.dist) fill(hit, pc, d, t, i);
        if (d < pc.wa + (pc.wb - pc.wa) * t) {
            Hit h;
            fill(h, pc, d, t, i);
            Hit& best = t > 0.0f && t < 1.0f ? inside : insideCap;
            if (h.level < best.level) {
                if (&best == &insideCap) { capEnd = t <= 0.0f ? pc.a : pc.b; capEndValid = true; }
                best = h;
            }
            if (t > 0.0f && t < 1.0f && !spanEndsFull) { // span holds the point: record both ends (stack, no heap: hot query)
                if (nSpanEnds < 32) spanEnds[nSpanEnds++] = pc.a; else spanEndsFull = true;
                if (nSpanEnds < 32) spanEnds[nSpanEnds++] = pc.b; else spanEndsFull = true;
            }
        }
        // (#641) A fall's plunge pool: the lower water out to the pool's rim, wider than the river (the half width reported is
        // the distance at which the rim lies along this point's line out from the river).
        float pdc;
        if (const FallSite* s = poolAt(i, p, pdc)) {
            Hit h;
            fill(h, pc, d, t, i);
            h.level = std::min(h.level, pc.lb);
            h.halfWidth = std::max(h.halfWidth, d + (s->poolR - pdc));
            if (h.level < inside.level) inside = h;
        }
    }
    // A cap at a joint can be lower than a span piece crossing it: the lower water wins (the higher would spill into it),
    // unless the span piece ends at the cap's joint (#2875: its interpolated level already accounts for that joint).
    bool capSteals = false;
    if (insideCap.level < inside.level && capEndValid && inside.level < 1e29f) {
        if (!spanEndsFull) {
            capSteals = true;
            for (int k = 0; k < nSpanEnds; ++k)
                if (Vector3Distance(spanEnds[k], capEnd) <= 1.0f) { capSteals = false; break; } // 1 m: span ends at the cap's joint
        }
    } else if (insideCap.level < inside.level) {
        capSteals = true; // no span (or no cap end recorded): the lone cap wins as before
    }
    if (capSteals) hit = insideCap;
    else if (inside.level < 1e29f) hit = inside;
    else if (insideCap.level < 1e29f) hit = insideCap;
    hit.found = hit.dist < reach;
    return hit;
}

float RiverNetwork::distToCell(Vector3 d, int c) const {
    // Equiangular cube-sphere: angles in the cell's face frame are (very nearly) arc lengths.
    const int face = c / (n * n), i = (c / n) % n, j = c % n;
    const float dn = Vector3DotProduct(d, kN[face]);
    if (dn < 0.2f) return 1e30f;
    const float da = 0.5f * PI / n;
    const float a = det::Atanf(Vector3DotProduct(d, kU[face]) / dn), b = det::Atanf(Vector3DotProduct(d, kV[face]) / dn);
    const float a0 = -0.25f * PI + i * da, b0 = -0.25f * PI + j * da;
    const float ea = std::max({ a0 - a, 0.0f, a - (a0 + da) }), eb = std::max({ b0 - b, 0.0f, b - (b0 + da) });
    return sqrtf(ea * ea + eb * eb) * R;
}

bool RiverNetwork::lakeAt(Vector3 dir, float& level, float& outside) const { int id; return lakeAt(dir, level, outside, id); }

bool RiverNetwork::lakeAt(Vector3 dir, float& level, float& outside, int& id) const {
    if (bake) return fineLakeAt(dir, level, outside, id);
    const int c = cellOf(dir);
    id = -1;
    if (lake[c]) { level = lakeLevel[c]; outside = 0.0f; id = lakeIdOf[c]; return true; }
    if (lakeSteps[c] != 1) return false;
    // Next to a lake: within the margin of a lake cell (the nearest; the highest on a tie).
    int nb[8];
    neighbours(c, nb);
    bool found = false;
    for (int k = 0; k < 8; ++k) {
        const int m = nb[k];
        if (m < 0 || !lake[m]) continue;
        const float d = distToCell(dir, m);
        if (d >= 2.0f * kLakeMargin) continue; // the water ends at the margin; the bank fades out by twice it
        if (!found || d < outside - 0.01f || (d < outside + 0.01f && lakeLevel[m] > level)) { level = lakeLevel[m]; outside = d; id = lakeIdOf[m]; found = true; }
    }
    return found;
}

bool RiverNetwork::lakeNear(Vector3 dir, float extent) const {
    const int s = lakeSteps[cellOf(dir)];
    if (s == 255) return false;
    // A cell s steps away is at least (s - 1) cells from the lake's cells.
    return (float)std::max(0, s - 1) * cell <= extent + kLakeMargin;
}

bool RiverNetwork::riverNear(Vector3 dir, float extent) const {
    const int c = cellOf(dir);
    if (index[c].empty()) return false;
    const Hit h2 = nearest(dir, 60.0f + extent);
    return h2.found && h2.dist < h2.halfWidth * 1.3f + extent;
}

int RiverNetwork::checkDownstream(float& worstRise, float& worstShrink) const {
    worstRise = 0.0f; worstShrink = 0.0f;
    int links = 0;
    for (int c = 0; c < (int)river.size(); ++c) {
        if (!river[c] || parent[c] < 0 || !river[parent[c]]) continue;
        ++links;
        worstRise = std::max(worstRise, L[parent[c]] - L[c]);
        worstShrink = std::max(worstShrink, hw[c] - hw[parent[c]]);
    }
    for (const Piece& pc : pieces) {
        worstRise = std::max(worstRise, pc.lb - pc.la);
        if (!bake) worstShrink = std::max(worstShrink, pc.wa - pc.wb);
    }
    if (bake) { // bake-native: every node draining into another, and junctions continuous (#607): each piece ends at its outlet's level
        for (int k = 0; k < (int)nodeParent.size(); ++k) {
            const int p = nodeParent[k];
            if (p < 0) continue;
            ++links;
            worstRise = std::max(worstRise, fabsf(pieces[nodePiece[k]].lb - pieces[nodePiece[p]].la)); // a step at the junction
            // The discharge's width never shrinks downstream; the drawn width may (#637: a river fills ~0.8 of the valley floor
            // it wore, and narrows where the valley does, into a gorge).
            worstShrink = std::max(worstShrink, nodeDisc[k] - nodeDisc[p]);
        }
    }
    return links;
}

void RiverNetwork::longestPath(float step, std::vector<Vector3>& dirs, std::vector<float>& levels) const {
    dirs.clear(); levels.clear();
    if (bake) { // bake-native (#547): the node with the longest run to the sea, then its pieces node by node
        const int M = (int)nodeCell.size();
        std::vector<float> toSea(M, -1.0f);
        for (int k = 0; k < M; ++k) {
            std::vector<int> chain = UpToSea(k, M, nodeParent, toSea);
            // The stop node is never in chain (UpToSea stops before pushing it): seed with its cached
            // distance, or 0 at the sea / on a capped cyclic walk — the base walk's semantics.
            const int stop = chain.empty() ? -1 : nodeParent[chain.back()];
            float d = stop >= 0 && toSea[stop] >= 0.0f ? toSea[stop] : 0.0f;
            for (int i = (int)chain.size() - 1; i >= 0; --i) { d += 2.0f * pieces[nodePiece[chain[i]]].halfLen; toSea[chain[i]] = d; }
        }
        int best = -1;
        for (int k = 0; k < M; ++k) if (best < 0 || toSea[k] > toSea[best]) best = k;
        for (int x : DownToSea(best, M, nodeParent)) {
            const Piece& pc = pieces[nodePiece[x]];
            const float len = 2.0f * pc.halfLen;
            for (float s = 0.0f; s < len; s += step) {
                const float t = s / len;
                dirs.push_back(Vector3Normalize(Vector3Lerp(pc.a, pc.b, t)));
                levels.push_back(pc.fallT < 0.0f ? pc.la + (pc.lb - pc.la) * t : t < pc.fallT ? pc.la : pc.lb);
            }
        }
        return;
    }
    // The source with the longest run to the sea.
    int best = -1, bestLen = 0;
    for (int c = 0; c < (int)river.size(); ++c) {
        if (!river[c] || mainChild[c] >= 0) continue;
        int len = 0;
        for (int x = c; x >= 0 && river[x]; x = parent[x]) ++len;
        if (len > bestLen) { bestLen = len; best = c; }
    }
    if (best < 0) return;
    // Walk its pieces (each link's 8 pieces were stored together, in order).
    std::vector<int> firstPiece(river.size(), -1);
    int k = 0;
    for (int c = 0; c < (int)river.size(); ++c) if (river[c] && parent[c] >= 0) { firstPiece[c] = k; k += 8; }
    for (int x = best; x >= 0 && river[x]; x = parent[x]) {
        if (firstPiece[x] < 0) break;
        for (int i = firstPiece[x]; i < firstPiece[x] + 8; ++i) {
            const Piece& pc = pieces[i];
            const float len = Vector3Distance(pc.a, pc.b);
            for (float s = 0.0f; s < len; s += step) {
                const float t = s / len;
                dirs.push_back(Vector3Normalize(Vector3Lerp(pc.a, pc.b, t)));
                levels.push_back(pc.fallT < 0.0f ? pc.la + (pc.lb - pc.la) * t : t < pc.fallT ? pc.la : pc.lb);
            }
        }
    }
}

RiverNetwork::RiverNetwork(float radius, unsigned int seed, const std::function<float(Vector3)>& height) : RiverNetwork(radius, seed, height, Params()) {}

void RiverNetwork::forEachCentrePoint(float step, const std::function<void(Vector3, float, float)>& fn) const {
    for (const Piece& pc : pieces) {
        const int n = std::max(1, (int)ceilf(2.0f * pc.halfLen / step));
        for (int i = 0; i < n; ++i) {
            const float t = (i + 0.5f) / n;
            const float level = pc.fallT < 0.0f ? pc.la + (pc.lb - pc.la) * t : t < pc.fallT ? pc.la : pc.lb;
            fn(Vector3Normalize(Vector3Lerp(pc.a, pc.b, t)), level, pc.da + (pc.db - pc.da) * t);
        }
    }
}

std::vector<RiverNetwork::Fall> RiverNetwork::waterfalls() const {
    std::vector<Fall> out;
    for (const Piece& pc : pieces) {
        if (pc.fallT < 0.0f) continue;
        Fall f;
        f.lip = Vector3Normalize(Vector3Lerp(pc.a, pc.b, pc.fallT));
        f.down = Vector3Normalize(Vector3Subtract(pc.b, pc.a));
        f.drop = pc.la - pc.lb;
        f.top = pc.la;
        f.halfWidth = pc.wa + (pc.wb - pc.wa) * pc.fallT;
        f.t = pc.fallT;
        f.linkLen = 2.0f * pc.halfLen;
        f.depth = pc.da + (pc.db - pc.da) * pc.fallT;
        if (pc.site >= 0) { f.poolRadius = sites[pc.site].poolR; f.poolDepth = sites[pc.site].poolD; }
        out.push_back(f);
    }
    return out;
}

void RiverNetwork::forEachFallNear(Vector3 dir, float reach, const std::function<void(const Fall&)>& fn) const {
    // (#2528 part 1) The per-cell index, as forEachPieceNearId; the Fall fields are waterfalls()'s, same expressions.
    const Vector3 p = Vector3Scale(dir, R);
    for (int i : index[cellOf(dir)]) {
        const Piece& pc = pieces[i];
        if (pc.fallT < 0.0f) continue;
        if (Vector3Distance(p, pc.mid) - pc.halfLen >= reach) continue;
        Fall f;
        f.lip = Vector3Normalize(Vector3Lerp(pc.a, pc.b, pc.fallT));
        f.down = Vector3Normalize(Vector3Subtract(pc.b, pc.a));
        f.drop = pc.la - pc.lb;
        f.top = pc.la;
        f.halfWidth = pc.wa + (pc.wb - pc.wa) * pc.fallT;
        f.t = pc.fallT;
        f.linkLen = 2.0f * pc.halfLen;
        f.depth = pc.da + (pc.db - pc.da) * pc.fallT;
        if (pc.site >= 0) { f.poolRadius = sites[pc.site].poolR; f.poolDepth = sites[pc.site].poolD; }
        if (Vector3Distance(p, Vector3Scale(f.lip, R)) < reach) fn(f);
    }
}

// (#2526 step 5c) Lake rule: level = spill height. RAYLIBGAME_LAKE_SPILL=1 on, default off; RAYLIBGAME_STILL_WATER=0
// (5b's master switch) forces the old rule. Read per call: a unit test setenvs at runtime.
static bool LakeSpillRule() {
    const char* s = getenv("RAYLIBGAME_LAKE_SPILL");
    if (!s || s[0] == '0') return false;
    const char* m = getenv("RAYLIBGAME_STILL_WATER");
    return !m || m[0] != '0';
}

// ---- Open lakes and ponds (#6398) ----
// The generator's levels come from the bake's flood, and the ground the game shows is not the bake's: lakes stood with a
// side open to lower dry ground and drained under S0 water. Each lake with no river outlet, and each still pond, is
// flooded on the game's ground at 4 m from its own water; when the water gets out (into lower water, the sea, or past
// 500 m of dry ground) under the level, the level comes down to that rim. Rounds: every flood of a round reads the levels
// of the round before, so the order of the bodies does not matter; levels only go down, and a round's changes send the
// bodies that met them through the next, until nothing changes (connected water ends at one level: the lower).
namespace {
    constexpr float kOpenStep = 4.0f;       // m: the flood's grid
    constexpr float kOpenDryReach = 500.0f; // m of dry path past the water: the water is out
    constexpr float kOpenFreed = 300.0f;    // m past a dropped lake's radius: further off, no pond's rule saw it
    constexpr float kOpenBank = 30.0f;      // m past a pond's reach: its shore rule shapes no ground further
    constexpr float kOpenUnder = 0.1f;      // m: a lowered body stands this far under its rim (the bank follows the level: at the rim it crept)
    constexpr int kOpenRounds = 200;        // the bank follows the level down, so one body can move many times
    constexpr int kOpenPatience = 16;       // moves of one lake before its step under the rim doubles every 4th (it creeps)
    constexpr int kOpenMaxDouble = 4;       // ... at most this often: 1.5 m under the rim just found
    constexpr size_t kOpenMaxCells = 4000000;

    // Grid points already taken: bit blocks of 64 x 64.
    struct OpenSeen {
        std::unordered_map<uint64_t, std::array<uint64_t, 64>> blocks;
        size_t count = 0;
        bool take(int i, int j) {
            const uint64_t key = ((uint64_t)(uint32_t)(i >> 6) << 32) | (uint32_t)(j >> 6);
            auto [it, fresh] = blocks.try_emplace(key);
            if (fresh) it->second.fill(0);
            uint64_t& row = it->second[j & 63];
            const uint64_t bit = 1ull << (i & 63);
            if (row & bit) return false;
            row |= bit;
            ++count;
            return true;
        }
    };
}

void RiverNetwork::settleOpenWater(const Params& params, float lakeDepth, const std::vector<int>& endLakes) {
    const int nLakes = (int)lakes.size();
    std::vector<std::vector<int>> cellsOf(nLakes);
    for (const auto& fl : fineLake) cellsOf[fl.second].push_back(fl.first);
    for (auto& v : cellsOf) std::sort(v.begin(), v.end());
    std::vector<char> outlet(nLakes, 0), gone(nLakes, 0);
    for (int g : nodeCell) if (const auto it = fineLake.find(g); it != fineLake.end()) outlet[it->second] = 1; // a river runs through: kept
    for (int i : endLakes) outlet[i] = 1; // (#6436) a river ends in it: kept
    std::vector<float> lakeFrom(nLakes), lakeFloor(nLakes, 1e30f);
    for (int i = 0; i < nLakes; ++i) lakeFrom[i] = lakes[i].level;

    // Ponds: keyed by bake index; `from`/`floor` are those of the pond before its first change. A pond's floor is its
    // bowl's (the terrain digs it under whatever level it gets, so lower ground within its shore says nothing of what is
    // left, and a level far under the bowl would dig a pit).
    struct PondState { float from = 0.0f, floor = 0.0f; Vector3 dir{}; bool changed = false; };
    std::map<int, PondState> pondState;
    std::set<int> firstPonds;
    std::vector<OpenPond> ponds;
    std::unordered_map<uint64_t, std::vector<int>> pondGrid;
    constexpr float kGrid = 200.0f; // m: larger than a pond's reach
    auto gridKey = [](int x, int y, int z) { return ((uint64_t)(x & 0x1FFFFF) << 42) | ((uint64_t)(y & 0x1FFFFF) << 21) | (uint64_t)(z & 0x1FFFFF); };
    // The pond list, asked again only where it can have changed: every pond at first, then those with a new cap and
    // those near a dropped lake (nothing else a pond's rule reads changes during the pass).
    const std::vector<std::pair<int, Vector3>> sites = params.openPond && params.openPondShore ? params.openPondSites() : std::vector<std::pair<int, Vector3>>();
    std::vector<OpenPond> found(sites.size());
    std::vector<char> has(sites.size(), 0), stale(sites.size(), 1);
    auto gather = [&] {
        ponds.clear(); pondGrid.clear();
        for (size_t i = 0; i < sites.size(); ++i) {
            if (stale[i]) has[i] = params.openPond(*this, sites[i].first, found[i]);
            stale[i] = 0;
            if (has[i]) ponds.push_back(found[i]);
        }
        for (int i = 0; i < (int)ponds.size(); ++i) {
            const Vector3 p = Vector3Scale(ponds[i].dir, R);
            pondGrid[gridKey((int)floorf(p.x / kGrid), (int)floorf(p.y / kGrid), (int)floorf(p.z / kGrid))].push_back(i);
        }
    };
    // The highest pond whose water covers d (by its shore), or -1.
    auto pondAt = [&](Vector3 d) {
        if (ponds.empty()) return -1;
        const Vector3 p = Vector3Scale(d, R);
        const int x = (int)floorf(p.x / kGrid), y = (int)floorf(p.y / kGrid), z = (int)floorf(p.z / kGrid);
        int best = -1;
        for (int dz = -1; dz <= 1; ++dz) for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
            const auto it = pondGrid.find(gridKey(x + dx, y + dy, z + dz));
            if (it == pondGrid.end()) continue;
            for (int i : it->second) {
                const OpenPond& q = ponds[i];
                const float dist = Vector3Distance(d, q.dir) * R;
                if (dist >= q.reach * 1.05f || dist >= params.openPondShore(q, d) * 1.05f) continue;
                if (best < 0 || q.level > ponds[best].level || (q.level == ponds[best].level && q.bake < ponds[best].bake)) best = i;
            }
        }
        return best;
    };

    struct Body { bool pond; int id; }; // id: the lake's, or the pond's bake index
    struct Flood { float spill = 0.0f, floor = 1e30f, water = -2e30f; // water: the lower water at the spill (none: -2e30)
        std::vector<int> metLakes, metPonds; };
    auto flood = [&](Body body, int pondIdx) {
        Flood out;
        const OpenPond* own = body.pond ? &ponds[pondIdx] : nullptr;
        const Vector3 c = own ? own->dir : lakes[body.id].dir;
        const float level = own ? own->level : lakes[body.id].level;
        out.spill = level;
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(c, fabsf(c.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const Vector3 t2 = Vector3CrossProduct(t1, c);
        auto dirAt = [&](int i, int j) {
            return Vector3Normalize(Vector3Add(c, Vector3Scale(Vector3Add(Vector3Scale(t1, i * kOpenStep), Vector3Scale(t2, j * kOpenStep)), 1.0f / R)));
        };
        struct Cell { float g, other; int i, j, dry; bool mine, sea; // other: the level of lower water here, else kNone
            bool operator<(const Cell& o) const { return g != o.g ? g > o.g : i != o.i ? i > o.i : j > o.j; } };
        constexpr float kNone = -2e30f;
        std::priority_queue<Cell> q;
        std::vector<std::pair<int, int>> inside; // the lake's own cells: under its level by the shore rule, free
        OpenSeen seen;
        std::set<int> metL, metP;
        auto add = [&](int i, int j, int dry) {
            if (!seen.take(i, j)) return;
            const Vector3 d = dirAt(i, j);
            if (!own) if (const auto it = fineLake.find(bake->flowCellOf(d)); it != fineLake.end() && it->second == body.id) { inside.push_back({ i, j }); return; }
            float lv = 0.0f, lo = 0.0f; int lid = -1;
            const bool near = lakeAt(d, lv, lo, lid);
            if (near && (own || lid != body.id)) metL.insert(lid);
            const int at = pondAt(d);
            if (at >= 0 && (!own || ponds[at].bake != own->bake)) metP.insert(ponds[at].bake);
            // A pond's own flood meets its bank too, which stands outside its water; else the pond whose water is here.
            const OpenPond* shaped = own && Vector3Distance(d, own->dir) * R < own->reach + kOpenBank ? own : at >= 0 ? &ponds[at] : nullptr;
            const float g = params.openGround(*this, d, shaped);
            if (g >= level) return;
            Cell cell{ g, kNone, i, j, dry, false, false };
            const bool ownPond = own && Vector3Distance(d, own->dir) * R < std::min(own->reach, params.openPondShore(*own, d)) * 1.05f;
            bool wet = false;
            float water = kNone;
            if (near && lo < kLakeMargin) { if (!own && lid == body.id) { wet = true; cell.mine = true; } else if (g < lv) { wet = true; water = lv; } }
            else { const Hit rh = nearest(d, 60.0f); if (rh.found && rh.dist < rh.halfWidth * 1.05f && g < rh.level) { wet = true; water = rh.level; } }
            if (ownPond) { cell.mine = true; wet = true; water = kNone; }
            else if (at >= 0 && (!own || ponds[at].bake != own->bake) && g < ponds[at].level && ponds[at].level > water) { wet = true; water = ponds[at].level; cell.mine = false; }
            if (cell.mine) cell.dry = 0;
            else if (wet) {
                if (water >= level) return; // water as high as this one: a barrier
                cell.other = water;
            }
            cell.sea = !wet && g <= 0.0f;
            q.push(cell);
        };
        auto around = [&](int i, int j, int dry) { add(i + 1, j, dry); add(i - 1, j, dry); add(i, j + 1, dry); add(i, j - 1, dry); };
        auto drain = [&] {
            while (!inside.empty() && seen.count < kOpenMaxCells) {
                const auto [i, j] = inside.back();
                inside.pop_back();
                around(i, j, 0);
            }
        };
        if (own) add(0, 0, 0);
        else for (int g : cellsOf[body.id]) {
            const Vector3 d = bake->flowDir(g);
            const float k = Vector3DotProduct(d, c);
            const Vector3 off = Vector3Scale(Vector3Subtract(Vector3Scale(d, 1.0f / k), c), R);
            add((int)lroundf(Vector3DotProduct(off, t1) / kOpenStep), (int)lroundf(Vector3DotProduct(off, t2) / kOpenStep), 0);
        }
        drain();
        const int budget = (int)(kOpenDryReach / kOpenStep);
        float high = -1e30f, best = level;
        while (!q.empty() && seen.count < kOpenMaxCells) {
            const Cell cell = q.top();
            q.pop();
            high = std::max(high, cell.g);
            if (high >= best) break;
            if (cell.other != kNone) { // that water's level: one surface
                if (const float at = std::max(high - kOpenUnder, cell.other); at < best) { best = at; out.water = cell.other; }
                continue;
            }
            if ((cell.sea && high > 0.0f) || cell.dry >= budget) {
                if (high - kOpenUnder < best) { best = high - kOpenUnder; out.water = kNone; }
                continue;
            }
            around(cell.i, cell.j, cell.mine ? 1 : cell.dry + 1);
            drain();
        }
        out.spill = best;
        out.metLakes.assign(metL.begin(), metL.end());
        out.metPonds.assign(metP.begin(), metP.end());
        // What would be left of a lake: the lowest ground over its cells (only asked of one that would move).
        if (!own && best < level) {
            const int steps = std::max(1, (int)(0.5f * st.cellSize / kOpenStep));
            for (int g : cellsOf[body.id]) {
                const Vector3 d = bake->flowDir(g);
                const Vector3 u = Vector3Normalize(Vector3CrossProduct(d, fabsf(d.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
                const Vector3 v = Vector3CrossProduct(u, d);
                for (int a = -steps; a <= steps; ++a)
                    for (int b = -steps; b <= steps; ++b) {
                        const Vector3 p = Vector3Normalize(Vector3Add(d, Vector3Scale(Vector3Add(Vector3Scale(u, a * kOpenStep), Vector3Scale(v, b * kOpenStep)), 1.0f / R)));
                        if (bake->flowCellOf(p) == g) out.floor = std::min(out.floor, params.openGround(*this, p, nullptr));
                    }
            }
        }
        return out;
    };

    std::vector<Flood> lakeFlood(nLakes);
    std::map<int, Flood> pondFlood;
    std::set<int> movedLakes, movedPonds;
    std::vector<int> moves(nLakes, 0);
    const int T = RiverThreads();
    int rounds = 0;
    for (; rounds < kOpenRounds; ++rounds) {
        gather();
        std::vector<std::pair<Body, int>> todo; // the body, its index in ponds
        auto met = [&](const Flood& f) {
            for (int i : f.metLakes) if (movedLakes.count(i)) return true;
            for (int i : f.metPonds) if (movedPonds.count(i)) return true;
            return false;
        };
        for (int i = 0; i < nLakes; ++i)
            if (!outlet[i] && !gone[i] && (rounds == 0 || movedLakes.count(i) || met(lakeFlood[i]))) todo.push_back({ { false, i }, -1 });
        for (int i = 0; i < (int)ponds.size(); ++i) {
            const int b = ponds[i].bake;
            if (rounds == 0) firstPonds.insert(b);
            if (rounds == 0 || movedPonds.count(b) || !pondFlood.count(b) || met(pondFlood[b])) todo.push_back({ { true, b }, i });
        }
        if (todo.empty()) break;
        if (gOpenWaterReverseForTest) std::reverse(todo.begin(), todo.end());
        std::vector<Flood> res(todo.size());
        std::atomic<size_t> next{ 0 };
        std::vector<std::thread> pool;
        for (int t = 0; t < T; ++t)
            pool.emplace_back([&] { for (size_t k; (k = next++) < todo.size();) res[k] = flood(todo[k].first, todo[k].second); });
        for (auto& th : pool) th.join();
        // Apply: nothing above reads what is written here until the next round.
        movedLakes.clear(); movedPonds.clear();
        bool removed = false;
        for (size_t k = 0; k < todo.size(); ++k) {
            const Body b = todo[k].first;
            const float spill = res[k].spill;
            if (!b.pond) {
                lakeFlood[b.id] = std::move(res[k]);
                LakeInfo& li = lakes[b.id];
                const float floor = lakeFloor[b.id] = std::min(lakeFloor[b.id], lakeFlood[b.id].floor);
                if (spill >= li.level) continue;
                movedLakes.insert(b.id);
                const int late = std::max(0, ++moves[b.id] - kOpenPatience) / 4;
                // A creeping lake steps past the rim just found, never past the lower water its water gets out into.
                const float level = late ? std::max(spill - kOpenUnder * (float)((1 << std::min(late, kOpenMaxDouble)) - 1), lakeFlood[b.id].water) : spill;
                li.level = level;
                li.depth = std::max(0.0f, level - floor);
                if (level - floor <= lakeDepth || level <= 1.0f) { gone[b.id] = 1; removed = true; }
            } else {
                const OpenPond& p = ponds[todo[k].second];
                PondState& ps = pondState[b.id];
                if (!ps.changed) { ps.from = p.level; ps.floor = p.level - p.depth; ps.dir = p.dir; }
                const float floor = ps.floor;
                pondFlood[b.id] = std::move(res[k]);
                if (spill >= p.level) continue;
                movedPonds.insert(b.id);
                ps.changed = true;
                pondCaps[b.id] = (spill - floor <= lakeDepth || spill <= 1.0f) ? kPondGone : spill;
            }
        }
        for (size_t i = 0; i < sites.size(); ++i) {
            if (movedPonds.count(sites[i].first)) stale[i] = 1;
            for (size_t k = 0; k < todo.size(); ++k) {
                const Body b = todo[k].first;
                if (!b.pond && movedLakes.count(b.id) && gone[b.id] && Vector3Distance(sites[i].second, lakes[b.id].dir) * R < lakes[b.id].r + kOpenFreed) stale[i] = 1;
            }
        }
        if (removed)
            for (auto it = fineLake.begin(); it != fineLake.end();) it = gone[it->second] ? fineLake.erase(it) : std::next(it);
        if (movedLakes.empty() && movedPonds.empty()) break;
    }
    if (rounds >= kOpenRounds) printf("rivers: open water: still moving after %d rounds: %d lakes, %d ponds\n", rounds, (int)movedLakes.size(), (int)movedPonds.size());

    // What changed, and the dropped lakes out of the list (ids stay in the lakes' order).
    changes.clear();
    std::vector<float> lakeDrop, pondDrop;
    int lakesDropped = 0, pondsDropped = 0, pondsNew = 0;
    for (int i = 0; i < nLakes; ++i) {
        if (!gone[i] && lakes[i].level >= lakeFrom[i]) continue;
        changes.push_back({ lakes[i].dir, lakeFrom[i], lakes[i].level, false, gone[i] != 0 });
        if (gone[i]) ++lakesDropped; else lakeDrop.push_back(lakeFrom[i] - lakes[i].level);
    }
    gather();
    for (const auto& [b, ps] : pondState) {
        if (!ps.changed) continue;
        float cap = 0.0f;
        const bool dropped = pondCap(b, cap) && cap == kPondGone;
        changes.push_back({ ps.dir, ps.from, dropped ? 0.0f : cap, true, dropped });
        if (dropped) ++pondsDropped; else pondDrop.push_back(ps.from - cap);
    }
    for (const OpenPond& p : ponds) if (!firstPonds.count(p.bake)) ++pondsNew;
    std::vector<int> newId(nLakes, -1);
    std::vector<LakeInfo> kept;
    for (int i = 0; i < nLakes; ++i)
        if (!gone[i]) { newId[i] = (int)kept.size(); kept.push_back(lakes[i]); }
    lakes.swap(kept);
    st.lakeCells = (int)fineLake.size();
    for (auto& fl : fineLake) fl.second = newId[fl.second];
    auto median = [](std::vector<float>& v) { if (v.empty()) return 0.0f; std::sort(v.begin(), v.end()); return v[v.size() / 2]; };
    const float ml = median(lakeDrop), mp = median(pondDrop);
    printf("rivers: open water: lakes %d lowered (median %.2f m), %d dropped of %d; ponds %d lowered (median %.2f m), %d dropped, %d new; %d rounds\n",
           (int)lakeDrop.size(), ml, lakesDropped, nLakes, (int)pondDrop.size(), mp, pondsDropped, pondsNew, rounds + 1);
}

// ---- Bake-native rivers (#547, #607, #608, #609) ----

RiverNetwork::RiverNetwork(const PlanetErosion& ero, float radius, const Params& params) {
    bake = &ero;
    R = radius;
    n = std::max(4, (int)ceilf(0.5f * PI * R / params.cell)); // the index grid (as the old network's cells)
    cell = 0.5f * PI * R / n;
    reachM = params.maxReach;
    const int N = 6 * n * n, G = ero.flowCells();
    const float fineM = 0.5f * PI * R / sqrtf((float)G / 6.0f); // ~50 m
    st.cells = G; st.cellSize = fineM;
    // The nodes: every bake cell on land draining params.riverArea or more, in cell order.
    std::unordered_map<int, int> nodeOf;
    for (int g = 0; g < G; ++g) {
        if (ero.flowHeight(g) <= 0.0f) continue;
        ++st.landCells;
        if (ero.flowArea(g) >= params.riverArea) { nodeOf[g] = (int)nodeCell.size(); nodeCell.push_back(g); }
    }
    const int M = (int)nodeCell.size();
    st.riverCells = M;
    // The bake's heights as the runtime ground has them (#903): biomes reshape the ground after the bake (a swamp pulled 24 m
    // down left its rivers standing in the air), so every height a level comes from moves with it.
    auto shifted = [&](int g, float h) {
        if (params.groundHeight) h = params.groundHeight(h); // (#6436) the one way in for the bake's heights
        return params.regionalShift ? h + params.regionalShift(ero.flowDir(g), h) : h;
    };
    auto groundOf = [&](int g) { return shifted(g, ero.flowHeight(g)); };
    std::unordered_map<int, float> fillLevel;
    for (const auto& fc : ero.filledCells()) fillLevel[fc.first] = shifted(fc.first, fc.second);
    // Lakes: the flood's filled basins deeper than params.lakeDepth. RAYLIBGAME_LAKE_SPILL=1 (5c) levels a basin at its spill
    // height, the lowest ground on its rim; off, at its highest filled height (the flood's jitter climbs across a basin's
    // flat floor, and the lowest stood under the ground at its far side: dry lake beds).
    {
        std::unordered_map<int, int> comp;
        int nb[8];
        for (const auto& fc : ero.filledCells()) {
            if (comp.count(fc.first)) continue;
            std::vector<int> cells(1, fc.first);
            comp[fc.first] = fc.first;
            float level = fillLevel[fc.first], lowest = groundOf(fc.first), rim = 1e30f;
            for (size_t i = 0; i < cells.size(); ++i) {
                ero.flowNeighbours(cells[i], nb);
                for (int k = 0; k < 8; ++k) {
                    if (nb[k] < 0) continue;
                    if (fillLevel.count(nb[k])) {
                        if (!comp.count(nb[k])) { comp[nb[k]] = fc.first; cells.push_back(nb[k]); }
                    } else rim = std::min(rim, groundOf(nb[k])); // unfilled neighbour: the rim
                }
                level = std::max(level, fillLevel[cells[i]]);
                lowest = std::min(lowest, groundOf(cells[i]));
            }
            if (LakeSpillRule() && rim < 1e29f) level = rim; // (#2526 step 5c) the spill height, not the jitter-climbed max
            if (level - lowest <= params.lakeDepth || level <= 1.0f) continue;
            LakeInfo li; Vector3 sum{ 0, 0, 0 };
            for (int c : cells) sum = Vector3Add(sum, ero.flowDir(c));
            li.dir = Vector3Normalize(sum); li.level = level; li.depth = level - lowest; li.cells = (int)cells.size();
            for (int c : cells) li.r = std::max(li.r, Vector3Distance(li.dir, ero.flowDir(c)) * R + fineM);
            const int id = (int)lakes.size();
            for (int c : cells) { fineLake[c] = id; fillLevel[c] = level; }
            st.lakeCells += (int)cells.size();
            lakes.push_back(li);
        }
    }
    // Links and levels: a node's own level is its lake's, or the filled surface, or its worn channel's ground plus 0.8 of
    // the incision the bake gave it (the water fills most of the channel). Then, upstream first, never above what drains
    // into it, and never under the next lake downstream (a river arrives at a lake's surface).
    // A river widens and deepens from nothing at its head (#625: one was born 8 m wide at a waterfall): 0 at riverArea, full at 4x.
    const float riverA = params.riverArea;
    auto headRamp = [riverA](float a) { return std::clamp((a / riverA - 1.0f) / 3.0f, 0.0f, 1.0f); };
    nodeParent.assign(M, -1);
    std::vector<float> own(M), area(M), L(M, 0.0f), floorL(M, kMinLevel);
    std::vector<int> seaCell(M, -1), mainChildN(M, -1);
    for (int k = 0; k < M; ++k) {
        const int g = nodeCell[k];
        area[k] = ero.flowArea(g);
        const auto fl = fillLevel.find(g);
        // A head starts as a seep (#625): its water rises from the ground with the drainage (none at riverArea, the full 0.8 of
        // the incision at 4x it).
        own[k] = fl != fillLevel.end() ? fl->second : groundOf(g) + 0.8f * PlanetErosion::IncisionDepth(area[k]) * headRamp(area[k]);
        const int r = ero.flowReceiver(g);
        const auto it = r >= 0 ? nodeOf.find(r) : nodeOf.end();
        if (it != nodeOf.end()) { nodeParent[k] = it->second; }
        else { seaCell[k] = r; ++st.mouths; }
    }
    bool topoComplete = true; std::vector<int> topo = KahnTopo(M, nodeParent, topoComplete);
    if (!topoComplete) LOG_WARN("rivers", "river graph has a cycle: %d of %d nodes ordered", (int)topo.size(), M);
    for (int i = (int)topo.size() - 1; i >= 0; --i) { // downstream first: the next lake's level
        const int k = topo[i], p = nodeParent[k];
        const float below = p >= 0 ? floorL[p] : kMinLevel;
        const auto lk = fineLake.find(nodeCell[k]);
        floorL[k] = lk != fineLake.end() ? std::max(lakes[lk->second].level, below) : below;
    }
    for (int k : topo) { const int p = nodeParent[k]; if (p >= 0 && (mainChildN[p] < 0 || area[k] > area[mainChildN[p]])) mainChildN[p] = k; }
    // Positions: each node's cell centre eased toward its main tributary's and its outlet's (shared by every link that
    // meets there, so the curves join exactly and the 50 m grid's stairs soften).
    std::vector<Vector3> centreN(M), pos(M);
    for (int k = 0; k < M; ++k) centreN[k] = ero.flowDir(nodeCell[k]);
    for (int k = 0; k < M; ++k) {
        const Vector3 a = mainChildN[k] >= 0 ? centreN[mainChildN[k]] : centreN[k];
        const Vector3 b = nodeParent[k] >= 0 ? centreN[nodeParent[k]] : centreN[k];
        pos[k] = Vector3Normalize(Vector3Add(Vector3Scale(centreN[k], 0.5f), Vector3Add(Vector3Scale(a, 0.25f), Vector3Scale(b, 0.25f))));
    }
    // #1988 (option B): the meander. Every node moves along the bake's noise field, so the links wind off the 50 m grid
    // path (lake nodes stay: the lake is the bake's); the valley carve follows the moved line.
    if (params.meanderShift) for (int k = 0; k < M; ++k) if (!fineLake.count(nodeCell[k])) pos[k] = params.meanderShift(pos[k], area[k]);
    // Widths and depths by drainage. A head's trickle is at least 2 m wide and 0.5 m deep (#631: a 1.6 m x 0.3 m one showed
    // as an empty trench - the water mesh draws nothing under 0.15 m, and coarser terrain never resolved the channel).
    // Discharge (#637, user: most rivers 10-20 m wide, the big ones where several join 30-50 m and several metres deep): each
    // node's own drainage times its runoff (params.runoff: wetter climates and a busier water cycle give more water per km^2),
    // plus all its tributaries bring - so a river never narrows flowing into drier country. Hydraulic geometry on it: full
    // width 6 + 8 s m (s = sqrt(discharge area / 7.06 km^2): ~14 m at s = 1, ~38 m at s = 4, at most 60 m), depth 1 + 0.7 s m
    // (at most 6 m); a head still ramps up from its trickle.
    std::vector<float> wetArea = area; // the discharge, as an area drained at the default runoff (m^2)
    if (params.runoff) {
        std::vector<float> runoff(M, 1.0f);
        const int T = RiverThreads();
        std::vector<std::thread> pool;
        for (int t = 0; t < T; ++t) pool.emplace_back([&, t] { for (int k = t; k < M; k += T) runoff[k] = std::max(0.05f, params.runoff(pos[k])); });
        for (auto& th : pool) th.join();
        // Each node's own drainage (its area less its tributaries') at its runoff, accumulated downstream (sources first).
        std::vector<float> childArea(M, 0.0f);
        for (int k = 0; k < M; ++k) if (nodeParent[k] >= 0) childArea[nodeParent[k]] += area[k];
        std::vector<float> acc(M, 0.0f);
        for (int k = 0; k < M; ++k) acc[k] = std::max(0.0f, area[k] - childArea[k]) * runoff[k];
        for (int k : topo) { wetArea[k] = acc[k]; if (nodeParent[k] >= 0) acc[nodeParent[k]] += acc[k]; }
    }
    auto sOf = [&](int k) { return sqrtf(wetArea[k] / 7.06e6f); };
    // (#637) The valley floor each river wore: from the node, out both ways across its link in 2 m steps to 60 m, while the
    // ground beside it stays within 0.5 m of the water's level; the narrower side is the floor's half width. A river fills
    // ~0.8 of it (x valleyFill, from the water cycle): the discharge width alone left 2-5 m streams in 30-50 m worn sand
    // valleys, which read as dry beds (#1438's slides).
    std::vector<float> floorHalf(M, 0.0f);
    if (params.bankHeight && params.valleyFill > 0.0f) {
        const int T = RiverThreads();
        std::vector<std::thread> pool;
        for (int t = 0; t < T; ++t)
            pool.emplace_back([&, t] {
                for (int k = t; k < M; k += T) {
                    if (fillLevel.count(nodeCell[k])) continue; // lakes keep their own shores
                    const Vector3 P = Vector3Scale(pos[k], R);
                    const Vector3 Q = nodeParent[k] >= 0 ? Vector3Scale(pos[nodeParent[k]], R) : P;
                    const Vector3 along = Vector3Length(Vector3Subtract(Q, P)) > 1.0f ? Vector3Normalize(Vector3Subtract(Q, P))
                                         : Vector3Normalize(Vector3CrossProduct(pos[k], fabsf(pos[k].y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
                    const Vector3 side = Vector3Normalize(Vector3CrossProduct(along, pos[k]));
                    float reach[2] = { 0.0f, 0.0f };
                    for (int s = 0; s < 2; ++s)
                        for (float off = 2.0f; off <= 60.0f; off += 2.0f) {
                            if (params.bankHeight(Vector3Normalize(Vector3Add(P, Vector3Scale(side, (s ? 1.0f : -1.0f) * off)))) > own[k] + 0.5f) break;
                            reach[s] = off;
                        }
                    floorHalf[k] = std::min(reach[0], reach[1]);
                }
            });
        for (auto& th : pool) th.join();
    }
    auto discOf = [&](int k) { return std::min(3.0f + 4.0f * sOf(k), 30.0f); };
    auto widthOf = [&](int k) { // half width: the discharge's, or the valley floor's share when wider
        const float valley = std::min(0.8f * floorHalf[k], 30.0f) * params.valleyFill;
        return std::max(1.0f, std::max(discOf(k), valley) * headRamp(area[k]));
    };
    // The bank hold's half width: the discharge's alone, so the levels don't move with the valley fill (#637: sampling the
    // banks at the filled width read other ground and stepped neighbouring pieces' levels apart by up to 1 m).
    auto discWidthOf = [&](int k) { return std::max(1.0f, discOf(k) * headRamp(area[k])); };
    auto depthOf = [&](int k) { return std::max(0.5f, std::min(1.0f + 0.7f * sOf(k), 6.0f) * headRamp(area[k])); };
    // Banks (#640): the bake's level stood over the real ground beside a third of the rivers (the runtime adds detail the
    // bake's 50 m cells average away), and the water ended there as a wall. Each node's level is held 0.3 m under the bank
    // ground sampled 2 m and 6 m beyond both edges, at the node and halfway along its link, lowered by at most kMaxLower
    // (a deeper deficit is a slope the river runs along, not a bank: cutting that far made trenches). In parallel: ~6 field
    // samples a node.
    if (params.bankHeight) {
        constexpr float kMaxLower = 3.0f;
        const bool perchedOld = EnvFlag("RAYLIBGAME_RIVER_PERCHED_OLD"); // (#1520) A/B: =1 the 3 m limit everywhere
        const int T = RiverThreads();
        std::vector<std::thread> pool;
        for (int t = 0; t < T; ++t)
            pool.emplace_back([&, t] {
                for (int k = t; k < M; k += T) {
                    if (fillLevel.count(nodeCell[k])) continue; // lakes and filled basins keep the flood's level
                    const Vector3 P = Vector3Scale(pos[k], R);
                    const Vector3 Q = nodeParent[k] >= 0 ? Vector3Scale(pos[nodeParent[k]], R) : P;
                    const Vector3 along = Vector3Length(Vector3Subtract(Q, P)) > 1.0f ? Vector3Normalize(Vector3Subtract(Q, P))
                                         : Vector3Normalize(Vector3CrossProduct(pos[k], fabsf(pos[k].y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
                    const Vector3 side = Vector3Normalize(Vector3CrossProduct(along, pos[k]));
                    const float half = discWidthOf(k);
                    float capS[2] = { 1e30f, 1e30f }; // per side
                    const Vector3 at[2] = { P, Vector3Scale(Vector3Add(P, Q), 0.5f) };
                    for (int a = 0; a < 2; ++a)
                        for (float off : { half + 2.0f, half + 6.0f }) {
                            if (a == 1 && off > half + 2.0f) continue;
                            for (int s = 0; s < 2; ++s)
                                capS[s] = std::min(capS[s], params.bankHeight(Vector3Normalize(Vector3Add(at[a], Vector3Scale(side, (s ? 1.0f : -1.0f) * off)))) - 0.3f);
                        }
                    const float cap = std::min(capS[0], capS[1]);
                    // (#1520) Both banks far under the level is water perched over falling ground (rapids on gullied slopes stood
                    // 6-9 m over the ground on both sides, a tilted floating slab): no slope to run along, so it goes all the way
                    // down to where it would spill. One high bank keeps the limit (a river along a slope: no trench into it).
                    const bool perched = capS[0] < own[k] - kMaxLower && capS[1] < own[k] - kMaxLower && !perchedOld;
                    own[k] = perched ? std::min(own[k], cap) : std::max(std::min(own[k], cap), own[k] - kMaxLower);
                }
            });
        for (auto& th : pool) th.join();
    }
    // (#6436) A node's eased position can lie in a lake its cell is not part of: the river ends there, at the lake's level.
    // Only where the squeeze acts; under its knee the levels stay as they were.
    std::vector<int> endLakes; // (#6398) the open-water pass keeps these
    for (int k = 0; params.groundHeight && k < M; ++k)
        if (const auto it = fineLake.find(ero.flowCellOf(pos[k])); it != fineLake.end() && !fillLevel.count(nodeCell[k]))
            if (const float lv = lakes[it->second].level; params.groundHeight(lv) != lv) { own[k] = std::min(own[k], lv); endLakes.push_back(it->second); }
    std::vector<float> minChild(M, 1e30f);
    for (int k : topo) {
        L[k] = std::max(floorL[k], std::min(own[k], minChild[k]));
        const int p = nodeParent[k];
        if (p >= 0) minChild[p] = std::min(minChild[p], L[k]);
    }
    // (#2525, surface model step 4) The long profile by rock. The levels above follow the ground link by link; a river
    // grades its bed by what it runs on. One implicit stream-power step per node, outlets first (the Braun-Willett form the
    // bake uses): a node moves toward the level it drains to by f = kProfile x the bed rock's erodibility x sqrt(discharge)
    // per 50 m of link, so a soft reach settles toward its base level (in steady state it cuts f x its link's drop) and a
    // big river grades more than a stream. A resistant bed keeps its level: a node is lowered by at most params.rockCut on the
    // softest rock, fading to nothing at hardness kHoldHard (the levels only go down - water never rises over its banks -
    // and the valleys follow them, so the limit is how deep a soft reach may trench). The drop a soft reach gives up
    // gathers on the resistant bed upstream of it: a link from a resistant bed onto a bed softer by kStepContrast, dropping
    // more than kFallMin, is a waterfall, its lip where the rock changes along the link (or where the ground first falls
    // under its level, if sooner). Lakes, filled basins and mouths keep their levels. RAYLIBGAME_RIVER_PROFILE=0: off (A/B).
    // GUESSES: kProfile 1, rockCut 6 m (20 with RAYLIBGAME_RIVER_REACHES), kHoldHard 0.5 (every rock but the soft beds holds), kStepContrast 0.3.
    constexpr float kProfile = 1.0f, kHoldHard = 0.5f, kStepContrast = 0.3f;
    const bool profile = params.bedRock && !(getenv("RAYLIBGAME_RIVER_PROFILE") && getenv("RAYLIBGAME_RIVER_PROFILE")[0] == '0');
    std::vector<float> rockT(M, -1.0f); // a rock step's place along its link (0..1), -1: none
    std::vector<char> softBed(M, 0);    // the bed is soft rock: its steep links are rapids the river graded, not falls
    if (profile) {
        std::vector<BedRock> rock(M);
        const int T = RiverThreads();
        auto parallel = [&](const std::function<void(int)>& fn) {
            std::vector<std::thread> pool;
            for (int t = 0; t < T; ++t) pool.emplace_back([&, t] { for (int k = t; k < M; k += T) fn(k); });
            for (auto& th : pool) th.join();
        };
        parallel([&](int k) { rock[k] = params.bedRock(pos[k], L[k] - depthOf(k)); });
        for (int k = 0; k < M; ++k) softBed[k] = rock[k].hardness < kHoldHard;
        const std::vector<float> before = L;
        long lowered = 0; double cutSum = 0.0; float cutMax = 0.0f;
        std::vector<float> f(M, 0.0f), maxCut(M, 0.0f);
        for (int k = 0; k < M; ++k) {
            const int p = nodeParent[k];
            if (p < 0 || fillLevel.count(nodeCell[k])) continue; // mouths, lakes and filled basins keep their levels
            f[k] = kProfile * rock[k].erodibility * sOf(k) * 50.0f / std::max(1.0f, Vector3Distance(pos[k], pos[p]) * R);
            maxCut[k] = params.rockCut * std::clamp((kHoldHard - rock[k].hardness) / (kHoldHard - 0.1f), 0.0f, 1.0f);
        }
        GradeProfile(topo, nodeParent, f, maxCut, floorL, L);
        for (int k = 0; k < M; ++k)
            if (L[k] < before[k] - 0.01f) { ++lowered; cutSum += before[k] - L[k]; cutMax = std::max(cutMax, before[k] - L[k]); }
        // The rock steps: where along the link the bed turns softer (bisected at the upper node's bed height).
        std::atomic<int> steps{ 0 };
        parallel([&](int k) {
            const int p = nodeParent[k];
            if (p < 0 || fillLevel.count(nodeCell[k]) || L[k] - L[p] <= kFallMin || rock[k].hardness < kHoldHard || rock[k].hardness - rock[p].hardness < kStepContrast) return;
            const float h = L[k] - depthOf(k), soft = rock[k].hardness - 0.5f * kStepContrast;
            float lo = 0.0f, hi = 1.0f;
            for (int it = 0; it < 5; ++it) {
                const float m = 0.5f * (lo + hi);
                (params.bedRock(Vector3Normalize(Vector3Lerp(pos[k], pos[p], m)), h).hardness < soft ? hi : lo) = m;
            }
            rockT[k] = std::clamp(hi, 0.1f, 0.9f);
            ++steps;
        });
        LOG_INFO("Rivers", "long profile by rock (#2525): %ld of %d nodes lowered, mean %.2f m, most %.2f m; %d rock steps over %.1f m\n",
                 lowered, M, lowered ? cutSum / lowered : 0.0, cutMax, steps.load(), kFallMin);
    }
    // A link's fall: steep worn ground (#540), or a rock step (#2525); never near a head (#625), and with the profile never
    // from a soft bed (its gorge head lies back at the soft rock's slope, so the lip stood out over it: most of the falls
    // hanging or on a ledge on seed 2554 were these).
    auto fallHere = [&](int k, float la, float lb, float halfLen) {
        return headRamp(area[k]) >= 1.0f && !softBed[k] && (la - lb > std::max(kFallMin, 0.8f * halfLen) || (rockT[k] >= 0.0f && la - lb > kFallMin));
    };
    // Pieces: one per link, node to node (or into the sea cell).
    nodePiece.assign(M, -1);
    for (int k = 0; k < M; ++k) {
        const int p = nodeParent[k];
        const Vector3 A = Vector3Scale(pos[k], R);
        const Vector3 B = p >= 0 ? Vector3Scale(pos[p], R) : Vector3Scale(seaCell[k] >= 0 ? ero.flowDir(seaCell[k]) : pos[k], R);
        const float la = L[k], lb = p >= 0 ? L[p] : std::min(la, kMinLevel);
        const float wa = widthOf(k), wb = p >= 0 ? widthOf(p) : wa * 1.2f;
        const float da = depthOf(k), db = p >= 0 ? depthOf(p) : da;
        Piece pc{ A, B, la, lb, wa, wb, da, db };
        pc.mid = Vector3Scale(Vector3Add(A, B), 0.5f); pc.halfLen = 0.5f * Vector3Distance(A, B);
        pc.reachSlope = std::max(0.0f, la - lb) / std::max(1.0f, 2.0f * pc.halfLen);
        // (#2524) The valley at both nodes, kept with the link: a link and the next one down share the node, so the valley
        // runs on unbroken across it.
        pc.ca = PlanetErosion::valleyShape(wa, ero.valleyNoise(Vector3Normalize(A)));
        pc.cb = PlanetErosion::valleyShape(wb, ero.valleyNoise(Vector3Normalize(B)));
        pc.inLake = fineLake.count(nodeCell[k]) && (p < 0 || fineLake.count(nodeCell[p]));
        // A waterfall only where the worn ground itself drops steeply (#540; more than 0.4 m per m over the link): there the level
        // holds to where the ground first falls under it. A gentler drop is a rapid, its level along the link: stepping
        // every steep 50 m link wore flat terraces into the slopes.
        // Never near a head (#625): a stream still forming runs down its slope as a rapid.
        if (params.fineHeight && fallHere(k, la, lb, pc.halfLen)) {
            auto ground = [&](float u) { return params.fineHeight(Vector3Normalize(Vector3Lerp(A, B, u))); };
            float lo = 0.0f, hi = 1.0f;
            for (int s = 1; s <= 8; ++s) if (ground(s / 8.0f) < la) { hi = s / 8.0f; lo = (s - 1) / 8.0f; break; }
            if (hi < 1.0f) for (int it = 0; it < 5; ++it) { const float m = 0.5f * (lo + hi); (ground(m) < la ? hi : lo) = m; }
            pc.fallT = rockT[k] >= 0.0f ? std::min(hi, rockT[k]) : hi; // (#2525) a rock step: at the softer bed, if the ground holds that far
        }
        nodePiece[k] = (int)pieces.size();
        pieces.push_back(pc);
        if (mainChildN[k] < 0) st.highestSource = std::max(st.highestSource, ero.flowHeight(nodeCell[k]));
        if (ero.flowHeight(nodeCell[k]) > 700.0f) ++st.riverCellsAbove700;
    }
    // River flow state (#656): each node's discharge (its drainage) for mixing at confluences, the order sources first, and
    // every piece at its natural flow (node k's piece is piece k).
    nodeQ.assign(area.begin(), area.end());
    nodeChildQ.assign(nodeQ.size(), 0.0f);
    nodeDisc.resize(M);
    for (int k = 0; k < M; ++k) nodeDisc[k] = discWidthOf(k);
    for (int k = 0; k < M; ++k) if (nodeParent[k] >= 0) nodeChildQ[nodeParent[k]] += std::max(nodeQ[k], 1.0f);
    nodeTopo = topo;
    initFlow();
    // Heads (#625): every source, and whether a waterfall comes within its first 3 links.
    for (int k = 0; k < M; ++k) {
        if (mainChildN[k] >= 0) continue;
        ++st.heads;
        bool fall = false;
        for (int x = k, prev = -1, n2 = 0; x >= 0 && n2 < 3 && !fall && (prev < 0 || mainChildN[x] == prev); prev = x, x = nodeParent[x], ++n2)
            fall = pieces[nodePiece[x]].fallT >= 0.0f; // its own stem only (a short tributary joining a falling river is not its head)
        st.headFalls += fall;
    }
    // The index (the old network's grid, ~200 m cells): each piece in its cell and the ring around it; lakes flagged.
    std::vector<int> nbTable((size_t)N * 8);
    {
        const int T = RiverThreads();
        std::vector<std::thread> pool;
        for (int t = 0; t < T; ++t) pool.emplace_back([&, t] { for (int c = t; c < N; c += T) neighbours(c, &nbTable[(size_t)c * 8]); });
        for (auto& th : pool) th.join();
    }
    index.assign(N, {});
    const int rings = std::max(1, (int)ceilf(reachM / cell));
    std::vector<int> nearC, frontier, next;
    for (int i = 0; i < (int)pieces.size(); ++i) {
        nearC.assign(1, cellOf(Vector3Normalize(pieces[i].mid)));
        frontier = nearC;
        for (int r = 0; r < rings; ++r) {
            next.clear();
            for (int c : frontier) for (int k = 0; k < 8; ++k) { const int o = nbTable[(size_t)c * 8 + k]; if (o >= 0 && std::find(nearC.begin(), nearC.end(), o) == nearC.end()) { nearC.push_back(o); next.push_back(o); } }
            frontier.swap(next);
        }
        for (int c : nearC) index[c].push_back(i);
    }
    auto flagLakes = [&] {
    lake.assign(N, 0);
    for (const auto& fl : fineLake) lake[cellOf(ero.flowDir(fl.first))] = 1;
    lakeSteps.assign(N, 255);
    {
        std::vector<int> fr, nx;
        for (int c = 0; c < N; ++c) if (lake[c]) { lakeSteps[c] = 0; fr.push_back(c); }
        for (int d = 1; d < 255 && !fr.empty(); ++d) {
            nx.clear();
            for (int c : fr) for (int k = 0; k < 8; ++k) { const int o = nbTable[(size_t)c * 8 + k]; if (o >= 0 && lakeSteps[o] == 255) { lakeSteps[o] = (unsigned char)d; nx.push_back(o); } }
            fr.swap(nx);
        }
    }
    };
    flagLakes();
    // #631: a stream dropping into a bigger river's valley. elevation() cuts each river's valley (#1988, valleyCut) down to
    // just over ITS water along its meandering line, which lowers the slope a tributary comes down by tens of metres; the
    // lips above were placed on the ground before that cut, so the tributary ran flat over the cut-away slope and fell in
    // mid-air in front of the hill (seed 2554: 840 m water over 818 m ground for 35 m). Each fall's lip moves up to where
    // the ground with the other rivers' valleys cut first falls under its level. Links without a fall stay rapids (making
    // falls of them held their water level over the slope above the new lip: more water over the ground, not less).
    // Levels first: a node standing over ground another river's valley cut away (seed 2554: a stream's node at 840 m over
    // 831 m ground, a river at 804 m 145 m off) is lowered onto it (0.3 m under, as the banks hold levels), and levels
    // downstream never rise over it; the links it ends or starts take the new levels and their falls are placed again.
    // RAYLIBGAME_RIVER_FALL_CUT=0: off (A/B).
    if (params.fineHeight && ero.bFace >= 0 && !(getenv("RAYLIBGAME_RIVER_FALL_CUT") && getenv("RAYLIBGAME_RIVER_FALL_CUT")[0] == '0')) {
        constexpr float kValleyReach = 175.0f; // m: as elevation() gathers the valleys (valleyCut stays under 170 m)
        constexpr float kUnder = 1.0f;         // m under the level: the carved bed is ~1 m down, not a drop
        const int T = RiverThreads();
        auto parallel = [&](int count, const std::function<void(int)>& fn) {
            std::vector<std::thread> pool;
            for (int t = 0; t < T; ++t) pool.emplace_back([&, t] { for (int i = t; i < count; i += T) fn(i); });
            for (auto& th : pool) th.join();
        };
        // Its own river further down (the links it is the main stream of, ~400 m): their valleys follow its own fall
        // (counting them turned every steep link into a step, 111k new falls on seed 2554). Piece k = node k.
        auto stemOf = [&](int i, int stem[8]) {
            int n = 0;
            for (int x = i; n < 8;) {
                const int p = nodeParent[x];
                if (p < 0 || mainChildN[p] != x) break;
                stem[n++] = p;
                x = p;
            }
            return n;
        };
        // The ground at d with the other rivers' valleys cut (not link `self` nor its stem).
        auto cutGround = [&](Vector3 d, int self, const int* stem, int nStem) {
            const Vector3 p = Vector3Scale(d, R);
            const float base = params.fineHeight(d);
            float cut = 0.0f;
            for (int j : index[cellOf(d)]) {
                if (j == self || std::find(stem, stem + nStem, j) != stem + nStem) continue;
                const Piece& q = pieces[j];
                if (q.inLake || Vector3Distance(p, q.mid) - q.halfLen >= kValleyReach) continue;
                float dist, s;
                const float lv = valleyLevel(q, p, dist, s);
                if (dist >= kValleyReach) continue;
                cut = std::max(cut, StoredCorridors() ? ero.valleyCut(d, base, dist, lv, ShapeAt(q.ca, q.cb, s)) : ero.valleyCut(d, base, dist, lv, q.wa + (q.wb - q.wa) * s));
            }
            return base - cut;
        };
        std::vector<float> lv(M);
        parallel(M, [&](int k) {
            const Piece& pc = pieces[nodePiece[k]];
            lv[k] = pc.la;
            if (pc.inLake || fillLevel.count(nodeCell[k])) return; // lakes and filled basins keep the flood's level
            int stem[8];
            const int nStem = stemOf(k, stem);
            const float g = cutGround(pos[k], nodePiece[k], stem, nStem);
            // (#2605) Never under the next lake downstream (floorL): a river lowered onto a cut valley next to a lake reached it
            // 0.7 m under its surface (seed 42's longest river), a wall of water at the shore.
            if (g < pc.la - kUnder) lv[k] = std::max(g - 0.3f, floorL[k]);
        });
        for (int k : topo) { const int p = nodeParent[k]; if (p >= 0) lv[p] = std::max(floorL[p], std::min(lv[p], lv[k])); } // sources first
        std::vector<char> changed(pieces.size(), 0);
        for (int k = 0; k < M; ++k) {
            Piece& pc = pieces[nodePiece[k]];
            const int p = nodeParent[k];
            const float la = lv[k], lb = p >= 0 ? lv[p] : std::min(pc.lb, la);
            if (la == pc.la && lb == pc.lb) continue;
            if (la < pc.la) ++st.nodesLowered;
            pc.la = la; pc.lb = lb;
            pc.reachSlope = std::max(0.0f, la - lb) / std::max(1.0f, 2.0f * pc.halfLen);
            changed[nodePiece[k]] = 1;
        }
        // The changed links' falls again, as the network places them (steep links only, never near a head), on the cut ground.
        // Written after the threads end: cutGround reads the neighbouring links' falls.
        std::vector<float> againT(pieces.size(), -1.0f);
        parallel((int)pieces.size(), [&](int i) {
            if (!changed[i]) return;
            const Piece& pc = pieces[i];
            if (pc.inLake || !fallHere(i, pc.la, pc.lb, pc.halfLen)) return;
            int stem[8];
            const int nStem = stemOf(i, stem);
            auto ground = [&](float u) { return cutGround(Vector3Normalize(Vector3Lerp(pc.a, pc.b, u)), i, stem, nStem); };
            float lo = 0.0f, hi = 1.0f;
            for (int s = 1; s <= 8; ++s) if (ground(s / 8.0f) < pc.la) { hi = s / 8.0f; lo = (s - 1) / 8.0f; break; }
            if (hi < 1.0f) for (int it = 0; it < 5; ++it) { const float m = 0.5f * (lo + hi); (ground(m) < pc.la ? hi : lo) = m; }
            againT[i] = rockT[i] >= 0.0f ? std::min(hi, rockT[i]) : hi;
        });
        for (size_t i = 0; i < pieces.size(); ++i)
            if (changed[i]) pieces[i].fallT = againT[i];
        // Then every fall's lip up to where the cut ground first falls under its level.
        std::vector<float> newT(pieces.size(), -1.0f);
        parallel((int)pieces.size(), [&](int i) {
                {
                    const Piece& pc = pieces[i];
                    if (pc.inLake || pc.fallT < 0.0f) return;
                    int stem[8];
                    const int nStem = stemOf(i, stem);
                    auto sample = [&](float u) { return cutGround(Vector3Normalize(Vector3Lerp(pc.a, pc.b, u)), i, stem, nStem); };
                    constexpr int kSteps = 16;
                    float lo = 0.0f, hi = -1.0f;
                    for (int s = 1; s <= kSteps && (float)(s - 1) / kSteps < pc.fallT; ++s) {
                        const float u = std::min(pc.fallT, (float)s / kSteps);
                        if (sample(u) < pc.la - kUnder) { hi = u; lo = (float)(s - 1) / kSteps; break; }
                    }
                    if (hi < 0.0f) return;
                    for (int it = 0; it < 6; ++it) { const float m = 0.5f * (lo + hi); (sample(m) < pc.la - kUnder ? hi : lo) = m; }
                    if (hi < pc.fallT) newT[i] = hi;
                }
            });
        for (size_t i = 0; i < pieces.size(); ++i)
            if (newT[i] >= 0.0f) { ++st.valleyLipsMoved; pieces[i].fallT = newT[i]; }
    }
    // (#631) Each link's valley ends behind its start at the top of the nearest fall on its main stream upstream (valleyLevel).
    // Every link down to the valley's reach, not only the next one: a gentle link two down cut its valley back up the slope
    // to its own water extrapolated (770 m, 25 m behind a 784.7 m lip on seed 42), so the lip stood 14 m over the ground.
    // The links below also keep their nearest kBackFalls lips within that reach (a staircase of falls), for the gorge heads.
    if (!(getenv("RAYLIBGAME_RIVER_FALL_CUT") && getenv("RAYLIBGAME_RIVER_FALL_CUT")[0] == '0')) {
        std::vector<std::array<float, kBackFalls>> backD(pieces.size());
        for (auto& a : backD) a.fill(1e30f);
        for (int k = 0; k < M; ++k) {
            const Piece& c = pieces[nodePiece[k]];
            if (c.fallT < 0.0f || c.inLake) continue;
            float dist = (1.0f - c.fallT) * 2.0f * c.halfLen; // m from the lip to this link's end
            for (int x = k; dist < 175.0f;) {                  // valleyCut reaches under 170 m
                const int p = nodeParent[x];
                if (p < 0 || mainChildN[p] != x) break;
                const int di = nodePiece[p];
                Piece& down = pieces[di];
                if (down.inLake) break;
                if (down.backTop < -1e29f || dist < down.backDist) { // (a link below its own fall: that fall is nearer)
                    down.backTop = c.la; down.backDist = dist;
                    down.backLip = Vector3Lerp(c.a, c.b, c.fallT);
                    down.backDir = Vector3Normalize(Vector3Subtract(c.b, c.a));
                }
                // Insert by distance into the nearest kBackFalls (the list stays sorted; -1 ends it).
                int s = kBackFalls;
                while (s > 0 && dist < backD[di][s - 1]) --s;
                if (s < kBackFalls) {
                    for (int j = kBackFalls - 1; j > s; --j) { backD[di][j] = backD[di][j - 1]; down.backFalls[j] = down.backFalls[j - 1]; }
                    backD[di][s] = dist; down.backFalls[s] = nodePiece[k];
                }
                dist += 2.0f * down.halfLen;
                x = p;
            }
        }
    }
    // The longest river (source to sea), for stats and tests.
    std::vector<float> len(M, 0.0f);
    for (int k : topo) {
        const int p = nodeParent[k];
        const float l = len[k] + 2.0f * pieces[nodePiece[k]].halfLen;
        if (p >= 0) len[p] = std::max(len[p], l); else st.longestKm = std::max(st.longestKm, l / 1000.0f);
    }
    { // (#2525) The falls by kind and per km of river, for the log (the judge of a levels change).
        int steep = 0, rockSteps = 0, both = 0, softRapids = 0;
        double km = 0.0, dropSteep = 0.0, dropRock = 0.0;
        for (int k = 0; k < M; ++k) {
            const Piece& pc = pieces[nodePiece[k]];
            if (!pc.inLake) km += 2.0e-3 * pc.halfLen;
            if (pc.fallT < 0.0f) { softRapids += softBed[k] && !pc.inLake && headRamp(area[k]) >= 1.0f && pc.la - pc.lb > std::max(kFallMin, 0.8f * pc.halfLen); continue; }
            const bool s = pc.la - pc.lb > std::max(kFallMin, 0.8f * pc.halfLen), r = rockT[k] >= 0.0f;
            if (s && r) ++both;
            if (s) { ++steep; dropSteep += pc.la - pc.lb; } else if (r) { ++rockSteps; dropRock += pc.la - pc.lb; }
        }
        LOG_INFO("Rivers", "falls: %d on steep ground (mean drop %.1f m; %d of them also a rock step), %d rock steps only (mean drop %.1f m); %d steep links on soft beds left as rapids; %.0f km of river, %.2f falls per km\n",
                 steep, steep ? dropSteep / steep : 0.0, both, rockSteps, rockSteps ? dropRock / rockSteps : 0.0, softRapids, km, km > 0.0 ? (steep + rockSteps) / km : 0.0);
    }
    buildSites();
    initBackSlopes();
    if (params.openGround) { // (#6398) last: it reads the finished ground (the rivers' valleys and channels)
        const auto t0 = std::chrono::steady_clock::now();
        settleOpenWater(params, params.lakeDepth, endLakes);
        flagLakes();
        LOG_INFO("Rivers", "open lakes and ponds settled in %.2f s\n", std::chrono::duration<float>(std::chrono::steady_clock::now() - t0).count());
    }
}

void RiverNetwork::buildSites() {
    // #641 (user, 2026-11-29: the variation belongs to the bake): each fall's floor profile is made once with the network and
    // kept with it. The floor beside the river: up to 0.2 x the drop (at most 12 m, GUESS), 0.4x-1.6x that along the river
    // (value noise on 25 m), and the wall's foot wanders +-1.5 m on 15 m. Seeded by the lip's place (1 m), not the piece's
    // number, so a fall keeps its shape when other rivers change.
    sites.clear();
    for (Piece& pc : pieces) {
        pc.site = -1;
        if (pc.fallT < 0.0f) continue;
        const Vector3 lip = Vector3Lerp(pc.a, pc.b, pc.fallT);
        const uint32_t place = Hash((uint32_t)(int32_t)lroundf(lip.x), Hash((uint32_t)(int32_t)lroundf(lip.y), (uint32_t)(int32_t)lroundf(lip.z)));
        FallSite s;
        for (int bank = 0; bank < 2; ++bank) {
            const uint32_t key = place * 2u + (uint32_t)bank;
            auto noise = [&](float u, uint32_t salt) {
                const int u0 = (int)u;
                const float fu = u - (float)u0, sm = fu * fu * (3.0f - 2.0f * fu);
                auto n = [&](int k) { return (Hash((uint32_t)k, key ^ salt) & 0xffff) / 65535.0f; };
                return n(u0) + (n(u0 + 1) - n(u0)) * sm;
            };
            for (int k = 0; k < kSiteKnots; ++k) {
                const float a = kSiteStep * (float)k;
                const float w = std::min(12.0f, 0.2f * (pc.la - pc.lb)) * (0.4f + 1.2f * noise(a / 25.0f, 0x641u));
                s.floorW[bank][k] = std::max(0.0f, w + 3.0f * (noise(a / 15.0f, 0x6410u) - 0.5f));
            }
        }
        // The plunge pool (#641 review step 3): radius half + 0.3 x the drop (at most 25 m), depth 0.25 x the drop (1-6 m),
        // centred 0.6 x the radius past the lip so the headwall wraps the plunge (GUESSes). RAYLIBGAME_FALL_POOL=0: none.
        static const bool noPool = getenv("RAYLIBGAME_FALL_POOL") && getenv("RAYLIBGAME_FALL_POOL")[0] == '0';
        const float drop = pc.la - pc.lb, half = pc.wa + (pc.wb - pc.wa) * pc.fallT;
        if (!noPool && drop > 0.0f) {
            s.poolR = std::min(25.0f, half + 0.3f * drop);
            s.poolD = std::clamp(0.25f * drop, 1.0f, 6.0f);
            const Vector3 dirv = Vector3Normalize(Vector3Subtract(pc.b, pc.a));
            s.poolC = Vector3Add(lip, Vector3Scale(dirv, 0.6f * s.poolR));
        }
        pc.site = (int)sites.size();
        sites.push_back(s);
    }
}

const RiverNetwork::FallSite* RiverNetwork::poolAt(int i, Vector3 p, float& dc) const {
    const Piece& pc = pieces[i];
    if (pc.site < 0) return nullptr;
    const FallSite& s = sites[pc.site];
    if (s.poolR <= 0.0f) return nullptr;
    dc = Vector3Distance(p, s.poolC);
    if (dc >= s.poolR) return nullptr;
    // Only past the plane through the lip: the bowl never undercuts the cliff the river falls from.
    const Vector3 lip = Vector3Lerp(pc.a, pc.b, pc.fallT);
    return Vector3DotProduct(Vector3Subtract(p, lip), Vector3Subtract(pc.b, pc.a)) >= 0.0f ? &s : nullptr;
}

void RiverNetwork::forEachLink(const std::function<void(const Link&)>& fn) const {
    for (const Piece& pc : pieces) fn({ pc.a, pc.b, pc.la, pc.lb, 2.0f * pc.wa, 2.0f * pc.wb, pc.da, pc.db, pc.inLake }); // wa/wb are half widths
}

bool RiverNetwork::fineLakeAt(Vector3 dir, float& level, float& outside, int& id) const {
    const int g = bake->flowCellOf(dir);
    id = -1;
    if (const auto it = fineLake.find(g); it != fineLake.end()) { id = it->second; level = lakes[id].level; outside = 0.0f; return true; }
    if (lakeSteps[cellOf(dir)] > 1) return false; // no lake cell within ~200 m (cheap)
    // Beside a lake: the nearest lake cell within two cells (its edge, approximately: the centre less half a cell).
    const float half = 0.5f * st.cellSize;
    int nb[8], nb2[8];
    bool found = false;
    bake->flowNeighbours(g, nb);
    auto consider = [&](int m) {
        const auto it = fineLake.find(m);
        if (it == fineLake.end()) return;
        const float d = std::max(0.0f, Vector3Distance(dir, bake->flowDir(m)) * R - half);
        if (d >= 2.0f * kLakeMargin) return;
        if (!found || d < outside) { outside = d; level = lakes[it->second].level; id = it->second; found = true; }
    };
    for (int k = 0; k < 8; ++k) {
        if (nb[k] < 0) continue;
        consider(nb[k]);
        bake->flowNeighbours(nb[k], nb2);
        for (int k2 = 0; k2 < 8; ++k2) if (nb2[k2] >= 0) consider(nb2[k2]);
    }
    return found;
}

std::vector<Vector3> RiverNetwork::headDirs() const {
    std::vector<uint8_t> hasChild(nodeParent.size(), 0);
    for (int p : nodeParent) if (p >= 0) hasChild[p] = 1;
    std::vector<Vector3> out;
    for (size_t k = 0; k < nodeParent.size(); ++k)
        if (!hasChild[k] && nodeParent[k] >= 0 && !pieces[nodePiece[k]].inLake) out.push_back(Vector3Normalize(pieces[nodePiece[k]].a));
    return out;
}

bool RiverNetwork::nearestHead(Vector3 dir, float minLevel, Vector3& head, Vector3& down) const {
    if (!bake) return false;
    std::vector<uint8_t> hasChild(nodeParent.size(), 0);
    for (int p : nodeParent) if (p >= 0) hasChild[p] = 1;
    float best = 1e30f; int bk = -1;
    for (int k = 0; k < (int)nodeParent.size(); ++k) {
        if (hasChild[k] || nodeParent[k] < 0) continue;
        const Piece& pc = pieces[nodePiece[k]];
        if (pc.la < minLevel) continue;
        const float d = Vector3Distance(Vector3Normalize(pc.a), dir);
        if (d < best) { best = d; bk = k; }
    }
    if (bk < 0) return false;
    const Piece& pc = pieces[nodePiece[bk]];
    head = Vector3Normalize(pc.a);
    down = Vector3Normalize(Vector3Subtract(pc.b, pc.a));
    return true;
}

namespace {
    // (#641) How high a wall rises `run` m out from its foot at `base` m (at most `cap` m over it): up the beds a bed at a
    // time (at most 8 m a step), each as steep as its rock holds (m rise per m out). 1 m steps cost a quarter more chunk
    // build time near falls (Water's review of #2563).
    float RockRise(float run, float base, float cap, const RiverNetwork::RockSlope& slope) {
        float z = 0.0f, used = 0.0f;
        for (int s = 0; s < 48 && z < cap; ++s) {
            float span = 1.0f;
            const float k = std::max(0.2f, slope(base + z + 0.01f, span));
            const float step = std::min({ std::clamp(span, 0.5f, 8.0f), cap - z });
            if (used + step / k >= run) return z + (run - used) * k;
            used += step / k;
            z += step;
        }
        return std::min(z, cap);
    }
}

float RiverNetwork::valleyLevel(const Piece& pc, Vector3 p, float& d, float& t, bool valley, const RockSlope* rockSlope) const {
    d = SegDist(p, pc.a, pc.b, t);
    const float level = pc.fallT < 0.0f ? pc.la + (pc.lb - pc.la) * t : t < pc.fallT ? pc.la : pc.lb;
    static const bool old = getenv("RAYLIBGAME_RIVER_FALL_CUT") && getenv("RAYLIBGAME_RIVER_FALL_CUT")[0] == '0'; // A/B (#631)
    if (old) return level;
    float lv = level;
    if (t <= 0.0f) {
        // #631: upstream of the link's start, its water would be higher by its fall per metre. The level at the start held the
        // valley floor of every steep link's upstream neighbour under that neighbour's own water (the deepest valley wins):
        // 85k samples of river bed over 3 m above the ground on seed 2554. A bigger river a tributary joins falls gently, so
        // its valley still cuts the slope under the tributary.
        const Vector3 ab = Vector3Subtract(pc.b, pc.a);
        const float len = Vector3Length(ab);
        const float behind = len > 0.0f ? -Vector3DotProduct(Vector3Subtract(p, pc.a), ab) / len : 0.0f;
        // Behind the lip of a fall just upstream, the water is the fall's top: the round end of this valley cut a notch under
        // it (17 of 18 lips near seed 42's start stood over 3 m above the ground just upstream). "Behind the lip" is upstream
        // of the plane through it across the fall, not this link's axis: down a bending cascade of 30-45 m links the axis put
        // the lip nearer than it is, and the ground 4-12 m above six lips was still cut under them.
        const bool aboveLip = pc.backTop > -1e29f && Vector3DotProduct(Vector3Subtract(p, pc.backLip), pc.backDir) < 0.0f;
        lv = std::max(level + std::max(0.0f, behind) * std::max(pc.reachSlope, pc.backSlope), aboveLip ? pc.backTop : -1e30f); // backSlope: initBackSlopes (#2524)
    }
    static const bool noHead = getenv("RAYLIBGAME_RIVER_GORGE_HEAD") && getenv("RAYLIBGAME_RIVER_GORGE_HEAD")[0] == '0'; // A/B
    if (!valley || noHead) return lv; // the channel stays on its own water
    // Down a staircase of falls a link floors only at the nearest one's top, and a link two or three falls down still cut its
    // valley wall (54-65 m off) 6-7 m under the top 4 m before three higher lips on seed 42: each sheet started past the
    // cliff's edge. Behind each of its nearest lips upstream the valley floors at a gorge head: the top within kHeadFlat of
    // the lip, falling kHeadSlope per metre beyond, and never over a wall rising kHeadSlope per metre from this link's line
    // (its own floor stays at its water).
    // The same head on the fall's downstream side, its own fall included: the floor stepped from the top to the water below
    // across the plane through the lip, a straight vertical wall the whole valley wide (box-like notches beside the falls,
    // gorge631 captures). Past the lip the floor stays at the top beyond walls rising 1 m/m from the banks and gives way
    // 1 m/m downstream of the lip: a gorge that opens downstream, its head round the plunge (a radial cone round the lip
    // only touched the 30 m beside the channel, and walls from the centre line narrowed the pool). RAYLIBGAME_RIVER_FALL_BOWL=0:
    // off (A/B).
    static const bool noBowl = getenv("RAYLIBGAME_RIVER_FALL_BOWL") && getenv("RAYLIBGAME_RIVER_FALL_BOWL")[0] == '0';
    constexpr float kHeadFlat = 6.0f, kHeadSlope = 1.0f; // m, m/m (GUESS: a 45-degree gorge head)
    const float bank = std::max(0.0f, d - (pc.wa + (pc.wb - pc.wa) * std::clamp(t, 0.0f, 1.0f))); // m out from this link's bank
    // #641 (user, 2026-11-29: "the rock decides"; the even 1 m/m walls read as a man-made V): with rockSlope the walls climb
    // the beds at p, each as steep as its rock holds (cliffs in hard beds, laid-back banks in soft), and below a fall the
    // river keeps a floor beside it whose width changes along the river and from bank to bank. RAYLIBGAME_FALL_ROCK=0: the
    // fixed slope (A/B).
    static const bool noRock = getenv("RAYLIBGAME_FALL_ROCK") && getenv("RAYLIBGAME_FALL_ROCK")[0] == '0';
    const RockSlope* rock = noRock ? nullptr : rockSlope;
    auto wall = [&](float run, float cap) { return rock ? RockRise(run, level, cap, *rock) : std::min(cap, kHeadSlope * run); };
    auto gorgeHead = [&](const Piece& f, bool past) {
        const Vector3 lip = Vector3Lerp(f.a, f.b, f.fallT);
        const Vector3 dir = Vector3Normalize(Vector3Subtract(f.b, f.a));
        const float along = Vector3DotProduct(Vector3Subtract(p, lip), dir);
        if ((along >= 0.0f) != past) return;
        if (!past) {
            const float head = f.la - kHeadSlope * std::max(0.0f, Vector3Distance(p, lip) - kHeadFlat);
            if (head > lv) lv = std::max(lv, level + wall(d, head - level));
            return;
        }
        // With the rock, the gorge reaches twice as far downstream (its top falls 0.5 m per m past the lip, GUESS).
        const float head = f.la - (rock ? 0.5f : kHeadSlope) * std::max(0.0f, along - kHeadFlat);
        if (head <= lv) return; // (the floor already stands at this head or over: the wall changes nothing)
        float floorW = 0.0f;
        if (rock && f.site >= 0) {
            // The floor beside the river below the lip, from the fall's stored site (buildSites; +-3 m on 9 m drew the low hard
            // beds as wavy ribbons).
            const bool left = Vector3DotProduct(Vector3Subtract(p, lip), Vector3CrossProduct(dir, lip)) > 0.0f;
            const float* w = sites[f.site].floorW[left ? 1 : 0];
            const float u = std::min(std::max(0.0f, along) / kSiteStep, (float)(kSiteKnots - 1));
            const int k = std::min((int)u, kSiteKnots - 2);
            floorW = w[k] + (w[k + 1] - w[k]) * (u - (float)k);
        }
        lv = std::max(lv, level + wall(std::max(0.0f, bank - floorW), head - level));
    };
    for (int bi : pc.backFalls) {
        if (bi < 0) break;
        gorgeHead(pieces[bi], false);
        if (!noBowl) gorgeHead(pieces[bi], true);
    }
    if (!noBowl && pc.fallT >= 0.0f && t > pc.fallT) gorgeHead(pc, true);
    return lv;
}

void RiverNetwork::forEachPieceNear(Vector3 dir, float reach, const std::function<void(const Near&)>& fn, const RockSlope* rockSlope) const {
    const auto& list = index[cellOf(dir)];
    const Vector3 p = Vector3Scale(dir, R);
    PlanetErosion::ValleyNoise noise{};
    bool haveNoise = false;
    for (int i : list) {
        const Piece& pc = pieces[i];
        if (pc.inLake || Vector3Distance(p, pc.mid) - pc.halfLen >= reach) continue;
        float d, t;
        const float lv = valleyLevel(pc, p, d, t, true, rockSlope);
        if (d >= reach) continue;
        const float hw = pc.wa + (pc.wb - pc.wa) * t;
        float pdc;
        const FallSite* pool = poolAt(i, p, pdc);
        Near nr{ d, lv, hw, pool ? std::max(hw, d + (pool->poolR - pdc)) : hw, {} }; // (the pool's rim as nearest() reports it)
        if (StoredCorridors()) nr.shape = ShapeAt(pc.ca, pc.cb, t);
        else if (bake) { // A/B: the valley's shape from the noise at the sample
            if (!haveNoise) { noise = bake->valleyNoise(dir); haveNoise = true; }
            nr.shape = PlanetErosion::valleyShape(hw, noise);
        }
        fn(nr);
    }
}

void RiverNetwork::initBackSlopes() {
    // #2524 (corridor-first ground): behind a link's start its valley went on round the end rising at the link's OWN fall
    // per metre, under the steeper links that feed it: all 44 explained perched river points near seed 42's start (bed over
    // 3 m above the ground) lay behind the start of a link down their own river. The floor behind the start now rises at
    // the steepest line from the start to the water of any node up its rivers within the valleys' reach, so it passes
    // over every link feeding it (and meets its own level at the start: no step). A node off to the side of the link's
    // axis counts at 0.3 of its distance at least (a bend).
    for (Piece& pc : pieces) pc.backSlope = 0.0f;
    static const bool off = getenv("RAYLIBGAME_RIVER_CORRIDOR") && getenv("RAYLIBGAME_RIVER_CORRIDOR")[0] == '0'; // A/B
    if (off || !bake || nodeParent.size() != pieces.size()) return; // piece k = node k (bake-native)
    constexpr float kUp = 175.0f; // m up the rivers: as far as a valley reaches (forEachPieceNear)
    const int M = (int)pieces.size();
    std::vector<int> first(M + 1, 0), kids(M);
    for (int k = 0; k < M; ++k) if (nodeParent[k] >= 0) ++first[nodeParent[k] + 1];
    for (int k = 0; k < M; ++k) first[k + 1] += first[k];
    { std::vector<int> at(first.begin(), first.end() - 1); for (int k = 0; k < M; ++k) if (nodeParent[k] >= 0) kids[at[nodeParent[k]]++] = k; }
    BackSlopeGraph g;
    g.first = std::move(first);
    g.kids = std::move(kids);
    g.a.resize(M); g.halfLen.resize(M); g.la.resize(M); g.inLake.resize(M);
    for (int k = 0; k < M; ++k) { g.a[k] = pieces[k].a; g.halfLen[k] = pieces[k].halfLen; g.la[k] = pieces[k].la; g.inLake[k] = pieces[k].inLake ? 1 : 0; }
    std::vector<float> backSlope(M, 0.0f);
    for (int j = 0; j < M; ++j) {
        const Piece& pc = pieces[j];
        if (pc.inLake || pc.halfLen <= 0.0f) continue;
        const Vector3 axis = Vector3Scale(Vector3Subtract(pc.b, pc.a), 0.5f / pc.halfLen);
        BackSlopeWalk(j, pc.a, axis, pc.la, kUp, g, backSlope);
    }
    for (int k = 0; k < M; ++k) pieces[k].backSlope = backSlope[k];
}

void RiverNetwork::forEachPieceNearId(Vector3 dir, float reach, const std::function<void(int, float, float, float)>& fn) const {
    const Vector3 p = Vector3Scale(dir, R);
    for (int i : index[cellOf(dir)]) {
        const Piece& pc = pieces[i];
        if (pc.inLake || Vector3Distance(p, pc.mid) - pc.halfLen >= reach) continue;
        float d, t;
        const float lv = valleyLevel(pc, p, d, t, true, nullptr);
        if (d < reach) fn(i, d, lv, t);
    }
}

int RiverNetwork::downstreamPiece(int piece) const {
    // Nodes and pieces share the index (bake-native); legacy networks never fill nodeParent.
    return bake && piece >= 0 && piece < (int)nodeParent.size() ? nodeParent[piece] : -1;
}

void RiverNetwork::devReplace(const DevRiver& patch) {
    if (!bake) return;
    std::vector<unsigned char> gone(pieces.size(), 0);
    for (int i : patch.drop)
        if (i >= 0 && i < (int)pieces.size()) { gone[i] = 1; pieces[i].fallT = -1.0f; pieces[i].site = -1; }
    for (Piece& pc : pieces)
        if (pc.backFalls[0] >= 0 && pc.backFalls[0] < (int)gone.size() && gone[pc.backFalls[0]]) pc.backTop = -1e30f;
    for (auto& v : index) v.erase(std::remove_if(v.begin(), v.end(), [&](int i) { return gone[i] != 0; }), v.end());
    const int rings = std::max(1, (int)ceilf(reachM / cell));
    for (const DevRiver::Link& l : patch.links) {
        const Vector3 A = Vector3Scale(l.a, R), B = Vector3Scale(l.b, R);
        Piece pc{ A, B, l.la, l.lb, l.wa, l.wb, l.da, l.db };
        pc.mid = Vector3Scale(Vector3Add(A, B), 0.5f);
        pc.halfLen = 0.5f * Vector3Distance(A, B);
        pc.reachSlope = std::max(0.0f, l.la - l.lb) / std::max(1.0f, 2.0f * pc.halfLen);
        pc.ca = PlanetErosion::valleyShape(l.wa, bake->valleyNoise(l.a));
        pc.cb = PlanetErosion::valleyShape(l.wb, bake->valleyNoise(l.b));
        std::vector<int> near(1, cellOf(Vector3Normalize(pc.mid))), frontier = near, next;
        for (int r = 0; r < rings; ++r) {
            next.clear();
            for (int c : frontier) {
                int nb[8];
                neighbours(c, nb);
                for (int o : nb) if (o >= 0 && std::find(near.begin(), near.end(), o) == near.end()) { near.push_back(o); next.push_back(o); }
            }
            frontier.swap(next);
        }
        for (int c : near) index[c].push_back((int)pieces.size());
        pieces.push_back(pc);
    }
    initFlow();
}

float RiverNetwork::carve(Vector3 dir, float h, float fp) const {
    const auto& list = index[cellOf(dir)];
    if (list.empty()) return h;
    const Vector3 p = Vector3Scale(dir, R);
    constexpr float kBank = 0.6f, kBankReach = 15.0f; // the bank's slope just beyond the channel, and how far it reaches
    const float wide = RiverCoarseReach(fp); // (#5817)
    for (int i : list) {
        const Piece& pc = pieces[i];
        if (pc.inLake) continue;
        if (Vector3Distance(p, pc.mid) - pc.halfLen >= 45.0f + kBankReach + wide) continue;
        // (#641) The plunge pool: a bowl poolD under the lower water inside 0.7 x its radius, a gravel bar 0.3 m under it
        // out to 0.85, then up to the water at the rim and the bank beyond (the river's water reaches the rim: nearest()).
        if (pc.site >= 0 && sites[pc.site].poolR > 0.0f) {
            const FallSite& s = sites[pc.site];
            const float dc = Vector3Distance(p, s.poolC);
            const bool past = Vector3DotProduct(Vector3Subtract(p, Vector3Lerp(pc.a, pc.b, pc.fallT)), Vector3Subtract(pc.b, pc.a)) >= 0.0f;
            if (past && dc < s.poolR + kBankReach) {
                const float r = dc / s.poolR;
                const float bowl = std::max(0.0f, 1.0f - (r / 0.7f) * (r / 0.7f));
                h = std::min(h, r < 1.0f ? pc.lb - 0.3f * (1.0f - std::clamp((r - 0.85f) / 0.15f, 0.0f, 1.0f)) - (s.poolD - 0.3f) * bowl
                                         : pc.lb + (dc - s.poolR) * kBank);
            }
        }
        float d, t;
        const float level = valleyLevel(pc, p, d, t); // (#631) behind its start, the water there: no notch under a lip upstream
        const float half = pc.wa + (pc.wb - pc.wa) * t;
        if (d >= half + kBankReach + wide) continue;
        const float depth = pc.da + (pc.db - pc.da) * t;
        // light: deeper water only where the worn ground is lower (#609). At least 0.8 m (#637, the user's choice for river
        // heads): a head's 0.5 m left 7 cm over most of its narrow bed, under one fluid cell, so nothing showed; 0.8 m holds
        // ~0.3 m out to 0.7 of the half width, a visible trickle in the crease.
        const float dep = std::clamp(depth, 0.8f, 1.0f);
        const float bed = d < half ? level + 0.3f - (dep + 0.3f) * (1.0f - (d / half) * (d / half)) : level + 0.3f + (d - half) * kBank;
        h = std::min(h, bed);
        if (RiverCoarseApplies(fp)) // (#5817) under the water out to half + wide, then the bank from there
            h = std::min(h, level - RiverCoarseDrop(fp, pc.reachSlope) + std::max(0.0f, d - half - wide) * kBank);
    }
    return h;
}

float RiverNetwork::freeboard(Vector3 dir, float h, float uncarved, float fp) const {
    const auto& list = index[cellOf(dir)];
    if (list.empty()) return h;
    const Vector3 p = Vector3Scale(dir, R);
    // The bank stands kOver m over the water for kTop m past its edge (drawn to 1.05 half widths, waterElevation), then
    // falls away kFall m per m (GUESS: a low natural levee). It only closes shallow gaps: whole where the ground before the
    // channel's carve lies up to kFill m under the level, none from kNoFill m (GUESS). Deeper, the level is the fault, and
    // a bank there stood as a walled terrace beside steep streams (#359's pedestals).
    constexpr float kOver = 0.3f, kTop = 3.0f, kFall = 0.5f, kFill = 3.0f, kNoFill = 5.0f;
    constexpr float kReach = kTop + (kNoFill + kOver) / kFall; // m past the edge the highest bank reaches the ground
    float up = h;
    for (int i : list) {
        const Piece& pc = pieces[i];
        if (pc.inLake || Vector3Distance(p, pc.mid) - pc.halfLen >= 45.0f + kReach) continue;
        if (pc.site >= 0 && sites[pc.site].poolR > 0.0f) { // in its plunge pool (carve): water
            const bool past = Vector3DotProduct(Vector3Subtract(p, Vector3Lerp(pc.a, pc.b, pc.fallT)), Vector3Subtract(pc.b, pc.a)) >= 0.0f;
            if (past && Vector3Distance(p, sites[pc.site].poolC) < sites[pc.site].poolR) return h;
        }
        float t;
        const float d = SegDist(p, pc.a, pc.b, t);
        const float edge = 1.05f * (pc.wa + (pc.wb - pc.wa) * t) + RiverCoarseReach(fp); // (#5817: no bank in the lowered strip)
        if (d < edge) return h; // in a link's water: its bed is the carve's
        if (d >= edge + kReach) continue;
        // Round a link's upper end the water is the link's own there (not valleyLevel's rise behind the start: the links
        // feeding it bank their own water). Past its lower end the next link banks the water; at a mouth nothing does
        // (a bank round the end stood as an arc in the sea).
        if (pc.la >= pc.lb ? t >= 1.0f : t <= 0.0f) continue;
        const float level = pc.fallT < 0.0f ? pc.la + (pc.lb - pc.la) * t : t < pc.fallT ? pc.la : pc.lb;
        const float q = std::clamp((level - uncarved - kFill) / (kNoFill - kFill), 0.0f, 1.0f);
        const float bank = level + kOver - std::max(0.0f, d - edge - kTop) * kFall;
        up = std::max(up, h + (bank - h) * (1.0f - q * q * (3.0f - 2.0f * q)));
    }
    return up;
}

// ---------------------------------------------------------------------------------------------
// River flow (#656)
// ---------------------------------------------------------------------------------------------

float RiverNetwork::flowOf(int piece) const {
    if (!flowCur || piece < 0 || piece >= (int)pieces.size()) return 1.0f;
    return flowCur[piece].load(std::memory_order_relaxed) / 1024.0f;
}

void RiverNetwork::setReachFlow(int piece, float share) const {
    std::lock_guard<std::mutex> lock(flowMx);
    if (!flowCur || piece < 0 || piece >= (int)pieces.size()) return;
    flowSet[piece] = (int32_t)std::lroundf(std::clamp(share, 0.0f, 1.5f) * 1024.0f);
    flowAny.store(true, std::memory_order_relaxed);
}

void RiverNetwork::clearReachFlow(int piece) const {
    std::lock_guard<std::mutex> lock(flowMx);
    if (!flowCur || piece < 0 || piece >= (int)pieces.size()) return;
    flowSet[piece] = -1;
}

bool RiverNetwork::stepFlow(float dt, std::vector<int>& changed) const {
    std::lock_guard<std::mutex> lock(flowMx);
    if (!flowCur || !flowAny.load(std::memory_order_relaxed)) return false;
    // Sources first: each node's target is the share of its discharge arriving - its own drainage at its natural rate plus
    // what its tributaries carry now - unless a released reach sets it; it eases there, ~95% of the way in the time a wave takes along its link at
    // 5 m/s, a flow wave running ahead of the water itself (so a change runs down the river at that speed). Lakes keep their level (their whole
    // basin feeds them). (#4178: Q10 integer math - a fixed sim tick, so the same dt always eases by the same amount.)
    const int ticks = std::max(1, (int)std::lroundf(dt * 40.0f)); // sim tick 0.025 s
    std::vector<int64_t> inflowQ(nodeQ.size(), 0);
    bool off = false;
    for (int k : nodeTopo) {
        const Piece& pc = pieces[k];
        const float q = std::max(nodeQ[k], 1.0f);
        // Against the node's own natural total (its tributaries' plus its own drainage), so an untouched node is exactly 1: a
        // node whose drainage is a little under its tributaries' sum read > 1 and drifted, and 250k links remeshed (#656).
        const int64_t ownQ = (int64_t)std::lroundf(std::max(0.0f, q - nodeChildQ[k]) * 1024.0f);
        const int64_t naturalQ = (int64_t)std::lroundf((nodeChildQ[k] + std::max(0.0f, q - nodeChildQ[k])) * 1024.0f);
        int64_t targetQ = flowSet[k] >= 0 ? flowSet[k] : (inflowQ[k] + ownQ) * 1024 / std::max<int64_t>(naturalQ, 1024);
        if (pc.inLake) targetQ = 1024; else targetQ = std::clamp<int64_t>(targetQ, 0, 1536);
        const int64_t eQ = std::min<int64_t>(1024, (int64_t)ticks * 384 * 1024 / std::max<int64_t>(1024, flowDen[k])); // 384 = Q10(3*0.025*5.0)
        int32_t f = flowCur[k].load(std::memory_order_relaxed);
        const int64_t gap = targetQ - (int64_t)f;
        int64_t inc = gap * eQ / 1024;
        if (gap != 0 && inc == 0) inc = gap > 0 ? 1 : -1; // truncation would freeze a short gap: the last step moves at least 1 Q10 (#4178)
        f = (int32_t)((int64_t)f + inc);
        // Snap to natural within 2 Q10 shares of it, unless a released reach holds it elsewhere (#656; 0.002 share before).
        if (std::abs((int)f - 1024) < 2 && flowSet[k] < 0) f = 1024;
        flowCur[k].store(f, std::memory_order_relaxed);
        off = off || f != 1024 || flowSet[k] >= 0;
        if (std::abs(f - flowSent[k]) > 51 || (f == 1024 && flowSent[k] != 1024)) { changed.push_back(k); flowSent[k] = f; }
        const int p = nodeParent[k];
        if (p >= 0) inflowQ[p] += (int64_t)std::lroundf((double)q * f);
    }
    flowAny.store(off, std::memory_order_relaxed);
    return !changed.empty();
}

RiverNetwork::PieceBounds RiverNetwork::pieceBounds(int piece) const {
    if (piece < 0 || piece >= (int)pieces.size()) return { Vector3{}, 0.0f }; // stale (a queued refresh from another world)
    const Piece& pc = pieces[piece];
    return { pc.mid, pc.halfLen + std::max(pc.wa, pc.wb) + 20.0f };
}

void RiverNetwork::flowState(std::vector<std::pair<int, float>>& cur, std::vector<std::pair<int, float>>& set) const {
    std::lock_guard<std::mutex> lock(flowMx);
    if (!flowCur) return;
    for (size_t i = 0; i < pieces.size(); ++i) {
        const int32_t f = flowCur[i].load(std::memory_order_relaxed);
        if (f != 1024) cur.push_back({ (int)i, f / 1024.0f });
        if (flowSet[i] >= 0) set.push_back({ (int)i, flowSet[i] / 1024.0f });
    }
}

void RiverNetwork::setFlowState(const std::vector<std::pair<int, float>>& cur, const std::vector<std::pair<int, float>>& set) const {
    std::lock_guard<std::mutex> lock(flowMx);
    if (!flowCur) return;
    bool any = false;
    for (const auto& [i, f] : cur) if (i >= 0 && i < (int)pieces.size()) { flowCur[i].store((int32_t)std::lroundf(f * 1024.0f), std::memory_order_relaxed); flowSent[i] = (int32_t)std::lroundf(f * 1024.0f); any = true; }
    for (const auto& [i, f] : set) if (i >= 0 && i < (int)pieces.size()) { flowSet[i] = (int32_t)std::lroundf(f * 1024.0f); any = true; }
    flowAny.store(any || flowAny.load(), std::memory_order_relaxed);
}

int RiverNetwork::pieceBeyond(int piece, Vector3 centre, float dist) const {
    // Legacy (non-bake) networks never fill nodeParent: no downstream chain to walk (#1673).
    if (!bake || piece < 0 || piece >= (int)pieces.size() || piece >= (int)nodeParent.size()) return -1;
    for (int k = nodeParent[piece], j = 0; k >= 0 && k < (int)pieces.size() && k < (int)nodeParent.size() && j < 64; k = nodeParent[k], ++j) // from the next link: this one starts upstream
        if (Vector3Distance(pieces[k].a, centre) > dist) return k;
    return -1;
}

void RiverNetwork::initFlow() {
    flowCur.reset(new std::atomic<int32_t>[pieces.size()]);
    for (size_t i = 0; i < pieces.size(); ++i) flowCur[i].store(1024, std::memory_order_relaxed);
    flowSet.assign(pieces.size(), -1);
    flowSent.assign(pieces.size(), 1024);
    flowDen.resize(pieces.size());
    for (size_t i = 0; i < pieces.size(); ++i) flowDen[i] = std::max<int32_t>(1024, (int32_t)std::lroundf(2.0f * pieces[i].halfLen * 1024.0f));
    flowAny.store(false, std::memory_order_relaxed);
}

// ---------------------------------------------------------------------------------------------
// The stored network (#2523)
// ---------------------------------------------------------------------------------------------

namespace {
    constexpr char kRiverMagic[4] = { 'R', 'I', 'V', '3' }; // RIV2: + fall sites (#641); RIV3: + each piece's valley shapes (#2524)
    // rivers.cpp's build: the build code lives here, so a rebuilt file never loads a network an older build made.
    constexpr const char* kRiverBuildStamp = __DATE__ " " __TIME__;

    uint64_t Fnv(const unsigned char* p, size_t n, uint64_t h = 1469598103934665603ull) {
        for (size_t i = 0; i < n; ++i) { h ^= p[i]; h *= 1099511628211ull; }
        return h;
    }
    uint64_t StampedKey(uint64_t key) { return Fnv((const unsigned char*)kRiverBuildStamp, strlen(kRiverBuildStamp), key); }

    struct Out {
        std::vector<unsigned char>& b;
        template <class T> void pod(const T& v) { const auto* p = (const unsigned char*)&v; b.insert(b.end(), p, p + sizeof(T)); }
        void v3(Vector3 v) { pod(v.x); pod(v.y); pod(v.z); }
        template <class T> void vec(const std::vector<T>& v) { pod((uint32_t)v.size()); if (!v.empty()) { const auto* p = (const unsigned char*)v.data(); b.insert(b.end(), p, p + v.size() * sizeof(T)); } }
    };
    struct In {
        const unsigned char* p; size_t n, at = 0; bool ok = true;
        template <class T> void pod(T& v) { if (!ok || at + sizeof(T) > n) { ok = false; return; } memcpy(&v, p + at, sizeof(T)); at += sizeof(T); }
        void v3(Vector3& v) { pod(v.x); pod(v.y); pod(v.z); }
        template <class T> void vec(std::vector<T>& v, uint32_t maxCount = 1u << 28) {
            uint32_t c = 0; pod(c);
            if (!ok || c > maxCount || at + (size_t)c * sizeof(T) > n) { ok = false; return; }
            v.resize(c);
            if (c) memcpy(v.data(), p + at, (size_t)c * sizeof(T));
            at += (size_t)c * sizeof(T);
        }
    };
}

void RiverNetwork::serialise(std::vector<unsigned char>& out) const {
    Out o{ out };
    o.pod(R); o.pod(cell); o.pod(reachM); o.pod(n);
    o.pod(st); // ints and floats only (no padding)
    o.vec(lakes); // a Vector3 and four 4-byte fields (no padding)
    { // the lake cells, in cell order (the map's own order differs between runs)
        std::vector<std::pair<int, int>> fl(fineLake.begin(), fineLake.end());
        std::sort(fl.begin(), fl.end());
        o.pod((uint32_t)fl.size());
        for (const auto& [g, id] : fl) { o.pod(g); o.pod(id); }
    }
    o.vec(nodeCell); o.vec(nodeParent); o.vec(nodePiece); o.vec(nodeDisc); o.vec(nodeQ); o.vec(nodeChildQ); o.vec(nodeTopo);
    o.pod((uint32_t)pieces.size());
    for (const Piece& pc : pieces) { // field by field: the struct has padding
        o.v3(pc.a); o.v3(pc.b); o.pod(pc.la); o.pod(pc.lb); o.pod(pc.wa); o.pod(pc.wb); o.pod(pc.da); o.pod(pc.db);
        o.pod(pc.ca); o.pod(pc.cb); // four floats each (no padding)
        o.v3(pc.mid); o.pod(pc.halfLen); o.pod(pc.fallT); o.pod(pc.reachSlope); o.pod((uint8_t)pc.inLake);
        o.pod(pc.backTop); o.pod(pc.backDist); o.v3(pc.backLip); o.v3(pc.backDir);
        for (int b : pc.backFalls) o.pod(b);
        o.pod(pc.site);
    }
    { // the index, flattened: per cell its count, then every list
        std::vector<int> counts(index.size()), all;
        for (size_t c = 0; c < index.size(); ++c) { counts[c] = (int)index[c].size(); all.insert(all.end(), index[c].begin(), index[c].end()); }
        o.vec(counts); o.vec(all);
    }
    o.vec(lake); o.vec(lakeSteps);
    o.pod((uint32_t)pondCaps.size()); // #6398
    for (const auto& [index, cap] : pondCaps) { o.pod(index); o.pod(cap); }
    o.vec(sites); // #641: floats and a Vector3 only (no padding)
}

bool RiverNetwork::deserialise(const unsigned char* p, size_t size) {
    In in{ p, size };
    in.pod(R); in.pod(cell); in.pod(reachM); in.pod(n);
    in.pod(st);
    in.vec(lakes);
    uint32_t nl = 0; in.pod(nl);
    for (uint32_t i = 0; i < nl && in.ok; ++i) { int g = 0, id = 0; in.pod(g); in.pod(id); fineLake[g] = id; }
    in.vec(nodeCell); in.vec(nodeParent); in.vec(nodePiece); in.vec(nodeDisc); in.vec(nodeQ); in.vec(nodeChildQ); in.vec(nodeTopo);
    uint32_t np = 0; in.pod(np);
    if (!in.ok || np > (1u << 26)) return false;
    pieces.resize(np);
    for (Piece& pc : pieces) {
        uint8_t inLake = 0;
        in.v3(pc.a); in.v3(pc.b); in.pod(pc.la); in.pod(pc.lb); in.pod(pc.wa); in.pod(pc.wb); in.pod(pc.da); in.pod(pc.db);
        in.pod(pc.ca); in.pod(pc.cb);
        in.v3(pc.mid); in.pod(pc.halfLen); in.pod(pc.fallT); in.pod(pc.reachSlope); in.pod(inLake); pc.inLake = inLake != 0;
        in.pod(pc.backTop); in.pod(pc.backDist); in.v3(pc.backLip); in.v3(pc.backDir);
        for (int& b : pc.backFalls) in.pod(b);
        in.pod(pc.site);
    }
    std::vector<int> counts, all;
    in.vec(counts); in.vec(all);
    in.vec(lake); in.vec(lakeSteps);
    uint32_t nc = 0; in.pod(nc);
    for (uint32_t i = 0; i < nc && in.ok; ++i) { int index = 0; float cap = 0.0f; in.pod(index); in.pod(cap); pondCaps[index] = cap; }
    in.vec(sites);
    if (!in.ok || in.at != size || n < 1) return false;
    // Every index the queries follow must be in range (a damaged file must not crash a chunk build).
    const size_t N = (size_t)6 * n * n, M = nodeCell.size();
    if (counts.size() != N || lake.size() != N || lakeSteps.size() != N) return false;
    if (nodeParent.size() != M || nodePiece.size() != M || nodeDisc.size() != M || nodeQ.size() != M || nodeChildQ.size() != M || nodeTopo.size() != M || pieces.size() != M) return false;
    for (size_t k = 0; k < M; ++k)
        if (nodeParent[k] < -1 || nodeParent[k] >= (int)M || nodePiece[k] < 0 || nodePiece[k] >= (int)np || nodeTopo[k] < 0 || nodeTopo[k] >= (int)M) return false;
    for (const Piece& pc : pieces) for (int b : pc.backFalls) if (b < -1 || b >= (int)np) return false;
    for (const Piece& pc : pieces) if (pc.site < -1 || pc.site >= (int)sites.size()) return false;
    for (const auto& fl : fineLake) if (fl.second < 0 || fl.second >= (int)lakes.size()) return false;
    index.assign(N, {});
    size_t at = 0;
    for (size_t c = 0; c < N; ++c) {
        if (counts[c] < 0 || at + (size_t)counts[c] > all.size()) return false;
        index[c].assign(all.begin() + at, all.begin() + at + counts[c]);
        at += counts[c];
    }
    if (at != all.size()) return false;
    for (int i : all) if (i < 0 || i >= (int)np) return false;
    return true;
}

uint64_t RiverNetwork::contentHash() const {
    std::vector<unsigned char> b;
    serialise(b);
    return Fnv(b.data(), b.size());
}

bool RiverNetwork::save(const std::string& path, uint64_t key) const {
    if (!bake || path.empty()) return false;
    std::vector<unsigned char> body;
    serialise(body);
    const uint64_t k = StampedKey(key), sum = Fnv(body.data(), body.size()), len = body.size();
    // Through a temporary file and a rename: a reader (another run sharing the save) never sees half a file.
    const std::string tmp = path + ".tmp" + std::to_string((unsigned long long)std::chrono::steady_clock::now().time_since_epoch().count() & 0xffffff);
    FILE* f = fopen(tmp.c_str(), "wb");
    if (!f) return false;
    // The body deflated in pieces on threads, as the bake's grids (73 MB raw on seed 42).
    bool ok = fwrite(kRiverMagic, 1, 4, f) == 4 && fwrite(&k, sizeof k, 1, f) == 1 && fwrite(&len, sizeof len, 1, f) == 1 && fwrite(&sum, sizeof sum, 1, f) == 1;
    if (ok) WritePieces(f, body);
    ok = ok && !ferror(f);
    ok = fclose(f) == 0 && ok;
    if (ok) { std::remove(path.c_str()); ok = std::rename(tmp.c_str(), path.c_str()) == 0; }
    if (!ok) std::remove(tmp.c_str());
    return ok;
}

std::unique_ptr<RiverNetwork> RiverNetwork::Load(const std::string& path, uint64_t key, const PlanetErosion& ero) {
    FILE* f = path.empty() ? nullptr : fopen(path.c_str(), "rb");
    if (!f) return nullptr;
    char magic[4] = {};
    uint64_t k = 0, len = 0, sum = 0;
    std::vector<unsigned char> body;
    bool ok = fread(magic, 1, 4, f) == 4 && memcmp(magic, kRiverMagic, 4) == 0 && fread(&k, sizeof k, 1, f) == 1 && k == StampedKey(key) &&
              fread(&len, sizeof len, 1, f) == 1 && len < (1ull << 31) && fread(&sum, sizeof sum, 1, f) == 1;
    if (ok) ok = ReadPieces(f, body, (size_t)len) && sum == Fnv(body.data(), body.size());
    fclose(f);
    if (!ok) return nullptr;
    std::unique_ptr<RiverNetwork> net(new RiverNetwork());
    net->bake = &ero;
    if (!net->deserialise(body.data(), body.size())) return nullptr;
    net->initFlow();
    net->initBackSlopes();
    return net;
}

bool RiverReachesOn() {
    const char* e = getenv("RAYLIBGAME_RIVER_REACHES"); // read each time (asked once per build and key): tests flip it
    return e && e[0] == '1';
}

std::vector<ReachFall> RiverReachFalls(const std::vector<ReachNode>& nodes, const std::function<float(int, float)>& hardness, float limit) {
    constexpr float kDropMin = 5.0f, kStretch = 50.0f, kApart = 200.0f, kArea = 4.0e6f;
    constexpr float kCapHard = 0.5f, kContrast = 0.3f, kCapShare = 0.2f, kCapMin = 2.0f, kUniform = 0.65f, kScan = 0.25f;
    const int n = (int)nodes.size();
    std::vector<int> down(n), mainUp(n, -1);
    std::vector<std::vector<int>> up(n);
    for (int k = 0; k < n; ++k) {
        const int p = down[k] = nodes[k].down;
        if (p < 0) continue;
        up[p].push_back(k);
        if (mainUp[p] < 0 || nodes[k].area > nodes[mainUp[p]].area) mainUp[p] = k;
    }
    bool complete = true;
    const std::vector<int> topo = KahnTopo(n, down, complete);
    if (!complete) return {};

    auto solve = [&](const std::function<float(int)>& rock) {
        std::vector<float> L(n), f(n, 0.0f), maxCut(n, 0.0f), floorL(n);
        for (int k = 0; k < n; ++k) {
            const ReachNode& v = nodes[k];
            L[k] = v.level; floorL[k] = v.floorLevel;
            if (v.down < 0 || v.fixed) continue;
            const float h = rock(k);
            f[k] = (1.6f - 1.45f * h) * v.power * 50.0f / std::max(1.0f, v.length); // (Strata_Erodibility's line)
            maxCut[k] = limit * std::clamp((kCapHard - h) / (kCapHard - 0.1f), 0.0f, 1.0f);
        }
        GradeProfile(topo, down, f, maxCut, floorL, L);
        return L;
    };
    const std::vector<float> Lr = solve([&](int k) { return hardness(k, nodes[k].level - nodes[k].depth); });
    const std::vector<float> Lu = solve([](int) { return kUniform; });

    // The node and the metres along its link, x m from the start of link k (up the main stream when x < 0).
    auto walk = [&](int k, float x) {
        while (x < 0.0f && mainUp[k] >= 0) { k = mainUp[k]; x += nodes[k].length; }
        while (down[k] >= 0 && x > nodes[k].length) { x -= nodes[k].length; k = down[k]; }
        return std::pair<int, float>{ k, std::clamp(x, 0.0f, nodes[k].length) };
    };
    auto levelAt = [&](const std::vector<float>& L, std::pair<int, float> a) {
        const int p = down[a.first];
        return p < 0 ? L[a.first] : L[a.first] + (L[p] - L[a.first]) * a.second / std::max(nodes[a.first].length, 0.01f);
    };

    std::vector<ReachFall> found;
    for (int k = 0; k < n; ++k) {
        if (down[k] < 0 || nodes[k].fixed || nodes[k].area < kArea) continue;
        const auto a = walk(k, 0.5f * nodes[k].length - 0.5f * kStretch), b = walk(k, 0.5f * nodes[k].length + 0.5f * kStretch);
        const float drop = levelAt(Lr, a) - levelAt(Lr, b);
        if (!(drop > kDropMin)) continue;
        const float extra = drop - (levelAt(Lu, a) - levelAt(Lu, b));
        if (extra < 0.5f * drop - 1e-4f) continue;
        // The contact, scanned down this one column from above the stretch.
        const float hi = levelAt(Lr, a) - nodes[a.first].depth, lo = levelAt(Lr, b) - nodes[b.first].depth;
        const float need = std::max(kCapMin, kCapShare * drop);
        float run = 0.0f, prev = 0.0f;
        bool contact = false;
        for (float h = hi + 30.0f; h >= lo - 0.5f && !contact; h -= kScan) {
            const float v = hardness(k, h);
            contact = run >= need && v <= prev - kContrast && h <= hi && h >= lo - kScan;
            run = v >= kCapHard ? run + kScan : 0.0f;
            prev = v;
        }
        if (contact) found.push_back({ k, drop, extra });
    }

    // Largest first; each takes out all others within kApart m of flow distance.
    std::sort(found.begin(), found.end(), [](const ReachFall& a, const ReachFall& b) { return a.drop != b.drop ? a.drop > b.drop : a.extra != b.extra ? a.extra > b.extra : a.node < b.node; });
    std::vector<ReachFall> falls;
    std::vector<float> dist(n, 1e30f);
    for (const ReachFall& s : found) {
        if (dist[s.node] <= kApart) continue;
        falls.push_back(s);
        std::vector<std::pair<int, float>> open{ { s.node, 0.0f } };
        dist[s.node] = 0.0f;
        while (!open.empty()) {
            const auto [i, d] = open.back();
            open.pop_back();
            auto visit = [&](int j) {
                const float next = d + 0.5f * (nodes[i].length + nodes[j].length);
                if (next < dist[j] && next <= kApart) { dist[j] = next; open.push_back({ j, next }); }
            };
            for (int j : up[i]) visit(j);
            if (down[i] >= 0) visit(down[i]);
        }
    }
    return falls;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

// (#3678 step 1) A river of 40 nodes 50 m apart, falling 1 m a link to the mouth, draining 5 km^2.
namespace {
    std::vector<ReachNode> ReachRiver() {
        std::vector<ReachNode> r(40);
        for (int k = 0; k < 40; ++k) {
            r[k].down = k < 39 ? k + 1 : -1;
            r[k].level = 100.0f + (float)(39 - k);
            r[k].depth = 1.0f;
            r[k].power = 50.0f;
            r[k].area = 5.0e6f;
        }
        return r;
    }
}

TEST(RiverReaches, UniformRockHasNoFalls) {
    std::vector<ReachNode> r = ReachRiver();
    for (const float h : { 0.1f, 0.65f, 1.0f }) EXPECT_TRUE(RiverReachFalls(r, [h](int, float) { return h; }).empty()) << h;
    for (int k = 0; k <= 20; ++k) r[k].level += 10.0f; // a step that is in the ground, not in the rock
    EXPECT_TRUE(RiverReachFalls(r, [](int, float) { return 0.65f; }).empty());
}

TEST(RiverReaches, FlatHardOverSoftMakesOneFall) {
    const std::vector<ReachNode> r = ReachRiver();
    auto rock = [](int, float h) { return h >= 118.0f ? 0.65f : 0.1f; }; // the bed (level - 1) crosses it below node 20
    const std::vector<ReachFall> deep = RiverReachFalls(r, rock); // the switch's 20 m cut: the same lip, more drop
    ASSERT_EQ(deep.size(), 1u);
    EXPECT_EQ(deep[0].node, 20);
    EXPECT_GT(deep[0].drop, 15.0f);
    EXPECT_LE(deep[0].drop, 1.0f + kRiverReachRockCut);
    const std::vector<ReachFall> falls = RiverReachFalls(r, rock, kRiverRockCut);
    ASSERT_EQ(falls.size(), 1u);
    EXPECT_EQ(falls[0].node, 20);
    EXPECT_NEAR(falls[0].drop, 7.0f, 0.1f);
    EXPECT_NEAR(falls[0].extra, 6.0f, 0.1f);
    std::vector<ReachNode> small = r; // a stream under 4 km^2
    for (ReachNode& v : small) v.area = 3.0e6f;
    EXPECT_TRUE(RiverReachFalls(small, rock).empty());
}

TEST(RiverReaches, CanyonOrProvinceEdgeHasNoFall) {
    // The column changes between two nodes; neither has a contact of its own, though the profile steps there.
    const auto edge = [](int k, float) { return k <= 20 ? 0.65f : 0.1f; };
    EXPECT_TRUE(RiverReachFalls(ReachRiver(), edge).empty());
}

TEST(RiverReaches, SwitchIsOffUnlessSetToOne) {
    ASSERT_EQ(getenv("RAYLIBGAME_RIVER_REACHES"), nullptr);
    EXPECT_FALSE(RiverReachesOn());
    EXPECT_EQ(RiverRockCut(), 6.0f);
}

// #2525: the long profile's step on one river of 8 nodes (node 0 the source, 7 the mouth) falling 4 m a link, with a
// resistant bed at node 3 and a lake's floor under node 5. Soft nodes go down toward their receiver, by at most their
// limit; the resistant node, the mouth and a node at its floor stay; the levels still fall downstream; the drop the soft
// reach below the resistant bed gave up stands on that bed's link (the fall).
TEST(Rivers, LongProfileGradesSoftReachesAndHoldsResistantBeds) {
    const int n = 8;
    std::vector<int> topo(n), parent(n);
    std::vector<float> f(n, 1.0f), maxCut(n, 6.0f), floorL(n, 0.3f), L(n);
    for (int k = 0; k < n; ++k) { topo[k] = k; parent[k] = k + 1 < n ? k + 1 : -1; L[k] = 4.0f * (float)(n - k); }
    maxCut[3] = 0.0f;  // the resistant bed
    floorL[5] = 12.0f; // node 5 stands at a lake's level (4 x 3 = 12 m)
    const std::vector<float> before = L;
    GradeProfile(topo, parent, f, maxCut, floorL, L);
    EXPECT_FLOAT_EQ(L[7], before[7]);
    EXPECT_FLOAT_EQ(L[3], before[3]);
    EXPECT_FLOAT_EQ(L[5], before[5]);
    EXPECT_FLOAT_EQ(L[6], 0.5f * (before[6] + before[7])); // f = 1: halfway to its receiver
    for (int k = 0; k < n; ++k) {
        EXPECT_LE(L[k], before[k]) << k;
        EXPECT_GE(L[k], before[k] - maxCut[k] - 1e-4f) << k;
        EXPECT_GE(L[k], floorL[k]) << k;
        if (parent[k] >= 0) { EXPECT_GE(L[k], L[parent[k]]) << k; }
    }
    EXPECT_LT(L[4], before[4] - 1.0f);                // the soft reach below the resistant bed went down
    EXPECT_GT(L[3] - L[4], before[3] - before[4]);    // and its drop gathered on the resistant bed's link
    EXPECT_LT(L[2] - L[3], before[2] - before[3]);    // the reach above grades to the resistant bed
    // A stronger river grades further; none passes its limit.
    std::vector<float> strong = before;
    GradeProfile(topo, parent, std::vector<float>(n, 50.0f), maxCut, floorL, strong);
    for (int k = 0; k < n; ++k) { EXPECT_LE(strong[k], L[k] + 1e-4f) << k; EXPECT_GE(strong[k], before[k] - maxCut[k] - 1e-4f) << k; }
}

// Step 2 (riversolve.h): the graded floor stays within its limit and never runs uphill, also where a pinned node (a lake)
// stands lower than the ground below it could be raised to.
TEST(Rivers, SolvedFloorKeepsItsLimitAndNeverRunsUphill) {
    // 0 is the mouth; 0 <- 1 <- 2 <- 3 <- 4 (pinned) <- 5 <- 6, and a side arm 7 <- 8 joining at 2.
    const float today[9] = { 0, 2, 4, 6, 8, 300, 600, 90, 700 };
    const int down[9] = { -1, 0, 1, 2, 3, 4, 5, 2, 7 };
    const std::vector<int> topo = { 8, 6, 7, 5, 4, 3, 2, 1, 0 };
    std::vector<riversolve::Node> nodes(9);
    for (int k = 0; k < 9; ++k) nodes[k] = { down[k], today[k], 50.0f, 1.0f, k == 4, k == 4 };
    for (float limit : { 0.0f, 20.0f, 100.0f, 1000.0f }) {
        const std::vector<float> L = riversolve::Floor(topo, nodes, limit);
        EXPECT_FLOAT_EQ(L[0], today[0]);
        EXPECT_FLOAT_EQ(L[4], today[4]);
        for (int k = 0; k < 9; ++k) {
            EXPECT_LE(std::fabs(L[k] - today[k]), limit + 1e-3f) << k << " at " << limit;
            if (down[k] >= 0) { EXPECT_GE(L[k], L[down[k]]) << k << " at " << limit; }
        }
    }
}

TEST(Rivers, SolvedFloorDoesNotPerchARiverOverItsLake) {
    // 0 mouth <- 1 <- 2 (held lake, 100 m) <- 3 <- 4 <- 5 <- 6: the river comes down 600 m in 100 m of course above the lake.
    const std::vector<float> today = { 0, 50, 100, 105, 110, 400, 700 };
    const int down[7] = { -1, 0, 1, 2, 3, 4, 5 };
    const std::vector<int> topo = { 6, 5, 4, 3, 2, 1, 0 };
    std::vector<riversolve::Node> nodes(7);
    for (int k = 0; k < 7; ++k) nodes[k] = { down[k], today[k], 50.0f, 1.0f, k == 2, k == 2 };
    // With today's levels as the target only the slope limit could move 3 and 4: it does not lift them, the step stays.
    const std::vector<float> L = riversolve::Fit(topo, nodes, today, 100.0f);
    EXPECT_FLOAT_EQ(L[2], 100.0f);
    for (int k : { 3, 4 }) EXPECT_LE(L[k], today[k]) << k;
    for (int k = 1; k < 7; ++k) EXPECT_GE(L[k], L[down[k]]) << k;
    // A higher target may raise a node, but not one beside held water (`shore`).
    const std::vector<float> G = { 0, 50, 100, 180, 190, 400, 700 };
    EXPECT_GT(riversolve::Fit(topo, nodes, G, 100.0f)[3], today[3]);
    nodes[3].shore = true;
    EXPECT_LE(riversolve::Fit(topo, nodes, G, 100.0f)[3], today[3]);
}

TEST(Rivers, SolvedFloorRaisesNoMoreThanTheHeightOverItsMouth) {
    // 0 mouth (20 m) <- 1 <- 2 <- 3: the target asks for 1 and 2 to be raised and 3 to be cut.
    const std::vector<float> today = { 20, 25, 60, 320 };
    const int down[4] = { -1, 0, 1, 2 };
    const std::vector<int> topo = { 3, 2, 1, 0 };
    std::vector<riversolve::Node> nodes(4);
    for (int k = 0; k < 4; ++k) nodes[k] = { down[k], today[k], 1000.0f, 1.0f };
    const std::vector<float> G = { 20, 100, 150, 240 };
    EXPECT_EQ(riversolve::Fit(topo, nodes, G, 100.0f), (std::vector<float>{ 20, 30, 100, 240 }));
}

// #2526 step 5c: the lake stands at the spill height (the lowest ground on its rim), not the max fill.
TEST(Rivers, LakeLevelIsTheSpillHeight) {
    const float R = 3000.0f;
    const Vector3 c = Vector3Normalize({ 0.3f, 0.5f, 0.8f });
    auto height = [c](Vector3 d, float) {
        float h = 60.0f - 500.0f * std::max(0.0f, -0.2f - d.y); // plain; sea in the south
        const float t = Vector3Distance(d, c);
        if (t < 0.16f) h = 10.0f;                              // floor, 80 m under the rim
        else if (t < 0.26f) h = 10.0f + 800.0f * (t - 0.16f);
        else if (t < 0.34f) h = 90.0f;
        else if (t < 0.44f) h = 90.0f - 300.0f * (t - 0.34f);
        return h;
    };
    PlanetErosion b; const ErosionParams p;
    b.build(height, R, 7u, p, 2);
    ASSERT_TRUE(b.ready());
    ASSERT_TRUE(b.hasFlow()) << "no drainage";
    std::unordered_map<int, float> fillOf;
    for (const auto& fc : b.filledCells()) fillOf[fc.first] = fc.second;
    const int g0 = b.flowCellOf(c);
    ASSERT_TRUE(fillOf.count(g0)) << "no filled cell";
    std::unordered_map<int, int> inComp; std::vector<int> cells(1, g0); inComp[g0] = g0;
    int nb[8];
    for (size_t i = 0; i < cells.size(); ++i) {
        b.flowNeighbours(cells[i], nb);
        for (int k = 0; k < 8; ++k) if (nb[k] >= 0 && fillOf.count(nb[k]) && !inComp.count(nb[k])) { inComp[nb[k]] = g0; cells.push_back(nb[k]); }
    }
    float spill = 1e30f, maxFill = -1e30f;
    for (int q : cells) {
        maxFill = std::max(maxFill, fillOf[q]);
        b.flowNeighbours(q, nb);
        for (int k = 0; k < 8; ++k) if (nb[k] >= 0 && !fillOf.count(nb[k])) spill = std::min(spill, b.flowHeight(nb[k]));
    }
    ASSERT_LT(spill, 1e29f) << "no rim";
    ASSERT_LT(spill, maxFill) << "no jitter climb";
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_LAKE_SPILL", "1");
#else
    setenv("RAYLIBGAME_LAKE_SPILL", "1", 1);
#endif
    RiverNetwork net(b, R, RiverNetwork::Params{});
    float level, outside; int id = -1;
    ASSERT_TRUE(net.lakeAt(c, level, outside, id)) << "the crater is no lake";
    EXPECT_FLOAT_EQ(net.lakeInfo(id).level, spill);
#ifdef _WIN32
    _putenv("RAYLIBGAME_LAKE_SPILL=");
#else
    unsetenv("RAYLIBGAME_LAKE_SPILL");
#endif
}

// #2526 step 5c A/B: the rule is read per call, so one bake serves both; on, the lake stands at the rim (the spill
// height), off, above it, with the deeper overfill.
TEST(Rivers, LakeSpillRuleABSpillsOverTheLowRim) {
    const float R = 3000.0f;
    const Vector3 c = Vector3Normalize({ 0.3f, 0.5f, 0.8f });
    auto height = [c](Vector3 d, float) {
        float h = 60.0f - 500.0f * std::max(0.0f, -0.2f - d.y); // plain; sea in the south
        const float t = Vector3Distance(d, c);
        if (t < 0.16f) h = 10.0f;                              // floor, 80 m under the rim
        else if (t < 0.26f) h = 10.0f + 800.0f * (t - 0.16f);
        else if (t < 0.34f) h = 90.0f;
        else if (t < 0.44f) h = 90.0f - 300.0f * (t - 0.34f);
        return h;
    };
    PlanetErosion b; const ErosionParams p;
    b.build(height, R, 7u, p, 2);
    ASSERT_TRUE(b.ready());
    ASSERT_TRUE(b.hasFlow()) << "no drainage";
    std::unordered_map<int, float> fillOf;
    for (const auto& fc : b.filledCells()) fillOf[fc.first] = fc.second;
    const int g0 = b.flowCellOf(c);
    ASSERT_TRUE(fillOf.count(g0)) << "no filled cell";
    std::unordered_map<int, int> inComp; std::vector<int> cells(1, g0); inComp[g0] = g0;
    int nb[8];
    for (size_t i = 0; i < cells.size(); ++i) {
        b.flowNeighbours(cells[i], nb);
        for (int k = 0; k < 8; ++k) if (nb[k] >= 0 && fillOf.count(nb[k]) && !inComp.count(nb[k])) { inComp[nb[k]] = g0; cells.push_back(nb[k]); }
    }
    float spill = 1e30f, maxFill = -1e30f, lowest = 1e30f;
    for (int q : cells) {
        maxFill = std::max(maxFill, fillOf[q]);
        lowest = std::min(lowest, b.flowHeight(q)); // the basin's own floor, m
        b.flowNeighbours(q, nb);
        for (int k = 0; k < 8; ++k) if (nb[k] >= 0 && !fillOf.count(nb[k])) spill = std::min(spill, b.flowHeight(nb[k]));
    }
    ASSERT_LT(spill, 1e29f) << "no rim";
    ASSERT_LT(spill, maxFill) << "no jitter climb";
#ifdef _WIN32
    _putenv("RAYLIBGAME_LAKE_SPILL=");
#else
    unsetenv("RAYLIBGAME_LAKE_SPILL");
#endif
    RiverNetwork off(b, R, RiverNetwork::Params{});
    float levelOff, outside; int idOff = -1;
    ASSERT_TRUE(off.lakeAt(c, levelOff, outside, idOff)) << "the crater is no lake with the rule off";
    EXPECT_FLOAT_EQ(levelOff, maxFill);
    EXPECT_EQ(off.lakeInfo(idOff).cells, (int)cells.size());
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_LAKE_SPILL", "1");
#else
    setenv("RAYLIBGAME_LAKE_SPILL", "1", 1);
#endif
    RiverNetwork on(b, R, RiverNetwork::Params{});
#ifdef _WIN32
    _putenv("RAYLIBGAME_LAKE_SPILL=");
#else
    unsetenv("RAYLIBGAME_LAKE_SPILL");
#endif
    float levelOn; int idOn = -1;
    ASSERT_TRUE(on.lakeAt(c, levelOn, outside, idOn)) << "the crater is no lake with the rule on";
    EXPECT_FLOAT_EQ(levelOn, spill);            // at the spill height, the lowest rim ground
    EXPECT_EQ(on.lakeInfo(idOn).cells, (int)cells.size()); // one flat surface over every basin cell
    EXPECT_LT(levelOn, levelOff) << "the on lake stands at the rim, the off lake above it";
    EXPECT_LT(on.lakeInfo(idOn).depth, off.lakeInfo(idOff).depth) << "the overfill above the rim left the lake";
}

// (#6398) Three crater lakes. The game's ground has what the bake's has not: a cut through two of the walls, 40 m up in
// one (the lake comes down to it) and just over the floor in another (nothing is left). The third is closed.
namespace {
struct OpenCraters {
    static constexpr float R = 3000.0f, kSill = 25.0f;
    const Vector3 open = Vector3Normalize({ 0.3f, 0.5f, 0.8f }), drained = Vector3Normalize({ -0.8f, 0.5f, 0.3f }),
                  closed = Vector3Normalize({ 0.5f, 0.6f, -0.6f });
    float height(Vector3 d) const {
        float h = 60.0f - 500.0f * std::max(0.0f, -0.2f - d.y); // plain; sea in the south
        for (const Vector3& c : { open, drained, closed }) {
            const float t = Vector3Distance(d, c);
            if (t < 0.16f) h = 10.0f;
            else if (t < 0.26f) h = 10.0f + 800.0f * (t - 0.16f);
            else if (t < 0.34f) h = 90.0f;
            else if (t < 0.44f) h = 90.0f - 300.0f * (t - 0.34f);
        }
        return h;
    }
    float ground(Vector3 d, float sill = kSill) const {
        float h = height(d);
        const float t = Vector3Distance(d, closed);
        if (t > 0.27f && t < 0.34f) h = 200.0f; // closed for certain
        auto cut = [&](Vector3 c, float sill) { // a 120 m wide cut from the floor out to 0.6 rad, due "east" of the crater
            const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, c)), north = Vector3CrossProduct(c, east);
            if (Vector3Distance(d, c) < 0.6f && Vector3DotProduct(d, east) > 0.1f && std::fabs(Vector3DotProduct(d, north)) < 0.02f) h = std::min(h, sill);
        };
        cut(open, sill);
        cut(drained, 10.8f);
        return h;
    }
};
}

TEST(Rivers, OpenLakeComesDownToItsRim) {
    const OpenCraters w;
    PlanetErosion b; const ErosionParams p;
    b.build([&w](Vector3 d, float) { return w.height(d); }, w.R, 7u, p, 2);
    ASSERT_TRUE(b.hasFlow()) << "no drainage";
    RiverNetwork::Params params;
    params.lakeDepth = 1.5f;
    params.riverArea = 1.0e9f; // no rivers: every lake is without an outlet
    const RiverNetwork before(b, w.R, params);
    params.openGround = [&w](const RiverNetwork&, Vector3 d, const OpenPond*) { return w.ground(d); };
    const RiverNetwork after(b, w.R, params);
    float l0, l1, o; int i0 = -1, i1 = -1;
    for (const Vector3& c : { w.open, w.drained, w.closed }) ASSERT_TRUE(before.lakeAt(c, l0, o, i0)) << "a crater is no lake";
    ASSERT_TRUE(before.lakeAt(w.open, l0, o, i0));
    ASSERT_TRUE(after.lakeAt(w.open, l1, o, i1)) << "the open lake went though 15 m of it stay behind its cut";
    EXPECT_GT(l0, 35.0f) << "the bake wears the rims: the lake stands near 40 m";
    EXPECT_NEAR(l1, w.kSill, 0.5f) << "the level is the rim the water gets out over";
    EXPECT_FALSE(after.lakeAt(w.drained, l1, o, i1)) << "0.8 m over the floor: nothing left";
    ASSERT_TRUE(before.lakeAt(w.closed, l0, o, i0));
    ASSERT_TRUE(after.lakeAt(w.closed, l1, o, i1));
    EXPECT_EQ(l1, l0) << "a closed lake keeps its level";
    EXPECT_EQ(after.lakeInfo(i1).cells, before.lakeInfo(i0).cells);
    EXPECT_EQ(after.lakeInfo(i1).depth, before.lakeInfo(i0).depth);
    EXPECT_EQ(after.lakeCount(), before.lakeCount() - 1);

    gOpenWaterReverseForTest = true;
    const RiverNetwork reversed(b, w.R, params);
    gOpenWaterReverseForTest = false;
    EXPECT_EQ(reversed.contentHash(), after.contentHash()) << "the order of the lakes changed a level";
    const std::vector<OpenChange>&a = after.openChanges(), &r = reversed.openChanges();
    ASSERT_EQ(a.size(), 2u);
    ASSERT_EQ(r.size(), a.size());
    for (size_t i = 0; i < a.size(); ++i) { EXPECT_EQ(r[i].to, a[i].to); EXPECT_EQ(r[i].dropped, a[i].dropped); }
}

// (#6398) A bank that follows the water down makes the lake creep, and it then takes longer steps: they stay short, so it
// ends just under the rim that holds it (23 m here), not metres below it.
TEST(Rivers, CreepingOpenLakeStopsAtItsRim) {
    const OpenCraters w;
    PlanetErosion b; const ErosionParams p;
    b.build([&w](Vector3 d, float) { return w.height(d); }, w.R, 7u, p, 2);
    ASSERT_TRUE(b.hasFlow()) << "no drainage";
    static constexpr float kRim = 23.0f;
    RiverNetwork::Params params;
    params.lakeDepth = 1.5f;
    params.riverArea = 1.0e9f;
    params.openGround = [&w](const RiverNetwork& net, Vector3 d, const OpenPond*) {
        float level, outside;
        if (!net.lakeAt(w.open, level, outside)) level = kRim;
        return w.ground(d, std::max(kRim, level - 0.02f));
    };
    const RiverNetwork after(b, w.R, params);
    float level = 0.0f, outside; int id = -1;
    ASSERT_TRUE(after.lakeAt(w.open, level, outside, id)) << "a long step dropped the lake, 13 m deep at its rim";
    EXPECT_LT(level, kRim);
    EXPECT_GT(level, kRim - 1.7f) << "a long step left the lake far under its rim";
}

// (#5817) The coarse-mesh channel rule leaves the near ground (fp <= 1) as it was and stays bounded far out.
TEST(Rivers, CoarseChannelRuleIsOffNearAndCapped) {
    for (float fp : { 0.25f, 0.5f, 1.0f }) {
        EXPECT_EQ(RiverCoarseReach(fp), 0.0f);
        EXPECT_EQ(RiverCoarseDrop(fp, 0.5f), 0.0f);
    }
    EXPECT_GT(RiverCoarseDrop(4.0f, 0.2f), RiverCoarseDrop(4.0f, 0.0f));
    EXPECT_EQ(RiverCoarseReach(16.0f), 0.0f);
    EXPECT_EQ(RiverCoarseDrop(16.0f, 0.5f), 0.0f);
    EXPECT_FLOAT_EQ(RiverCoarseDrop(8.0f, 5.0f), 4.8f); // the deepest, however steep
    EXPECT_FLOAT_EQ(RiverCoarseDrop(2.0f, 5.0f), 2.0f); // the stride 1 chunks' skirt depth
}

// (#5817) On a network: carve and freeboard at fp 1 and 16 give the old ground, at fp 4 they lower it beside a channel.
TEST(Rivers, CoarseChannelRuleLowersTheNetworksGroundOnlyWhenCoarse) {
    const float R = 3000.0f;
    const Vector3 c = Vector3Normalize({ 0.3f, 0.5f, 0.8f });
    auto height = [](Vector3 d, float) { return 60.0f - 500.0f * std::max(0.0f, -0.2f - d.y); }; // plain; sea in the south
    PlanetErosion b; const ErosionParams p;
    b.build(height, R, 7u, p, 2);
    ASSERT_TRUE(b.ready());
    RiverNetwork net(b, R, RiverNetwork::Params{});
    std::vector<RiverNetwork::Link> links;
    net.forEachLink([&](const RiverNetwork::Link& l) { if (!l.inLake) links.push_back(l); });
    ASSERT_FALSE(links.empty()) << "no river";
    int carved = 0, banked = 0;
    for (size_t i = 0; i < links.size(); i += std::max<size_t>(1, links.size() / 50)) {
        const RiverNetwork::Link& l = links[i];
        const Vector3 mid = Vector3Normalize(Vector3Lerp(l.a, l.b, 0.5f));
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(mid, Vector3Subtract(l.b, l.a)));
        const float level = 0.5f * (l.la + l.lb);
        for (float off = 0.0f; off <= 12.0f; off += 1.0f) {
            const Vector3 d = Vector3Normalize(mid + side * ((0.25f * (l.wa + l.wb) + off) / R));
            const float high = level + 20.0f, near = net.carve(d, high, 0.0f), far = net.carve(d, high, 4.0f);
            EXPECT_EQ(net.carve(d, high, 1.0f), near);
            EXPECT_EQ(net.carve(d, high, 16.0f), near);
            EXPECT_LE(far, near);
            carved += far < near - 0.1f;
            const float low = level - 1.0f, up = net.freeboard(d, low, low, 0.0f), upFar = net.freeboard(d, low, low, 4.0f);
            EXPECT_EQ(net.freeboard(d, low, low, 1.0f), up);
            EXPECT_EQ(net.freeboard(d, low, low, 16.0f), up);
            banked += upFar < up - 0.1f; // no bank in the lowered strip (it moves out past it, so it can be higher there)
        }
    }
    EXPECT_GT(carved, 0);
    EXPECT_GT(banked, 0);
}

// RAYLIBGAME_LAKE_SPILL=1 for one test's scope. It must not outlive the test: later tests (and their death-test child
// processes) would build other rivers, and the full suite would disagree with a test run alone (#2516).
namespace {
struct LakeSpillOn {
#ifdef _WIN32
    LakeSpillOn() { _putenv_s("RAYLIBGAME_LAKE_SPILL", "1"); }
    ~LakeSpillOn() { _putenv_s("RAYLIBGAME_LAKE_SPILL", ""); }
#else
    LakeSpillOn() { setenv("RAYLIBGAME_LAKE_SPILL", "1", 1); }
    ~LakeSpillOn() { unsetenv("RAYLIBGAME_LAKE_SPILL"); }
#endif
};
}

// #4178: the flow state is int32 Q10 (1024 = 1 share); a released reach quantises to the nearest share and the
// network eases back to it, repeatably. The network is built as in LakeLevelIsTheSpillHeight, on the plain-slope
// height (no crater).
TEST(Rivers, FlowFixedPointQ10) {
    const float R = 3000.0f;
    const Vector3 c = Vector3Normalize({ 0.3f, 0.5f, 0.8f });
    auto height = [c](Vector3 d, float) {
        float h = 60.0f - 500.0f * std::max(0.0f, -0.2f - d.y); // plain; sea in the south
        const float t = Vector3Distance(d, c);
        if (t < 0.16f) h = 10.0f;                              // floor, 80 m under the rim
        else if (t < 0.26f) h = 10.0f + 800.0f * (t - 0.16f);
        else if (t < 0.34f) h = 90.0f;
        else if (t < 0.44f) h = 90.0f - 300.0f * (t - 0.34f);
        return h;
    };
    PlanetErosion b; const ErosionParams p;
    b.build(height, R, 7u, p, 2);
    ASSERT_TRUE(b.ready());
    ASSERT_TRUE(b.hasFlow()) << "no drainage";
    std::unordered_map<int, float> fillOf;
    for (const auto& fc : b.filledCells()) fillOf[fc.first] = fc.second;
    const int g0 = b.flowCellOf(c);
    ASSERT_TRUE(fillOf.count(g0)) << "no filled cell";
    std::unordered_map<int, int> inComp; std::vector<int> cells(1, g0); inComp[g0] = g0;
    int nb[8];
    for (size_t i = 0; i < cells.size(); ++i) {
        b.flowNeighbours(cells[i], nb);
        for (int k = 0; k < 8; ++k) if (nb[k] >= 0 && fillOf.count(nb[k]) && !inComp.count(nb[k])) { inComp[nb[k]] = g0; cells.push_back(nb[k]); }
    }
    float spill = 1e30f, maxFill = -1e30f;
    for (int q : cells) {
        maxFill = std::max(maxFill, fillOf[q]);
        b.flowNeighbours(q, nb);
        for (int k = 0; k < 8; ++k) if (nb[k] >= 0 && !fillOf.count(nb[k])) spill = std::min(spill, b.flowHeight(nb[k]));
    }
    ASSERT_LT(spill, 1e29f) << "no rim";
    ASSERT_LT(spill, maxFill) << "no jitter climb";
    const LakeSpillOn spill_on;
    RiverNetwork net(b, R, RiverNetwork::Params{});
    net.setReachFlow(0, 0.5004f);
    std::vector<std::pair<int, float>> cur, set;
    net.flowState(cur, set);
    ASSERT_EQ(set.size(), 1u); EXPECT_EQ(set[0].first, 0);
    // flowOf(0) reads natural until a step carries the share down: at a source the target is its own drainage at its
    // natural rate (a released reach holds only what leaves it), so the first step moves it onto the Q10 share.
    std::vector<int> changed;
    net.stepFlow(100.0f, changed);
    EXPECT_FLOAT_EQ(net.flowOf(0), 0.5f); // the Q10 share 512 reads back as exactly 0.5
    for (int t = 0; t < 100; ++t) net.stepFlow(100.0f, changed);
    const float f1 = net.flowOf(0);
    EXPECT_NEAR(f1, 0.5f, 0.02f);
    for (int t = 0; t < 5; ++t) net.stepFlow(100.0f, changed);
    EXPECT_FLOAT_EQ(net.flowOf(0), f1); // repeat identical
}

// #4178: the same network, but a released share and one fixed sim tick (dt 0.025 s): the easing factor there is
// eQ <= 384 < 1024, so a whole-share target truncates the last part of the gap to zero unless a step is floored at 1 Q10.
TEST(Rivers, FlowShareConvergesQ10) {
    const float R = 3000.0f;
    const Vector3 c = Vector3Normalize({ 0.3f, 0.5f, 0.8f });
    auto height = [c](Vector3 d, float) {
        float h = 60.0f - 500.0f * std::max(0.0f, -0.2f - d.y); // plain; sea in the south
        const float t = Vector3Distance(d, c);
        if (t < 0.16f) h = 10.0f;                              // floor, 80 m under the rim
        else if (t < 0.26f) h = 10.0f + 800.0f * (t - 0.16f);
        else if (t < 0.34f) h = 90.0f;
        else if (t < 0.44f) h = 90.0f - 300.0f * (t - 0.34f);
        return h;
    };
    PlanetErosion b; const ErosionParams p;
    b.build(height, R, 7u, p, 2);
    ASSERT_TRUE(b.ready());
    ASSERT_TRUE(b.hasFlow()) << "no drainage";
    const LakeSpillOn spill_on;
    RiverNetwork net(b, R, RiverNetwork::Params{});
    net.setReachFlow(0, 0.5f); // flowSet[0] = 512 in Q10
    std::vector<int> changed;
    for (int t = 0; t < 2000; ++t) {
        net.stepFlow(0.025f, changed); // one sim tick: eQ = min(1024, 384 * 1024 / flowDen[0]) <= 384 < 1024
        if ((int)std::lroundf(net.flowOf(0) * 1024.0f) == 512) break;
    }
    EXPECT_EQ((int)std::lroundf(net.flowOf(0) * 1024.0f), 512) << "the share froze short of its Q10 target";
}

// #4052: RiverThreads honours the RAYLIBGAME_CPU_THREADS cap.
// (#4285) Hermetic: save the cap, set it, restore the previous value after (not remove it).
TEST(Rivers, RiverThreadsHonoursCpuThreadsCap) {
    const std::string cpuWas = getenv("RAYLIBGAME_CPU_THREADS") ? getenv("RAYLIBGAME_CPU_THREADS") : "";
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_CPU_THREADS", "2");
#else
    setenv("RAYLIBGAME_CPU_THREADS", "2", 1);
#endif
    EXPECT_GE(RiverThreads(), 1);
    EXPECT_LE(RiverThreads(), 2);
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_CPU_THREADS", cpuWas.c_str()); // an empty value removes it again
#else
    if (!cpuWas.empty()) setenv("RAYLIBGAME_CPU_THREADS", cpuWas.c_str(), 1); else unsetenv("RAYLIBGAME_CPU_THREADS");
#endif
    EXPECT_EQ(std::string(getenv("RAYLIBGAME_CPU_THREADS") ? getenv("RAYLIBGAME_CPU_THREADS") : ""), cpuWas.c_str());
}

TEST(Rivers, ForEachFallNearMatchesWaterfallsNearby) {
    const float R = 1000.0f;
    auto height = [](Vector3 d) {
        if (d.y > 0.55f) return 150.0f;                            // plateau
        if (d.y > 0.45f) return 50.0f + 1000.0f * (d.y - 0.45f);   // cliff
        if (d.y > -0.45f) return 50.0f;                            // plain
        return std::max(-100.0f, 50.0f - 200.0f * (-0.45f - d.y)); // slope to the sea south
    };
    RiverNetwork::Params params;
    params.riverArea = 1.0e5f;  // below one cell: every land cell is a river
    params.maxReach = 1.0e4f;   // rings saturate: every piece is near every cell
    params.fineHeight = height; // levels follow the ground (#540): the cliff is a waterfall
    RiverNetwork net(R, 7u, height, params);
    const std::vector<RiverNetwork::Fall> all = net.waterfalls();
    ASSERT_FALSE(all.empty()) << "the fixture produced no falls";
    const Vector3 dir = Vector3Normalize({ 0.3f, 0.5f, 0.8f });
    const auto dOf = [&](const RiverNetwork::Fall& f) { return Vector3Distance(Vector3Scale(dir, R), Vector3Scale(f.lip, R)); };
    const auto same = [&](const RiverNetwork::Fall& a, const RiverNetwork::Fall& b) {
        return a.lip.x == b.lip.x && a.lip.y == b.lip.y && a.lip.z == b.lip.z && a.down.x == b.down.x
            && a.down.y == b.down.y && a.down.z == b.down.z && a.drop == b.drop && a.top == b.top
            && a.halfWidth == b.halfWidth && a.t == b.t && a.linkLen == b.linkLen && a.poolRadius == b.poolRadius
            && a.poolDepth == b.poolDepth && a.depth == b.depth;
    };
    int n0 = 0; // (a) reach 0: no call
    net.forEachFallNear(dir, 0.0f, [&](const RiverNetwork::Fall&) { ++n0; });
    EXPECT_EQ(n0, 0);
    int nb = 0; // (b) reach past every lip: every fall, same values
    net.forEachFallNear(dir, 3.0f * R, [&](const RiverNetwork::Fall& f) {
        ++nb;
        bool found = false;
        for (const RiverNetwork::Fall& a : all) if (same(a, f)) { found = true; break; }
        EXPECT_TRUE(found) << "forEachFallNear gave a fall waterfalls() does not list";
    });
    EXPECT_EQ(nb, (int)all.size());
    std::vector<float> ds; // (c) a mid reach between the nearest lip and the next
    for (const RiverNetwork::Fall& f : all) ds.push_back(dOf(f));
    const float dmin = *std::min_element(ds.begin(), ds.end());
    float dnext = 1e30f;
    for (float d : ds) if (d > dmin + 1.0f) dnext = std::min(dnext, d);
    if (dnext < 1e29f) { // two lips > 1 m apart: only the nearer falls are within mid
        const float mid = 0.5f * (dmin + dnext);
        int expect = 0;
        for (float d : ds) if (d < mid) ++expect;
        int nm = 0;
        net.forEachFallNear(dir, mid, [&](const RiverNetwork::Fall&) { ++nm; });
        EXPECT_EQ(nm, expect) << "a mid reach returned " << nm << " falls, expected " << expect;
    }
}

// (#4042) The three bounded walks on a cyclic parent graph (0<->1, 2->0, 3->4, 4 the sea) terminate within their caps.
TEST(Rivers, CyclicParentGraphLoopsTerminateWithinCaps) {
    const int M = 5;
    const std::vector<int> nodeParent = { 1, 0, 0, 4, -1 };
    // Kahn: a cycle leaves some nodes unordered (complete = false); only the acyclic tail is ordered.
    bool complete = true;
    std::vector<int> topo = KahnTopo(M, nodeParent, complete);
    EXPECT_FALSE(complete);
    EXPECT_EQ((int)topo.size(), 3);
    // UpToSea from a cycle member walks the cycle until the M cap.
    std::vector<int> up = UpToSea(0, M, nodeParent, std::vector<float>(M, -1.0f));
    EXPECT_EQ((int)up.size(), M);
    // DownToSea from a cycle member walks the cycle until the M+1 cap.
    std::vector<int> down = DownToSea(0, M, nodeParent);
    EXPECT_EQ((int)down.size(), M + 1);
    // BackSlopeWalk on the same graph: zero-length link at node 1 would loop forever without a visited set.
    BackSlopeGraph g;
    g.first = { 0, 2, 3, 3, 3, 4 };
    g.kids = { 1, 2, 0, 3 };
    g.a = { { 1, 0, 0 }, { 0.9f, 0.1f, 0 }, { 0, 1, 0 }, { 0, 0.9f, 0.1f }, { 0, 0, 1 } };
    g.halfLen = { 5.0f, 0.0f, 5.0f, 5.0f, 5.0f };
    g.la = { 1.0f, 2.0f, 3.0f, 4.0f, 5.0f };
    g.inLake = { 0, 0, 0, 0, 0 };
    const Vector3 axis = Vector3Normalize(Vector3Subtract(g.a[1], g.a[0]));
    std::vector<float> bs(M, 0.0f);
    const int pops = BackSlopeWalk(0, g.a[0], axis, g.la[0], 175.0f, g, bs);
    EXPECT_LE(pops, 2 * M + 8);
    EXPECT_TRUE(std::isfinite(bs[0]));
    // Deterministic: a second run into a fresh vector gives the same value.
    std::vector<float> bs2(M, 0.0f);
    BackSlopeWalk(0, g.a[0], axis, g.la[0], 175.0f, g, bs2);
    EXPECT_TRUE(bs[0] == bs2[0]);
}
#endif
