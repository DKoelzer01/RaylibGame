#ifndef RIVERSOLVE_H
#define RIVERSOLVE_H

// Step 2 of the one-terrain model (#2516): the graded valley floor of every river, held within a limit of today's.
// Called by the bake's write-back (riverfloor.h, only with RAYLIBGAME_RIVER_FLOOR), the solver tool and tests.

#include <algorithm>
#include <vector>

namespace riversolve {

struct Node {
    int down = -1;       // the node this one drains to; -1: a mouth
    float level = 0.0f;  // today's level (m); never rises going downstream
    float len = 0.0f;    // m to `down`
    float s = 1.0f;      // sqrt(discharge)
    bool held = false;   // keeps today's level (lakes; everything outside the basin being solved)
    bool anchor = false; // the graded base starts afresh here (lakes and filled basins)
    bool shore = false;  // beside held water: never raised above today's level (the ground there stays under the water)
};

constexpr float kMaxSlope = 0.15f; // the steepest link, where the limit allows it

// A tighter bound on raising alone (cutting keeps `limit`); the default changes nothing.
struct Raise {
    float cap = 1e30f;  // m: no node is raised more than this
    bool coast = false; // nor more than today's level stands over its mouth: low country near the sea is not lifted
};

// topo (both functions): every node, sources first.

// The graded base the floor aims at: each drainage tree gets one steepness U, so a link's graded drop is U x len / s,
// followed up from the mouths and anchors. No node is above any node upstream of it.
inline std::vector<float> Graded(const std::vector<int>& topo, const std::vector<Node>& nodes) {
    const int n = (int)nodes.size();
    std::vector<int> root(n, -1), base(n, -1);
    std::vector<float> run(n, 0.0f); // sum of len / s from the node's base
    std::vector<char> leaf(n, 1);
    for (int i = n - 1; i >= 0; --i) {
        const int k = topo[i], p = nodes[k].down;
        root[k] = p < 0 ? k : root[p];
        if (p >= 0) leaf[p] = 0;
        if (p < 0 || nodes[k].anchor) { base[k] = k; continue; }
        base[k] = base[p];
        run[k] = run[p] + nodes[k].len / std::max(nodes[k].s, 0.05f);
    }
    std::vector<double> need(n, 0.0), have(n, 0.0);
    for (int k = 0; k < n; ++k)
        if (leaf[k]) { need[root[k]] += std::max(0.0f, nodes[k].level - nodes[base[k]].level); have[root[k]] += run[k]; }
    std::vector<float> G(n, 0.0f);
    for (int i = n - 1; i >= 0; --i) {
        const int k = topo[i], p = nodes[k].down, r = root[k];
        if (p < 0 || nodes[k].anchor) { G[k] = nodes[k].level; continue; }
        const float U = have[r] > 0.0 ? (float)(need[r] / have[r]) : 0.0f;
        G[k] = G[p] + U * nodes[k].len / std::max(nodes[k].s, 0.05f);
    }
    for (int k : topo)
        if (const int p = nodes[k].down; p >= 0) G[p] = std::min(G[p], G[k]);
    return G;
}

// The valley floor: within `limit` m of today's (up or down, never under its mouth), no link steeper than maxSlope where
// that can be done without lifting a node above today's level, and otherwise as near the target G as the band and
// "downhill" permit. The slope limit never lifts a node above today's level: where the river above cannot come down far
// enough, the step stays steep there (a fall), and the reaches below are not perched over their lake. Held nodes, shore
// nodes (the two rings round held water) and mouths keep today's level. The result never rises
// going downstream. A rock cut comes on top of the limit and is not made here (the working values: floor 100 + cut 20 =
// 120 m down).
inline std::vector<float> Fit(const std::vector<int>& topo, const std::vector<Node>& nodes, const std::vector<float>& G,
                              float limit, float maxSlope = kMaxSlope,
                              Raise raise = {}) {
    const int n = (int)nodes.size();
    std::vector<float> mouth(n), lo(n), hi(n), L(n);
    for (int i = n - 1; i >= 0; --i) { const int k = topo[i], p = nodes[k].down; mouth[k] = p < 0 ? nodes[k].level : mouth[p]; }
    for (int k = 0; k < n; ++k) {
        const bool fixed = nodes[k].down < 0 || nodes[k].held;
        lo[k] = fixed ? nodes[k].level : std::max(nodes[k].level - limit, mouth[k]);
        float up = std::min(limit, raise.cap);
        if (raise.coast) up = std::min(up, std::max(0.0f, nodes[k].level - mouth[k]));
        hi[k] = fixed || nodes[k].shore ? nodes[k].level : nodes[k].level + up;
    }
    for (int k : topo) { // sources first: what the rivers above allow
        const int p = nodes[k].down;
        if (p < 0) continue;
        lo[k] = std::min(lo[k], hi[k]);
        hi[p] = std::min(hi[p], hi[k]);
        if (nodes[p].down >= 0) lo[p] = std::max(lo[p], std::min(lo[k] - maxSlope * nodes[k].len, nodes[p].level));
    }
    for (int i = n - 1; i >= 0; --i) { // downstream first
        const int k = topo[i], p = nodes[k].down;
        if (p < 0) { L[k] = nodes[k].level; continue; }
        const float a = std::max(std::min(lo[k], hi[k]), L[p]), b = std::max(a, std::min(hi[k], L[p] + maxSlope * nodes[k].len));
        L[k] = std::clamp(G[k], a, b);
    }
    return L;
}

inline std::vector<float> Floor(const std::vector<int>& topo, const std::vector<Node>& nodes, float limit, Raise raise = {}) {
    return Fit(topo, nodes, Graded(topo, nodes), limit, kMaxSlope, raise);
}

} // namespace riversolve

#endif
