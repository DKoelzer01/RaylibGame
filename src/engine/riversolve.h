#ifndef RIVERSOLVE_H
#define RIVERSOLVE_H

// Step 2 of the one-terrain model (#2516), offline: the graded valley floor of every river, held within a limit of today's.
// Nothing in the bake or the run-time ground calls this; the prototype's solver tool and its tests do (devriver.h shows the
// result on one basin).

#include <algorithm>
#include <vector>

namespace riversolve {

struct Node {
    int down = -1;      // the node this one drains to; -1: a mouth
    float level = 0.0f; // today's level (m); never rises going downstream
    float len = 0.0f;   // m to `down`
    float s = 1.0f;     // sqrt(discharge)
    bool pinned = false; // keeps today's level (lakes, everything outside the basin being solved)
};

// topo: every node, sources first. floor: how far (m) the valley floor may move from today's, up or down. A rock cut is
// reserved on top of it and is not made here (the working values: floor 100 + cut 20 = 120 m down).
// Each drainage tree gets one steepness U, so a link's graded drop is U x len / s; the levels are followed up from the
// mouths and pinned nodes and held inside their bounds, so a reach above one that met its bound grades on from it.
// The result never rises going downstream, and no node goes under the one it drains to.
inline std::vector<float> Floor(const std::vector<int>& topo, const std::vector<Node>& nodes, float floor) {
    const int n = (int)nodes.size();
    std::vector<int> root(n, -1), base(n, -1);
    std::vector<float> run(n, 0.0f); // sum of len / s from the node's base
    std::vector<char> leaf(n, 1);
    for (int i = n - 1; i >= 0; --i) {
        const int k = topo[i], p = nodes[k].down;
        root[k] = p < 0 ? k : root[p];
        if (p >= 0) leaf[p] = 0;
        if (p < 0 || nodes[k].pinned) { base[k] = k; continue; }
        base[k] = base[p];
        run[k] = run[p] + nodes[k].len / std::max(nodes[k].s, 0.05f);
    }
    std::vector<double> need(n, 0.0), have(n, 0.0);
    for (int k = 0; k < n; ++k)
        if (leaf[k]) { need[root[k]] += std::max(0.0f, nodes[k].level - nodes[base[k]].level); have[root[k]] += run[k]; }
    // The highest each node may stand: its own bound and every bound upstream of it.
    std::vector<float> cap(n);
    for (int k = 0; k < n; ++k) cap[k] = nodes[k].level + (nodes[k].down < 0 || nodes[k].pinned ? 0.0f : floor);
    for (int k : topo)
        if (const int p = nodes[k].down; p >= 0) cap[p] = std::min(cap[p], cap[k]);
    std::vector<float> L(n, 0.0f);
    for (int i = n - 1; i >= 0; --i) {
        const int k = topo[i], p = nodes[k].down;
        if (p < 0 || nodes[k].pinned) { L[k] = nodes[k].level; continue; }
        const int r = root[k];
        const float U = have[r] > 0.0 ? (float)(need[r] / have[r]) : 0.0f;
        const float graded = L[p] + U * nodes[k].len / std::max(nodes[k].s, 0.05f);
        L[k] = std::max(L[p], std::min(cap[k], std::max(graded, nodes[k].level - floor)));
    }
    return L;
}

} // namespace riversolve

#endif
