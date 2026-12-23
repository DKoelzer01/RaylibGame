#ifndef RIVERFLOOR_H
#define RIVERFLOOR_H

// Step 2 of the one-terrain model (#2516), the write-back: the solved valley floor (riversolve.h) put into the bake's 50 m
// ground after its routing (erosion.cpp routeFinal), which keeps every river's course. Off by default:
// RAYLIBGAME_RIVER_FLOOR=1. Pure: a grid of cells given by their neighbours and directions, so a test can run it on a
// small one.

#include "envflag.h"
#include "riversolve.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <queue>
#include <utility>
#include <vector>

// Read at each call (tests set it). The bake's key mixes it, so each setting bakes its own cache.
inline bool RiverFloorOn() { return EnvFlag("RAYLIBGAME_RIVER_FLOOR"); }

namespace riverfloor {

constexpr float kLimit = 100.0f;     // m: the floor lies within this of today's (the rivers' rock cut, 20 m, comes on top)
constexpr float kRiverArea = 1.0e6f; // m^2: streams from here, as the bake-native network's (PlanetField::riverParams)
constexpr float kLakeDepth = 1.5f;   // m: the same network's lakes, held at their level
constexpr float kSide = 0.57735f;    // tan 30 deg: a move fades out of the river at this slope
constexpr float kShore = 0.3f;       // m over a lake's level: the ground round it is not lowered under this

struct Stats {
    long nodes = 0, lakeCells = 0, lowered = 0, raised = 0; // river cells; lake cells held; cells moved down / up over 0.5 m
    long pondCells = 0;                                     // pond cells held
    int uphill = 0;                                         // solved links that run uphill (0 by construction)
    long cut = 0;                                           // links dropped to break a loop in the receivers
    double solveS = 0.0, writeS = 0.0;
};

// The finished routing's state: h the stored ground (changed here), hf its filled levels, area the drainage, recv each
// cell's receiver, ponds (empty or per cell) the ponds' cells. neighbours(g, int out[8]) with -1 for none; dir(g) a unit
// vector, R the planet's radius. floor (out): per river cell (area >= kRiverArea, not an outlet) its solved level, else
// NaN. held (out): per cell, 1 in a lake or pond: its ground and level stay.
template <class Neighbours, class Dir>
Stats WriteBack(std::vector<float>& h, const std::vector<float>& hf, const std::vector<float>& area, const std::vector<int>& recv,
                const std::vector<uint8_t>& outlet, const std::vector<uint8_t>& ponds, const Neighbours& neighbours, const Dir& dir,
                float R, std::vector<float>& floor, std::vector<uint8_t>& held) {
    Stats st;
    const int G = (int)h.size();
    auto t0 = std::chrono::steady_clock::now();
    auto lap = [&t0] { const auto t = std::chrono::steady_clock::now(); const double s = std::chrono::duration<double>(t - t0).count(); t0 = t; return s; };
    int nb[8];
    auto filled = [&](int g) { return !outlet[g] && hf[g] - h[g] > 0.05f; };
    // Held water: the filled basins deeper than kLakeDepth (lakes) and the ponds. keep: the level round each under which
    // the ground is not lowered (two rings); ring ground already at or under it (the sill) is not raised either.
    held.assign(G, 0);
    std::vector<uint8_t> seen(G, 0);
    std::vector<float> keep(G, -1e30f);
    std::vector<int> cells, ring, next;
    auto hold = [&](const std::vector<int>& water, float level) {
        for (int c : water) { held[c] = 1; keep[c] = 1e30f; }
        ring = water;
        for (int r = 0; r < 2; ++r) {
            next.clear();
            for (int c : ring) {
                neighbours(c, nb);
                for (int o : nb) if (o >= 0 && !held[o] && keep[o] < level + kShore) { keep[o] = level + kShore; next.push_back(o); }
            }
            ring.swap(next);
        }
    };
    for (int g0 = 0; g0 < G; ++g0) {
        if (seen[g0] || !filled(g0)) continue;
        cells.assign(1, g0); seen[g0] = 1;
        float level = hf[g0], low = h[g0];
        for (size_t i = 0; i < cells.size(); ++i) {
            const int c = cells[i];
            level = std::max(level, hf[c]); low = std::min(low, h[c]);
            neighbours(c, nb);
            for (int o : nb) if (o >= 0 && !seen[o] && filled(o)) { seen[o] = 1; cells.push_back(o); }
        }
        if (level - low <= kLakeDepth || level <= 1.0f) continue;
        st.lakeCells += (long)cells.size();
        hold(cells, level);
    }
    for (int g = 0; g < (int)ponds.size(); ++g)
        if (ponds[g] && !held[g]) { ++st.pondCells; hold({ g }, std::max(h[g], hf[g])); }
    // The solver's river graph.
    std::vector<int> nodeOf(G, -1), cellOfNode, topo;
    for (int g = 0; g < G; ++g)
        if (!outlet[g] && area[g] >= kRiverArea) { nodeOf[g] = (int)cellOfNode.size(); cellOfNode.push_back(g); }
    const int M = (int)cellOfNode.size();
    st.nodes = M;
    std::vector<riversolve::Node> nodes(M);
    for (int k = 0; k < M; ++k) {
        const int g = cellOfNode[k], r = recv[g], down = r >= 0 ? nodeOf[r] : -1;
        nodes[k] = { down, hf[g], down >= 0 ? Vector3Distance(dir(g), dir(r)) * R : 0.0f, std::sqrt(area[g] / 7.06e6f), held[g] != 0, filled(g) };
    }
    // Sources first, by the links themselves: a breach lowers cells the flood had already passed, so the flood's order
    // reversed is not one (the solver read past its arrays on it). A node in a loop, or below one, becomes a mouth.
    auto sort = [&] {
        std::vector<int> in(M, 0);
        topo.clear();
        for (int k = 0; k < M; ++k) if (nodes[k].down >= 0) ++in[nodes[k].down];
        for (int k = 0; k < M; ++k) if (!in[k]) topo.push_back(k);
        for (size_t i = 0; i < topo.size(); ++i) if (const int p = nodes[topo[i]].down; p >= 0 && --in[p] == 0) topo.push_back(p);
        return in;
    };
    if (const std::vector<int> in = sort(); (int)topo.size() < M) {
        for (int k = 0; k < M; ++k) if (in[k] > 0 && nodes[k].down >= 0) { nodes[k].down = -1; ++st.cut; }
        sort();
    }
    const std::vector<float> L = riversolve::Floor(topo, nodes, kLimit);
    floor.assign(G, NAN);
    std::vector<float> move(M, 0.0f);
    for (int k = 0; k < M; ++k) {
        floor[cellOfNode[k]] = L[k];
        const int g = cellOfNode[k];
        move[k] = held[g] ? 0.0f : std::clamp(L[k] - h[g], -kLimit, kLimit); // the stored ground onto the floor
        if (nodes[k].down >= 0 && L[nodes[k].down] - L[k] > 0.01f) ++st.uphill;
    }
    st.solveS = lap();
    // The move spreads from each river cell: whole on it and the cells beside it, then less by kSide per m, so the ground
    // keeps its own relief and the banks of a moved river lie back at 30 degrees. Down and up apart: at each cell the
    // largest of each (a max-first walk), and their difference.
    auto spread = [&](float sign) {
        std::vector<float> a(G, 0.0f);
        std::vector<uint8_t> core(G, 0);
        std::priority_queue<std::pair<float, int>> q;
        for (int k = 0; k < M; ++k)
            if (const float v = sign * move[k]; v > 0.05f) { const int g = cellOfNode[k]; a[g] = v; core[g] = 1; q.push({ v, g }); }
        while (!q.empty()) {
            const auto [v, c] = q.top();
            q.pop();
            if (v < a[c]) continue;
            neighbours(c, nb);
            for (int o : nb) {
                if (o < 0) continue;
                const float w = core[c] ? v : v - kSide * Vector3Distance(dir(c), dir(o)) * R;
                if (w > a[o] && w > 0.05f) { a[o] = w; q.push({ w, o }); }
            }
        }
        return a;
    };
    const std::vector<float> down = spread(-1.0f), up = spread(1.0f);
    std::vector<float> out = h;
    for (int g = 0; g < G; ++g) {
        if (outlet[g] || held[g] || h[g] <= keep[g] || (down[g] == 0.0f && up[g] == 0.0f)) continue;
        out[g] = std::max({ h[g] + up[g] - down[g], keep[g], std::min(h[g], 0.5f) });
    }
    // The rivers' own cells carry exactly their own move, and the ground beside one is never lowered under it.
    for (int k = 0; k < M; ++k) {
        const int g = cellOfNode[k];
        if (held[g] || h[g] <= keep[g]) continue;
        out[g] = std::max({ h[g] + move[k], keep[g], std::min(h[g], 0.5f) });
    }
    for (int k = 0; k < M; ++k) {
        const int g = cellOfNode[k];
        neighbours(g, nb);
        for (int o : nb) if (o >= 0 && nodeOf[o] < 0 && !outlet[o] && !held[o]) out[o] = std::max(out[o], std::min(h[o], out[g]));
    }
    for (int g = 0; g < G; ++g) {
        const float d = out[g] - h[g];
        if (d < -0.5f) ++st.lowered;
        if (d > 0.5f) ++st.raised;
    }
    h.swap(out);
    st.writeS = lap();
    return st;
}

} // namespace riverfloor

#endif
