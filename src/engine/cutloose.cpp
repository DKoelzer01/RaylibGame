#include "cutloose.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <queue>
#include <vector>

namespace {
    constexpr float kStep = 0.5f;             // m: the sampling grid the components are flood-filled on
    constexpr float kCarveRadius = 1.3f;      // m: one carve sphere per removed cell, the edit lattice's own reach
    constexpr int kMaxVisited = 4096;         // cells a pass may visit: a runaway (the whole mantle) is left alone
    constexpr float kMaxLooseVolume = 64.0f;  // m^3: a component at or over this is ground the world still holds

    // The density cache's states: a density costs a noise sample, so each cell is read at most once.
    constexpr uint8_t kUnknown = 0, kSolid = 1, kAir = 2;

    // A flat cell index's (i, j, k): i is the fastest axis, so the flood and the sphere order are reproducible.
    void Decode(int idx, int n, int& i, int& j, int& k) {
        i = idx % n;
        j = (idx / n) % n;
        k = idx / (n * n);
    }
}

CutLooseResult CutLoose_AfterCarve(const DensityField& field, const TerrainDeltas* deltas,
                                   Vector3 centre, float brushRadius) {
    CutLooseResult result;
    // Four times the brush, never under 3 m: a loose piece can hang a brush radius off the carve, and the box has to
    // reach past it so the pass can see whether the piece is held by the world.
    const float R = std::max(4.0f * brushRadius, 3.0f);
    const int n = (int)floorf(2.0f * R / kStep) + 1;
    const size_t count = (size_t)n * (size_t)n * (size_t)n;
    const float cellVolume = kStep * kStep * kStep; // m^3 of one grid cell

    std::vector<uint8_t> state(count, kUnknown);
    std::vector<char> visited(count, 0);

    const auto index = [n](int i, int j, int k) { return ((size_t)k * (size_t)n + (size_t)j) * (size_t)n + (size_t)i; };
    const auto posOf = [&](int i, int j, int k) {
        return Vector3{ centre.x - R + i * kStep, centre.y - R + j * kStep, centre.z - R + k * kStep };
    };
    const auto isBoundary = [n](int i, int j, int k) {
        return i == 0 || j == 0 || k == 0 || i == n - 1 || j == n - 1 || k == n - 1;
    };
    const auto solidAt = [&](int i, int j, int k) {
        const size_t idx = index(i, j, k);
        if (state[idx] == kUnknown)
            state[idx] = field.density(posOf(i, j, k), deltas) >= ISO_LEVEL ? kSolid : kAir;
        return state[idx] == kSolid;
    };

    // Seeds: the solid cells the brush itself reached. Scanning k (z), then j (y), then i (x) fixes the order the
    // components are flood-filled in, hence the order of the carve spheres the sim replays.
    std::queue<int> pending;
    for (int k = 0; k < n; ++k)
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
                const Vector3 p = posOf(i, j, k);
                const float dx = p.x - centre.x, dy = p.y - centre.y, dz = p.z - centre.z;
                if (sqrtf(dx * dx + dy * dy + dz * dz) > brushRadius + kStep) continue;
                if (!solidAt(i, j, k)) continue;
                const size_t seedIdx = index(i, j, k);
                if (!visited[seedIdx]) { visited[seedIdx] = 1; pending.push((int)seedIdx); }
            }

    // The six neighbours, +x first: a corner-only touch is not one piece of ground, so the reach is 6-connected.
    const int step[6][3] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    std::map<int, int> totals; // material -> cells removed (the key is the VoxelMaterial's value)
    int totalVisited = 0;      // cells visited so far across every component: the pass's budget

    while (!pending.empty()) {
        const int seed = pending.front();
        pending.pop();
        if (!visited[seed]) continue; // the seed was already flood-filled from another one
        std::vector<int> cells;
        std::queue<int> q;
        q.push(seed);
        std::map<int, int> counts;
        bool touchedBoundary = false;
        while (!q.empty()) {
            const int idx = q.front();
            q.pop();
            int i, j, k;
            Decode(idx, n, i, j, k);
            if (isBoundary(i, j, k)) touchedBoundary = true;
            cells.push_back(idx);
            // The cap is a budget on the whole pass: past it the component could be the planet itself, so the pass
            // stops with nothing carved rather than half a carve.
            if (++totalVisited > kMaxVisited) return CutLooseResult{ {}, 0.0f, VoxelMaterial::Rock, true };
            const Vector3 p = posOf(i, j, k);
            counts[(int)field.material(p, field.baseDensity(p))]++;
            for (const auto& d : step) {
                const int ni = i + d[0], nj = j + d[1], nk = k + d[2];
                if (ni < 0 || nj < 0 || nk < 0 || ni >= n || nj >= n || nk >= n) continue;
                const size_t nIdx = index(ni, nj, nk);
                if (visited[nIdx] || !solidAt(ni, nj, nk)) continue;
                visited[nIdx] = 1;
                q.push((int)nIdx);
            }
        }
        // Touching the box's edge means the ground runs on past what was sampled: it is held by the world.
        if (touchedBoundary) continue;
        // At or over the volume bound it is a slab of the ground, not loose rubble: left where it is.
        if ((float)cells.size() * cellVolume >= kMaxLooseVolume) continue;
        for (const auto& c : counts) totals[c.first] += c.second;
        result.volume += (float)cells.size() * cellVolume;
        for (const int idx : cells) { // BFS order: the spheres come out the way the flood found them
            int i, j, k;
            Decode(idx, n, i, j, k);
            TerrainEdit e{};
            e.center = posOf(i, j, k);
            e.radius = kCarveRadius;
            e.carve = true; // strength unused for a carve
            result.edits.push_back(e);
        }
    }

    // The dominant material among the removed cells: the highest count, ties to the lowest key (std::map is ordered,
    // so one walk finds it). Rock when nothing was removed.
    int bestKey = (int)VoxelMaterial::Rock;
    int bestCount = -1;
    for (const auto& t : totals)
        if (t.second > bestCount) { bestCount = t.second; bestKey = t.first; }
    if (bestCount > 0) result.material = (VoxelMaterial)bestKey;
    return result;
}
