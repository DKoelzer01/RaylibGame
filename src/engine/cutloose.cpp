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
                if (!visited[seedIdx]) pending.push((int)seedIdx);
            }

    // The six neighbours, +x first: a corner-only touch is not one piece of ground, so the reach is 6-connected.
    const int step[6][3] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    std::map<int, int> totals; // material -> cells removed (the key is the VoxelMaterial's value)
    int totalVisited = 0;      // cells visited so far across every component: the pass's budget

    while (!pending.empty()) {
        const int seed = pending.front();
        pending.pop();
        if (visited[seed]) continue; // the seed was already flood-filled from another one
        std::vector<int> cells;
        std::queue<int> q;
        q.push(seed);
        visited[seed] = 1;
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

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <raymath.h>

namespace {
struct CutLooseTestField : DensityField {
    float slabTop = -2.0f; // solid where p.y <= slabTop
    bool blob = false; Vector3 blobC{0,0,0}; float blobR = 0.0f; // solid where Vector3Length(Vector3Subtract(p, blobC)) <= blobR
    bool bridge = false; bool bridgeCarved = false; // bridge: solid where fabsf(p.x) < 0.25f && fabsf(p.z) < 0.25f && p.y >= slabTop && p.y <= blobC.y; with bridgeCarved, bridge cells of Vector3Length(p) < 1.0f are air
    VoxelMaterial mat = VoxelMaterial::Rock;

    float baseDensity(Vector3 p) const override {
        if (blob && Vector3Length(Vector3Subtract(p, blobC)) <= blobR) return 1.0f;
        if (bridge && fabsf(p.x) < 0.25f && fabsf(p.z) < 0.25f && p.y >= slabTop && p.y <= blobC.y) {
            if (bridgeCarved && Vector3Length(p) < 1.0f) return 0.0f;
            return 1.0f;
        }
        if (p.y <= slabTop) return 1.0f;
        return 0.0f;
    }
    VoxelMaterial material(Vector3, float) const override { return mat; }
    Vector3 fallbackUp(Vector3) const override { return { 0, 1, 0 }; }
    float maxRadius() const override { return 100.0f; }
};
}

TEST(CutLoose, FloatingBlobVolume) {
    CutLooseTestField field;
    field.slabTop = -6.0f;
    field.blob = true;
    field.blobC = { 3.5f, 0, 0 };
    field.blobR = 1.5f;
    field.mat = VoxelMaterial::Ice;

    CutLooseResult res = CutLoose_AfterCarve(field, nullptr, {0,0,0}, 1.5f);

    EXPECT_FALSE(res.aborted);
    ASSERT_FALSE(res.edits.empty());
    for (const auto& e : res.edits) {
        EXPECT_TRUE(e.carve);
        EXPECT_NEAR(e.radius, 1.3f, 1e-6f);
    }
    EXPECT_NEAR(res.volume, 14.137f, 2.13f); // 15% of 4/3*pi*1.5^3
    EXPECT_EQ(res.material, VoxelMaterial::Ice);
}

TEST(CutLoose, BridgeCarvedLoosesBlob) {
    CutLooseTestField field;
    field.slabTop = -2.0f;
    field.blob = true;
    field.blobC = { 0, 2.5f, 0 };
    field.blobR = 1.0f;
    field.bridge = true;

    // bridgeCarved = false: attached through the uncarved bridge, component reaches box boundary
    field.bridgeCarved = false;
    CutLooseResult res = CutLoose_AfterCarve(field, nullptr, {0,0,0}, 1.0f);
    EXPECT_TRUE(res.edits.empty());

    // bridgeCarved = true: bridge is broken, blob is loose
    field.bridgeCarved = true;
    res = CutLoose_AfterCarve(field, nullptr, {0,0,0}, 1.0f);
    EXPECT_FALSE(res.aborted);
    EXPECT_FALSE(res.edits.empty());
    EXPECT_GT(res.volume, 0.0f);
    EXPECT_LT(res.volume, 64.0f);
}

TEST(CutLoose, BoundaryComponentAlone) {
    CutLooseTestField field;
    field.slabTop = -0.5f; // ground reaches every box face

    CutLooseResult res = CutLoose_AfterCarve(field, nullptr, {0,0,0}, 1.0f);
    EXPECT_TRUE(res.edits.empty());
    EXPECT_EQ(res.volume, 0.0f);
    EXPECT_FALSE(res.aborted);
}

TEST(CutLoose, CapAborts) {
    CutLooseTestField field;
    field.slabTop = -6.0f;
    field.blob = true;
    field.blobC = { 9.5f, 0, 0 };
    field.blobR = 5.5f; // box half-width R = 16 m, blob spans x 4..15, inside the box; ~5575 cells, over the 4096 cap

    CutLooseResult res = CutLoose_AfterCarve(field, nullptr, {0,0,0}, 4.0f);
    EXPECT_TRUE(res.aborted);
    EXPECT_TRUE(res.edits.empty());
    EXPECT_EQ(res.volume, 0.0f);
}

TEST(CutLoose, DeterministicOrder) {
    CutLooseTestField field;
    field.slabTop = -6.0f;
    field.blob = true;
    field.blobC = { 3.5f, 0, 0 };
    field.blobR = 1.5f;
    field.mat = VoxelMaterial::Ice;

    CutLooseResult a = CutLoose_AfterCarve(field, nullptr, {0,0,0}, 1.5f);
    CutLooseResult b = CutLoose_AfterCarve(field, nullptr, {0,0,0}, 1.5f);

    EXPECT_EQ(a.edits.size(), b.edits.size());
    for (size_t i = 0; i < a.edits.size(); ++i) {
        EXPECT_EQ(a.edits[i].center, b.edits[i].center);
        EXPECT_EQ(a.edits[i].radius, b.edits[i].radius);
        EXPECT_EQ(a.edits[i].carve, b.edits[i].carve);
    }
    EXPECT_EQ(a.volume, b.volume);
    EXPECT_EQ(a.material, b.material);
    EXPECT_EQ(a.aborted, b.aborted);
}
#endif // RAYLIBGAME_UNIT_TESTS
