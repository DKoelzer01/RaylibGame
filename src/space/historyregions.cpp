#include "historyregions.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846;

// Cube faces as (normal, u, v) with u x v = normal.
struct FaceDef { double n[3]; double u[3]; double v[3]; };
constexpr FaceDef kFaces[6] = {
    {{1, 0, 0}, {0, 0, 1}, {0, -1, 0}},   // 0: +X
    {{-1, 0, 0}, {0, 0, 1}, {0, 1, 0}},   // 1: -X
    {{0, 1, 0}, {1, 0, 0}, {0, 0, -1}},   // 2: +Y
    {{0, -1, 0}, {1, 0, 0}, {0, 0, 1}},   // 3: -Y
    {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}},    // 4: +Z
    {{0, 0, -1}, {-1, 0, 0}, {0, 1, 0}},  // 5: -Z
};

double Dot(const double a[3], const double b[3]) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

Vector3 FaceDir(int face, double s, double t) {
    const FaceDef& f = kFaces[face];
    double d[3];
    for (int i = 0; i < 3; ++i) d[i] = f.n[i] + f.u[i] * s + f.v[i] * t;
    const double len = std::sqrt(Dot(d, d));
    return Vector3{(float)(d[0] / len), (float)(d[1] / len), (float)(d[2] / len)};
}

struct FaceCell { int face; int cellX; int cellY; };

FaceCell FaceCellFromDir(Vector3 d, int n) {
    const double c[3] = {(double)d.x, (double)d.y, (double)d.z};
    // Dominant axis (strict > keeps the first axis on ties), then the face by sign.
    int axis = 0;
    double best = -1.0;
    for (int a = 0; a < 3; ++a) {
        const double mag = c[a] < 0 ? -c[a] : c[a];
        if (mag > best) { best = mag; axis = a; }
    }
    const int face = axis == 0 ? (c[0] >= 0 ? 0 : 1) : axis == 1 ? (c[1] >= 0 ? 2 : 3) : (c[2] >= 0 ? 4 : 5);
    const FaceDef& fd = kFaces[face];
    const double dn = Dot(c, fd.n);
    const double a = Dot(c, fd.u) / dn;
    const double b = Dot(c, fd.v) / dn;
    int cellX = (int)std::floor((a + 1.0) * 0.5 * (double)n);
    int cellY = (int)std::floor((b + 1.0) * 0.5 * (double)n);
    cellX = std::clamp(cellX, 0, n - 1);
    cellY = std::clamp(cellY, 0, n - 1);
    return FaceCell{face, cellX, cellY};
}

uint32_t RegionId(int face, int cellY, int cellX, int n) {
    return (uint32_t)(((face * n) + cellY) * n + cellX);
}

int TravelCost(const HistoryRegion& a, const HistoryRegion& b, bool oceanA, bool oceanB) {
    int cost = 10 + 10 * std::max(a.slopeClass, b.slopeClass);
    if (oceanA || oceanB) cost *= 3;
    return cost;
}

}  // namespace

void BuildHistoryRegions(HistoryDb& db, float radius, RegionSampler sample, const void* ctx) {
    const int n = std::clamp((int)std::round((double)radius * kPi / 2.0 / 4000.0), 1, 64);
    constexpr int kFertility[12] = {0, 70, 60, 10, 10, 75, 90, 45, 35, 15, 10, 0};
    std::vector<HistoryRegion> regions;
    std::vector<char> ocean;
    regions.reserve((size_t)6 * n * n);
    ocean.reserve((size_t)6 * n * n);

    for (int face = 0; face < 6; ++face) {
        for (int cellY = 0; cellY < n; ++cellY) {
            for (int cellX = 0; cellX < n; ++cellX) {
                double sumHeight = 0.0;
                float minHeight = 0.0f, maxHeight = 0.0f;
                int oceanCount = 0, maxRiver = 0;
                std::vector<std::pair<int, int>> biomeCounts;
                for (int k = 0; k < 4; ++k) {
                    for (int l = 0; l < 4; ++l) {
                        const double s = -1.0 + 2.0 * ((double)cellX + ((double)k + 0.5) / 4.0) / (double)n;
                        const double t = -1.0 + 2.0 * ((double)cellY + ((double)l + 0.5) / 4.0) / (double)n;
                        const RegionSample smp = sample(FaceDir(face, s, t), ctx);
                        sumHeight += (double)smp.heightM;
                        if (k == 0 && l == 0) { minHeight = maxHeight = smp.heightM; }
                        else {
                            if (smp.heightM < minHeight) minHeight = smp.heightM;
                            if (smp.heightM > maxHeight) maxHeight = smp.heightM;
                        }
                        if (smp.ocean) ++oceanCount;
                        if (smp.riverSize > maxRiver) maxRiver = smp.riverSize;
                        if (!smp.ocean && smp.biome >= 0) {
                            bool found = false;
                            for (auto& p : biomeCounts) if (p.first == smp.biome) { ++p.second; found = true; break; }
                            if (!found) biomeCounts.push_back({smp.biome, 1});
                        }
                    }
                }
                int biome = 0;
                int bestCount = -1;
                for (const auto& p : biomeCounts) {
                    if (p.second > bestCount || (p.second == bestCount && p.first < biome)) {
                        biome = p.first; bestCount = p.second;
                    }
                }
                if (oceanCount > 8) biome = 0;
                const double range = (double)maxHeight - (double)minHeight;
                HistoryRegion r;
                r.face = (uint32_t)face;
                r.cellX = cellX;
                r.cellY = cellY;
                r.biome = biome;
                r.meanHeight = (int)std::floor(sumHeight / 16.0 + 0.5);
                r.slopeClass = range < 50.0 ? 0 : range < 200.0 ? 1 : range < 600.0 ? 2 : 3;
                r.riverSize = maxRiver;
                r.oreHint = 0;
                r.fertility = (biome >= 0 && biome < 12) ? kFertility[biome] : 0;
                regions.push_back(r);
                ocean.push_back(oceanCount > 8 ? 1 : 0);
            }
        }
    }

    for (int face = 0; face < 6; ++face) {
        for (int cellY = 0; cellY < n; ++cellY) {
            for (int cellX = 0; cellX < n; ++cellX) {
                const uint32_t id = RegionId(face, cellY, cellX, n);
                HistoryRegion& r = regions[id];
                const double centreS = -1.0 + 2.0 * ((double)cellX + 0.5) / (double)n;
                const double centreT = -1.0 + 2.0 * ((double)cellY + 0.5) / (double)n;
                const double steps[4][2] = {
                    {-1.0 + 2.0 * ((double)cellX + 1.0) / (double)n + 0.001, centreT},  // east
                    {-1.0 + 2.0 * (double)cellX / (double)n - 0.001, centreT},          // west
                    {centreS, -1.0 + 2.0 * ((double)cellY + 1.0) / (double)n + 0.001},  // north
                    {centreS, -1.0 + 2.0 * (double)cellY / (double)n - 0.001},          // south
                };
                for (const auto& step : steps) {
                    const FaceCell fc = FaceCellFromDir(FaceDir(face, step[0], step[1]), n);
                    const uint32_t nid = RegionId(fc.face, fc.cellY, fc.cellX, n);
                    r.neighbours.push_back(HistoryNeighbour{nid, TravelCost(r, regions[nid], ocean[id] != 0, ocean[nid] != 0)});
                }
            }
        }
    }

    for (size_t i = 0; i < regions.size(); ++i) {
        if (!ocean[i]) {
            for (const auto& nb : regions[i].neighbours) {
                if (ocean[nb.region]) { regions[i].coast = true; break; }
            }
        }
    }
    for (const auto& r : regions) db.AddRegion(r);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
RegionSample FlatSample(Vector3, const void*) {
    RegionSample s; s.heightM = 100.0f; s.biome = 6; s.ocean = false; s.riverSize = 0; return s;
}

RegionSample HalfOceanSample(Vector3 dir, const void*) {
    RegionSample s;
    if (dir.y < 0) { s.heightM = 0.0f; s.biome = 0; s.ocean = true; }
    else { s.heightM = 100.0f; s.biome = 6; s.ocean = false; }
    s.riverSize = 0;
    return s;
}

RegionSample SteepSample(Vector3 dir, const void*) {
    RegionSample s;
    s.heightM = (2.0f * dir.z + dir.y) >= 0 ? 900.0f : -900.0f;
    s.biome = 6; s.ocean = false; s.riverSize = 0;
    return s;
}

RegionSample TwoOceanSample(Vector3 dir, const void*) {
    RegionSample s;
    if (dir.y < 0 || dir.x < 0) { s.heightM = 0.0f; s.biome = 0; s.ocean = true; }
    else { s.heightM = 100.0f; s.biome = 6; s.ocean = false; }
    s.riverSize = 0;
    return s;
}

RegionSample FlatOceanSample(Vector3 dir, const void*) {
    RegionSample s;
    s.heightM = 100.0f;
    if (dir.y < 0) { s.biome = 0; s.ocean = true; }
    else { s.biome = 6; s.ocean = false; }
    s.riverSize = 0;
    return s;
}
}  // namespace

TEST(HistoryRegions, RegionCountMatchesSixFaces) {
    HistoryDb db;
    BuildHistoryRegions(db, 40000.0f, FlatSample, nullptr);
    EXPECT_EQ(db.RegionCount(), 1536u);
    const HistoryRegion* first = db.Region(0);
    ASSERT_NE(first, nullptr);
    EXPECT_EQ(first->face, 0u); EXPECT_EQ(first->cellX, 0); EXPECT_EQ(first->cellY, 0);
    const HistoryRegion* last = db.Region(1535);
    ASSERT_NE(last, nullptr);
    EXPECT_EQ(last->face, 5u); EXPECT_EQ(last->cellX, 15); EXPECT_EQ(last->cellY, 15);
}

TEST(HistoryRegions, TwoBuildsAreIdentical) {
    HistoryDb a, b;
    BuildHistoryRegions(a, 40000.0f, FlatSample, nullptr);
    BuildHistoryRegions(b, 40000.0f, FlatSample, nullptr);
    EXPECT_EQ(a.RegionCount(), b.RegionCount());
    EXPECT_EQ(a.ContentHash(), b.ContentHash());
}

TEST(HistoryRegions, NeighboursAreSymmetricDistinctAndNotSelf) {
    for (float radius : {40000.0f, 2544.0f, 5089.0f}) {
        HistoryDb db;
        BuildHistoryRegions(db, radius, FlatSample, nullptr);
        for (uint32_t i = 0; i < db.RegionCount(); ++i) {
            const HistoryRegion* r = db.Region(i);
            ASSERT_NE(r, nullptr);
            ASSERT_EQ(r->neighbours.size(), 4u);
            for (size_t a = 0; a < r->neighbours.size(); ++a) {
                EXPECT_NE(r->neighbours[a].region, i);
                EXPECT_LT(r->neighbours[a].region, db.RegionCount());
                for (size_t b = a + 1; b < r->neighbours.size(); ++b)
                    EXPECT_NE(r->neighbours[a].region, r->neighbours[b].region);
                const HistoryRegion* other = db.Region(r->neighbours[a].region);
                bool found = false;
                for (const auto& back : other->neighbours)
                    if (back.region == i && back.travelCost == r->neighbours[a].travelCost) found = true;
                EXPECT_TRUE(found);
            }
        }
    }
}
TEST(HistoryRegions, CoastOnlyOnLandNextToOcean) {
    // n=1: one region per face; face 3 (-Y) is ocean, all others land.
    // The side faces (0,1,4,5) neighbour face 3, so they are coast; faces 2
    // and 3 are not.
    HistoryDb db;
    BuildHistoryRegions(db, 2544.0f, HalfOceanSample, nullptr);
    ASSERT_EQ(db.RegionCount(), 6u);
    const HistoryRegion* ocean = db.Region(3);
    ASSERT_NE(ocean, nullptr);
    EXPECT_EQ(ocean->biome, 0);
    EXPECT_EQ(ocean->fertility, 0);
    EXPECT_TRUE(db.Region(0)->coast);
    EXPECT_TRUE(db.Region(1)->coast);
    EXPECT_FALSE(db.Region(2)->coast);
    EXPECT_FALSE(db.Region(3)->coast);
    EXPECT_TRUE(db.Region(4)->coast);
    EXPECT_TRUE(db.Region(5)->coast);
}

TEST(HistoryRegions, AdjacentOceanFacesAreNotCoast) {
    // Faces 1 (-X) and 3 (-Y) are both ocean and neighbours of each other;
    // ocean regions are never coast, even next to another ocean region.
    HistoryDb db;
    BuildHistoryRegions(db, 2544.0f, TwoOceanSample, nullptr);
    ASSERT_EQ(db.RegionCount(), 6u);
    EXPECT_FALSE(db.Region(1)->coast);
    EXPECT_FALSE(db.Region(3)->coast);
}

TEST(HistoryRegions, OceanEdgesCostTriple) {
    // All heights are 100 m, so slopeClass is 0 everywhere and the base
    // cost is 10; edges touching ocean region 3 cost 3x (30), others 10.
    HistoryDb db;
    BuildHistoryRegions(db, 2544.0f, FlatOceanSample, nullptr);
    ASSERT_EQ(db.RegionCount(), 6u);
    for (const auto& nb : db.Region(3)->neighbours) {
        EXPECT_EQ(nb.travelCost, 30);
        const HistoryRegion* other = db.Region(nb.region);
        ASSERT_NE(other, nullptr);
        bool found = false;
        for (const auto& back : other->neighbours)
            if (back.region == 3u) { EXPECT_EQ(back.travelCost, 30); found = true; }
        EXPECT_TRUE(found);
    }
    for (const auto& nb : db.Region(2)->neighbours) {
        EXPECT_EQ(nb.travelCost, 10);
        const HistoryRegion* other = db.Region(nb.region);
        ASSERT_NE(other, nullptr);
        bool found = false;
        for (const auto& back : other->neighbours)
            if (back.region == 2u) { EXPECT_EQ(back.travelCost, 10); found = true; }
        EXPECT_TRUE(found);
    }
}

TEST(HistoryRegions, SteepCostsMoreThanFlat) {
    // The 2z+y=0 diagonal cuts region 0's cell, giving slopeClass 3 there;
    // travel from it must cost more than from a flat region.
    auto minNeighbourCost = [](const HistoryDb& db, uint32_t id) {
        int minCost = INT32_MAX;
        for (const auto& nb : db.Region(id)->neighbours)
            minCost = std::min(minCost, nb.travelCost);
        return minCost;
    };
    HistoryDb flat, steep;
    BuildHistoryRegions(flat, 5089.0f, FlatSample, nullptr);
    BuildHistoryRegions(steep, 5089.0f, SteepSample, nullptr);
    const int flatMin = minNeighbourCost(flat, 0);
    const int steepMin = minNeighbourCost(steep, 0);
    EXPECT_EQ(flatMin, 10);
    EXPECT_GT(steepMin, flatMin);
}
struct CounterCtx { int counter = 0; };

RegionSample LandBiomeIgnoresOceanSample(Vector3, const void* ctx) {
    CounterCtx* c = const_cast<CounterCtx*>(static_cast<const CounterCtx*>(ctx));
    const int call = c->counter++;
    RegionSample s; s.heightM = 100.0f; s.riverSize = 0;
    if (call < 7) { s.ocean = true; s.biome = 0; }
    else if (call < 12) { s.ocean = false; s.biome = 5; }
    else if (call < 16) { s.ocean = false; s.biome = 6; }
    else { s.ocean = false; s.biome = 6; }
    return s;
}

RegionSample KnownSamplesSample(Vector3, const void* ctx) {
    CounterCtx* c = const_cast<CounterCtx*>(static_cast<const CounterCtx*>(ctx));
    const int call = c->counter++;
    RegionSample s; s.ocean = false;
    if (call < 8) { s.heightM = 101.0f; s.biome = 4; s.riverSize = (call == 0) ? 7 : 2; }
    else if (call < 16) { s.heightM = 100.0f; s.biome = 3; s.riverSize = 2; }
    else { s.heightM = 100.0f; s.biome = 6; s.riverSize = 0; }
    return s;
}

TEST(HistoryRegions, LandBiomeIgnoresOceanSamples) {
    CounterCtx ctx;
    HistoryDb db;
    BuildHistoryRegions(db, 2544.0f, LandBiomeIgnoresOceanSample, &ctx);
    const HistoryRegion* r = db.Region(0);
    ASSERT_NE(r, nullptr);
    EXPECT_EQ(r->biome, 5);
    EXPECT_EQ(r->fertility, 75);
}

TEST(HistoryRegions, KnownSamplesExactValues) {
    CounterCtx ctx;
    HistoryDb db;
    BuildHistoryRegions(db, 2544.0f, KnownSamplesSample, &ctx);
    const HistoryRegion* r = db.Region(0);
    ASSERT_NE(r, nullptr);
    EXPECT_EQ(r->meanHeight, 101);
    EXPECT_EQ(r->riverSize, 7);
    EXPECT_EQ(r->biome, 3);
    EXPECT_EQ(r->fertility, 10);
    EXPECT_EQ(r->slopeClass, 0);
}

struct SlopeCtx { int counter = 0; float range = 0.0f; };

RegionSample SlopeRangeSample(Vector3, const void* ctx) {
    SlopeCtx* c = const_cast<SlopeCtx*>(static_cast<const SlopeCtx*>(ctx));
    const int call = c->counter++;
    RegionSample s; s.biome = 6; s.ocean = false; s.riverSize = 0;
    // Region 0's first 16 calls set min 0 and max range; all later calls
    // are flat height 0 so no other region's range is affected.
    if (call < 16) s.heightM = (call == 15) ? c->range : 0.0f;
    else s.heightM = 0.0f;
    return s;
}

TEST(HistoryRegions, SlopeClassBoundaries) {
    // slopeClass thresholds: <50 -> 0, <200 -> 1, <600 -> 2, else 3.
    for (const auto& tc : std::vector<std::pair<float, int>>{{49.0f, 0}, {50.0f, 1}, {199.0f, 1}, {200.0f, 2}, {599.0f, 2}, {600.0f, 3}}) {
        SlopeCtx ctx; ctx.range = tc.first;
        HistoryDb db;
        BuildHistoryRegions(db, 2544.0f, SlopeRangeSample, &ctx);
        const HistoryRegion* r = db.Region(0);
        ASSERT_NE(r, nullptr);
        EXPECT_EQ(r->slopeClass, tc.second) << "range " << tc.first;
    }
}

TEST(HistoryRegions, RadiusClamps) {
    // n = round(radius * pi / 2 / 4000), clamped to [1, 64]: 6*64*64 = 24576.
    HistoryDb large;
    BuildHistoryRegions(large, 1000000.0f, FlatSample, nullptr);
    EXPECT_EQ(large.RegionCount(), 24576u);
    HistoryDb small;
    BuildHistoryRegions(small, 100.0f, FlatSample, nullptr);
    EXPECT_EQ(small.RegionCount(), 6u);
}
#endif  // RAYLIBGAME_UNIT_TESTS
