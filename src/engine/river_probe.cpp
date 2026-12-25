#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <cstdio>
#include <cstdlib>
#include <chrono>
#include <cmath>
#include <vector>
#include "erosion.h"
#include "raymath.h"
#include "rivers.h"
#include "voxel.h"

namespace {
struct Dump { uint64_t hash; std::vector<RiverNetwork::Link> links; std::vector<RiverNetwork::Fall> falls; };
Dump Build(const PlanetField& f, bool old, int threads) {
    if (old) setenv("PROBE_OLD", "1", 1); else unsetenv("PROBE_OLD");
    gRiverThreadsForTest = threads;
    auto net = f.buildRivers();
    Dump d{ net->contentHash(), {}, net->waterfalls() };
    net->forEachLink([&](const RiverNetwork::Link& l) { d.links.push_back(l); });
    gRiverThreadsForTest = 0;
    return d;
}
void Diff(const char* what, float R, const Dump& a, const Dump& b) {
    size_t moved = 0, lev = 0, lev1cm = 0; float maxPos = 0, maxLev = 0, maxFall = 0, maxDrop = 0; size_t fallMoved = 0;
    for (size_t i = 0; i < a.links.size() && i < b.links.size(); ++i) {
        const auto &x = a.links[i], &y = b.links[i];
        const float p = std::max(Vector3Distance(x.a, y.a), Vector3Distance(x.b, y.b));
        const float l = std::max(std::fabs(x.la - y.la), std::fabs(x.lb - y.lb));
        if (p > 0) ++moved; if (l > 0) ++lev; if (l > 0.01f) ++lev1cm;
        maxPos = std::max(maxPos, p); maxLev = std::max(maxLev, l);
    }
    for (size_t i = 0; i < a.falls.size() && i < b.falls.size(); ++i) {
        const float m = R * Vector3Distance(a.falls[i].lip, b.falls[i].lip);
        if (m > 0.01f) ++fallMoved;
        maxFall = std::max(maxFall, m); maxDrop = std::max(maxDrop, std::fabs(a.falls[i].drop - b.falls[i].drop));
    }
    printf("probe diff %s: links %zu/%zu, pos changed %zu (max %g m), level changed %zu (over 1 cm: %zu, max %g m), falls %zu/%zu, lips moved >1 cm %zu (max %g m), drop max %g m\n",
           what, a.links.size(), b.links.size(), moved, maxPos, lev, lev1cm, maxLev, a.falls.size(), b.falls.size(), fallMoved, maxFall, maxDrop);
}
}

TEST(RiverProbe, Threads) {
    for (float R : { 60000.0f })
    for (unsigned seed : { 42u, 2554u }) {
        PlanetField f(seed, R, false);
        f.bakeErosion("");
        const auto t0 = std::chrono::steady_clock::now(); const Dump o8 = Build(f, true, 8); printf("probe old build %.1f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        printf("probe seed %u old8 %016llx\n", seed, (unsigned long long)o8.hash);
        Dump first{};
        for (int t : { 1, 2, 3, 4, 6, 8, 16 }) {
            const auto t1 = std::chrono::steady_clock::now(); const Dump n = Build(f, false, t); if (t == 8) printf("probe new build %.1f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count());
            printf("probe R %.0f seed %u new threads %d rivers %016llx\n", R, seed, t, (unsigned long long)n.hash);
            fflush(stdout);
            if (t == 1) first = n;
        }
        Diff("old8-new", R, o8, first);
        fflush(stdout);
    }
}
#endif
