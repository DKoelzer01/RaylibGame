#ifdef RAYLIBGAME_UNIT_TESTS
// (#2516 step A1) One cold bake of the whole planet, timed, with hashes of everything it stores: the before/after of a
// pure speedup. Also lists the drainage basins and falls of one area, to pick step A2's test area.
// Skipped unless RAYLIBGAME_BAKE_TIMING=1 (minutes of CPU):
//   RAYLIBGAME_BAKE_TIMING=1 game_tests --gtest_filter=BakeTiming.ColdPlanetBake
#include <gtest/gtest.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <map>
#include <string>
#include <vector>
#include "erosion.h"
#include "raymath.h"
#include "rivers.h"
#include "voxel.h"

extern int gProbeDeflateLevel;

namespace {

uint64_t FileHash(const std::string& path) {
    uint64_t h = 1469598103934665603ull; // FNV-1a
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) return 0;
    unsigned char buf[1 << 16];
    for (size_t got; (got = fread(buf, 1, sizeof buf, f)) > 0;)
        for (size_t i = 0; i < got; ++i) h = (h ^ buf[i]) * 1099511628211ull;
    fclose(f);
    return h;
}

// Basins and falls in a `half` m square around a place: each flow cell is followed downstream to where it leaves the
// drainage (the sea or a sink), and the cells are grouped by that end.
void PrintArea(const PlanetField& field, const PlanetErosion& e, const RiverNetwork& net, float lat, float lon, float half) {
    const float deg = 3.14159265f / 180.0f, la = lat * deg, lo = lon * deg, R = field.radius;
    const Vector3 c{ cosf(la) * cosf(lo), sinf(la), cosf(la) * sinf(lo) };
    const Vector3 east{ -sinf(lo), 0.0f, cosf(lo) };
    const Vector3 north{ -sinf(la) * cosf(lo), cosf(la), -sinf(la) * sinf(lo) };
    auto local = [&](Vector3 d, float& x, float& y) {
        const float s = d.x * c.x + d.y * c.y + d.z * c.z;
        x = R * (d.x * east.x + d.y * east.y + d.z * east.z) / s;
        y = R * (d.x * north.x + d.y * north.y + d.z * north.z) / s;
        return s > 0.0f && std::fabs(x) <= half && std::fabs(y) <= half;
    };
    auto latLon = [&](Vector3 d, float& a, float& o) { a = asinf(d.y) / deg; o = atan2f(d.z, d.x) / deg; };
    struct Basin { int cells = 0; float x = 0, y = 0, area = 0, low = 1e9f, high = -1e9f; };
    std::map<int, Basin> basins;
    int inBox = 0, land = 0;
    for (int g = 0; g < e.flowCells(); ++g) {
        float x, y;
        if (!local(e.flowDir(g), x, y)) continue;
        ++inBox;
        const float h = e.flowHeight(g);
        if (h <= 0.0f) continue;
        ++land;
        int end = g;
        for (int steps = 0, r; steps < 200000 && (r = e.flowReceiver(end)) >= 0 && r != end; ++steps) end = r;
        Basin& b = basins[end];
        ++b.cells; b.x += x; b.y += y; b.area = std::max(b.area, e.flowArea(g)); b.low = std::min(b.low, h); b.high = std::max(b.high, h);
    }
    std::vector<std::pair<int, Basin>> top(basins.begin(), basins.end());
    std::sort(top.begin(), top.end(), [](const auto& a, const auto& b) { return a.second.cells > b.second.cells; });
    printf("area %.4f %.4f half %.0f m: %d flow cells, %d land\n", lat, lon, half, inBox, land);
    for (size_t i = 0; i < top.size() && i < 6; ++i) {
        float a, o; latLon(e.flowDir(top[i].first), a, o);
        const Basin& b = top[i].second;
        printf("  basin end %.4f %.4f: %d cells here (%.0f%% of land), centre E %.0f N %.0f m, largest drainage here %.1f km2, heights %.0f..%.0f m\n",
               a, o, b.cells, 100.0 * b.cells / std::max(1, land), b.x / b.cells, b.y / b.cells, b.area * 1e-6, b.low, b.high);
    }
    std::vector<RiverNetwork::Fall> falls;
    for (const RiverNetwork::Fall& f : net.waterfalls()) { float x, y; if (local(f.lip, x, y)) falls.push_back(f); }
    std::sort(falls.begin(), falls.end(), [](const auto& a, const auto& b) { return a.drop * a.halfWidth > b.drop * b.halfWidth; });
    printf("  %zu falls\n", falls.size());
    for (size_t i = 0; i < falls.size() && i < 8; ++i) {
        float a, o, x, y; const Vector3 d = Vector3Normalize(falls[i].lip); latLon(d, a, o); local(d, x, y);
        printf("  fall %.5f %.5f (E %.0f N %.0f m): drop %.1f m, half width %.1f m, lip %.0f m\n", a, o, x, y, falls[i].drop, falls[i].halfWidth, falls[i].top);
    }
}

TEST(BakeTiming, ColdPlanetBake) {
    const char* on = getenv("RAYLIBGAME_BAKE_TIMING");
    if (!on || on[0] != '1') GTEST_SKIP() << "set RAYLIBGAME_BAKE_TIMING=1";
    auto now = [] { return std::chrono::steady_clock::now(); };
    auto sec = [](auto a, auto b) { return std::chrono::duration<double>(b - a).count(); };
    PlanetField f(42u, 60000.0f, false);
    const auto t0 = now();
    f.bakeErosion("");
    const auto t1 = now();
    const PlanetErosion* e = f.testErosion();
    ASSERT_NE(e, nullptr);
    printf("bake timing: bake %.1f s wall\nbake timing: %s\n", sec(t0, t1), e->profile.c_str());
    fflush(stdout);
    const auto t2 = now();
    const RiverNetwork* net = f.rivers();
    const auto t3 = now();
    ASSERT_NE(net, nullptr);
    const std::string path = ::testing::TempDir() + "bake-timing.erosion";
    ASSERT_TRUE(e->save(path));
    const auto t4 = now();
    printf("bake timing: river network %.1f s, cache save %.1f s\n", sec(t2, t3), sec(t3, t4));
    printf("bake hashes: bake %016llx, file %016llx, rivers %016llx\n", (unsigned long long)e->hash(), (unsigned long long)FileHash(path), (unsigned long long)net->contentHash());
    std::remove(path.c_str());
    for (int level : { 8, 5, 3, 1, 8 }) {
        gProbeDeflateLevel = level;
        const std::string bp = ::testing::TempDir() + "probe.erosion", rp = bp + ".rivers";
        const auto a = now();
        ASSERT_TRUE(e->save(bp));
        const auto b = now();
        ASSERT_TRUE(net->save(rp, 1));
        const auto c = now();
        uint64_t key = 0; unsigned seed = 0;
        ASSERT_TRUE(PlanetErosion::PeekKey(bp, key, seed));
        PlanetErosion back;
        const auto d = now();
        ASSERT_TRUE(back.load(bp, f.radius, seed, key));
        const auto g = now();
        auto netBack = RiverNetwork::Load(rp, 1, back);
        const auto h = now();
        ASSERT_NE(netBack, nullptr);
        ASSERT_EQ(back.hash(), e->hash());
        ASSERT_EQ(netBack->contentHash(), net->contentHash());
        printf("level %d: bake save %.2f s %.1f MB load %.2f s | rivers save %.2f s %.1f MB load %.2f s\n", level, sec(a, b),
               std::filesystem::file_size(bp) / 1e6, sec(d, g), sec(b, c), std::filesystem::file_size(rp) / 1e6, sec(g, h));
        fflush(stdout);
        std::remove(bp.c_str());
        std::remove(rp.c_str());
    }
    gProbeDeflateLevel = 8;
    PrintArea(f, *e, *net, -29.3912964f, 170.3363800f, 10000.0f);
    fflush(stdout);
}

} // namespace
#endif
