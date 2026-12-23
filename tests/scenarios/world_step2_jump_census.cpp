// world/step2-jump-census (#2516, measuring only, not for merge): this variant's falls, river km and ground round the three
// picture sites into STEP2CENSUS_OUT, for today vs RAYLIBGAME_RIVER_FLOOR=1.
#include "scenario.h"
#include "rivers.h"
#include "riverfloor.h"
#include <vector>
#include "voxel.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

// The write-back on a made grid: one straight river (150 x 5 cells of 50 m), every river cell 1 m above its solved level
// and one (i = 100) 40 m above it. By the fade rule the bank far from that cell is cut 1 m.
static void SpreadDemo() {
    const int W = 150, H = 5, G = W * H;
    const float R = 60000.0f;
    std::vector<float> h(G), hf(G), area(G, 0.0f), floor, keep;
    std::vector<int> recv(G, -1);
    std::vector<uint8_t> outlet(G, 0), ponds, held;
    for (int j = 0; j < H; ++j)
        for (int i = 0; i < W; ++i) {
            const int g = j * W + i;
            const float level = 10.0f + 0.5f * i;
            h[g] = hf[g] = level + 60.0f;
            if (j == 2) { hf[g] = level; h[g] = level + (i == 100 ? 40.0f : 1.0f); area[g] = 5.0e6f; recv[g] = i ? g - 1 : -1; outlet[g] = i == 0; }
        }
    const std::vector<float> old = h;
    auto nbs = [&](int g, int out[8]) {
        int n = 0;
        for (int b = -1; b <= 1; ++b)
            for (int a = -1; a <= 1; ++a) {
                if (!a && !b) continue;
                const int i = g % W + a, j = g / W + b;
                out[n++] = i < 0 || j < 0 || i >= W || j >= H ? -1 : j * W + i;
            }
    };
    auto dirAt = [&](int g) { return Vector3Normalize(Vector3{ 1.0f, (g / W) * 50.0f / R, (g % W) * 50.0f / R }); };
    riverfloor::WriteBack(h, hf, area, recv, outlet, ponds, nbs, dirAt, R, floor, held, keep);
    for (int i : { 5, 20, 40, 60, 80, 100, 120, 145 })
        printf("jump: demo i=%d (%d m from the 40 m cell): river moved %.1f, bank moved %.1f, far bank %.1f\n", i, std::abs(i - 100) * 50,
               h[2 * W + i] - old[2 * W + i], h[3 * W + i] - old[3 * W + i], h[4 * W + i] - old[4 * W + i]);
}

SCENARIO("world/step2-jump-census") {
    s.tags = { "scratch", "local" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_LOAD_TIMEOUT_S", "20" } };
    s.timeout = 850.0;
    s.record = false;
    s.step("census", 800.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const RiverNetwork* net = f.rivers();
        const char* out = std::getenv("STEP2CENSUS_OUT");
        if (!c.check("a river network and an output folder", net && out)) return true;
        const float R = f.radius;
        const std::string dir = out;
        auto dirOf = [](float lat, float lon) { const float a = lat * DEG2RAD, o = lon * DEG2RAD; return Vector3{ cosf(a) * cosf(o), sinf(a), cosf(a) * sinf(o) }; };
        auto lat = [](Vector3 u) { return std::asin(u.y) * RAD2DEG; };
        auto lon = [](Vector3 u) { return std::atan2(u.z, u.x) * RAD2DEG; };
        auto water = [&](Vector3 d) { const float w = f.waterElevation(d, 0.0f); return w == PlanetField::kNoWater ? -9999.0f : w; };
        FILE* o = std::fopen((dir + "/falls.csv").c_str(), "w");
        if (!c.check("output opens", o != nullptr)) return true;
        for (const RiverNetwork::Fall& x : net->waterfalls())
            std::fprintf(o, "%.7f,%.7f,%.2f,%.2f,%.1f\n", lat(x.lip), lon(x.lip), x.drop, x.top, x.halfWidth);
        std::fclose(o);
        double km = 0.0, lakeKm = 0.0;
        net->forEachLink([&](const RiverNetwork::Link& l) { (l.inLake ? lakeKm : km) += Vector3Distance(l.a, l.b) / 1000.0; });
        printf("jump: R %.0f, %zu falls, %.1f km of river (%.1f km more in lakes)\n", R, net->waterfalls().size(), km, lakeKm);
        const struct { const char* name; float lat, lon; } at[] = {
            { "lower-eye", -10.0648546f, -14.3358879f }, { "lower-subj", -10.0955467f, -14.2987413f }, { "mouth-eye", -10.7020168f, -13.9359522f },
            { "mouth-subj", -10.6689377f, -13.9165163f }, { "high-subj", -10.1360683f, -13.9935274f }, { "valley-subj", -10.2365341f, -14.4873362f } };
        for (const auto& p : at) {
            const Vector3 d = dirOf(p.lat, p.lon);
            printf("jump: point %s ground %.2f water %.2f\n", p.name, f.elevation(d, 0.0f), water(d));
        }
        const struct { const char* name; float lat, lon; } sites[] = { { "60600", -10.35f, -14.10f }, { "22360", -29.3913f, 170.3364f }, { "85636", 14.6025f, 28.1768f } };
        for (const auto& s0 : sites) {
            const Vector3 n = dirOf(s0.lat, s0.lon), e = Vector3Normalize(Vector3CrossProduct(n, Vector3{ 0, 1, 0 })), no = Vector3CrossProduct(e, n);
            o = std::fopen((dir + "/ground-" + s0.name + ".csv").c_str(), "w");
            if (!o) continue;
            for (int i = -100; i <= 100; ++i)
                for (int j = -100; j <= 100; ++j) {
                    const Vector3 d = Vector3Normalize(n * R + e * (10.0f * i) + no * (10.0f * j));
                    std::fprintf(o, "%.7f,%.7f,%.2f,%.2f\n", lat(d), lon(d), f.elevation(d, 0.0f), water(d));
                }
            std::fclose(o);
        }
        o = std::fopen((dir + "/planet.csv").c_str(), "w");
        for (int i = 0; o && i < 200000; ++i) { // a golden-angle spiral
            const float y = 1.0f - 2.0f * (i + 0.5f) / 200000.0f, r = std::sqrt(1.0f - y * y), a = 2.399963f * i;
            std::fprintf(o, "%.2f\n", f.elevation(Vector3{ r * std::cos(a), y, r * std::sin(a) }, 0.0f));
        }
        if (o) std::fclose(o);
        SpreadDemo();
        fflush(stdout);
        return true;
    });
}
