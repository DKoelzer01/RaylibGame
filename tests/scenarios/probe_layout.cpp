// PROBE (#5439, scratch branch only): first layout, one added machine, load of a saved factory.
#include "scenario.h"
#include "factory.h"
#include "plots.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <array>
#include <vector>

namespace {
struct P { int step = 0; long frame = 0; uint64_t body = 0; uint32_t plot0 = 0; } G;
double Ms(std::chrono::steady_clock::time_point a) { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count(); }
}

SCENARIO("probe/layout") {
    s.tags = { "probe-layout" };
    s.world = ScenarioWorld::Sandbox;
    s.record = false;
    s.timeout = 300.0;
    s.step("first, add, load", 250.0, [](ScenarioCtx& c) {
        if (G.step == 0) {
            if (c.T < 1.0 || !WorldIdle()) return false;
            const int target = atoi(getenv("PROBE_N")), per = getenv("PROBE_PER_PLOT") ? atoi(getenv("PROBE_PER_PLOT")) : 400;
            const int groups = target / 4, perPlot = per / 4, plots = (groups + perPlot - 1) / perPlot, side = (int)ceilf(sqrtf((float)plots));
            const Vector3 dir = c.spawnDirLocal();
            const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir)), north = Vector3CrossProduct(dir, east);
            if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
            int placed = 0;
            std::vector<std::pair<uint32_t, std::array<int, 3>>> seeds;
            for (int pi = 0; pi < plots; ++pi) {
                const float ex = ((pi % side) - (side - 1) * 0.5f) * 80.0f, nz = ((pi / side) - (side - 1) * 0.5f) * 80.0f;
                const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Add(Vector3Scale(east, ex), Vector3Scale(north, nz))));
                Plot* plot = c.body->plots->plotFor(Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f), 0.0f, true);
                if (pi == 0) { G.body = c.body->id; G.plot0 = plot->id; }
                for (int g = 0; g < std::min(perPlot, groups - pi * perPlot); ++g) {
                    const int bx = (g % 10) * 12, bz = (g / 10) * 5;
                    const int a = plot->place({ PartType::Generator, { bx, 0, bz }, 0 });
                    const int b = plot->place({ PartType::Macerator, { bx + 3, 0, bz }, 0 });
                    const int d = plot->place({ PartType::Macerator, { bx + 6, 0, bz }, 0 });
                    const int e = plot->place({ PartType::Chest, { bx + 9, 0, bz }, 0 });
                    for (int x = 0; x < 8; ++x) plot->place({ PartType::Cable, { bx + x, 0, bz - 1 }, 0 });
                    for (int x = 3; x < 11; ++x) plot->place({ PartType::Conveyor, { bx + x, 0, bz + 2 }, 0 });
                    seeds.push_back({ plot->id, { a, b, d } });
                    placed += (a >= 0) + (b >= 0) + (d >= 0) + (e >= 0);
                }
            }
            c.camera(Vector3Scale(dir, c.field->radius + c.field->elevation(dir) + 120.0f), Vector3Scale(dir, c.field->radius), north);
            fprintf(stderr, "PROBE CASE first N=%d per=%d plots=%d placed=%d\n", target, per, plots, placed);
            Factory::Sync(c.world);
            if (getenv("PROBE_SEED")) for (auto& [pid, m] : seeds) { Factory::Seed(c.body->id, pid, m[0], "coal", 64); Factory::Seed(c.body->id, pid, m[1], "stone", 64); Factory::Seed(c.body->id, pid, m[2], "stone", 64); }
            G.step = 1; G.frame = c.frame;
            return false;
        }
        Factory::Sync(c.world);
        if (G.step == 1) {
            if (c.frame - G.frame < 300) return false;
            Plot* plot = nullptr;
            for (auto& pl : c.body->plots->plots) if (pl->id == G.plot0) plot = &*pl;
            auto t = std::chrono::steady_clock::now();
            const int m = plot->place({ PartType::Macerator, { 0, 0, -5 }, 0 });
            fprintf(stderr, "PROBE CASE add placed=%d place=%.2f\n", m >= 0, Ms(t));
            Factory::Sync(c.world);
            G.step = 2; G.frame = c.frame;
            return false;
        }
        if (G.step == 2) {
            if (c.frame - G.frame < 300) return false;
            auto t = std::chrono::steady_clock::now();
            if (const char* sp = getenv("PROBE_SAVEPATH")) SetWorldSavePath(sp);
            const bool saved = SaveWorld(c.world);
            fprintf(stderr, "PROBE CASE save ok=%d ms=%.1f\n", saved, Ms(t));
            t = std::chrono::steady_clock::now();
            const bool ok = LoadWorldSave(c.world);
            fprintf(stderr, "PROBE CASE load ok=%d LoadWorldSave=%.1f\n", ok, Ms(t));
            G.step = 3; G.frame = c.frame;
            return false;
        }
        return c.frame - G.frame >= 600;
    });
}
