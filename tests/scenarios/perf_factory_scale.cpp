// perf/factory-scale (#1207, #997; the factory doc's section 4): N machines, all near (default 5000; RAYLIBGAME_FACTORY_N),
// in working chains on plots of ~400 machines: each group a generator on a cable to two macerators (stone -> sand) and a
// chest on their conveyor. After a 10 s warm-up the factory's own last-minute ring gives the tick's mean, p99 and worst
// and its phases (commands, plots, views). Reported only (perf policy); the doc's target, < 5 ms mean and p99 < 8 ms at
// 5000 all near, is for scale 2 (parallel plots). Quiet machine only.
#include "scenario.h"
#include "factory.h"
#include "plots.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <deque>
#include <utility>
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

namespace {
constexpr int kMachinesPerPlot = 400;     // (guess, the doc's)
constexpr int kGroupMachines = 4;         // generator, 2 macerators, chest
constexpr float kPlotSpacing = 80.0f;     // m between plot origins (all within 1000 m of the camera: near)
constexpr double kWarmup = 10.0, kMeasure = 60.0; // s of factory time
int target = 5000;
double t0 = 0.0;
long long made0 = 0;
long long tick0 = 0, lastMade = 0; // (scratch, #5280) tick counting
bool got1200 = false;
double sim0 = 0.0;
// (#1230) frame times over the measured minute (the factory shares the cores with chunk building), and the camera path
// when RAYLIBGAME_FACTORY_FLY=1: a 300 m circle 60 m up at 40 m/s (streaming terrain meanwhile)
std::vector<double> frameMs;
std::chrono::steady_clock::time_point lastFrame{};
bool fly = false;
Vector3 dir0{}, east0{}, north0{};
float ground0 = 0.0f;
float idleShare = 0.0f; // RAYLIBGAME_FACTORY_IDLE: the share of groups starved (idle machines: the sleeping-machines case)
uint64_t body0 = 0; uint32_t plot0 = 0; int mac0 = -1, chest0 = -1; // the first group (the views checked at the end)
std::deque<std::pair<double,int>> activeWin; // (#4980) (sim s, activeMachines) per frame, last ~5 s: a single tick reads 0 (phase-lock)
double lastWorkT = -1e9; // (#4980) sim s of the last frame the first macerator worked
}

SCENARIO("perf/factory-scale") {
    s.tags = { "perf", "factory-scale" }; // (not "factory": the runner runs that tag, and this one is a quiet-machine timing)
    s.world = ScenarioWorld::Sandbox;
    s.record = false;
    s.timeout = 150.0;
    s.step("N machines in working chains on plots of 400", 20.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        if (const char* n = getenv("RAYLIBGAME_FACTORY_N")) target = std::max(kGroupMachines, atoi(n));
        if (const char* f = getenv("RAYLIBGAME_FACTORY_IDLE")) idleShare = std::clamp((float)atof(f), 0.0f, 1.0f); // (starved groups: coal, no stone)
        const int groups = target / kGroupMachines, perPlot = kMachinesPerPlot / kGroupMachines;
        const int plots = (groups + perPlot - 1) / perPlot, side = (int)ceilf(sqrtf((float)plots));
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir)), north = Vector3CrossProduct(dir, east);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        int placed = 0;
        for (int pi = 0; pi < plots; ++pi) {
            const float ex = ((pi % side) - (side - 1) * 0.5f) * kPlotSpacing, nz = ((pi / side) - (side - 1) * 0.5f) * kPlotSpacing;
            const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Add(Vector3Scale(east, ex), Vector3Scale(north, nz))));
            Plot* plot = c.body->plots->plotFor(Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f), 0.0f, true);
            const int here = std::min(perPlot, groups - pi * perPlot), perRow = 10;
            struct Seeds { int gi, gen, m1, m2; };
            std::vector<Seeds> seeds;
            for (int g = 0; g < here; ++g) {
                const int bx = (g % perRow) * 12, bz = (g / perRow) * 5;
                const int gen = plot->place({ PartType::Generator, { bx, 0, bz }, 0 });
                const int m1 = plot->place({ PartType::Macerator, { bx + 3, 0, bz }, 0 });
                const int m2 = plot->place({ PartType::Macerator, { bx + 6, 0, bz }, 0 });
                const int ch = plot->place({ PartType::Chest, { bx + 9, 0, bz }, 0 });
                for (int x = 0; x < 8; ++x) plot->place({ PartType::Cable, { bx + x, 0, bz - 1 }, 0 });
                for (int x = 3; x < 11; ++x) plot->place({ PartType::Conveyor, { bx + x, 0, bz + 2 }, 0 });
                if (gen < 0 || m1 < 0 || m2 < 0 || ch < 0) continue;
                placed += 4;
                if (chest0 < 0) { body0 = c.body->id; plot0 = plot->id; mac0 = m1; chest0 = ch; }
                seeds.push_back({ pi * perPlot + g, gen, m1, m2 });
            }
            // (#5439) One layout per plot, then its seeds: a Sync per group queued 1250 whole-plot layouts at 5000 machines,
            // all applied in the first tick (12 s at -O1). The game sends a plot's layout at most once a frame.
            Factory::Sync(c.world);
            for (const Seeds& sd : seeds) {
                Factory::Seed(c.body->id, plot->id, sd.gen, "coal", 64);
                // (#1207) a share of the groups starved: their macerators idle, their generator unloaded
                if (std::floor((sd.gi + 1) * idleShare) > std::floor(sd.gi * idleShare)) continue;
                Factory::Seed(c.body->id, plot->id, sd.m1, "stone", 64);
                Factory::Seed(c.body->id, plot->id, sd.m2, "stone", 64);
            }
        }
        c.metric("machines", placed, "");
        c.metric("plots", plots, "");
        c.check("the machines placed", placed >= target * 9 / 10, TextFormat("%d of %d", placed, target));
        c.camera(Vector3Scale(dir, c.field->radius + c.field->elevation(dir) + 120.0f), Vector3Scale(dir, c.field->radius), north); // the field from above
        dir0 = dir; east0 = east; north0 = north; ground0 = c.field->radius + c.field->elevation(dir);
        if (const char* e = getenv("RAYLIBGAME_FACTORY_FLY")) fly = e[0] == '1';
        t0 = c.T;
        return true;
    });
    // (#1230) with RAYLIBGAME_FACTORY_FLY=1 the camera circles 300 m out, 60 m up, at 40 m/s (terrain streams meanwhile);
    // the plots stay within 1000 m (near).
    auto flyCamera = [](ScenarioCtx& c) {
        if (!fly) return;
        const float a = (float)(c.T * 40.0 / 300.0);
        const Vector3 off = Vector3Add(Vector3Scale(east0, 300.0f * cosf(a)), Vector3Scale(north0, 300.0f * sinf(a)));
        const Vector3 at = Vector3Add(Vector3Scale(dir0, ground0), off);
        const Vector3 ahead = Vector3Add(Vector3Scale(east0, -sinf(a)), Vector3Scale(north0, cosf(a)));
        c.camera(Vector3Add(at, Vector3Scale(dir0, 60.0f)), Vector3Add(at, Vector3Scale(ahead, 100.0f)), dir0);
    };
    s.step("warm up", kWarmup + 5.0, [flyCamera](ScenarioCtx& c) {
        Factory::Sync(c.world);
        flyCamera(c);
        if (c.T - t0 < kWarmup) return false;
        made0 = Factory::Stats().itemsMade; t0 = c.T;
        tick0 = Factory::Stats().ticks; sim0 = c.T; lastMade = made0; got1200 = false;
        frameMs.clear(); lastFrame = std::chrono::steady_clock::now(); // wall-clock: a timing metric
        return true;
    });
    s.step("a minute of factory ticks", kMeasure + 10.0, [flyCamera](ScenarioCtx& c) {
        Factory::Sync(c.world);
        flyCamera(c);
        { // (scratch, #5280) which tick each batch landed on, and the items after exactly 1200 ticks
            const FactoryStats now = Factory::Stats();
            if (now.itemsMade != lastMade) { TraceLog(LOG_WARNING, "TICKS batch at tick +%lld (+%lld items)", now.ticks - tick0, now.itemsMade - lastMade); lastMade = now.itemsMade; }
            if (!got1200 && now.ticks - tick0 >= 1200) { got1200 = true; TraceLog(LOG_WARNING, "TICKS at +%lld ticks: %lld items", now.ticks - tick0, now.itemsMade - made0); }
        }
        activeWin.emplace_back(c.T, Factory::Stats().activeMachines); // (#4980) sample every frame, not one tick
        while (!activeWin.empty() && activeWin.front().first < c.T - 5.0) activeWin.pop_front();
        if (Factory::Working(body0, plot0, mac0)) lastWorkT = c.T;
        const auto now = std::chrono::steady_clock::now(); // wall-clock: a timing metric
        frameMs.push_back(std::chrono::duration<double, std::milli>(now - lastFrame).count());
        lastFrame = now;
        c.waitingFor(TextFormat("%.0f / %.0f s", c.T - t0, kMeasure));
        if (c.T - t0 < kMeasure + 1.0) return false;
        if (!frameMs.empty()) { // (#1230) the game's frames meanwhile (the factory shares the cores with chunk building)
            std::vector<double> f = frameMs;
            std::sort(f.begin(), f.end());
            double sum = 0.0; for (double v : f) sum += v;
            c.metric("frame mean", sum / f.size(), "ms");
            c.metric("frame p99", f[std::min(f.size() - 1, (size_t)(f.size() * 0.99))], "ms");
            c.metric("frame max", f.back(), "ms");
            c.metric("flying", fly ? 1.0 : 0.0, "", false);
        }
        const FactoryStats st = Factory::Stats();
        double winMax = 0.0; // (#4980) the most activeMachines in the last ~5 s (stays 0 when the factory never works)
        for (const auto& p : activeWin) winMax = std::max(winMax, (double)p.second);
        TraceLog(LOG_WARNING, "TICKS window: %.2f sim s = %.0f ticks owed, %lld run, %lld items; tick mean %.2f p99 %.1f worst %.1f views %.3f", c.T - sim0, (c.T - sim0) * 20.0, st.ticks - tick0, st.itemsMade - made0, st.meanTickMs, st.p99TickMs, st.worstRecentMs, st.viewMs);
        c.metric("factory tick mean", st.meanTickMs, "ms");
        c.metric("factory tick p99", st.p99TickMs, "ms");
        c.metric("factory tick worst", st.worstRecentMs, "ms");
        c.metric("commands", st.cmdMs, "ms");
        c.metric("plots", st.tickOnlyMs, "ms");
        c.metric("views", st.viewMs, "ms");
        c.metric("machines working", winMax, "", false);
        c.metric("items made in the minute", (double)(st.itemsMade - made0), "", false);
        c.gt("items made in the minute", (double)(st.itemsMade - made0), 40000.0); // (#4980) ~65000 in a good run; a dead factory fails here
        c.gt("ticks measured", st.recentTicks, 1000.0);
        c.gt("the fed chains work", winMax, st.machines * 0.4 * (1.0 - idleShare));
        c.metric("idle share (starved groups)", idleShare, "", false);
        // (#1207) the near-plot views (republished only on change) still show the chest filling and the macerator working
        int sand = 0;
        for (const auto& [item, n] : Factory::ChestContents(body0, plot0, chest0)) if (item == "sand") sand += n;
        c.gt("the first chest shows the sand its conveyor brought", sand, 0.0);
        c.check("the first macerator shows working", lastWorkT >= c.T - 5.0);
        c.note(TextFormat("doc target (scale 2): mean < 5 ms, p99 < 8 ms at 5000 all near; now %.2f / %.2f ms", st.meanTickMs, st.p99TickMs));
        return true;
    });
}
