// perf/water-flow (#697; A/B scene for #4193): GPU timing of flowing river water at one fixed camera. Sandbox (no
// erosion bake): water/flow-look's stone channel - a head spring (0.3 m^3/s) feeding a stream and a river - so
// water.fs's streak path runs through the timed window. Warm-up until the flow is sustained, then 300
// frames at the fixed 1/60 dt. A/B: run twice on the gpu runner, same exe, seed 42, only resources/water.fs
// swapped; compare "water pass gpu mean/max" and "frame mean/p95". Tagged perf (runner full tier).
#include "perf_budget.h"
#include "profiler.h"
#include "scenario.h"
#include "fluid.h"
#include "plots.h"
#include "player.h"
#include "buildtool.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <memory>

namespace {
constexpr float kRate = 0.3f, kHead = 0.6f, kMinFlow = 0.15f, kMinWater = 0.05f; // as water/flow-look
constexpr int kStreamLen = 24, kRiverLen = 24, kStreamEvery = 6, kRiverEvery = 12; // cells, as water/flow-look
constexpr long kTimed = 300; // frames in the timed window (5 s)
struct State {
    Plot* plot = nullptr;
    Int3 base{};
    double lo = 1e9;
    long f0 = -1;
    BudgetFrames frames;
    Vector3 at(float x, float y, float z) const { return plot->toBody({ x, y, z }); }
    float cell(int c, int b) const { return (b + c + 0.5f) * kCellSize; }
    int r(int x) const { return base.y - (x < kStreamLen ? x / kStreamEvery : kStreamLen / kStreamEvery + (x - kStreamLen) / kRiverEvery); }
    float floorTop(int x) const { return (r(x) + 1) * kCellSize; }
    void Look(ScenarioCtx& c) const { // the one fixed camera: the river from the side, 6 m up (flow-look's view 3)
        const float xt = cell(kStreamLen + 12, base.x);
        c.camera(at(xt, floorTop(kStreamLen + 12) + 6.0f, cell(24, base.z)), at(xt, floorTop(kStreamLen + 12) + 0.1f, cell(2, base.z)),
                 Vector3Normalize(Vector3Subtract(at(0, 1, 0), at(0, 0, 0))));
    }
} S;
}
SCENARIO("perf/water-flow") {
    s.tags = { "perf" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--no-hud" };
    s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" }, { "FLUID_CPU", "1" } }; // sustained flow, same water anywhere (flow-look)
    s.timeout = 300.0;
    s.needsRender = true;
    s.record = false; // the harness then passes --fixed-dt 0.0166666667

    s.step("build the channel", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        S.plot = c.body->plots->plotFor(feet, 0.0f, true);
        S.base = S.plot->cellAt(S.plot->toPlot(feet));
        S.base.x += 2; S.base.y += 8; S.base.z -= 8; // ahead of the player, clear of the ground
        const uint8_t mat = (uint8_t)std::max(0, BuildMaterialForItem("stone_brick"));
        auto put = [&](int x, int y, int z) { S.plot->place(Part{ PartType::Cube, { S.base.x + x, S.base.y + y, S.base.z + z }, 0, mat }); };
        for (int x = 0; x < kStreamLen; ++x) { // stream: floor, walls, closed at the head
            const int dy = S.r(x) - S.base.y;
            for (int z = 0; z <= 4; ++z) put(x, dy, z);
            for (int z : { 0, 4 }) { put(x, dy + 1, z); put(x, dy + 2, z); }
            if (x == 0) for (int y = 1; y <= 2; ++y) for (int z = 1; z <= 3; ++z) put(0, dy + y, z);
        }
        for (int x = kStreamLen; x < kStreamLen + kRiverLen; ++x) { // river: floor, low banks, end wall so it fills
            const int dy = S.r(x) - S.base.y;
            for (int z = -5; z <= 9; ++z) put(x, dy, z);
            for (int z : { -5, 9 }) put(x, dy + 1, z);
            if (x == kStreamLen + kRiverLen - 1) for (int z = -5; z <= 9; ++z) { put(x + 1, dy, z); put(x + 1, dy + 1, z); put(x + 1, dy + 2, z); }
        }
        Fluid::AddSource(*c.body, S.at(S.cell(1, S.base.x), S.floorTop(1) + 0.3f, S.cell(2, S.base.z)), 0, kRate, kHead);
        S.Look(c);
        return true;
    });

    s.step("fill the channel: warm-up", 90.0, [](ScenarioCtx& c) {
        S.Look(c);
        // the readout smooths; its first call at a new spot is zero (fluid.h)
        const double f = (double)Vector3Length(Fluid::FlowAt(*c.body, S.at(S.cell(12, S.base.x), S.floorTop(12) + 0.15f, S.cell(2, S.base.z)), 1.0f));
        if (c.t >= 25.0) S.lo = std::min(S.lo, f);
        c.waitingFor("the channel to fill and the flow to run");
        if (c.t < 50.0) return false;
        c.gt("stream flow sustained (m^3/s)", S.lo, kMinFlow);
        return true;
    });

    s.step("timed window: 300 frames", 60.0, [](ScenarioCtx& c) {
        S.Look(c);
        if (S.f0 < 0) { S.f0 = c.frame; Profiler_Reset(); } // covers this window only (perf/water-shore)
        S.frames.frame();
        c.waitingFor("the 300-frame timed window");
        if (c.frame - S.f0 < kTimed) return false;
        S.frames.report(c); // frame mean, p95, max; checks the window held frames
        c.metric("water pass gpu mean", std::max(0.0, Profiler_ZoneMeanMs("gpu:water")), "ms");
        c.metric("water pass gpu max", std::max(0.0, Profiler_ZoneMaxMs("gpu:water")), "ms");
        c.gt("water at the view (m^3)", Fluid::WaterAt(*c.body, S.at(S.cell(kStreamLen + 12, S.base.x), S.floorTop(kStreamLen + 12) + 0.1f, S.cell(2, S.base.z)), 2.0f), kMinWater);
        return true;
    });
}
