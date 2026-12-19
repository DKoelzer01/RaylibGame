// water/flow-look (#3420): what moving water looks like on a slope. In the sandbox a stone channel drops from a head spring
// through a 12 m stream (1.5 m inside) on a moderate slope into a 12 m river (6.5 m inside) on a gentler one, the two floors
// meeting in a 0.5 m fall. This chunk builds the channel and checks the stream keeps its flow: Fluid::FlowAt across the
// stream's middle stays well above 0 once the water has run for a while. Evaporation is off (RAYLIBGAME_FLUID_NOEVAP=1) and
// the fluid runs on the CPU kernel (FLUID_CPU=1), the same water on any machine. The views come in a later chunk.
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
constexpr float kRate = 0.3f;     // m^3/s the head spring feeds
constexpr float kHead = 0.6f;     // m: the spring rests once the water over it stands this high
constexpr float kMinFlow = 0.15f; // m^3/s: the flow a sustained stream must keep (fluid/flow-meter reads 0.6-1.4 from 1 m^3/s)
constexpr float kMinWater = 0.05f; // m^3, GUESS - a little water at a view
constexpr int kStreamLen = 24;    // cells (12 m) of the steep channel, along +x
constexpr int kRiverLen = 24;     // cells (12 m) of the gentler one after the fall
constexpr int kStreamEvery = 6;   // cells down per cell along: the stream's slope
constexpr int kRiverEvery = 12;   // cells down per cell along: the river's, half as steep

struct State {
    Plot* plot = nullptr;
    Int3 base{};
    double lo = 1e9, hi = 0; // the slowest and fastest flow over the stream's middle once it runs (m^3/s)
    int placed = 0, want = 0;

    Vector3 at(float x, float y, float z) const { return plot->toBody({ x, y, z }); }
    float cell(int c, int b) const { return (b + c + 0.5f) * kCellSize; }
    // The floor's cell row at cell x: one cell down every kStreamEvery on the stream, every kRiverEvery on the river.
    int r(int x) const { return base.y - (x < kStreamLen ? x / kStreamEvery : kStreamLen / kStreamEvery + (x - kStreamLen) / kRiverEvery); }
    float floorTop(int x) const { return (r(x) + 1) * kCellSize; }
} S;
}
SCENARIO("water/flow-look") {
    s.tags = { "water", "light" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--record-on-cue" };
    s.timeout = 300.0;
    s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" }, { "FLUID_CPU", "1" } };

    s.step("build the channel", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        S.plot = c.body->plots->plotFor(feet, 0.0f, true);
        S.base = S.plot->cellAt(S.plot->toPlot(feet));
        S.base.x += 2; S.base.y += 8; S.base.z -= 8; // ahead of the player, up where the channel stands clear of the ground
        const uint8_t mat = (uint8_t)std::max(0, BuildMaterialForItem("stone_brick"));
        auto put = [&](int x, int y, int z) { ++S.want; S.placed += S.plot->place(Part{ PartType::Cube, { S.base.x + x, S.base.y + y, S.base.z + z }, 0, mat }) >= 0; };
        // Stream: x 0..23, floor and walls, closed at the head, open at the far end.
        for (int x = 0; x < kStreamLen; ++x) {
            const int row = S.r(x);
            const int dy = row - S.base.y; // relative y-offset for put
            for (int z = 0; z <= 4; ++z) put(x, dy, z);                       // the floor under the water, 1.5 m inside
            for (int z : { 0, 4 }) { put(x, dy + 1, z); put(x, dy + 2, z); } // the walls, 1 m high
            if (x == 0) for (int y = 1; y <= 2; ++y) for (int z = 1; z <= 3; ++z) put(0, dy + y, z); // closed at the head
        }
        // River: x 24..47, floor and low banks only, no head wall, open at far end.
        for (int x = kStreamLen; x < kStreamLen + kRiverLen; ++x) {
            const int row = S.r(x);
            const int dy = row - S.base.y;
            for (int z = -5; z <= 9; ++z) put(x, dy, z);     // the floor under the water, 6.5 m inside
            for (int z : { -5, 9 }) put(x, dy + 1, z);       // the low banks only
            if (x == kStreamLen + kRiverLen - 1) for (int z = -5; z <= 9; ++z) { put(x + 1, dy, z); put(x + 1, dy + 1, z); put(x + 1, dy + 2, z); } // an end wall: the river fills, no drain onto the ground
        }
        c.eq("cubes placed", S.placed, S.want);
        Fluid::AddSource(*c.body, S.at(S.cell(1, S.base.x), S.floorTop(1) + 0.3f, S.cell(2, S.base.z)), 0, kRate, kHead);
        return true;
    });

    s.step("let it settle", 90.0, [](ScenarioCtx& c) {
        // Asked every frame: the readout smooths and its first call at a new spot is zero (fluid.h).
        const double f = (double)Vector3Length(Fluid::FlowAt(*c.body, S.at(S.cell(12, S.base.x), S.floorTop(12) + 0.15f, S.cell(2, S.base.z)), 1.0f));
        if (c.t >= 25.0) { S.lo = std::min(S.lo, f); S.hi = std::max(S.hi, f); }
        if (c.t < 50.0) return false;
        c.metric("stream flow low (m^3/s)", S.lo);
        c.metric("stream flow high (m^3/s)", S.hi);
        c.gt("stream flow sustained (m^3/s, GUESS bound)", S.lo, kMinFlow);
        return true;
    });

    s.step("view 1: low in the stream, along the flow", 10.0, [](ScenarioCtx& c) {
        const Vector3 target = S.at(S.cell(14, S.base.x), S.floorTop(14) + 0.2f, S.cell(2, S.base.z));
        c.camera(S.at(S.cell(3, S.base.x), S.floorTop(3) + 1.0f, S.cell(2, S.base.z)), target, Vector3Normalize(Vector3Subtract(S.at(0, 1, 0), S.at(0, 0, 0))));
        static bool checked = false;
        static bool cued = false; if (!cued) { cued = true; c.cue(); } // the recording starts at the views
        if (c.t >= 3.0 && !checked) { checked = true; c.gt("water at view 1 (m^3, GUESS)", Fluid::WaterAt(*c.body, target, 2.0f), kMinWater); }
        return c.t > 4.0;
    });

    s.step("view 2: 3 m up, down at the surface at an angle", 10.0, [](ScenarioCtx& c) {
        const Vector3 target = S.at(S.cell(12, S.base.x), S.floorTop(12) + 0.1f, S.cell(2, S.base.z));
        static bool checked = false;
        c.camera(S.at(S.cell(8, S.base.x), S.floorTop(8) + 3.0f, S.cell(6, S.base.z)), target, Vector3Normalize(Vector3Subtract(S.at(0, 1, 0), S.at(0, 0, 0))));
        if (c.t >= 3.0 && !checked) { checked = true; c.gt("water at view 2 (m^3, GUESS)", Fluid::WaterAt(*c.body, target, 2.0f), kMinWater); }
        return c.t > 4.0;
    });

    s.step("view 3: the river, 15 m out at play range", 10.0, [](ScenarioCtx& c) {
        const Vector3 target = S.at(S.cell(36, S.base.x), S.floorTop(36) + 0.1f, S.cell(2, S.base.z));
        static bool checked = false;
        c.camera(S.at(S.cell(36, S.base.x), S.floorTop(36) + 6.0f, S.cell(24, S.base.z)), target, Vector3Normalize(Vector3Subtract(S.at(0, 1, 0), S.at(0, 0, 0))));
        if (c.t >= 3.0 && !checked) { checked = true; c.gt("water at view 3 (m^3, GUESS)", Fluid::WaterAt(*c.body, target, 2.0f), kMinWater); }
        return c.t > 4.0;
    });

    s.step("view 4: side-on at the fall", 10.0, [](ScenarioCtx& c) {
        const Vector3 target = S.at(S.cell(24, S.base.x), S.floorTop(24) + 0.4f, S.cell(2, S.base.z));
        static bool checked = false;
        c.camera(S.at(S.cell(28, S.base.x), S.floorTop(28) + 1.8f, S.cell(-3, S.base.z)), target, Vector3Normalize(Vector3Subtract(S.at(0, 1, 0), S.at(0, 0, 0))));
        if (c.t >= 3.0 && !checked) { checked = true; c.gt("water at view 4 (m^3, GUESS)", Fluid::WaterAt(*c.body, target, 2.0f), kMinWater); }
        return c.t > 4.0;
    });

    s.step("done", 1.0, [](ScenarioCtx& c) {
        c.keepCapture("the look of moving water (#3420): for a person to judge");
        return true;
    });
}
