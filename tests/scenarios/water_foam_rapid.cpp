// (#6036 foam experiment, not for merge) a 1:3 stone chute fed with 0.9 m^3/s (water/flow-look's build, steeper)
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
#include "water_foam_matrix.h"

namespace {
constexpr float kRate = 0.9f;     // m^3/s the head spring feeds
constexpr float kHead = 0.6f;     // m: the spring rests once the water over it stands this high
constexpr float kMinFlow = 0.15f; // m^3/s: the flow a sustained stream must keep (fluid/flow-meter reads 0.6-1.4 from 1 m^3/s)
constexpr float kMinWater = 0.05f; // m^3, GUESS - a little water at a view
constexpr int kStreamLen = 24;    // cells (12 m) of the steep channel, along +x
constexpr int kRiverLen = 24;     // cells (12 m) of the gentler one after the fall
constexpr int kStreamEvery = 3;   // cells down per cell along: the stream's slope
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
SCENARIO("water/foam-rapid") {
    s.tags = { "water", "light" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--no-hud", "--window", "1280", "720", "--native-window" };
    s.record = false;
    s.needsRender = true;
    s.timeout = 850.0;
    s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" } };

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

    auto m = std::make_shared<foam::Matrix>();
    m->scene = "rapid";
    m->s0 = false;
    s.step("pictures", 700.0, [m](ScenarioCtx& c) {
        if (m->cams.empty()) {
            const Vector3 up = Vector3Normalize(Vector3Subtract(S.at(0, 1, 0), S.at(0, 0, 0)));
            const int z = S.base.z + 2;
            const float zc = (z + 0.5f) * kCellSize;
            auto x = [](int i) { return (S.base.x + i + 0.5f) * kCellSize; };
            m->cams.push_back({ "clip", S.at(x(7), S.floorTop(7) + 3.0f, zc + 2.0f), S.at(x(13), S.floorTop(13) + 0.1f, zc), up });
            m->cams.push_back({ "low", S.at(x(4), S.floorTop(4) + 1.0f, zc), S.at(x(15), S.floorTop(15) + 0.2f, zc), up });
        }
        return foam::Step(c, *m);
    });
}
