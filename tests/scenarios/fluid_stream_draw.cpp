// fluid/stream-draw (#3417): a stream that keeps running draws the solver's current. In the sandbox, a 1.5 m wide channel of
// stone-brick cubes (6 m long, walls, closed at the head) is fed by a spring at its head and open at the far end, where the water
// runs off the floor for good: the flow lasts the whole run. Once it has developed, the current the mesher draws over the channel
// (Fluid::DrawnCurrentAt, the solver's own flow published per column) must stay clearly above 0 in CPU mode and in GPU lockstep
// alike. Before #3417 GPU lockstep published none (a slope estimate was drawn instead) and CPU mode read the wrong cell.
// Evaporation is off (RAYLIBGAME_FLUID_NOEVAP=1).
#include "scenario.h"
#include "fluid.h"
#include "plots.h"
#include "player.h"
#include "buildtool.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <memory>

namespace {
constexpr int kLen = 12;   // channel length in cells (6 m), along +x
constexpr int kWide = 4;   // the walls at z = 0 and kWide (inside: 1..kWide-1)
struct State {
    Plot* plot = nullptr;
    Int3 base{};
    double lo = 1e9, hi = 0.0; // the slowest and fastest drawn current over the channel's middle, after it developed (m/s)
    int missing = 0;           // samples with no published current
    Vector3 at(float x, float y, float z) const { return plot->toBody({ x, y, z }); } // plot metres -> body-local
    float floorTop() const { return (base.y + 1) * kCellSize; }
    float cell(int c, int b) const { return (b + c + 0.5f) * kCellSize; }
    // The drawn current at the channel's cells 4, 6 and 8 along, mid-width: the slowest of the three (m/s), -1 if one has none.
    double mid(const Planetoid& body) const {
        double worst = 1e9;
        for (int x : { 4, 6, 8 }) {
            const float v = Fluid::DrawnCurrentAt(body, at(cell(x, base.x), floorTop() + 0.1f, cell(2, base.z)));
            if (v < 0.0f) return -1.0;
            worst = std::min(worst, (double)v);
        }
        return worst;
    }
} S;

void Build(ScenarioDef& s) {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 180.0;
    s.step("build the channel", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        S.plot = c.body->plots->plotFor(feet, 0.0f, true);
        S.base = S.plot->cellAt(S.plot->toPlot(feet));
        S.base.x += 2; S.base.y += 2; S.base.z -= kWide / 2 + 3; // ahead of the player, 1 m up (clear of the ground)
        const uint8_t mat = (uint8_t)std::max(0, BuildMaterialForItem("stone_brick"));
        int placed = 0, want = 0;
        auto put = [&](int x, int y, int z) { ++want; placed += S.plot->place(Part{ PartType::Cube, { S.base.x + x, S.base.y + y, S.base.z + z }, 0, mat }) >= 0; };
        for (int x = 0; x < kLen; ++x)
            for (int z = 0; z <= kWide; ++z) put(x, 0, z);
        for (int y = 1; y <= 2; ++y) {
            for (int x = 0; x < kLen; ++x) { put(x, y, 0); put(x, y, kWide); }
            for (int z = 1; z < kWide; ++z) put(0, y, z); // closed at the head, open at the far end
        }
        c.eq("cubes placed", placed, want);
        const float mid = S.cell(kLen / 2, S.base.x), midz = S.cell(kWide / 2, S.base.z);
        c.camera(S.at(mid, S.floorTop() + 7.0f, midz + 2.0f), S.at(mid, S.floorTop(), midz), Vector3Normalize(Vector3Subtract(S.at(0, 1, 0), S.at(0, 0, 0))));
        c.cue(); // --record-start finds the moment the spring starts
        Fluid::AddSource(*c.body, S.at(S.cell(1, S.base.x), S.floorTop() + 0.3f, S.cell(2, S.base.z)), 0, 0.1f, 0.6f);
        return true;
    });
    s.step("let the stream run", 60.0, [](ScenarioCtx& c) {
        if (c.t > 12.0 && c.t <= 30.0) { // developed: sampled from 12 s to 30 s
            const double v = S.mid(*c.body);
            if (v < 0.5 && fmod(c.t, 0.25) < 0.02) c.note(TextFormat("DIAG low %.3f t=%.2f x4 %.2f x6 %.2f x8 %.2f", v, c.t, Fluid::DrawnCurrentAt(*c.body, S.at(S.cell(4, S.base.x), S.floorTop() + 0.1f, S.cell(2, S.base.z))), Fluid::DrawnCurrentAt(*c.body, S.at(S.cell(6, S.base.x), S.floorTop() + 0.1f, S.cell(2, S.base.z))), Fluid::DrawnCurrentAt(*c.body, S.at(S.cell(8, S.base.x), S.floorTop() + 0.1f, S.cell(2, S.base.z))))); // TEMP
            if (v < 0.0) ++S.missing; else { S.lo = std::min(S.lo, v); S.hi = std::max(S.hi, v); }
        }
        return c.t > 30.0;
    });
    s.step("report", 1.0, [](ScenarioCtx& c) {
        c.note(TextFormat("drawn current over the channel's middle: %.3f to %.3f m/s, %d samples with none published", S.lo, S.hi, S.missing));
        c.metric("slowest drawn current in the stream", S.lo, "m/s", false);
        c.metric("fastest drawn current in the stream", S.hi, "m/s", false);
        c.eq("a published current in every sample", S.missing, 0);
        c.gt("the stream draws its current the whole time (m/s, GUESS bound; measured 0.92 to 1.40)", S.lo, 0.5);
        return true;
    });
}
}

SCENARIO("fluid/stream-draw") { s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" } }; Build(s); }
