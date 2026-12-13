// water/stacked-bodies: two 3 m^3 pours into a stone-brick pen (a floor and a ring of cubes, 8 x 8 plot cells, 0.5 m cells,
// walls 1.5 m high) raised 1 m over the sandbox's flat ground, the second on top of the first. The stack must hold its volume and stand at depth: the
// water is read from the simulation's own bricks (Fluid::VolumeIn) and from the published field (WaterField::CellFill).
// Evaporation is off (RAYLIBGAME_FLUID_NOEVAP=1); the pour runs on fluid time (ticks x 25 ms), so a slow machine skips
// ticks instead of timing out. Headless: nothing here looks at the screen.
#include "scenario.h"
#include "fluid.h"
#include "waterfield.h"
#include "plots.h"
#include "player.h"
#include "buildtool.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <memory>

namespace {
struct State {
    Plot* plot = nullptr;
    Int3 base{};
    Vector3 spot{};
    double nextPour = 0.0;
    int pours1 = 0, pours2 = 0;
    long long tick0 = -1; // (#1431) fluid ticks once the pour is in the ledger: the clock of a pouring step
    Fluid::Ledger l0{};
    float depth = 0.0f;   // m, the stack's top over the ground at its centre
} S;
Vector3 at(float x, float y, float z) { return S.plot->toBody({ x, y, z }); } // plot metres -> body-local
constexpr int kFloor = 8; // the pen's cells across (4 m)
float Ground() { return (S.base.y + 1) * kCellSize; } // the top of the pen's floor (plot metres)
// The plot's axes in body-local space: the plot stands on a sphere, so the box VolumeIn reads must follow its tilt.
Vector3 axis(float x, float y, float z) { return Vector3Normalize(Vector3Subtract(at(x, y, z), at(0, 0, 0))); }
// Pour 6 x 0.5 m^3 (one a second), then wait 20 s of fluid time from the moment the pour is in the ledger.
bool PourAndSettle(ScenarioCtx& c, int& pours, const char* which) {
    if (c.t >= S.nextPour && pours < 6) {
        S.nextPour = c.t + 1.0;
        Fluid::Pour(*c.body, S.spot, 0.5f);
        ++pours;
    }
    // The clock starts once the pour is in the ledger: read before it, the tick count can be stale and jump past the mark.
    if (S.tick0 < 0 && Fluid::GetLedger().poured - S.l0.poured >= 2.85) S.tick0 = Fluid::GetStats().ticks;
    const double ft = S.tick0 < 0 ? 0.0 : (double)(Fluid::GetStats().ticks - S.tick0) * 0.025;
    c.waitingFor(TextFormat("fluid time %.0f of 20 s since %s pour (m^3 poured %.2f)", ft, which, Fluid::GetLedger().poured - S.l0.poured));
    // The fluid tick counter stops once every brick sleeps (a settled pool), so asleep after 5 s counts as the 20 s too.
    return S.tick0 >= 0 && (ft >= 20.0 || (ft >= 5.0 && Fluid::Asleep()));
}
}

SCENARIO("water/stacked-bodies") {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" }, { "RAYLIBGAME_SPAWN_SCORE", "0" } }; // #1938: pinned to the old start; the scored start (#1883) moves the ground the pen is built on
    s.timeout = 240.0;
    s.step("build the pen", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        S.plot = c.body->plots->plotFor(feet, 0.0f, true);
        S.base = S.plot->cellAt(S.plot->toPlot(feet));
        S.base.x -= 4; S.base.z += 12; // the pen's low corner: 8 x 8 cells around the player's cell, 6 m ahead of him
        S.base.y += 2; // 1 m up, clear of the ground (the terrain leaks water into a pen built on it)
        S.l0 = Fluid::GetLedger();
        const float gy = Ground();
        S.spot = at((S.base.x + 4) * kCellSize, gy + 0.3f, (S.base.z + 4) * kCellSize); // the pen's middle, 0.3 m over the ground
        const uint8_t mat = (uint8_t)std::max(0, BuildMaterialForItem("stone_brick"));
        int placed = 0;
        for (int y = 0; y <= 3; ++y) // a floor, then 3 cubes of wall (1.5 m), so the stack can stand without spilling
            for (int x = 0; x < kFloor; ++x)
                for (int z = 0; z < kFloor; ++z) {
                    if (y > 0 && x != 0 && x != kFloor - 1 && z != 0 && z != kFloor - 1) continue; // above the floor: the ring only
                    placed += S.plot->place(Part{ PartType::Cube, { S.base.x + x, S.base.y + y, S.base.z + z }, 0, mat }) >= 0;
                }
        c.eq("floor and wall cubes placed", placed, 64.0 + 3 * 28.0);
        return true;
    });
    s.step("pour body 1, 3 m^3", 90.0, [](ScenarioCtx& c) { return PourAndSettle(c, S.pours1, "the first"); });
    s.step("start body 2", 5.0, [](ScenarioCtx&) {
        S.l0 = Fluid::GetLedger(); S.tick0 = -1; S.nextPour = 0.0; // the second pour's clock starts from here, once
        return true;
    });
    s.step("pour body 2, 3 m^3 on top", 90.0, [](ScenarioCtx& c) { return PourAndSettle(c, S.pours2, "the second"); });
    s.step("report", 5.0, [](ScenarioCtx& c) {
        const float gy = Ground();
        auto fillAt = [&](float x, float z, float h) { return WaterField::CellFill(*WaterField::Current(), c.body->id, at(x, gy + h, z), 0); };
        // A box over the pen's inside (6 x 6 cells = 3 x 3 m; half extents), 0 to 1.8 m over the ground: the two bodies together.
        const double held = Fluid::VolumeIn(*c.body, at((S.base.x + 4) * kCellSize, gy + 0.8f, (S.base.z + 4) * kCellSize),
                                           axis(1, 0, 0), axis(0, 1, 0), axis(0, 0, 1), { 1.5f, 1.0f, 1.5f });
        c.near("volume held after two stacked pours (m^3)", held, 6.0, 0.25);
        const float cx = (S.base.x + 4) * kCellSize, cz = (S.base.z + 4) * kCellSize;
        for (float h = 1.4f; h > 0.0f; h -= 0.05f) // the topmost wet cell down the stack's middle (m over the ground)
            if (fillAt(cx, cz, h) > 0) { S.depth = h; break; }
        c.gt("stack stands at depth (m)", S.depth, 0.4);
        c.lt("stack stays below the wall top (m)", S.depth, 1.4);
        c.metric("volume held (m^3)", held, "m^3", false);
        for (float r : { 2.0f, 3.0f, 5.0f }) { // where the rest went: the same column widened (diagnostics)
            const double v = Fluid::VolumeIn(*c.body, at((S.base.x + 4) * kCellSize, gy + 1.0f, (S.base.z + 4) * kCellSize),
                                             axis(1, 0, 0), axis(0, 1, 0), axis(0, 0, 1), { r, 2.0f, r });
            c.metric(TextFormat("volume within %.0f m of the pen's middle (m^3)", r), v, "m^3", false);
        }
        c.metric("fluid volume in the world (m^3)", Fluid::GetStats().volume, "m^3", false);
        return true;
    });
}
