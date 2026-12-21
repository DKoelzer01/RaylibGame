// water/fall-start-height: a 3 m^3 pour into a stone-brick shelf pen (8 x 8 plot cells, 0.5 m cells) with a notch
// in the wall to test that the waterfall starts at the lip height and not one voxel too low. The water must flow
// off the shelf and land at the correct fall distance. Evaporation is off (RAYLIBGAME_FLUID_NOEVAP=1); the pour
// runs on fluid time (ticks x 25 ms), so a slow machine skips ticks instead of timing out. Headless: nothing here
// looks at the screen.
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
    long long tick0 = -1; // fluid ticks once the pour is in the ledger: the clock of a pouring step
    Fluid::Ledger l0{};
    int poured = 0;
} S;
Vector3 at(float x, float y, float z) { return S.plot->toBody({ x, y, z }); } // plot metres -> body-local
constexpr int kFloor = 8; // the pen's cells across (4 m)
// The plot's axes in body-local space: the plot stands on a sphere, so the box VolumeIn reads must follow its tilt.
Vector3 axis(float x, float y, float z) { return Vector3Normalize(Vector3Subtract(at(x, y, z), at(0, 0, 0))); }
}

SCENARIO("water/fall-start-height") {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" }, { "RAYLIBGAME_SPAWN_SCORE", "0" } };
    s.timeout = 240.0;
    s.step("build the shelf pen", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        S.plot = c.body->plots->plotFor(feet, 0.0f, true);
        S.base = S.plot->cellAt(S.plot->toPlot(feet));
        S.base.x -= 4; S.base.z += 12; S.base.y += 2;
        const float floorTop = (S.base.y + 1) * kCellSize;
        const float gnd = floorTop - 1.0f;
        S.l0 = Fluid::GetLedger(); S.tick0 = -1; S.nextPour = 0.0;
        S.spot = at((S.base.x + 4) * kCellSize, floorTop + 0.3f, (S.base.z + 4) * kCellSize);
        const uint8_t mat = (uint8_t)std::max(0, BuildMaterialForItem("stone_brick"));
        int placed = 0;
        // 8x8 floor at y=0, then ring walls at y=1..3 on border cells, except a notch at (x=7,z=3) and (x=7,z=4) at y=1
        for (int y = 0; y <= 3; ++y)
            for (int x = 0; x < kFloor; ++x)
                for (int z = 0; z < kFloor; ++z) {
                    if (y > 0) {
                        // Above the floor: only the ring (border cells)
                        if (x != 0 && x != kFloor - 1 && z != 0 && z != kFloor - 1) continue;
                        // The notch: (x=7,z=3) and (x=7,z=4) at y=1 are open
                        if (y == 1 && x == 7 && (z == 3 || z == 4)) continue;
                    }
                    placed += S.plot->place(Part{ PartType::Cube, { S.base.x + x, S.base.y + y, S.base.z + z }, 0, mat }) >= 0;
                }
        c.eq("floor and wall cubes placed", placed, 146.0);
        return true;
    });
    s.step("pour 3 m^3 and settle", 120.0, [](ScenarioCtx& c) {
        if (c.t >= S.nextPour && S.poured < 6) {
            S.nextPour = c.t + 1.0;
            Fluid::Pour(*c.body, S.spot, 0.5f);
            ++S.poured;
        }
        if (S.tick0 < 0 && Fluid::GetLedger().poured - S.l0.poured >= 2.85) S.tick0 = Fluid::GetStats().ticks;
        const double ft = S.tick0 < 0 ? 0.0 : (double)(Fluid::GetStats().ticks - S.tick0) * 0.025;
        c.waitingFor(TextFormat("fluid time %.0f of 20 s since pour (m^3 poured %.2f)", ft, Fluid::GetLedger().poured - S.l0.poured));
        return S.tick0 >= 0 && (ft >= 20.0 || (ft >= 5.0 && Fluid::Asleep()));
    });
    s.step("report", 5.0, [](ScenarioCtx& c) {
        const float floorTop = (S.base.y + 1) * kCellSize;
        const float gnd = floorTop - 1.0f;
        const float edge = (S.base.x + 8) * kCellSize;
        const float zc = (S.base.z + 4) * kCellSize;
        auto fillAt = [&](float x, float z, float h) { return WaterField::CellFill(*WaterField::Current(), c.body->id, at(x, h, z), 0); };
        // 1. Scan h from floorTop+0.4f down by 0.05f at (edge-0.25f, zc): find the first wet cell
        float hTop = -1.0f;
        for (float h = floorTop + 0.4f; h > floorTop - 1.0f; h -= 0.05f)
            if (fillAt(edge - 0.25f, zc, h) > 0) { hTop = h; break; }
        c.gt("stream wet at the lip (m over floorTop)", hTop - floorTop, -0.05);
        // 2. Count wet ground cells below the fall (reported, not asserted: #4567 thin film issue)
        int wet = 0;
        for (float x = edge + 0.5f; x <= edge + 3.5f; x += 0.5f)
            for (float z = zc - 1.5f; z <= zc + 1.5f; z += 0.5f)
                if (fillAt(x, z, gnd + 0.1f) > 0) ++wet;
        c.metric("wet ground cells below the fall (#4567)", (double)wet, "", false);
        // 3. Volume held past the edge (reported, not asserted: #4567)
        const double held = Fluid::VolumeIn(*c.body, at(edge + 2.0f, gnd + 1.0f, zc), axis(1, 0, 0), axis(0, 1, 0), axis(0, 0, 1), { 3.0f, 1.5f, 3.0f });
        c.near("poured (m^3)", Fluid::GetLedger().poured - S.l0.poured, 3.0, 0.05);
        c.metric("volume held past the edge (m^3) (#4567)", held, "m^3", false);
        return true;
    });
}
