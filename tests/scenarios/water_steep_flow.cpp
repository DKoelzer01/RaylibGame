// water/steep-slope-flow (#3683): a staircase ramp (8 steps, 1 cell up per 2 across, ~27 degrees) with a 0.5 m^3/s spring
// at its top. The water must flow down the ramp and be measured by Fluid::FlowAt mid-ramp. Evaporation is off
// (RAYLIBGAME_FLUID_NOEVAP=1). Headless: nothing here looks at the screen.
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
    long long tick0 = -1;
    Vector3 flow{};
    float front = -1.0f;
} S;
Vector3 at(float x, float y, float z) { return S.plot->toBody({ x, y, z }); }
Vector3 axis(float x, float y, float z) { return Vector3Normalize(Vector3Subtract(at(x, y, z), at(0, 0, 0))); }
}

SCENARIO("water/steep-slope-flow") {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" }, { "RAYLIBGAME_SPAWN_SCORE", "0" } };
    s.timeout = 360.0;

    s.step("build the ramp", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        S.plot = c.body->plots->plotFor(feet, 0.0f, true);
        S.base = S.plot->cellAt(S.plot->toPlot(feet));
        S.base.x -= 4; S.base.z += 12; S.base.y += 2;
        const uint8_t mat = (uint8_t)std::max(0, BuildMaterialForItem("stone_brick"));
        int placed = 0;
        for (int i = 0; i < 8; ++i) {
            for (int x = 2 * i; x <= 2 * i + 1; ++x) {
                // Floor cells: 3 wide (z=0..2), 1.5 m wide channel
                for (int z = 0; z <= 2; ++z)
                    placed += S.plot->place(Part{ PartType::Cube, { S.base.x + x, S.base.y + 7 - i, S.base.z + z }, 0, mat }) >= 0;
            }
            // Side walls at z=-1 and z=3, one cell above each floor cell (y = 8 - i): 4 wall cells per step
            for (int x = 2 * i; x <= 2 * i + 1; ++x) {
                placed += S.plot->place(Part{ PartType::Cube, { S.base.x + x, S.base.y + 8 - i, S.base.z - 1 }, 0, mat }) >= 0;
                placed += S.plot->place(Part{ PartType::Cube, { S.base.x + x, S.base.y + 8 - i, S.base.z + 3 }, 0, mat }) >= 0;
            }
        }
        c.eq("ramp cubes placed", placed, 80.0);
        const float midZ = (S.base.z + 1) * kCellSize;
        // Spring at the top step: (S.base.x+1) across, (S.base.y+7) is the first floor level, +0.2 over it
        Fluid::AddSource(*c.body, at((S.base.x + 1) * kCellSize, (S.base.y + 7) * kCellSize + 0.2f, midZ), 0, 0.5f, 0.5f);
        S.tick0 = Fluid::GetStats().ticks;
        S.flow = Vector3{ 0, 0, 0 };
        S.front = -1.0f;
        return true;
    });

    s.step("stream down the ramp", 200.0, [](ScenarioCtx& c) {
        const double ft = (double)(Fluid::GetStats().ticks - S.tick0) * 0.025;
        const float midZ = (S.base.z + 1) * kCellSize;
        const Vector3 mid = at((S.base.x + 5) * kCellSize, (S.base.y + 6) * kCellSize + 0.15f, midZ);
        const Vector3 q = Fluid::FlowAt(*c.body, mid, 2.0f);
        if (ft >= 30.0) S.flow = q;
        // Front scan: find the furthest x with water on the floor
        for (int x = 0; x <= 16; ++x) {
            const float px = (S.base.x + 0.5f + x) * kCellSize;
            const float floorAt = (x <= 14 ? (float)(S.base.y + 7 - x / 2) : (float)(S.base.y + 1)) * kCellSize;
            if (WaterField::CellFill(*WaterField::Current(), c.body->id, at(px, floorAt + 0.15f, midZ), 0) > 0)
                S.front = std::max(S.front, (float)x);
        }
        // Diagnostics every 300 frames
        if (c.frame % 300 == 0 && c.frame > 0) {
            const double spring = Fluid::GetLedger().spring;
            const double held = Fluid::VolumeIn(*c.body, at((S.base.x + 5) * kCellSize, (S.base.y + 6) * kCellSize + 0.5f, midZ),
                                                axis(1, 0, 0), axis(0, 1, 0), axis(0, 0, 1), { 2.0f, 1.5f, 0.75f });
            const Vector3 ax = axis(2, -1, 0);
            const float along = Vector3DotProduct(S.flow, ax);
            c.note(TextFormat("fluid time %.1f s, spring %.3f, held %.3f m^3, along-slope %.3f m^3/s", ft, spring, held, along));
        }
        c.waitingFor(TextFormat("fluid time %.0f of 40 s", ft));
        return ft >= 40.0;
    });
    s.step("report", 5.0, [](ScenarioCtx& c) {
        const Vector3 ax = axis(2, -1, 0);
        const float along = Vector3DotProduct(S.flow, ax);
        c.gt("wet front reached the ramp bottom (plot m)", S.front, 7.0);
        c.between("flow down the steep ramp (m^3/s)", along, 0.3, 0.8);
        const double held = Fluid::VolumeIn(*c.body, at((S.base.x + 5) * kCellSize, (S.base.y + 6) * kCellSize + 0.5f,
                                                (S.base.z + 1) * kCellSize),
                                            axis(1, 0, 0), axis(0, 1, 0), axis(0, 0, 1), { 2.0f, 1.5f, 0.75f });
        c.metric("water held over the ramp (m^3)", held, "m^3", false);
        c.metric("wet front (plot m)", S.front, "", false);
        return true;
    });
}
