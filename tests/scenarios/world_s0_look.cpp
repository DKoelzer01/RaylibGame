// world/s0-look (#5655): a capture only, three views of the S0 test spot held for 10 s of sim each. The switches come from
// the environment (RAYLIBGAME_WATER_S0, RAYLIBGAME_FALLS_DRAW), so one file gives the ON and the OFF recording. Recording
// starts (--record-on-cue) once S0's water has run long enough for the fall to pour; with the switch off, after as long.
#include "scenario.h"
#include "s0spot.h"
#include "s0terrain.h"
#include "voxel.h"
#include "bodies.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cstdlib>
#include <string>

SCENARIO("world/s0-look") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 900.0;
    s.record = false;
    s.needsRender = true;
    s.step("the water runs", 600.0, [](ScenarioCtx& c) {
        const char* e = getenv("RAYLIBGAME_WATER_S0");
        c.waitingForWall("S0 water running");
        if (!e || std::string(e) != "1") return c.t >= 40.0;
        const s0spot::Spot* spot = s0spot::Active();
        return spot && spot->snapshot().tick >= 1600; // 40 s: c17's strands appear from about tick 1200
    });
    struct View { const char* name; float ex, ey, ealt, tx, ty, talt; };
    // world/s0-spot's views. Box coordinates (m east, m north, m above sea level).
    static const View views[] = {
        { "fall_from_lake", -26.0f, -4.0f, 627.0f, 16.0f, 0.0f, 628.0f },
        { "from_bank", -4.0f, 24.0f, 629.0f, 12.0f, 0.0f, 626.0f },
        { "outlet", 2.0f, 6.0f, 632.0f, -40.0f, 0.0f, 620.0f },
    };
    for (const View& v : views) {
        s.step(std::string(v.name) + " settle", 300.0, [&v](ScenarioCtx& c) {
            const float R = c.field->radius;
            auto at = [R](float x, float y, float alt) { return Vector3Scale(s0terrain::DirAt(x, y, R), R + alt); };
            if (c.t < 0.5) c.camera(at(v.ex, v.ey, v.ealt), at(v.tx, v.ty, v.talt), s0terrain::DirAt(v.ex, v.ey, R));
            c.waitingFor("the terrain there built");
            return c.t >= 3.0 && (WorldIdle() || c.t >= 15.0); // 15: all three views fit 360 frames at every 12th
        });
        s.step(v.name, 100.0, [&v](ScenarioCtx& c) {
            c.cue();
            if (c.t < 10.0) return false;
            c.note(std::string(v.name) + (WorldIdle() ? ": world idle" : ": world NOT idle"));
            const char* e = getenv("RAYLIBGAME_WATER_S0");
            const bool on = e && std::string(e) == "1";
            c.check(std::string(v.name) + ": the S0 spot exists exactly when switched on", (s0spot::Active() != nullptr) == on);
            return true;
        });
    }
}
