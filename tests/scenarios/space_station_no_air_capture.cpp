// Station no-air capture (PR 5732): picture evidence for the empty-room warnings. A sealed station room with an
// empty reserve holds no air: opening its hatch toasts "No air...", and aiming at the StationCore shows the NO AIR
// panel line. Both captures use tolerance 100 (never fail on pixels; judged later on a GPU).
#include "scenario.h"
#include "buildtool.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "station.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>
#include <memory>

namespace {
double Mu(const Planetoid& b) { const double R = b.gravityRadius > 0.0f ? b.gravityRadius : b.radius * b.scale; return b.surfaceGravity * R * R; }
}

SCENARIO("space/station-no-air-capture") {
    s.tags = { "space", "world" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 120.0;
    s.needsRender = true;
    s.step("an idle world", 90.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    struct Built { Planetoid* st = nullptr; Plot* plot = nullptr; bool used = false; };
    auto b = std::make_shared<Built>();
    const Vector3 feet = { 2.25f, 0.55f, 2.25f }; // on the floor, in the middle (plot metres)
    s.step("a sealed station room with no air", 20.0, [b, feet](ScenarioCtx& c) {
        Planetoid& t = *c.body;
        const double R = t.radius * t.scale, r = R + 45000.0, mu = Mu(t);
        const DVec3 pos = t.worldPos + DVec3(0.0, 1.0, 0.0) * r;
        const DVec3 v = DVec3(t.linearVelocity) + DVec3(1.0, 0.0, 0.0) * sqrt(mu / r);
        Planetoid* st = Station_Create(c.world, t, pos, v.toFloat(), { 0, 0, 0, 1 }, 8.0f);
        if (!st) { c.fail("no station"); return true; }
        if (!st->plots) st->plots = std::make_unique<PlotSet>();
        Plot* plot = st->plots->plotFor({ 0.0f, 2.0f, 0.0f }, 0.0f, true);
        if (!plot) { c.fail("no plot"); return true; }
        constexpr int n = 9;
        for (int z = 0; z < n; ++z)
            for (int y = 0; y < n; ++y)
                for (int x = 0; x < n; ++x)
                    if (x == 0 || y == 0 || z == 0 || x == n - 1 || y == n - 1 || z == n - 1) plot->place(Part{ PartType::Cube, { x, y, z }, 0, 0 });
        for (int z = 3; z <= 4; ++z) for (int y = 1; y <= 2; ++y) plot->remove(plot->partAt({ 0, y, z })); // a 1 m doorway in the x = 0 wall
        c.check("the hatch is placed", plot->place(Part{ PartType::Hatch, { 0, 1, 3 }, 0, 0 }) >= 0);
        c.check("the core is placed", plot->place(Part{ PartType::StationCore, { 1, 1, 1 }, 0, 0 }) >= 0);
        const int wall = plot->partAt({ 4, 0, 4 });
        const Part hole = plot->parts[wall];
        plot->remove(wall); // vent the room, then patch it so it starts empty
        c.check("vented: not pressurised", !Station_Pressurised(*st, st->toWorldD(DVec3(plot->toBody(feet)))));
        plot->place(hole);
        c.check("no air in the reserve", Station_AirReserve(*st) == 0.0f);
        c.check("no air in the room", Station_NoAir(*st));
        c.check("patched: not pressurised", !Station_Pressurised(*st, st->toWorldD(DVec3(plot->toBody(feet)))));
        b->st = st;
        b->plot = plot;
        return true;
    });
    s.step("opening the hatch toasts no air", 10.0, [b](ScenarioCtx& c) {
        if (!b->plot) return true; // the build step failed
        Planetoid* st = b->st;
        Plot* plot = b->plot;
        player.position = st->toWorldD(DVec3(plot->toBody({ 2.5f, 1.5f, 3.5f })));
        player.nearest = st;
        player.flyMode = false;
        buildTool.active = false;
        c.camera(plot->toBody({ 2.5f, 1.5f, 3.5f }), plot->toBody({ 0.5f, 1.5f, 3.5f }), plot->up);
        if (!b->used) { // once only: the hatch branch opens it and toasts "No air..."
            b->used = true;
            PlayerInput in;
            in.press(Act::Use);
            Machine_Update(c.world, in);
        }
        c.waitingFor("0.3 s after opening the hatch");
        if (c.t < 0.3) return false;
        c.check("the room still has no air", Station_NoAir(*st));
        c.check("the hatch is open", plot->parts[plot->partAt({ 0, 1, 3 })].material == 1);
        c.shot("station_no_air_toast", 100.0);
        return true;
    });
    s.step("aiming at the core shows the NO AIR panel", 10.0, [b](ScenarioCtx& c) {
        if (!b->plot) return true; // the build step failed
        Planetoid* st = b->st;
        Plot* plot = b->plot;
        player.position = st->toWorldD(DVec3(plot->toBody({ 3.5f, 2.5f, 1.5f })));
        player.nearest = st;
        player.flyMode = false;
        c.camera(plot->toBody({ 3.5f, 2.5f, 1.5f }), plot->toBody({ 1.5f, 1.5f, 1.5f }), plot->up);
        c.waitingFor("1 s aimed at the core");
        if (c.t < 1.0) return false;
        c.check("the room still has no air", Station_NoAir(*st));
        c.check("no air in the reserve", Station_AirReserve(*st) == 0.0f);
        c.shot("station_no_air_panel", 100.0);
        return true;
    });
}
