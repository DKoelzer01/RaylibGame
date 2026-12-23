// Station air (#1275): the rooms of a station plot decide whether a player in it can breathe.
//   space/station-air: a station is founded over Terra and a sealed 9x9x9-cell cube of parts is built on its plot. A player
//     standing inside breathes with no vacuum clock (Survival_StepFor on copies of the player and the survival state). The
//     plot's wall cell is then removed (a breach): the room is gone, and the same player is in vacuum and cannot breathe.
//     Patched again, the room is back but empty (no air carried from a vented space). With a StationCore and air in the reserve it refills (not with an empty one); a wall
//     destroyed by damage vents it, and repaired it refills again.
#include "scenario.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "rocket.h"
#include "station.h"
#include "suit.h"
#include "survival.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>
#include <memory>

namespace {
double Mu(const Planetoid& b) { const double R = b.gravityRadius > 0.0f ? b.gravityRadius : b.radius * b.scale; return b.surfaceGravity * R * R; }

// One step of survival for a copy of the player standing at `feet` (plot coordinates, m) in the station's plot.
SurvivalState Stand(ScenarioCtx& c, Planetoid& st, Plot& plot, Vector3 feet) {
    SurvivalState s = survival;
    Player p = player;
    const DVec3 feetW = st.toWorldD(DVec3(plot.toBody({ feet.x, feet.y, feet.z })));
    const DVec3 headW = st.toWorldD(DVec3(plot.toBody({ feet.x, feet.y + 1.0f, feet.z })));
    p.position = feetW;
    p.up = Vector3Normalize((headW - feetW).toFloat());
    p.nearest = &st;
    s.oxygen = 100.0f; s.health = 100.0f; s.dead = false; s.invulnerable = false;
    Survival_StepFor(c.world, 0.1f, PlayerInput::None(), s, p, inventory, Suit_Stats(), true);
    return s;
}
}

SCENARIO("space/station-air") {
    s.tags = { "space", "world" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 120.0;
    s.step("an idle world", 90.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    struct Built { Planetoid* st = nullptr; Plot* plot = nullptr; };
    auto b = std::make_shared<Built>();
    const Vector3 feet = { 2.25f, 0.55f, 2.25f }; // on the floor, in the middle (plot metres)
    s.step("a station with a sealed room: breathable; breached: vacuum; patched: empty", 20.0, [b, feet](ScenarioCtx& c) {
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
        c.check("a room at its feet", Station_Pressurised(*st, st->toWorldD(DVec3(plot->toBody(feet)))));
        SurvivalState inside = Stand(c, *st, *plot, feet);
        c.check("sealed: breathes, no vacuum", inside.breathable && !inside.inVacuum);
        const int wall = plot->partAt({ 4, 0, 4 });
        const Part hole = plot->parts[wall];
        plot->remove(wall);
        c.check("breached: no pressurised room", !Station_Pressurised(*st, st->toWorldD(DVec3(plot->toBody(feet)))));
        SurvivalState vented = Stand(c, *st, *plot, feet);
        c.check("breached: vacuum, cannot breathe", vented.inVacuum && !vented.breathable);
        plot->place(hole);
        SurvivalState empty = Stand(c, *st, *plot, feet);
        c.check("patched: the room is back but holds no air", !empty.breathable && empty.inVacuum);
        c.check("a core is placed", plot->place(Part{ PartType::StationCore, { 1, 1, 1 }, 0, 0 }) >= 0);
        b->st = st;
        b->plot = plot;
        return true;
    });
    auto refilled = [b, feet](ScenarioCtx& c) {
        if (!b->plot) return true; // the step above failed
        c.waitingFor("the core to refill the room");
        return Stand(c, *b->st, *b->plot, feet).breathable;
    };
    s.step("an empty reserve refills nothing", 10.0, [b, feet](ScenarioCtx& c) {
        if (!b->plot) return true;
        c.waitingFor("two seconds of air steps");
        if (c.t < 2.0) return false;
        c.check("no reserve: still empty", Station_AirReserve(*b->st) == 0.0f && !Stand(c, *b->st, *b->plot, feet).breathable);
        c.check("air added", Station_AddAir(*b->st, 100.0f) == 100.0f);
        return true;
    });
    s.step("the core refills the room", 30.0, refilled);
    s.step("a destroyed wall vents it; repaired: empty", 10.0, [b, feet](ScenarioCtx& c) {
        if (!b->plot) return true;
        const int wall = b->plot->partAt({ 4, 0, 4 });
        Rocket_DamagePart(*b->plot, wall, 1.0f);
        SurvivalState vented = Stand(c, *b->st, *b->plot, feet);
        c.check("wall destroyed: vacuum", vented.inVacuum && !vented.breathable);
        Rocket_DamagePart(*b->plot, wall, -1.0f);
        c.check("repaired: still empty", !Stand(c, *b->st, *b->plot, feet).breathable);
        return true;
    });
    s.step("repaired: breathable again", 30.0, refilled);
    s.step("the refills came out of the reserve", 5.0, [b](ScenarioCtx& c) {
        if (b->st) c.check("reserve drawn down", Station_AirReserve(*b->st) < 100.0f);
        return true;
    });
}
