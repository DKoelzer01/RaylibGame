// Station hatch (#1275): a hatch in a wall opening seals the room while shut and vents it while open.
//   space/station-hatch: a sealed 9x9x9-cell cube of parts has a 1 m doorway in its x = 0 wall with a hatch in it. Shut: a
//     player inside breathes. Swung open (Station_ToggleHatch, the call the RMB click and the host's machine action make):
//     vacuum. Swung shut: the room is back but holds no air (as after a patched breach).
#include "scenario.h"
#include "buildtool.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "station.h"
#include "suit.h"
#include "survival.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>

namespace {
double HatchMu(const Planetoid& b) { const double R = b.gravityRadius > 0.0f ? b.gravityRadius : b.radius * b.scale; return b.surfaceGravity * R * R; }

SurvivalState HatchStand(ScenarioCtx& c, Planetoid& st, Plot& plot, Vector3 feet) {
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

SCENARIO("space/station-hatch") {
    s.tags = { "space", "world" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 120.0;
    s.step("an idle world", 90.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("a hatch shut: breathable; open: vacuum; shut again: empty", 20.0, [](ScenarioCtx& c) {
        Planetoid& t = *c.body;
        const double R = t.radius * t.scale, r = R + 45000.0, mu = HatchMu(t);
        const DVec3 pos = t.worldPos + DVec3(0.0, 1.0, 0.0) * r;
        const DVec3 v = DVec3(t.linearVelocity) + DVec3(1.0, 0.0, 0.0) * sqrt(mu / r);
        Planetoid* st = Station_Create(c.world, t, pos, v.toFloat(), { 0, 0, 0, 1 }, 8.0f);
        if (!st) { c.fail("no station"); return true; }
        Station_AddAir(*st, 100.0f); // a new station starts empty (#1275); with a reserve the first scan is at 1 atm
        if (!st->plots) st->plots = std::make_unique<PlotSet>();
        Plot* plot = st->plots->plotFor({ 0.0f, 2.0f, 0.0f }, 0.0f, true);
        if (!plot) { c.fail("no plot"); return true; }
        constexpr int n = 9;
        for (int z = 0; z < n; ++z)
            for (int y = 0; y < n; ++y)
                for (int x = 0; x < n; ++x)
                    if (x == 0 || y == 0 || z == 0 || x == n - 1 || y == n - 1 || z == n - 1) plot->place(Part{ PartType::Cube, { x, y, z }, 0, 0 });
        for (int z = 3; z <= 4; ++z) for (int y = 1; y <= 2; ++y) plot->remove(plot->partAt({ 0, y, z })); // a 1 m doorway in the x = 0 wall
        const int hatch = plot->place(Part{ PartType::Hatch, { 0, 1, 3 }, 0, 0 });
        c.check("the hatch is placed", hatch >= 0);
        const Vector3 feet = { 2.25f, 0.55f, 2.25f };
        SurvivalState shut = HatchStand(c, *st, *plot, feet);
        c.check("shut: the room holds air, breathable", shut.breathable && !shut.inVacuum);
        const int open = Station_ToggleHatch(*plot, plot->partAt({ 0, 1, 3 }));
        c.check("swung open", open == 1);
        SurvivalState vented = HatchStand(c, *st, *plot, feet);
        c.check("open: the room is vented, vacuum", vented.inVacuum && !vented.breathable);
        const int closed = Station_ToggleHatch(*plot, plot->partAt({ 0, 1, 3 }));
        c.check("swung shut", closed == 0);
        SurvivalState empty = HatchStand(c, *st, *plot, feet);
        c.check("shut again: the room is back but holds no air", !empty.breathable && empty.inVacuum);
        return true;
    });
}
