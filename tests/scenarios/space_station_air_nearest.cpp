// Station air with `player.nearest` as the game leaves it (#5568). space/station-air sets it to the station by hand; no update
// ever does (NearestPlanetoid skips vehicle bodies).
//   space/station-air-nearest: a station is founded over Terra with a sealed 9x9x9-cell cube of parts on its plot (a new room
//     holds air). A copy of the updated player, with its own `nearest`, stands in the room with 20 oxygen and takes one
//     survival step, as the local player and as a host runs it for a joined one: breathable, no vacuum, oxygen up.
//     The step only: whether the physics keeps a player aboard a flying station is not covered (#5568).
#include "scenario.h"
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

SCENARIO("space/station-air-nearest") {
    s.tags = { "space", "world" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 120.0;
    s.step("an idle world", 90.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("in a filled room, nearest as the update left it", 20.0, [](ScenarioCtx& c) {
        Planetoid& t = *c.body;
        const double R = t.radius * t.scale, r = R + 45000.0;
        const double g = t.gravityRadius > 0.0f ? t.gravityRadius : R, mu = t.surfaceGravity * g * g;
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
        const Vector3 feet = { 2.25f, 0.55f, 2.25f }; // on the floor, in the middle (plot metres)
        const DVec3 feetW = st->toWorldD(DVec3(plot->toBody(feet)));
        const DVec3 headW = st->toWorldD(DVec3(plot->toBody({ feet.x, feet.y + 1.0f, feet.z })));
        c.check("a room at its feet", Station_Pressurised(*st, feetW));
        Player p = player;
        p.position = feetW;
        p.up = Vector3Normalize((headW - feetW).toFloat());
        c.note(TextFormat("nearest is '%s'", p.nearest ? p.nearest->name.c_str() : "none"));
        c.check("nearest is not the station", p.nearest != st);
        for (const bool local : { true, false }) {
            SurvivalState sv = survival;
            sv.oxygen = 20.0f; sv.health = 100.0f; sv.dead = false; sv.invulnerable = false;
            Player q = p;
            Survival_StepFor(c.world, 1.0f, PlayerInput::None(), sv, q, inventory, Suit_Stats(), local);
            const char* who = local ? "the local player" : "a joined player (the host's step)";
            c.note(TextFormat("%s: oxygen %.1f (from 20), breathable %d, inVacuum %d", who, sv.oxygen, (int)sv.breathable, (int)sv.inVacuum));
            c.check(TextFormat("%s breathes, no vacuum", who), sv.breathable && !sv.inVacuum && sv.oxygen > 20.0f);
        }
        return true;
    });
}
