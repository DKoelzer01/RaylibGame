// Station air in normal play (#5568): nobody sets `player.nearest`.
//   space/station-air-live: a station is founded over Terra with a sealed 17x17x17-cell cube of parts on its plot (a new room
//     holds air; big, because a player put there from outside the sim reads ~3 m, a step of the station's flight, off the spot). The player is put inside with 20 oxygen and then left to the game's own update: the oxygen must refill,
//     with no vacuum clock, while they stay in the room. Then the step a host runs for a joined player (Survival_StepFor,
//     local false) on the same player as the update left them. The host's input loop and a real join are not covered.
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

namespace {
struct LiveAir {
    uint64_t station = 0;
    double t0 = 0.0;
    int frames = 0, inRoom = 0;
};
LiveAir live;
const Vector3 kFeet = { 4.25f, 0.55f, 4.25f }; // on the floor, in the middle (plot metres)
}

SCENARIO("space/station-air-live") {
    s.tags = { "space", "world" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 120.0;
    s.step("an idle world", 90.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("put the player in a filled station room", 10.0, [](ScenarioCtx& c) {
        live = LiveAir{};
        Planetoid& t = *c.body;
        const double R = t.radius * t.scale, r = R + 45000.0;
        const double g = t.gravityRadius > 0.0f ? t.gravityRadius : R, mu = t.surfaceGravity * g * g;
        const DVec3 pos = t.worldPos + DVec3(0.0, 1.0, 0.0) * r;
        const DVec3 v = DVec3(t.linearVelocity) + DVec3(1.0, 0.0, 0.0) * sqrt(mu / r);
        Planetoid* st = Station_Create(c.world, t, pos, v.toFloat(), { 0, 0, 0, 1 }, 8.0f);
        if (!st) { c.fail("no station"); return true; }
        if (!st->plots) st->plots = std::make_unique<PlotSet>();
        Plot* plot = st->plots->plotFor({ 0.0f, 2.0f, 0.0f }, 0.0f, true);
        if (!plot) { c.fail("no plot"); return true; }
        constexpr int n = 17;
        for (int z = 0; z < n; ++z)
            for (int y = 0; y < n; ++y)
                for (int x = 0; x < n; ++x)
                    if (x == 0 || y == 0 || z == 0 || x == n - 1 || y == n - 1 || z == n - 1) plot->place(Part{ PartType::Cube, { x, y, z }, 0, 0 });
        const DVec3 feetW = st->toWorldD(DVec3(plot->toBody(kFeet)));
        const DVec3 headW = st->toWorldD(DVec3(plot->toBody({ kFeet.x, kFeet.y + 1.0f, kFeet.z })));
        c.check("a room at its feet", Station_Pressurised(*st, feetW));
        player.flyMode = false;
        player.position = feetW;
        player.up = Vector3Normalize((headW - feetW).toFloat());
        player.velocity = st->linearVelocity;
        player.anchorTo(t); // as a step aboard leaves them (carried with Terra, whose frame the next update moves them in)
        survival.oxygen = 20.0f;
        survival.vacuumTime = 0.0f;
        const Vector3 put = plot->toPlot(st->toLocalD(player.position)), rel = Vector3Subtract(player.velocity, st->linearVelocity);
        c.note(TextFormat("placed: reads (%.2f, %.2f, %.2f), %.1f m/s off the station's velocity, grounded %d, station %.2f m/s", put.x, put.y, put.z, Vector3Length(rel), (int)player.grounded, Vector3Length(st->linearVelocity)));
        live.station = st->id;
        live.t0 = c.T;
        return true;
    });
    s.step("3 s aboard: the oxygen refills", 20.0, [](ScenarioCtx& c) {
        Planetoid* st = Planetoid::find(live.station);
        if (!st) { c.fail("the station is gone"); return true; }
        ++live.frames;
        live.inRoom += Station_Pressurised(*st, player.position + DVec3(player.up) * (double)player.eyeHeight);
        const Plot& plot = *st->plots->plots.front();
        const Vector3 at = plot.toPlot(st->toLocalD(player.position));
        if (live.frames <= 3 || live.frames % 60 == 0) {
            const Vector3 rel = Vector3Subtract(player.velocity, st->linearVelocity);
            c.note(TextFormat("frame %d: feet at plot (%.2f, %.2f, %.2f), velocity off the station's (%.2f, %.2f, %.2f), grounded %d, frame %s", live.frames,
                              at.x, at.y, at.z, rel.x, rel.y, rel.z, (int)player.grounded, player.frame.frame.body == st->netId ? "station" : "other"));
        }
        c.waitingFor("3 s aboard");
        if (c.T - live.t0 < 3.0) return false;
        c.note(TextFormat("after %.2f s: oxygen %.1f (from 20), breathable %d, inVacuum %d, vacuum clock %.2f s, head in the room %d of %d frames, nearest '%s'",
                          c.T - live.t0, survival.oxygen, (int)survival.breathable, (int)survival.inVacuum, survival.vacuumTime,
                          live.inRoom, live.frames, player.nearest ? player.nearest->name.c_str() : "none"));
        c.check("still in the room", live.inRoom == live.frames);
        c.check("breathable, no vacuum", survival.breathable && !survival.inVacuum && survival.vacuumTime == 0.0f);
        c.check("the oxygen refilled", survival.oxygen > 25.0f);
        SurvivalState joined = survival;
        Player p = player;
        joined.oxygen = 20.0f;
        Survival_StepFor(c.world, 0.1f, PlayerInput::None(), joined, p, inventory, Suit_Stats(), false);
        c.check("the host's step for a joined player: breathable, no vacuum", joined.breathable && !joined.inVacuum && joined.oxygen > 20.0f);
        return true;
    });
}
