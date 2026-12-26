// world/spawn-by-water (#1787): a spawn (placeAt, as a teleport or a bench does) while water is moving releases the player
// promptly, and the player is under gravity after it. --test-pond's swim spawn hit a loading screen that never saw an idle
// world (20 s, #1793) and then judged its swim on the first frame after it, with gravity still 0 (the player isn't updated
// while the screen is up). 300 m^3 are poured on flat ground (it spreads for a long while), then the player is put down 40 m
// off, on dry ground, 1 m up. Old water: on the sandbox. (#5854) Under "S0 only" S0 owns no sandbox, so the same geometry
// is on the planet, at its spawn, and the pour waits for the S0 window before and for the water after.
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "playersession.h"
#include "s0_water_helper.h"
#include "world.h"
#include <raymath.h>
#include <cmath>

namespace {
struct State {
    Vector3 home{}, side{}, spot{}, dir{};
    double placedWall = 0.0; // the wall clock when the player was put down
    double h0 = 0.0;         // height over the centre then (m)
} S;
double Height(ScenarioCtx& c) { return Vector3Length(c.body->toLocalOf(LocalSession().player.position, c.world.renderOrigin)); }

constexpr float kAroundM = 16.0f;    // the S0 water looked at round the pour (m)
constexpr float kFoundM3 = 1.0f;     // of the 300 poured; a dry spot reads 0 (GUESS)
constexpr float kMovingMs = 0.01f;   // its mean speed; the S0 helper's at-rest speed
// The spawn's loading screen (s). On the planet it is mostly the terrain build: on a loaded sandbox 10.7 to 21.3 beside the
// poured water and 11.8 to 21.1 in control runs without S0 water or without any, so the sandbox's 10 does not carry over.
constexpr double kHeldSandboxS = 10.0, kHeldPlanetS = 30.0;

// The S0 water round the pour. All zero where the window does not cover the body, so only "more than" passes on it.
s0world::Water Poured(ScenarioCtx& c) { return s0world::Around(*c.body, S.spot, kAroundM); }

void Pour(ScenarioCtx& c, bool s0) {
    S = State{};
    S.home = c.field->findSpawnDir(c.body->seed);
    S.side = Vector3Normalize(Vector3CrossProduct(S.home, { 0, 1, 0 }));
    S.dir = Vector3Normalize(Vector3Add(S.home, Vector3Scale(S.side, 8.0f / c.field->radius)));
    S.spot = Vector3Scale(S.dir, c.field->radius + c.field->elevation(S.dir) + 0.5f);
    if (s0) {
        c.check("S0 owns this body", s0world::Owns(*c.body));
        std::printf("s0 before the pour: %.1f m^3 round the spot\n", Poured(c).m3);
    }
    const float poured = s0water::Pour(*c.body, S.spot, 300.0f);
    if (s0world::Owns(*c.body)) c.gt("S0 took the pour (m^3)", poured, 299.0);
}

void PutDown(ScenarioCtx& c) {
    const Vector3 at = Vector3Normalize(Vector3Add(S.dir, Vector3Scale(S.side, -40.0f / c.field->radius)));
    const Vector3 feet = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 1.0f); // 1 m up: it falls onto the ground
    Player& p = LocalSession().player;
    p.flyMode = false;
    p.placeAt(c.world, *c.body, c.body->toWorld(feet)); // a spawn: the loading screen comes up
    S.placedWall = GetTime(); // wall-clock: the loading screen's length is wall time
    S.h0 = Vector3Length(feet);
}
}

SCENARIO("world/spawn-by-water") {
    const bool s0 = s0world::Only();
    s.tags = { "world" }; // (one runner list: "fluid" put it in part 1 as well, and static check 5 refuses a scenario run twice)
    s.world = s0 ? ScenarioWorld::Planet : ScenarioWorld::Sandbox;
    s.timeout = s0 ? 600.0 : 90.0; // (a loaded sandbox reached 280 s of sim time, most of it the planet's loading)
    s.step("settle", s0 ? 180.0 : 30.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play, an idle world and (S0) its window");
        return c.T >= 2.0 && WorldIdle() && s0water::WindowReady(*c.body);
    });
    if (!s0) {
        s.step("pour 300 m^3 on flat ground, then put the player down 40 m off", 2.0, [](ScenarioCtx& c) {
            Pour(c, false);
            PutDown(c);
            return true; // (no c.camera: a scenario camera flies the player with it)
        });
    } else {
        // S0 queues a pour and ticks it outside loading screens only, so the water has to be there before the spawn.
        s.step("pour 300 m^3 on the ground", 2.0, [](ScenarioCtx& c) { Pour(c, true); return true; });
        s.step("S0 has the water, and it is moving", 60.0, [](ScenarioCtx& c) {
            const s0world::Water w = Poured(c);
            c.waitingFor("the poured water moving in the S0 window");
            return w.m3 > kFoundM3 && w.speedMs > kMovingMs;
        });
        s.step("put the player down 40 m off", 2.0, [](ScenarioCtx& c) { PutDown(c); return true; });
    }
    // Steps don't run while a loading screen is up: the first frame here comes when it has closed.
    s.step("the loading screen closes once the ground is built", 2.0, [](ScenarioCtx& c) {
        const double held = GetTime() - S.placedWall; // wall-clock: the loading screen's length is wall time
        if (s0world::Owns(*c.body)) {
            const s0world::Water w = Poured(c);
            c.gt("the poured water is in the S0 window (m^3)", w.m3, kFoundM3);
            c.gt("the water is moving (S0 mean speed, m/s)", w.speedMs, kMovingMs);
        } else c.check("the water is moving (the world isn't idle)", !Fluid::Asleep());
        c.lt("the spawn's loading screen beside moving water (s; #1793: it timed out at 20 s)", held, s0world::Owns(*c.body) ? kHeldPlanetS : kHeldSandboxS);
        return true;
    });
    s.step("the player falls onto the ground (under gravity, not held)", 3.0, [](ScenarioCtx& c) {
        if (c.t < 1.5) return false;
        const Player& p = LocalSession().player;
        c.gt("gravity on the player (m/s^2)", p.gravity, 1.0);
        c.check("the player has landed", p.grounded);
        c.gt("the player came down from 1 m up (m)", S.h0 - Height(c), 0.3);
        return true;
    });
}
