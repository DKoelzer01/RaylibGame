// space/star-eclipse (#1273, Plan 13 step 1): with the star on, a moon between the camera and the star dims the direct sun
// (Scene::sunEclipse, scene.cpp). The camera goes to 300 km from Luna on the line to the star, first on the star's side of
// Luna (open sun), then on the far side (Luna, 10 km, 0.033 rad from there, covers the whole star disc of 0.005 rad). Both
// views look at Terra, whose sunlit face dims in the eclipse; each is held for a recording (the capture skill).
// Staying out of Luna's 1.5 radii keeps the "standing on it" exception out of play.
#include "scenario.h"
#include "player.h"
#include "starmath.h"
#include "world.h"
#include "worldtypes.h"
#include <cmath>

namespace {
struct State { Planetoid* luna = nullptr; int phase = 0; int wait = 0; } S;
constexpr double kStandOff = 300000.0; // m from Luna's centre
constexpr int kReadFrame = 6;          // frames for the scene's light to settle before sunEclipse is read
constexpr int kHoldFrames = 90;        // frames each view is held after that (1.5 s at 60 FPS)
}

SCENARIO("space/star-eclipse") {
    s.tags = { "space", "star", "world" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 90.0;
    s.env = { { "RAYLIBGAME_STAR", "1" } };
    s.step("star on, fly out", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        for (Planetoid* b : Planetoid::All()) if (b->kind == BodyKind::Moon && b->name == "luna") S.luna = b;
        if (!c.check("star on and Luna found", Star_Active() && S.luna, "no star line in bodies.txt or no luna")) return true;
        player.flyMode = true;
        return true;
    });
    struct Case { double side; const char* name; bool covered; };
    static const Case cases[] = { { -1.0, "the star side of Luna: open sun", false }, { 1.0, "Luna between the camera and the star", true } };
    s.step("eclipse and open sun", 40.0, [](ScenarioCtx& c) {
        if (!S.luna) return true;
        const Case& k = cases[S.phase];
        const DVec3 dir = Star_SunDirection(WorldTime()); // from Terra; the star is far, so the same from Luna
        // side +1: the eye on the far side from the star (Luna between it and the star); -1: on the star's side of Luna.
        const DVec3 eye = S.luna->worldPos - dir * (k.side * kStandOff);
        gScenarioCamera = true; // the camera is the scenario's, not the player's
        c.world.setCameraWorld(eye, DVec3(0, 0, 0)); // looking at Terra
        player.position = eye;
        player.velocity = { 0, 0, 0 };
        ++S.wait;
        if (S.wait < kReadFrame) return false;
        if (S.wait == kReadFrame) {
            const float e = c.world.sunEclipse;
            if (k.covered) c.lt(k.name, e, 0.01);
            else c.gt(k.name, e, 0.99);
            c.note(TextFormat("%s: camera %.0f m from Luna, sunEclipse %.4f", k.name, (c.world.cameraWorld() - S.luna->worldPos).length(), e));
        }
        if (S.wait < kReadFrame + kHoldFrames) return false;
        S.wait = 0;
        return ++S.phase >= 2;
    });
}
