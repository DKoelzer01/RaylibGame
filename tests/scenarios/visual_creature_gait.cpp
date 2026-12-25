// visual/creature-gait-slope and visual/creature-gait-flat (#3088): quadrupeds on the move, for the foot IK's before/after
// captures. Slope (planet world): the steepest walkable hillside within 80 m of the start (a height-map slope near 24
// degrees), a woolback and a hornhide spawned on it and made to flee along the contour, across the slope; the camera on the
// downhill side, following the woolback. Flat (sandbox): a plains runner and a woolback flee across the view; the camera
// follows the runner from the side. RAYLIBGAME_FOOT_IK=0 shows the old leg cycle. The recording starts on the cue (the
// flight begins): capture with `--scenario <name> --record-on-cue`. Checks: the creatures stay drawn, the legs were solved.
#include "scenario.h"
#include "animals.h"
#include "creaturelegs.h"
#include "envflag.h"
#include "player.h"
#include "scene.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
struct Gait {
    uint64_t net[2] = {};
    Vector3 up{}, along{}, uphill{}; // body-local: the flight's direction, and the camera's side (uphill: it stands opposite)
    float camSide = 6.0f, camUp = 1.0f;
    int solvedFrames = 0, frames = 0;
    double probes = 0.0, ms = 0.0;
} G;

Vector3 Ground(ScenarioCtx& c, Vector3 p) {
    const Vector3 dir = Vector3Normalize(p);
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
float Elev(ScenarioCtx& c, Vector3 p) { return c.field->elevation(Vector3Normalize(p)); }

bool Spawn(ScenarioCtx& c, const char* id, Vector3 at, int k) {
    Animals_Spawn(c.world, *c.body, id, at, 1, false, 0.01f);
    const int i = Animals_Nearest(at, 2.0f);
    if (i < 0) { c.fail(TextFormat("no %s spawned", id)); return false; }
    G.net[k] = Animals_NetId(i);
    Animals_TestPin(i, at, G.along);
    return true;
}
void Flee() { // run along G.along: the threat behind them
    for (uint64_t n : G.net) {
        const int i = Animals_FindNet(n);
        if (i >= 0) Animals_TestFlee(i, Vector3Subtract(Animals_Position(i), Vector3Scale(G.along, 5.0f)), 8.0f);
    }

}
void Follow(ScenarioCtx& c) {
    const int i = Animals_FindNet(G.net[0]);
    if (i < 0) return;
    const Vector3 p = Animals_Position(i), up = Vector3Normalize(p);
    const Vector3 target = Vector3Add(p, Vector3Scale(up, 0.4f));
    c.camera(Vector3Add(Vector3Add(target, Vector3Scale(G.uphill, -G.camSide)), Vector3Scale(up, G.camUp)), target, up);
}
bool Watch(ScenarioCtx& c, double seconds) {
    Follow(c);
    const legs::Stats st = legs::LastFrameStats();
    ++G.frames;
    if (st.solves > 0) ++G.solvedFrames;
    G.probes += st.probes; G.ms += st.ms;
    c.waitingFor("the run across");
    if (c.t < seconds) return false;
    for (uint64_t n : G.net) c.check("the creature is still there", Animals_FindNet(n) >= 0);
    c.metric("leg ms per frame", G.ms / std::max(1, G.frames), "ms");
    c.metric("leg probes per frame", G.probes / std::max(1, G.frames));
    if (getenv("RAYLIBGAME_FOOT_IK") == nullptr || getenv("RAYLIBGAME_FOOT_IK")[0] != '0')
        c.gt("frames with legs solved", G.solvedFrames, G.frames * 0.5);
    return true;
}
}

SCENARIO("visual/creature-gait-slope") {
    s.tags = { "visual", "creatures" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 240.0;
    s.needsRender = true;
    s.step("a hillside, two creatures on it", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false);
        G = Gait();
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        const Vector3 up = Vector3Normalize(feet);
        const Vector3 X = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.z) < 0.9f ? Vector3{ 0, 0, 1 } : Vector3{ 1, 0, 0 }));
        const Vector3 Z = Vector3CrossProduct(X, up);
        float best = 1e9f; Vector3 at = Ground(c, feet), grad = X;
        for (int i = -10; i <= 10; ++i)
            for (int j = -10; j <= 10; ++j) {
                const Vector3 q = Ground(c, Vector3Add(feet, Vector3Add(Vector3Scale(X, i * 8.0f), Vector3Scale(Z, j * 8.0f))));
                if (Elev(c, q) < 2.0f) continue; // the sea
                const float gx = (Elev(c, Vector3Add(q, Vector3Scale(X, 2.0f))) - Elev(c, Vector3Subtract(q, Vector3Scale(X, 2.0f)))) / 4.0f;
                const float gz = (Elev(c, Vector3Add(q, Vector3Scale(Z, 2.0f))) - Elev(c, Vector3Subtract(q, Vector3Scale(Z, 2.0f)))) / 4.0f;
                const float sl = sqrtf(gx * gx + gz * gz), score = fabsf(sl - 0.45f);
                if (sl > 0.2f && sl < 0.8f && score < best) { best = score; at = q; grad = Vector3Normalize(Vector3Add(Vector3Scale(X, gx), Vector3Scale(Z, gz))); }
            }
        c.note(TextFormat("hillside slope score %.2f", best));
        G.up = Vector3Normalize(at);
        G.uphill = grad;
        G.along = Vector3Normalize(Vector3CrossProduct(G.up, grad));
        G.camSide = 4.0f; G.camUp = 2.2f; // looking down past the grass at the feet
        if (!Spawn(c, "woolback", at, 0)) return true;
        if (!Spawn(c, "hornhide", Ground(c, Vector3Add(at, Vector3Scale(G.along, -3.0f))), 1)) return true;
        Follow(c);
        return true;
    });
    s.step("settle", 10.0, [](ScenarioCtx& c) { Follow(c); return c.t >= 1.5; });
    s.step("flee across the slope", 15.0, [](ScenarioCtx& c) {
        if (G.frames == 0) { Flee(); c.cue(); }
        return Watch(c, 7.0);
    });
}

namespace {
bool FlatPair(ScenarioCtx& c, float camSide, float camUp) {
    c.waitingFor("1 s of play and an idle world");
    if (c.T < 1.0 || !WorldIdle()) return false;
    Animals_SetNaturalSpawns(false);
    G = Gait();
    const Vector3 feet = c.body->toLocalD(player.position).toFloat();
    G.up = Vector3Normalize(feet);
    const Vector3 away = Vector3Normalize(Vector3CrossProduct(G.up, fabsf(G.up.z) < 0.9f ? Vector3{ 0, 0, 1 } : Vector3{ 1, 0, 0 }));
    G.along = Vector3CrossProduct(away, G.up);
    G.uphill = away; // the camera stands back toward the player
    G.camSide = camSide; G.camUp = camUp;
    const Vector3 at = Ground(c, Vector3Add(feet, Vector3Scale(away, 14.0f)));
    if (!Spawn(c, "plains_runner", at, 0)) return true;
    if (!Spawn(c, "woolback", Ground(c, Vector3Add(at, Vector3Add(Vector3Scale(G.along, -3.0f), Vector3Scale(away, 2.0f)))), 1)) return true;
    Follow(c);
    return true;
}
}

SCENARIO("visual/creature-gait-flat") {
    s.tags = { "visual", "creatures" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 120.0;
    s.needsRender = true;
    s.step("two creatures on flat ground", 30.0, [](ScenarioCtx& c) { return FlatPair(c, 4.5f, 0.6f); });
    s.step("settle", 10.0, [](ScenarioCtx& c) { Follow(c); return c.t >= 1.5; });
    s.step("run", 15.0, [](ScenarioCtx& c) {
        if (G.frames == 0) { Flee(); c.cue(); }
        return Watch(c, 7.0);
    });
}

// (#4881) The same pair from 93 m, well past the near shadow map (+-32 m): their shadows lie in the far map, with the far
// shadow spread switched on at Low quality. Checks that the far map is kept while the creatures are drawn over it every
// frame. The captures must show the shadows moving with the creatures. RAYLIBGAME_FAR_SHADOW_SPREAD=0 leaves the spread
// off (the A/B's OFF capture) and skips the checks that only hold with it on.
SCENARIO("visual/far-shadow-creature") {
    s.tags = { "creatures" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 120.0;
    s.needsRender = true;
    static bool wasSpread;
    static int wasQuality;
    s.step("two creatures, the camera 93 m off", 30.0, [](ScenarioCtx& c) { return FlatPair(c, 90.0f, 24.0f); });
    s.step("far shadow spread on", 5.0, [](ScenarioCtx& c) {
        wasSpread = c.world.farSpread;
        wasQuality = Scene_ShadowQuality();
        c.world.farSpread = EnvFlagOr("RAYLIBGAME_FAR_SHADOW_SPREAD", true);
        Scene_SetShadowQuality(0);
        return true;
    });
    s.step("settle", 10.0, [](ScenarioCtx& c) { Follow(c); return c.t >= 1.5; });
    s.step("run", 15.0, [](ScenarioCtx& c) {
        if (G.frames == 0) { c.world.resetFarShadowCount(); Flee(); c.cue(); }
        if (!Watch(c, 4.0)) return false;
        for (uint64_t n : G.net) {
            const int i = Animals_FindNet(n);
            if (i < 0) continue; // Watch has failed it
            const Vector3 at = c.body->toWorld(Animals_Position(i));
            const Vector3 nearClip = Vector3Transform(at, c.world.lightSpaceNear), farClip = Vector3Transform(at, c.world.lightSpaceMatrix);
            c.check("the creature is 8 m or more outside the near map", std::max(fabsf(nearClip.x), fabsf(nearClip.y)) > 1.25f);
            c.check("the creature is inside the far map", std::max(fabsf(farClip.x), fabsf(farClip.y)) < 1.0f);
        }
        c.note(c.world.farShadowLine());
        if (c.world.farSpread) {
            c.gt("frames with moving casters drawn over the kept map", (double)c.world.farShadowMovers, c.world.farShadowFrames * 0.9);
            c.gt("frames against twice the static redraws", (double)c.world.farShadowFrames, c.world.farShadowRedraws * 2.0);
        }
        c.shot("far-shadow-creature", 100.0);
        c.world.farSpread = wasSpread;
        Scene_SetShadowQuality(wasQuality);
        return true;
    });
}
