 // ui/ingame-load (#5668): F9 raises the loading screen until the ground is in, as a menu load does: on the first
 // non-loading frame after it, and each following frame until idle, the world is idle with no uncovered LOD node.
#include "scenario.h"
#include "playerinput.h"
#include "world.h"
namespace {
struct State { bool armed = false; int loadingFrames = 0, frames = 0, bad = 0, preLoadBefore = 0; } S;
constexpr uint64_t Bit(Act a) { return 1ull << (int)a; }
}
SCENARIO("ui/ingame-load") {
    s.tags = { "world", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 120.0;
    s.loading = [] { if (S.armed) ++S.loadingFrames; };
    s.step("settle on an idle world", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.body && WorldIdle();
    });
    s.step("save, then quickload with F9", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world before the F9 press");
        if (!WorldIdle()) return false;
        c.check("the world saves", SaveWorld(c.world));
        S.preLoadBefore = gPreLoadFramesDrawn; // (#5668) the F9 load must present a loading frame before its blocking work
        gScenarioInput = true;
        S.armed = true;
        gFakeHeld |= Bit(Act::Load); // BeginFrame turns this hold's first frame into a pressed edge for TerrainTool_Update
        return true;
    });
    // Steps don't run while a loading screen is up: the first frame here is the first non-loading frame after it.
    s.step("the node under the player is ready on every frame until idle", 60.0, [](ScenarioCtx& c) {
        ++S.frames;
        const bool ready = WorldIdle() && GetWorldStats().lodUncovered == 0;
        if (!ready) ++S.bad;
        c.waitingFor("the loaded world, idle with no uncovered LOD node");
        return ready;
    });
    s.step("the F9 load went through the loading screen", 10.0, [](ScenarioCtx& c) {
        if (!c.body || !WorldIdle()) return false; // idle can flicker for a frame as the view re-settles; wait for a settled frame
        S.armed = false;
        gFakeHeld = 0;
        gScenarioInput = false;
        c.gt("loading-screen frames after the F9 load", S.loadingFrames, 0);
        c.gt("pre-load frames drawn before the blocking load", gPreLoadFramesDrawn, S.preLoadBefore);
        c.gt("non-loading frames checked after the load", S.frames, 0);
        c.eq("non-loading frames before the world was ready", S.bad, 0.0);
        c.check("the world is loaded and idle", c.body && WorldIdle());
        return true;
    });
}
