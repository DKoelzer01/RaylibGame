// perf/preload-cap4 (#4089): the spawn preload ring finishes at RAYLIBGAME_CPU_THREADS=4. The ring's builds are
// background-priority jobs and WorldIdle() ignores them, so a low cap starves the ring through the loading screen.
#include "scenario.h"
#include "world.h"

namespace { struct State { bool begun = false; float progress0 = 0.0f; } S; }

SCENARIO("perf/preload-cap4") {
    s.tags = { "perf", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--preload", "300" }; // the ring as in play; the harness default argv is --preload 0
    s.env = { { "RAYLIBGAME_CPU_THREADS", "4" }, { "RAYLIBGAME_LOAD_TIMEOUT_S", "300" } }; // headroom so a slow runner's first build does not trip #2436
    s.record = false;
    s.timeout = 240.0;

    s.step("settle", 90.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && WorldIdle();
    });
    s.step("the spawn preload ring finishes at cap 4", 300.0, [](ScenarioCtx& c) {
        if (!S.begun) {
            S.begun = true;
            SpawnPreloadPending(&S.progress0); // the ring may already be partly built while the world settled
            BeginSpawnPreload();               // urgent: the ring's builds run at full rate (#294)
            c.note(TextFormat("ring progress when the preload began: %.0f%%", S.progress0 * 100.0f));
        }
        float p = 0.0f;
        if (SpawnPreloadPending(&p)) return false;
        c.metric("ring wall time from BeginSpawnPreload (s)", c.wall, "s"); // wall-clock: a metric, how long the ring takes in real time
        c.check("the spawn preload finished at cap 4", p >= 1.0f);
        return true;
    });
}
