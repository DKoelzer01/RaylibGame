// harness/load-timeout (#2436, perf review A13): the loading screen ends on readiness; its timeout is a fallback that is
// logged, counted and fails perf/ and soak/ scenarios. Here the timeout is forced short (RAYLIBGAME_LOAD_TIMEOUT_S=0.3:
// the entry load takes seconds), so the entry's screen must end on it and be counted. (The perf/soak FAIL itself is
// checked by running a perf scenario with the same variable: see #2436.)
#include "scenario.h"
#include "world.h"

SCENARIO("harness/load-timeout") {
    s.tags = { "world", "harness", "planet" }; // world: the runner's headless part 2
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_LOAD_TIMEOUT_S", "0.3" } };
    s.timeout = 120.0;
    s.record = false;
    s.step("counted", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("the first frame after the loading screen");
        if (c.T < 0.5) return false;
        c.gt("the entry's loading screen ended on its 0.3 s timeout and was counted", Scenario_LoadTimeouts(), 0.0);
        c.note(WorldIdle() ? "the world was idle by the first frame after the screen" : "the world was still building after the screen");
        return true;
    });
}
