// harness/hidden-window (#3100): with RAYLIBGAME_BENCH_HIDDEN=1 a scenario's window is created hidden, not only
// unfocused, so an AI playtester run on the user's PC shows no window at all (plan chunk 11, #3086). Tagged local:
// the null-GL shards and the headless runner open no real window.
#include "scenario.h"
#include <raylib.h>

SCENARIO("harness/hidden-window") {
    s.tags = { "harness", "local" };
    s.world = ScenarioWorld::Sandbox;
    s.env = { { "RAYLIBGAME_BENCH_HIDDEN", "1" } };
    s.timeout = 30.0;
    s.step("the window is hidden", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        c.check("the window is hidden (FLAG_WINDOW_HIDDEN)", IsWindowState(FLAG_WINDOW_HIDDEN));
        return true;
    });
}
