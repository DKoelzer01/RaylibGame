// harness/stall-slow (#6431): the stall detector's other side. Pausing and resuming in cycles
// keeps each no-progress gap under the 2 s threshold while total wall exceeds it, so the run
// must PASS: slow progress is not a stall.
#include "scenario.h"
#include <cstdlib>
#include <string>

extern int gameState; // main.cpp: 1 play, 2 the pause menu

namespace {
bool ArmStallThreshold(ScenarioCtx& c) {
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_SCENARIO_STALL_SECONDS", "2");
#else
    setenv("RAYLIBGAME_SCENARIO_STALL_SECONDS", "2", 1);
#endif
    const char* v = getenv("RAYLIBGAME_SCENARIO_STALL_SECONDS");
    return c.check("stall threshold armed to 2 s", v && std::string(v) == "2");
}
}

SCENARIO("harness/stall-slow") {
    s.tags = { "world", "harness" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;
    s.step("arm a 2 s stall threshold", 10.0, [](ScenarioCtx& c) { return ArmStallThreshold(c); });
    s.step("pause and resume, total wall over the threshold", 30.0, [](ScenarioCtx& c) {
        static int cycle = 0; // 0..2: paused phase; 3..5: resumed phase
        static double phaseWall = 0.0; // wall seconds since the current phase began
        static double phaseT = 0.0; // sim seconds since the current phase began
        if (phaseWall == 0.0 && phaseT == 0.0) { phaseWall = c.wall; phaseT = c.t; }
        if (cycle % 2 == 0) { // paused phase: sim frozen, wall still runs
            gameState = 2;
            if (c.wall - phaseWall >= 1.0) { // under the 2 s threshold
                gameState = 1;
                ++cycle; phaseWall = c.wall; phaseT = c.t;
            }
        } else { // resumed phase: sim advances again
            gameState = 1;
            if (c.t - phaseT >= 0.5) {
                ++cycle; phaseWall = c.wall; phaseT = c.t;
            }
        }
        if (cycle >= 6) { // 3 cycles done
            gameState = 1;
            c.check("total wall over the 2 s threshold", c.wall > 2.0);
            return true;
        }
        return false;
    });
}
