// harness/stall-detect (#6431): the stall detector ends a run FAIL/STALLED when no progress lasts
// >= StallThreshold() wall seconds. This arms a 2 s threshold, then freezes the sim by pausing
// (gameState 2): SimTime() stops advancing while Scenario_Frame keeps running, so the run must
// end STALLED within a few wall seconds, naming this step and the waiting string.
// Local-only: it intentionally ends FAIL, so it must never run in a tag CI step.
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

SCENARIO("harness/stall-detect") {
    s.tags = { "local", "harness" }; // local-only: intentionally ends FAIL
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 30.0; // wall backstop 120 s (timeout x WallFactor), well above the 2 s stall threshold
    s.step("arm a 2 s stall threshold", 10.0, [](ScenarioCtx& c) { return ArmStallThreshold(c); });
    s.step("freeze the sim and wait", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("the sim to advance while paused");
        gameState = 2; // pause: SimClock_BeginFrame gets 0.0, so SimTime() freezes while Scenario_Frame keeps running
        return false; // never done: the stall detector must end the run STALLED
    });
}
