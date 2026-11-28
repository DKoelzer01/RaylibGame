// harness/exit-code (#2137): a single-name `--scenario NAME` run exits non-zero when its verdict is not PASS; it exited 0
// on a FAIL, so a session checking one scenario by hand read a failure as a pass. One check, which fails on purpose when
// RAYLIBGAME_SCENARIO_SELFTEST_FAIL is on: tools/ci/nogl_scenarios.sh runs it that way and wants exit 1 (and exit 0
// without the switch, as every tag run does).
#include "scenario.h"
#include "envflag.h"

SCENARIO("harness/exit-code") {
    s.tags = { "world", "harness" };
    s.world = ScenarioWorld::Sandbox;
    s.step("one check, failed on purpose by RAYLIBGAME_SCENARIO_SELFTEST_FAIL", 10.0, [](ScenarioCtx& c) {
        if (c.T < 0.5) return false;
        const bool fail = EnvFlag("RAYLIBGAME_SCENARIO_SELFTEST_FAIL");
        c.check("the self-test switch is off", !fail, fail ? "RAYLIBGAME_SCENARIO_SELFTEST_FAIL is on: this check fails on purpose" : "");
        return true;
    });
}
