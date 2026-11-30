// magic/burden-shade (#2496): with RAYLIBGAME_MAGIC on, in the sandbox, the player's burden is set to 90 (Overburdened). The
// shade is announced first and comes kShadeWarn s later, on the ground kShadeDist m away (the camera turns to it for a shot).
// Killed, it leaves Rot essence; the same in-game day no second one comes. The leash (it fades when its player gets away) and
// the quiet rules are unit tests (BurdenShade.*).
#include "scenario.h"
#include "animals.h"
#include "burdensymptoms.h"
#include "inventory.h"
#include "player.h"
#include "playersession.h"
#include "world.h"
#include <filesystem>
#include <raymath.h>

namespace {
double setAt = 0.0;    // c.T when the burden was raised
double cameAt = -1.0;  // c.T when the shade came
int rotBefore = 0;
}

SCENARIO("magic/burden-shade") {
    s.tags = { "magic", "creatures", "visual" }; // (visual: it takes a shot, so not on the null-GL shards; the GPU runner runs it)
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("Overburdened", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play, an idle world, on the ground");
        player.flyMode = false; // (a scenario starts the player flying over the start)
        if (c.T < 2.0 || !WorldIdle() || !player.grounded) return false;
        c.check("no shade before the burden", BurdenSymptoms_ShadeId() == 0);
        LocalSession().magic.burden = 90.0f;
        setAt = c.T;
        rotBefore = (int)inventory.count("essence_rot");
        return true;
    });
    s.step("announced, then it comes", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("the shade");
        if (BurdenSymptoms_ShadeId() == 0) return false;
        cameAt = c.T;
        c.gt("seconds from Overburdened to the shade (announced first)", cameAt - setAt, kShadeWarn - 0.5);
        const int i = Animals_FindNet(BurdenSymptoms_ShadeId());
        if (!c.check("the shade is an animal", i >= 0)) return true;
        c.check("it is a shade", Animals_SpeciesOf(i).first == "shade");
        const float d = Animals_DistanceToPlayer(BurdenSymptoms_ShadeId());
        c.gt("its distance to the player (m)", d, kShadeDist - 6.0);
        c.lt("its distance to the player (m) ", d, kShadeDist + 6.0);
        return true;
    });
    s.step("look at it", 10.0, [](ScenarioCtx& c) { // the player's own view, turned to it
        const int i = Animals_FindNet(BurdenSymptoms_ShadeId());
        if (i < 0) { c.fail("the shade went before the shot"); return true; }
        const Vector3 at = Animals_Position(i), up = Vector3Normalize(at);
        const Vector3 eye = Vector3Add(c.body->toLocalOf(player.position, c.world.renderOrigin), Vector3Scale(up, 1.6f));
        player.forward = c.body->dirToWorld(Vector3Normalize(Vector3Subtract(Vector3Add(at, Vector3Scale(up, 0.9f)), eye)));
        if (c.t < 1.5) return false;
        // (#2624) The shot is a picture kept for review (100 %: no pixel gate). The Linux runner runs this scenario
        // (tag:creatures) but has no baseline store, so recording the first baseline there would fail: skip it, noted.
        std::error_code ec;
        if (std::filesystem::is_directory(Scenario_BaselineDir(), ec)) c.shot("burden_shade", 100.0);
        else c.note("no baseline store at " + Scenario_BaselineDir() + ": no shot");
        return true;
    });
    s.step("killed, it leaves Rot essence", 10.0, [](ScenarioCtx& c) {
        const int i = Animals_FindNet(BurdenSymptoms_ShadeId());
        if (!c.check("the shade is still there", i >= 0)) return true;
        c.check("a heavy hit fells it (weak)", Animals_Hit(i, 50.0f));
        c.gt("Rot essence gained", (int)inventory.count("essence_rot") - rotBefore, 0.5);
        return true;
    });
    s.step("no second shade the same day", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("10 s at burden 90 after the kill");
        if (Animals_FindNet(BurdenSymptoms_ShadeId()) >= 0) { c.fail("a second shade came the same day"); return true; }
        if (c.t < 10.0) return false;
        c.check("none came in 10 s at burden 90", Animals_FindNet(BurdenSymptoms_ShadeId()) < 0);
        return true;
    });
}
