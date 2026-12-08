// playtest/observe (#3097, AI playtesters #3086): PtObs_Collect fills the playtester's observation from the live game
// and PtObs_Text prints it. Home is the player's body-local start; carried logs and fibre show in INVENTORY, tier 0 and
// its tasks in TASKS, the player's place as "home" (no step taken), and a machine from the run's table in MACHINES.
#include "scenario.h"
#include "inventory.h"
#include "playersession.h"
#include "ptobserve.h"
#include "scene.h"
#include <string>

SCENARIO("playtest/observe") {
    s.tags = { "playtest", "local" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 30.0;
    s.step("the observation shows what a player could read", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        inventory.add("oak_log", 3);
        inventory.add("fibre", 2);
        PtWorldRefs refs;
        refs.home = c.body->toLocalD(LocalSession().player.position);
        refs.turn = 1;
        refs.last = "nothing yet";
        refs.machines = { { "campfire", 1 } };
        PtObs obs;
        PtObs_Collect(c.world, refs, obs);
        const std::string text = PtObs_Text(obs);
        c.note(text);
        c.check("TURN line first", text.rfind("TURN 1", 0) == 0);
        c.check("inventory lists oak_log 3", text.find("oak_log 3") != std::string::npos);
        c.check("inventory lists fibre 2", text.find("fibre 2") != std::string::npos);
        c.check("tier 0 tasks are listed", text.find("TASKS tier 0") != std::string::npos && !obs.tasks.empty());
        c.check("the player stands at home", obs.pos == "home");
        c.check("MACHINES lists the campfire", text.find("campfire") != std::string::npos);
        c.check("the text fits its cap", text.size() <= 2800);
        return true;
    });
}
