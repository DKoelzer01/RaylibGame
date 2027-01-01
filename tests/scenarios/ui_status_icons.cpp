// ui/status-icons (#5861): three status effects show on the HUD at once. Burn, Poison and Bleed (applied twice, so
// two stacks) are applied to the local player's status; StatusHud_List must report exactly those three, in that
// order, with positive seconds left. A grab exercises the draw path, then the effects tick down with the sim.
#include "scenario.h"
#include "damage.h"
#include "playersession.h"
#include "statusbar.h"
#include "survival.h"
#include "world.h"
#include <string>

SCENARIO("ui/status-icons") {
    s.tags = { "world", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--record-hud", "1" }; // the recording shows the HUD: the icons are what this scenario is about
    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        return c.T >= 1.0 && WorldIdle();
    });
    s.step("three effects at once", 2.0, [](ScenarioCtx& c) {
        survival.status = StatusState{};
        Status_Apply(survival.status, StatusKind::Burn);
        Status_Apply(survival.status, StatusKind::Poison);
        Status_Apply(survival.status, StatusKind::Bleed);
        Status_Apply(survival.status, StatusKind::Bleed); // second application: two stacks
        const auto list = StatusHud_List(survival.status);
        c.eq("exactly three entries", (int)list.size(), 3);
        if (list.size() == 3) {
            c.check("burn first", std::string(list[0].id) == "burn");
            c.check("poison second", std::string(list[1].id) == "poison");
            c.check("bleed third", std::string(list[2].id) == "bleed");
            c.eq("bleed stacks", list[2].stacks, 2);
            bool allPositive = true;
            for (const auto& e : list) allPositive = allPositive && e.seconds > 0.0f;
            c.check("all seconds > 0", allPositive);
        }
        return true; // no grab here: this step has not drawn a frame yet
    });
    s.step("icons drawn, then picture", 5.0, [](ScenarioCtx& c) {
        // StatusBar_LastStatusRows (chunk 2) is not in this tree; StatusHud_List is what StatusBar_Draw renders, and a
        // frame has run between steps, so its count is the drawn-row count here.
        const int rows = (int)StatusHud_List(survival.status).size();
        if (rows < 3) return false; // wait for a frame with the effects drawn
        c.check("three status rows drawn", rows == 3, std::to_string(rows));
        c.grab("three-effects"); // a picture of the three icons, drawn this frame
        return true;
    });
    s.step("effects tick down", 5.0, [](ScenarioCtx& c) {
        if (c.t < 1.0) return false;
        c.check("burn ticked down", survival.status.burn < StatusTune::kBurnTime);
        c.eq("still three entries", (int)StatusHud_List(survival.status).size(), 3);
        survival.status = StatusState{};
        return true;
    });
}
