// ui/hud-widget-toggles (#575): the minimap hides with the Interface tab's toggle, and its caption (gated on
// Nav_MinimapShown()) goes with it. All four widget settings off for 0.5 s: nothing draws, no crash.
#include "scenario.h"
#include "inventory.h"
#include "menus.h"
#include "navigation.h"
#include "player.h"
#include "world.h"

SCENARIO("ui/hud-widget-toggles") {
    s.tags = { "world", "ui" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day", "--record-hud", "1" };
    s.timeout = 60.0;
    s.step("settle on the ground", 40.0, [](ScenarioCtx& c) {
        player.flyMode = false;
        c.waitingFor("grounded and an idle world");
        return c.T >= 1.0 && player.grounded && WorldIdle();
    });
    s.step("the minimap draws with a map", 10.0, [](ScenarioCtx& c) {
        inventory.add("map", 1);
        c.waitingFor("Nav_MinimapShown()");
        return Nav_MinimapShown();
    });
    s.step("minimap off", 3.0, [](ScenarioCtx& c) {
        settings.showMinimap = false;
        c.waitingFor("0.6 s with the setting off");
        if (c.t < 0.6) return false;
        const bool off = !Nav_MinimapShown();
        settings.showMinimap = true;
        return c.check("the minimap stops drawing (its caption goes with it)", off);
    });
    s.step("minimap on again", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("the minimap to draw again");
        if (c.t < 1.5) return false;
        return c.check("Nav_MinimapShown() is true again", Nav_MinimapShown());
    });
    s.step("all four widgets off", 3.0, [](ScenarioCtx& c) {
        settings.showHotbar = settings.showVitals = settings.showMinimap = settings.showToasts = false;
        c.waitingFor("0.5 s with all four off");
        if (c.t < 0.5) return false;
        settings.showHotbar = settings.showVitals = settings.showMinimap = settings.showToasts = true;
        return true;
    });
}
