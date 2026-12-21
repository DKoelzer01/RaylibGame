// ui/settings-rows-fit (#2955): every Settings tab's rows end at or above Back in both menus - the same check
// --shot-settings does, headless via Menu_TestSettings/Menu_SettingsLayout; 3 drawn frames settle the rows.
#include "scenario.h"
#include "menus.h"
#include "world.h"

extern int gameState; // main.cpp: 1 play, 2 the pause menu

namespace {
struct St { int tab = 0; long settle = -1; } st;
const char* const kTabs[] = { "graphics", "controls", "keys", "audio", "gameplay", "interface" };

void CheckFit(const char* menu, ScenarioCtx& c) {
    float bottom = 0.0f; Rectangle back{};
    Menu_SettingsLayout(bottom, back);
    c.check(TextFormat("%s %s: rows end at or above Back", menu, kTabs[st.tab]),
            bottom > 0.0f && back.height > 0.0f && bottom <= back.y && back.y >= 0.0f && back.y + back.height <= (float)GetScreenHeight(),
            TextFormat("rows end at %.0f, Back at %.0f-%.0f (screen %d)", bottom, back.y, back.y + back.height, GetScreenHeight()));
}
}

SCENARIO("ui/settings-rows-fit") {
    s.tags = { "world", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.lod = 1.5;
    s.needsWorld = false; // the main-menu phase runs with no world
    s.timeout = 120.0;
    s.step("an idle world", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && c.body && WorldIdle();
    });
    s.step("pause menu: rows end at or above Back", 40.0, [](ScenarioCtx& c) {
        gameState = 2;
        if (st.settle < 0) { Menu_TestSettings(st.tab, true); st.settle = c.frame; return false; }
        if (c.frame - st.settle < 3) return false;
        CheckFit("pause", c);
        if (++st.tab < 6) { st.settle = -1; return false; }
        st.tab = 0; st.settle = -1;
        gMenuRequest = MenuResult{}; gMenuRequest.action = MenuAction::SaveAndQuit;
        return true;
    });
    s.step("back at the main menu", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("Save & Quit to unload the world");
        return gameState == 0 && !c.body;
    });
    s.step("main menu: rows end at or above Back", 40.0, [](ScenarioCtx& c) {
        if (st.settle < 0) { Menu_TestSettings(st.tab, false); st.settle = c.frame; return false; }
        if (c.frame - st.settle < 3) return false;
        CheckFit("main", c);
        if (++st.tab < 6) { st.settle = -1; return false; }
        return true;
    });
}
