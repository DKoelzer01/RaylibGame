// ui/s0-menu (#6067): the two places that set a world's water, for the eye: the New World screen, the Load page's row and
// its confirmation. Hidden until the go: the scenario sets RAYLIBGAME_S0_MENU=1 itself and fails if the rows are still
// hidden. A scratch save is made and removed.
#include "scenario.h"
#include "menus.h"
#include "newworld.h"
#include "s0world.h"
#include "world.h"
#include <cstdio>
#include <filesystem>

extern int gameState; // main.cpp: 0 the main menu, 3 the New World screen

namespace {
const char* const kName = "zz s0 menu";
const char* const kLongName = "zz s0 menu with the longest name allowed"; // 40 characters: the row has to widen for it
std::string SavePath(const char* name = kName) { return std::string("saves/") + name + ".sav"; }
struct St { long at = -1; } st;
bool Settled(ScenarioCtx& c, long frames) {
    if (st.at < 0) st.at = c.frame;
    if (c.frame - st.at < frames) return false;
    st.at = -1;
    return true;
}
}

SCENARIO("ui/s0-menu") {
    s.tags = { "ui", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.needsWorld = false;
    s.needsRender = true;
    s.args = { "--window", "1920", "1080" }; // the menus are laid out for 1080p
    s.env = { { "RAYLIBGAME_S0_MENU", "1" } };
    s.timeout = 120.0;
    s.step("leave the world", 30.0, [](ScenarioCtx& c) {
        if (!s0world::MenuShown()) { c.fail("the water rows are hidden (RAYLIBGAME_S0_MENU)"); return true; }
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !c.body || !WorldIdle()) return false;
        gMenuRequest = MenuResult{}; gMenuRequest.action = MenuAction::SaveAndQuit;
        return true;
    });
    s.step("the New World screen", 60.0, [](ScenarioCtx& c) {
        static bool asked = false;
        if (gameState == 0 && !asked) { if (!c.body) { asked = true; gMenuRequest = MenuResult{}; gMenuRequest.action = MenuAction::NewGame; } return false; }
        if (gameState != 3 || !Settled(c, 90)) return false; // the preview builds
        c.shot("new-world", 100.0);
        gameState = 0;
        std::error_code ec;
        std::filesystem::create_directories("saves", ec);
        for (const char* n : { kName, kLongName })
            if (FILE* f = fopen(SavePath(n).c_str(), "w")) { fputs("RAYLIBGAME_SAVE 13\nwater_s0 1\n", f); fclose(f); }
        Menu_TestLoadPage("");
        return true;
    });
    s.step("the Load page's row", 30.0, [](ScenarioCtx& c) {
        if (!Settled(c, 10)) return false;
        c.shot("load-page", 100.0);
        Menu_TestLoadPage(kName);
        return true;
    });
    s.step("its confirmation", 30.0, [](ScenarioCtx& c) {
        if (!Settled(c, 10)) return false;
        c.shot("load-confirm", 100.0);
        std::error_code ec;
        for (const char* n : { kName, kLongName }) std::filesystem::remove(SavePath(n), ec);
        return true;
    });
}
