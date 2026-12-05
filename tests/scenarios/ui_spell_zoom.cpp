// ui/spell-zoom (#3032): the Spells tab canvas's wheel through the SpellTab test hooks (no real input is injected): it opens
// at 80% zoom; the wheel zooms about the canvas centre (the cell there stays put), Shift+wheel pans sideways and
// Ctrl+wheel up and down. The held staff's draft is the three-node row of ui/spell-keyboard: (1,4), (14,4), (28,4).
// Grabs: "spell-zoom-out" (two notches out: the whole row fits), "spell-zoom-in" (back in, past the default).
#include "scenario.h"
#include "focusbooks.h"
#include "gameui.h"
#include "hotbar.h"
#include "inventory.h"
#include "magicsight.h"
#include "player.h"
#include "playersession.h"
#include "spelleditor.h"
#include "spellgraph.h"
#include "spellhost.h"
#include "spelltab.h"
#include "world.h"
#include <cmath>
#include <string>

namespace {
struct St {
    int frames0 = 0, phase = 0;
    uint32_t book = 0;
    double t0 = 0.0;
} S;

int HeldCell() { return Inventory::kGrid + LocalSession().hotbar.selected; }
void FillPool() { MagicPlayerState& m = LocalSession().magic; m.poolMax = 100.0f; m.pool = 100.0f; }
}

SCENARIO("ui/spell-zoom") {
    s.tags = { "world", "ui", "magic" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" }, { "RAYLIBGAME_MAGIC_ALL", "1" } };
    s.timeout = 120.0;

    s.step("settle, a staff in the hand and a draft of three nodes", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        SpellHost_EnsureTables();
        SpellHost_Reset();
        const uint32_t book = FocusBooks_New();
        FocusBooks_Set(book, 0, "g1/rt@1_4,to@14_4,bu@28_4/0.0-1,1.0-2");
        SpellEditor_ClearDrafts();
        LocalSession().inventory.grid()[HeldCell()] = InvSlot{ "staff", 100, 0.0f, Focus_Record(book) };
        S.book = Focus_BookId(Focus_Record(book));
        FillPool();
        SpellEditor_Draft("staff", 0, 0, "g1/rt@1_4,to@14_4,bu@28_4/0.0-1,1.0-2");
        return true;
    });
    s.step("the tab opens on the draft at 80%", 10.0, [](ScenarioCtx& c) {
        if (S.phase == 0) { S.frames0 = SpellTab_TestFrames(); GameUI_ShowTab("Spells"); S.phase = 1; return false; }
        c.waitingFor("the tab to draw 5 frames");
        if (SpellTab_TestFrames() < S.frames0 + 5) return false;
        c.check("on the Spells screen", GameUI_Screen() == GameScreen::Spells);
        if (!c.check("the held staff is selected", SpellTab_TestSelect("staff", (uint32_t)S.book, 0))) { c.fail("no slot"); return true; }
        float z, x, y;
        SpellTab_TestView(z, x, y);
        c.near("the canvas opens at 80%", z, 0.8, 1e-4);
        S.phase = 0;
        return true;
    });
    s.step("two notches out: smaller, the centre cell kept", 10.0, [](ScenarioCtx& c) {
        if (S.phase == 0) {
            float z0, x0, y0, z, x, y;
            SpellTab_TestView(z0, x0, y0);
            SpellTab_TestWheel(-1.0f, false, false);
            SpellTab_TestWheel(-1.0f, false, false);
            SpellTab_TestView(z, x, y);
            c.check("zoomed out", z < z0 * 0.8f);
            c.check("the view's top left moved up and left (the centre stays)", x < x0 && y < y0);
            S.phase = 1; S.t0 = c.T;
            return false;
        }
        if (c.T - S.t0 < 1.0) return false;
        c.grab("spell-zoom-out");
        S.phase = 0;
        return true;
    });
    s.step("Shift+wheel pans sideways, Ctrl+wheel up and down, the zoom kept", 10.0, [](ScenarioCtx& c) {
        float z0, x0, y0, z, x, y;
        SpellTab_TestView(z0, x0, y0);
        SpellTab_TestWheel(-1.0f, true, false);
        SpellTab_TestView(z, x, y);
        c.near("Shift+wheel down: 3 cells right", x - x0, 3.0, 1e-3);
        c.near("Shift+wheel: no vertical pan", y - y0, 0.0, 1e-3);
        SpellTab_TestWheel(1.0f, false, true);
        SpellTab_TestView(z, x, y);
        c.near("Ctrl+wheel up: 3 cells up", y - y0, -3.0, 1e-3);
        c.near("the zoom is kept", z, z0, 1e-4);
        SpellTab_TestWheel(1.0f, true, false);  // back
        SpellTab_TestWheel(-1.0f, false, true);
        return true;
    });
    s.step("four notches in: past the default", 10.0, [](ScenarioCtx& c) {
        if (S.phase == 0) {
            for (int i = 0; i < 4; ++i) SpellTab_TestWheel(1.0f, false, false);
            float z, x, y;
            SpellTab_TestView(z, x, y);
            c.check("zoomed in past 80%", z > 0.85f);
            S.phase = 1; S.t0 = c.T;
            return false;
        }
        if (c.T - S.t0 < 1.0) return false;
        c.grab("spell-zoom-in");
        return true;
    });
}
