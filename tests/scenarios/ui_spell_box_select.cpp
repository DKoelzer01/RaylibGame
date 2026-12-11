// ui/spell-box-select (#2598; the spell grammar #2578): the Spells tab's canvas box select, group delete and undo, through the
// SpellTab test hooks (no real input is injected). The held staff is an inscribed copy (a fresh book holds the program),
// so the tab's draft of it is the three-node graph on one row: root token at (1,4), (14,4), (28,4); the box
// (13,3)-(40,6) captures the last two, the full-canvas box all three.
#include "scenario.h"
#include "focusbooks.h"
#include "gameui.h"
#include "hotbar.h"
#include "inventory.h"
#include "magicsight.h"
#include "player.h"
#include "playersession.h"
#include "simclock.h"
#include "spelleditor.h"
#include "spellgraph.h"
#include "spellhost.h"
#include "spelltab.h"
#include "world.h"
#include <algorithm>
#include <string>

namespace {
struct St {
    int frames0 = 0, phase = 0;
    uint32_t book = 0;
    double t0 = 0.0;
} S;

int HeldCell() { return Inventory::kGrid + LocalSession().hotbar.selected; }
void FillPool() { MagicPlayerState& m = LocalSession().magic; m.poolMax = 100.0f; m.pool = 100.0f; }
bool IsSet(const std::vector<int>& v, int n) { return std::find(v.begin(), v.end(), n) != v.end(); }
}

SCENARIO("ui/spell-box-select") {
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
        // a fresh book whose slot 0 holds the three-node program: CurrentDraft rebuilds a draft from Focus_Program when
        // its inscribed text differs, so a plain copy (book 0, program "") would replace the draft with an empty graph
        const uint32_t book = FocusBooks_New();
        FocusBooks_Set(book, 0, "g1/rt@1_4,to@14_4,bu@28_4/0.0-1,1.0-2");
        SpellEditor_ClearDrafts();
        LocalSession().inventory.grid()[HeldCell()] = InvSlot{ "staff", 100, 0.0f, Focus_Record(book) };
        S.book = Focus_BookId(Focus_Record(book));
        FillPool();
        // the draft exists before the tab reads it: root token (1,4), (14,4), (28,4) on one row
        SpellEditor_Draft("staff", 0, 0, "g1/rt@1_4,to@14_4,bu@28_4/0.0-1,1.0-2");
        return true;
    });
    s.step("the tab opens on the draft", 10.0, [](ScenarioCtx& c) {
        if (S.phase == 0) { S.frames0 = SpellTab_TestFrames(); GameUI_ShowTab("Spells"); S.phase = 1; return false; }
        c.waitingFor("the tab to draw 5 frames");
        if (SpellTab_TestFrames() < S.frames0 + 5) return false;
        c.check("the game window is open", GameUI_InventoryOpen());
        c.check("on the Spells screen", GameUI_Screen() == GameScreen::Spells);
        if (!c.check("the held staff is selected", SpellTab_TestSelect("staff", (uint32_t)S.book, 0))) { c.fail("no slot"); return true; }
        SpellGraph* g = SpellTab_TestGraph();
        if (!c.check("a draft to edit", g != nullptr)) { c.fail("no draft"); return true; }
        c.eq("the draft holds three nodes", (int)g->nodes.size(), 3);
        S.phase = 0;
        return true;
    });
    s.step("box select, group delete and undo", 10.0, [](ScenarioCtx& c) {
        SpellTab_TestBox(13, 3, 40, 6);
        std::vector<int> sel = SpellTab_TestSelectedNodes();
        c.eq("the box around (14,4) and (28,4) selects 2 nodes", (int)sel.size(), 2);
        c.check("the box selects nodes 1 and 2", IsSet(sel, 1) && IsSet(sel, 2), "size " + std::to_string(sel.size()));
        SpellTab_TestBox(0, 0, 50, 10);
        sel = SpellTab_TestSelectedNodes();
        c.eq("the full-canvas box selects 3 nodes", (int)sel.size(), 3);
        c.check("the full-canvas box selects nodes 0, 1 and 2", IsSet(sel, 0) && IsSet(sel, 1) && IsSet(sel, 2), "size " + std::to_string(sel.size()));
        if (!c.check("group delete removes the selection", SpellTab_TestDeleteSelection())) { c.fail("delete refused"); return true; }
        c.eq("the draft keeps the root node", (int)SpellTab_TestGraph()->nodes.size(), 1);
        if (!c.check("undo restores the selection", SpellTab_TestUndo())) { c.fail("undo refused"); return true; }
        c.eq("undo brings back three nodes", (int)SpellTab_TestGraph()->nodes.size(), 3);
        SpellTab_TestBox(13, 3, 40, 6);
        S.t0 = c.T;
        return true;
    });
    s.step("the highlighted pair is captured", 5.0, [](ScenarioCtx& c) {
        // hold the step so the canvas draws a frame with the highlighted pair before the grab
        if (c.T - S.t0 < 2.0) return false;
        c.grab("spell-box-select");
        return true;
    });
}
