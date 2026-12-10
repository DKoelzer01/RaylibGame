// ui/spell-keyboard (#2917): the Spells tab canvas's arrow keys through the SpellTab test hooks (no real input is
// injected): arrows walk the selection node to node (nothing selected: the root), Ctrl+arrows nudge it one cell, undo
// takes the nudge back. The held staff's draft is the three-node row of ui/spell-box-select: (1,4), (14,4), (28,4).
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
#include <string>
#include <vector>

namespace {
struct St {
    int frames0 = 0, phase = 0;
    uint32_t book = 0;
    double t0 = 0.0;
} S;

int HeldCell() { return Inventory::kGrid + LocalSession().hotbar.selected; }
void FillPool() { MagicPlayerState& m = LocalSession().magic; m.poolMax = 100.0f; m.pool = 100.0f; }
int Selected() { const std::vector<int> v = SpellTab_TestSelectedNodes(); return v.size() == 1 ? v[0] : -1; }
}

SCENARIO("ui/spell-keyboard") {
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
    s.step("the tab opens on the draft", 10.0, [](ScenarioCtx& c) {
        if (S.phase == 0) { S.frames0 = SpellTab_TestFrames(); GameUI_ShowTab("Spells"); S.phase = 1; return false; }
        c.waitingFor("the tab to draw 5 frames");
        if (SpellTab_TestFrames() < S.frames0 + 5) return false;
        c.check("on the Spells screen", GameUI_Screen() == GameScreen::Spells);
        if (!c.check("the held staff is selected", SpellTab_TestSelect("staff", (uint32_t)S.book, 0))) { c.fail("no slot"); return true; }
        SpellGraph* g = SpellTab_TestGraph();
        if (!c.check("a draft to edit", g != nullptr)) { c.fail("no draft"); return true; }
        c.eq("the draft holds three nodes", (int)g->nodes.size(), 3);
        S.phase = 0;
        return true;
    });
    s.step("arrows walk, Ctrl+arrow nudges, undo takes it back", 10.0, [](ScenarioCtx& c) {
        c.check("right with nothing selected: no graph change", !SpellTab_TestArrow(1, 0, false));
        c.eq("right with nothing selected picks the root", Selected(), 0);
        SpellTab_TestArrow(1, 0, false);
        c.eq("right again: node 1 at (14,4)", Selected(), 1);
        SpellTab_TestArrow(1, 0, false);
        c.eq("right again: node 2 at (28,4)", Selected(), 2);
        SpellTab_TestArrow(-1, 0, false);
        c.eq("left: back to node 1", Selected(), 1);
        c.eq("up from node 1: nothing there, the selection stays", (SpellTab_TestArrow(0, -1, false), Selected()), 1);
        if (!c.check("Ctrl+down nudges node 1", SpellTab_TestArrow(0, 1, true))) { c.fail("nudge refused"); return true; }
        c.eq("node 1 is one cell lower", SpellTab_TestGraph()->nodes[1].y, 5);
        c.eq("node 1 kept its column", SpellTab_TestGraph()->nodes[1].x, 14);
        if (!c.check("undo", SpellTab_TestUndo())) { c.fail("undo refused"); return true; }
        c.eq("undo puts node 1 back on row 4", SpellTab_TestGraph()->nodes[1].y, 4);
        SpellTab_TestArrow(1, 0, false); // leave node 2 selected for the capture
        S.t0 = c.T;
        return true;
    });
    s.step("the selected node is captured", 5.0, [](ScenarioCtx& c) {
        if (c.T - S.t0 < 2.0) return false;
        c.grab("spell-keyboard");
        return true;
    });
}
