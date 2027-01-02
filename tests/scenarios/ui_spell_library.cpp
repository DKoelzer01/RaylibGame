// ui/spell-library (#2920; the spell grammar #2578): the Spells tab's "Mine" and "Team" tabs, offline (the lists are edited
// directly; a joined client's messages are magic/spellbook-team's). RAYLIBGAME_MAGIC=1 shows the Spells tab.
//   A: the starter (slot 1's draft) is kept in the own library and in the team spellbook under one name each; an empty draft
//      and a blank name are not kept. The "Mine" tab lists one row.
//   B: the kept spell is loaded into empty slot 2's draft: the draft holds its text, nothing is inscribed, undo empties it.
//   C: the "Team" tab lists the team spellbook's row, with the player as its author.
//   E: inserting the kept spell into slot 2's draft holds its text (3 nodes) and can be inscribed; undo returns it to Cast alone.
//   D: both are removed: the lists and the tab's rows are empty.
// The mouse (the tabs, the name field, the row's click and x) is not driven: the calls are the buttons' actions.
#include "scenario.h"
#include "gameui.h"
#include "hotbar.h"
#include "inventory.h"
#include "menus.h"
#include "playerrecord.h"
#include "playersession.h"
#include "researchtab.h"
#include "spelleditor.h"
#include "spellhost.h"
#include "spelllibrary.h"
#include "spelltab.h"
#include "world.h"
#include <string>

namespace {
struct St {
    int frames0 = 0, phase = 0, ePhase = 0;
    std::string kept; // slot 1's draft (the starter, laid out by the editor)
} S;

// Switches the right column's tab, then waits for it to be drawn.
bool Drawn(ScenarioCtx& c, int pane) {
    if (S.phase == 0) { SpellTab_TestShowPane(pane); S.frames0 = SpellTab_TestFrames(); S.phase = 1; return false; }
    c.waitingFor("the tab to draw 5 frames");
    if (SpellTab_TestFrames() < S.frames0 + 5) return false;
    S.phase = 0;
    return true;
}
}

SCENARIO("ui/spell-library") {
    s.tags = { "world", "ui", "magic" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 120.0;

    s.step("settle, a plain wand in the hand, the Spells tab", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (S.phase == 0) {
            if (c.T < 1.0 || !WorldIdle()) return false;
            SpellHost_EnsureTables();
            SpellHost_Reset();
            SpellEditor_ClearDrafts();
            SpellLibrary_Reset();
            LocalSession().inventory.grid()[Inventory::kGrid + LocalSession().hotbar.selected] = InvSlot{ "wand", 100, 0.0f };
            S.frames0 = SpellTab_TestFrames();
            GameUI_ShowTab("Spells");
            S.phase = 1;
            return false;
        }
        if (SpellTab_TestFrames() < S.frames0 + 5) return false;
        S.phase = 0;
        return true;
    });
    s.step("A: the starter is kept in both lists", 10.0, [](ScenarioCtx& c) {
        if (S.phase == 0) {
            c.check("A: slot 2 selected", SpellTab_TestSelect("wand", 0, 1));
            c.check("A: an empty draft is not kept", !SpellTab_TestKeep(0, "empty"));
            c.check("A: slot 1 selected", SpellTab_TestSelect("wand", 0, 0));
            S.kept = SpellEditor_ProgramText(*SpellTab_TestGraph());
            c.check("A: a blank name is not kept", !SpellTab_TestKeep(0, "  "));
            c.check("A: kept in the own library", SpellTab_TestKeep(0, "zap"));
            c.check("A: kept in the team spellbook", SpellTab_TestKeep(1, "shared"));
            const SpellLibrary& own = SpellLibrary_Personal(PlayerId_Local());
            c.eq("A: the own library holds one", (int)own.entries.size(), 1);
            c.check("A: its text is the draft's", !own.entries.empty() && own.entries[0].program == S.kept, own.entries.empty() ? "no entry" : own.entries[0].program);
        }
        if (!Drawn(c, 1)) return false;
        c.eq("A: the Mine tab lists one row", SpellTab_TestLibraryRows(), 1);
        c.grab("spell-library-mine");
        return true;
    });
    s.step("B: loading puts it in slot 2's draft", 10.0, [](ScenarioCtx& c) {
        c.check("B: slot 2 selected", SpellTab_TestSelect("wand", 0, 1));
        SpellGraph* g = SpellTab_TestGraph();
        if (!c.check("B: a draft", g != nullptr)) { c.fail("no draft"); return true; }
        c.eq("B: it opens as Cast alone", (int)g->nodes.size(), 1);
        c.check("B: an unknown name loads nothing", !SpellTab_TestLoad(0, "none"));
        c.check("B: loaded", SpellTab_TestLoad(0, "zap"));
        c.check("B: the draft holds its text", SpellEditor_ProgramText(*SpellTab_TestGraph()) == S.kept, SpellEditor_ProgramText(*SpellTab_TestGraph()));
        c.check("B: it can be inscribed (nothing inscribed yet)", SpellTab_TestCanInscribe());
        c.check("B: undo", SpellTab_TestUndo());
        c.eq("B: the draft is Cast alone again", (int)SpellTab_TestGraph()->nodes.size(), 1);
        return true;
    });
    s.step("C: the team spellbook's view", 10.0, [](ScenarioCtx& c) {
        if (!Drawn(c, 2)) return false;
        c.eq("C: the Team tab lists one row", SpellTab_TestLibraryRows(), 1);
        const SpellLibrary& team = SpellLibrary_Team(ResearchTab_Team());
        c.check("C: its author is the player", !team.entries.empty() && team.entries[0].author == settings.mpName,
                team.entries.empty() ? "no entry" : team.entries[0].author);
        c.grab("spell-library-team");
        return true;
    });
    s.step("E: inserting the kept spell into slot 2's draft", 10.0, [](ScenarioCtx& c) {
        if (S.ePhase == 0) {
            c.check("E: slot 2 selected", SpellTab_TestSelect("wand", 0, 1));
            SpellGraph* g = SpellTab_TestGraph();
            if (!c.check("E: a draft", g != nullptr)) { c.fail("no draft"); return true; }
            c.eq("E: it opens as Cast alone after step B's undo", (int)g->nodes.size(), 1);
            S.phase = 1;
            S.ePhase = 1;
            return false;
        }
        if (S.ePhase == 1) {
            if (!Drawn(c, 1)) return false;
            c.grab("spell-library-before-insert");
            c.check("E: inserted", SpellTab_TestInsert(0, "zap"));
            c.check("E: the draft holds its text", SpellEditor_ProgramText(*SpellTab_TestGraph()) == S.kept, SpellEditor_ProgramText(*SpellTab_TestGraph()));
            c.eq("E: the draft has 3 nodes", (int)SpellTab_TestGraph()->nodes.size(), 3);
            c.check("E: it can be inscribed", SpellTab_TestCanInscribe());
            S.frames0 = SpellTab_TestFrames();
            S.ePhase = 2;
            return false;
        }
        c.waitingFor("the tab to redraw 5 frames after the insert");
        if (SpellTab_TestFrames() < S.frames0 + 5) return false;
        c.grab("spell-library-after-insert");
        c.check("E: undo", SpellTab_TestUndo());
        c.eq("E: the draft is back to 1 node", (int)SpellTab_TestGraph()->nodes.size(), 1);
        c.check("E: an unknown name inserts nothing", !SpellTab_TestInsert(0, "none"));
        return true;
    });
    s.step("D: both are removed", 10.0, [](ScenarioCtx& c) {
        if (S.phase == 0) {
            c.check("D: removed from the team spellbook", SpellTab_TestRemove(1, "shared"));
            c.check("D: removed from the own library", SpellTab_TestRemove(0, "zap"));
            c.eq("D: the own library is empty", (int)SpellLibrary_Personal(PlayerId_Local()).entries.size(), 0);
            c.eq("D: the team spellbook is empty", (int)SpellLibrary_Team(ResearchTab_Team()).entries.size(), 0);
        }
        if (!Drawn(c, 2)) return false;
        c.eq("D: the Team tab lists no rows", SpellTab_TestLibraryRows(), 0);
        if (GameUI_InventoryOpen()) GameUI_ToggleInventory();
        return true;
    });
}
