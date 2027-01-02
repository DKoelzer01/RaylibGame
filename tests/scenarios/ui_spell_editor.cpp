// ui/spell-editor (#2598; the spell grammar #2578, PR G): the Spells tab of the game window edits a wand's second slot and
// inscribes it. RAYLIBGAME_MAGIC=1 shows the tab; RAYLIBGAME_MAGIC_ALL=1 unlocks Power, On hit and Heal (tome pages otherwise).
//   A: the tab opens through the game window (GameUI_ShowTab("Spells"), the path the tab row and the tome's links use), draws
//      frames, selects the held wand and draws the starter's three node cards; the canvas is 24 x 12 em at least and no tab label is shortened (#2841).
//   B: slot 2 is built with the editor's model calls (the calls the mouse makes): Cast -> Power -> Touch -> Burn, and Touch's
//      event pin -> On hit -> Self -> Heal. A wire of the wrong type is refused, a loop is drawn red and blocks Inscribe.
//   C: Inscribe (the button's action). The plain wand becomes an inscribed one in the same hotbar cell; the host's book holds
//      the editor's text in slot 2 and the starter in slot 1.
//   D: the spell is cast at a hornhide held 2 m ahead: a Cast event of slot 2, the creature loses health.
// The mouse itself (dragging nodes and wires on the canvas) is not driven here: no real input is injected, and the canvas's
// hit-testing is unit-tested (SpellEditor.*). The grab shows the tab with the finished spell.
#include "scenario.h"
#include "animals.h"
#include "focusbooks.h"
#include "foci.h"
#include "gameui.h"
#include "hotbar.h"
#include "inventory.h"
#include "magicsight.h"
#include "player.h"
#include "playersession.h"
#include "simclock.h"
#include "spelldeck.h"
#include "spelleditor.h"
#include "spellgraph.h"
#include "spellhost.h"
#include "spelltab.h"
#include "spelltokens.h"
#include "world.h"
#include <raymath.h>
#include <string>

namespace {
struct St {
    int frames0 = 0, phase = 0;
    uint32_t book = 0, seq0 = 0;
    std::string text;
    uint64_t net = 0;
    Vector3 at{}, face{};
    float hp0 = 0.0f;
} S;

int HeldCell() { return Inventory::kGrid + LocalSession().hotbar.selected; }
void FillPool() { MagicPlayerState& m = LocalSession().magic; m.poolMax = 100.0f; m.pool = 100.0f; }
int Idx() { return S.net ? Animals_FindNet(S.net) : -1; }
void Hold() { const int i = Idx(); if (i >= 0) Animals_TestPin(i, S.at, S.face); }
uint32_t LastSeq() { const auto& e = SpellHost_Events(); return e.empty() ? 0u : e.back().seq; }
}

SCENARIO("ui/spell-editor") {
    s.tags = { "world", "ui", "magic" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" }, { "RAYLIBGAME_MAGIC_ALL", "1" } };
    s.timeout = 120.0;

    s.step("settle, a plain wand in the hand", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        SpellHost_EnsureTables();
        SpellHost_Reset();
        SpellEditor_ClearDrafts();
        LocalSession().inventory.grid()[HeldCell()] = InvSlot{ "wand", 100, 0.0f };
        FillPool();
        return true;
    });
    s.step("A: the Spells tab opens and draws the starter", 10.0, [](ScenarioCtx& c) {
        if (S.phase == 0) { S.frames0 = SpellTab_TestFrames(); GameUI_ShowTab("Spells"); S.phase = 1; return false; }
        c.waitingFor("the tab to draw 5 frames");
        if (SpellTab_TestFrames() < S.frames0 + 5) return false;
        c.check("A: the game window is open", GameUI_InventoryOpen());
        c.check("A: on the Spells screen", GameUI_Screen() == GameScreen::Spells);
        std::string item; uint32_t book = 9; int slot = 9;
        SpellTab_TestSelection(item, book, slot);
        c.check("A: the held wand is selected", item == "wand" && book == 0 && slot == 0, item + " book " + std::to_string(book) + " slot " + std::to_string(slot));
        c.eq("A: the starter's node cards drawn (Cast, Touch, Burn)", SpellTab_TestNodesDrawn(), 3);
        float cw = 0.0f, ch = 0.0f; SpellTab_TestCanvasEm(cw, ch);
        c.gt("A: the canvas is at least 24 em wide", cw, 24.0);
        c.gt("A: the canvas is at least 12 em tall", ch, 12.0);
        c.eq("A: no screen tab label is shortened", GameUI_TestTabsTruncated(), 0);
        { float lw = 0.0f, inner = 0.0f, row = 0.0f; SpellTab_TestLeftFit(lw, inner, row);
          c.check("A: the widest slot row fits the left column", row <= inner, "row " + std::to_string(row) + " inner " + std::to_string(inner));
          c.check("A: left width at 960x540 (avail 672, em 16) is at least 11em", SpellTab_TestLeftWidthAt(672.0f, 16.0f) >= 176.0f, std::to_string(SpellTab_TestLeftWidthAt(672.0f, 16.0f)));
          c.check("A: left width at 1920x1080 (avail 1344, em 16) is at least 11em", SpellTab_TestLeftWidthAt(1344.0f, 16.0f) >= 176.0f, std::to_string(SpellTab_TestLeftWidthAt(1344.0f, 16.0f))); }
        c.check("A: nothing to inscribe yet", !SpellTab_TestCanInscribe());
        S.phase = 0;
        return true;
    });
    s.step("B: slot 2 built with the editor's calls", 10.0, [](ScenarioCtx& c) {
        if (S.phase == 0) {
            if (!c.check("B: slot 2 selected", SpellTab_TestSelect("wand", 0, 1))) { c.fail("no slot 2"); return true; }
            SpellGraph* g = SpellTab_TestGraph();
            if (!c.check("B: a draft to edit", g != nullptr)) { c.fail("no draft"); return true; }
            c.eq("B: an empty slot opens as Cast alone", (int)g->nodes.size(), 1);
            auto add = [&](const char* id, float x, float y) { return SpellEditor_AddNode(*g, SpellTokens_Find(id), x, y); };
            const int power = add("power", 18, 6), touch = add("touch", 30, 6), burn = add("burn", 42, 3);
            const int onHit = add("on_hit", 42, 9), self = add("self", 54, 9), heal = add("heal", 66, 9);
            c.check("B: six parts added", power > 0 && touch > 0 && burn > 0 && onHit > 0 && self > 0 && heal > 0);
            c.check("B: Cast -> Power", SpellEditor_Connect(*g, 0, 0, power));
            c.check("B: Power -> Touch", SpellEditor_Connect(*g, power, 0, touch));
            c.check("B: a deliver pin does not take a trigger", SpellEditor_CanWire(*g, touch, 0, onHit) == WireCheck::WrongType);
            c.check("B: Touch delivers Burn", SpellEditor_Connect(*g, touch, 0, burn));
            c.check("B: Touch's event -> On hit", SpellEditor_Connect(*g, touch, 1, onHit));
            c.check("B: On hit -> Self", SpellEditor_Connect(*g, onHit, 0, self));
            c.check("B: unfinished (Self delivers nothing): no Inscribe", !SpellTab_TestCanInscribe());
            c.check("B: Self delivers Heal", SpellEditor_Connect(*g, self, 0, heal));
            c.check("B: Inscribe is offered", SpellTab_TestCanInscribe());
            // a loop: On hit -> Power closes one; its wires are marked and Inscribe goes away, then the wire is put back
            c.check("B: a looping wire can be drawn", SpellEditor_Connect(*g, onHit, 0, power));
            int marked = 0;
            for (const bool b : SpellEditor_CycleWires(*g)) marked += b;
            c.gt("B: the loop's wires are marked", marked, 1);
            c.check("B: a loop blocks Inscribe", !SpellTab_TestCanInscribe());
            c.check("B: On hit -> Self again (replaces the loop's wire)", SpellEditor_Connect(*g, onHit, 0, self));
            c.check("B: Inscribe is offered again", SpellTab_TestCanInscribe());
            S.text = SpellEditor_ProgramText(*g);
            c.note("B: the draft's text: " + S.text);
            S.frames0 = SpellTab_TestFrames();
            S.phase = 1;
            return false;
        }
        c.waitingFor("the tab to draw the draft");
        if (SpellTab_TestFrames() < S.frames0 + 5) return false;
        c.eq("B: seven node cards drawn", SpellTab_TestNodesDrawn(), 7);
        c.grab("spell-editor-draft");
        S.phase = 0;
        return true;
    });
    s.step("C: Inscribe writes the host's book", 10.0, [](ScenarioCtx& c) {
        if (S.phase == 0) {
            if (!c.check("C: Inscribe", SpellTab_TestInscribe())) { c.fail("the inscription was refused"); return true; }
            std::string item; int slot = 0;
            SpellTab_TestSelection(item, S.book, slot);
            c.check("C: the tab follows the wand to its book", S.book != 0 && slot == 1, "book " + std::to_string(S.book) + " slot " + std::to_string(slot));
            const InvSlot& held = LocalSession().inventory.grid()[HeldCell()];
            c.check("C: the inscribed wand is in the hand", held.id == "wand" && Focus_BookId(held.data) == S.book, held.id + " " + held.data);
            c.check("C: the book's slot 2 is the editor's text", FocusBooks_Get(S.book, 1) == S.text, FocusBooks_Get(S.book, 1));
            c.check("C: the book's slot 1 is the starter", FocusBooks_Get(S.book, 0) == SpellGraph_Text(SpellGraph_Starter()), FocusBooks_Get(S.book, 0));
            c.check("C: the host casts that text from slot 2", SpellHost_ProgramOf(&c.world, kSpellLocalCaster, 1) == S.text);
            S.frames0 = SpellTab_TestFrames();
            S.phase = 1;
            return false;
        }
        if (SpellTab_TestFrames() < S.frames0 + 3) return false;
        c.check("C: inscribed: nothing left to inscribe", !SpellTab_TestCanInscribe());
        c.grab("spell-editor-inscribed");
        if (GameUI_InventoryOpen()) GameUI_ToggleInventory();
        S.phase = 0;
        return true;
    });
    s.step("a hornhide 2 m ahead, held in place", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.3) return false;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        const Vector3 up = Vector3Normalize(feet);
        const Vector3 f = c.body->dirToLocal(player.forward);
        const Vector3 flat = Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
        S.face = Vector3Normalize(Vector3CrossProduct(flat, up));
        const Vector3 dir = Vector3Normalize(Vector3Add(feet, Vector3Scale(flat, 2.0f)));
        S.at = Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
        const int before = Animals_Count();
        Animals_Spawn(c.world, *c.body, "hornhide", S.at, 1, false, 0.01f);
        if (!c.check("a hornhide spawned", Animals_Count() > before)) { c.fail("no hornhide"); return true; }
        S.net = Animals_NetId(Animals_Count() - 1);
        Hold();
        return true;
    });
    s.step("D: the inscribed spell casts", 15.0, [](ScenarioCtx& c) {
        Hold();
        if (S.phase == 0) {
            FillPool();
            MagicSight_SetCastSlot(1);
            S.hp0 = Animals_HealthOf(Idx());
            S.seq0 = LastSeq();
            const SpellCastAnswer a = SpellHost_Request(c.world, SimTick(), kSpellLocalCaster, 1, S.net);
            if (!c.check("D: the request is accepted", a.reason == DeckReason::None, "reason " + std::to_string((int)a.reason))) { c.fail("not accepted"); return true; }
            S.phase = 1;
            return false;
        }
        c.waitingFor("the Cast event");
        for (const SpellHostEvent& e : SpellHost_Events()) {
            if (e.seq <= S.seq0 || e.caster != kSpellLocalCaster || e.refund) continue;
            c.check("D: a Cast event", e.outcome == SpellCastOutcome::Cast, "outcome " + std::to_string((int)e.outcome));
            c.gt("D: mana spent", e.spent, 12.0);
            const int i = Idx();
            if (!c.check("D: the hornhide is still there", i >= 0)) return true;
            c.gt("D: the hornhide lost health (Burn with Power)", S.hp0 - Animals_HealthOf(i), 12.0 - 1e-3);
            c.note("D: spent " + std::to_string(e.spent) + ", creature health lost " + std::to_string(S.hp0 - Animals_HealthOf(i)));
            c.grab("spell-hud");
            return true;
        }
        return false;
    });
}
