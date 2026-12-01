// visual/tome-plates (#2781): a spellcraft tome page's tooltip shows its plate, what the page gives in the spell UI's look:
// each unlocked spell part as its ink icon on a class-washed seal over parchment, a focus recipe as the focus's icon.
// The Tome tab is opened with magic found, and three pages' tooltips are shown as if hovered (TomeTab_TestHover).
// Checks: Spellcraft's plate has 2 cells (Heal, the wand), Reckoning's 3 (If hurt, Echo, If creature), Weaving's 2 (Twin,
// Repeat), and a page that unlocks a machine (The Research Table) none. Shots: tome_plate_spellcraft, tome_plate_reckoning,
// tome_plate_weaving.
#include "scenario.h"
#include "gameui.h"
#include "playersession.h"
#include "tometab.h"
#include <raylib.h>
#include <string>

namespace {
struct Plate { const char* page; int cells; const char* shot; };
const Plate kPlates[] = { { "spellcraft", 2, "tome_plate_spellcraft" }, { "reckoning", 3, "tome_plate_reckoning" },
                          { "weaving", 2, "tome_plate_weaving" }, { "research_table", 0, nullptr } };
}

SCENARIO("visual/tome-plates") {
    s.tags = { "visual", "art", "magic", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 60.0;
    s.step("open the Tome", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        LocalSession().magic.found = true;
        GameUI_ShowTab("Tome");
        return true;
    });
    for (const Plate& p : kPlates)
        s.step(std::string("the plate of ") + p.page, 5.0, [p](ScenarioCtx& c) {
            c.waitingFor("0.5 s of its tooltip");
            TomeTab_TestHover(p.page);
            if (c.t < 0.5) return false;
            c.check(std::string("the Tome is open for ") + p.page, GameUI_InventoryOpen());
            c.eq(std::string(p.page) + "'s plate cells", TomeTab_TestPlateCells(), p.cells);
            if (p.shot) c.shot(p.shot, 100.0);
            return true;
        });
    s.step("close", 2.0, [](ScenarioCtx&) {
        TomeTab_TestHover("");
        return true;
    });
}
