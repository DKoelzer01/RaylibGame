// magic/focus-book-sweep (#2922 end-to-end): books survive save/load when referenced, orphan books are swept.
#include "scenario.h"
#include "combat.h"
#include "focusbooks.h"
#include "hotbar.h"
#include "inventory.h"
#include "player.h"
#include "playersession.h"
#include "spellgraph.h"
#include "spellhost.h"
#include "world.h"
#include <string>

namespace {
const char* kProgram = "g1/rt,bo,bu/0.0-1,1.0-2";
}

static uint32_t K = 0, P = 0, D = 0;

SCENARIO("magic/focus-book-sweep") {
    s.tags = { "magic", "factory" };
    s.world = ScenarioWorld::Sandbox;
    s.env = { { "RAYLIBGAME_MAGIC", "1" }, { "RAYLIBGAME_MAGIC_ALL", "1" } };
    s.timeout = 180.0;

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        SpellHost_EnsureTables(); // the token table the parser checks the root against
        FocusBooks_Clear();
        SpellGraph g;
        std::string err;
        if (!c.check("the program parses", SpellGraph_Parse(kProgram, g, &err), err)) { c.fail("bad program"); return true; }
        const std::string canon = SpellGraph_Text(g);
        K = FocusBooks_New(); P = FocusBooks_New(); D = FocusBooks_New();
        c.check("the books take the program", FocusBooks_Set(K, 0, canon) && FocusBooks_Set(P, 0, canon) && FocusBooks_Set(D, 0, canon));
        PlayerSession& ses = LocalSession();
        ses.inventory.grid()[Inventory::kGrid + ses.hotbar.selected] = InvSlot{ "staff", 100, 0.0f, Focus_Record(K) };
        if (!Combat_DropFor(c.body->name, c.body->toLocalD(player.position), InvSlot{ "staff", 100, 0.0f, Focus_Record(P) }, std::string())) c.fail("the pile did not drop");
        return true;
    });

    s.step("save, load, save, load", 90.0, [](ScenarioCtx& c) {
        if (!c.check("the first save", SaveWorld(c.world))) return true;
        if (!c.check("the first load", LoadWorldSave(c.world), LastLoadError())) return true;
        if (!c.check("the second save", SaveWorld(c.world))) return true;
        return c.check("the second load", LoadWorldSave(c.world), LastLoadError());
    });

    s.step("checks", 5.0, [](ScenarioCtx& c) {
        c.check("K (the staff in the inventory) is still a book", FocusBooks_Has(K));
        c.check("P (the dropped pile) is still a book", FocusBooks_Has(P));
        c.check("D (named nowhere) was dropped", !FocusBooks_Has(D));
        return true;
    });
}
