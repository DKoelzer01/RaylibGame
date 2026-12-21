// civ/trader-barter (#3781, trader v0 part 3): the caravan's barter logic end to end in a sandbox world. The player sells eggs and
// buys stone through the barter panel's functions (BarterUI_Sell / BarterUI_Buy): inventory, copper ledger, caravan stock and the
// trade counter all move; then the caravan's save text, written and read back mid-visit, keeps the visit, the stock and the counter.
// The panel's drawing is not checked here.
#include "scenario.h"
#include "barterui.h"
#include "caravan.h"
#include "inventory.h"
#include "world.h"
#include <cstdio>

SCENARIO("civ/trader-barter") {
    s.tags = { "world", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.lod = 1.5;
    s.step("a visit is up and the player trades eggs for stone", 5.0, [](ScenarioCtx& c) {
        inventory.remove("egg", inventory.count("egg")); inventory.remove("stone", inventory.count("stone"));
        Caravan_Reset();
        BarterUI_ResetForTests();
        const double now = WorldTime();
        Caravan_SetVisitForTests(now - 5.0, now + 300.0, 7, now + 4000.0);
        Caravan_SetStandForTests(1234, DVec3{ 1.0, 2.0, 3.0 });
        c.check("the visit is active", Caravan_VisitActive());
        inventory.add("egg", 5);
        c.check("selling 4 eggs works", BarterUI_Sell("egg", 4), BarterUI_LastReason());
        c.check("the eggs left the inventory", inventory.count("egg") == 1);
        c.check("the caravan holds 20 eggs", Caravan_StockOf("egg") == 20);
        c.check("the ledger got 24 copper", BarterUI_Copper() == 24, std::to_string(BarterUI_Copper()));
        c.check("buying 5 stone works", BarterUI_Buy("stone", 5), BarterUI_LastReason());
        c.check("the stone is in the inventory", inventory.count("stone") == 5);
        c.check("the caravan holds 15 stone", Caravan_StockOf("stone") == 15);
        c.check("the ledger paid 20 copper", BarterUI_Copper() == 4, std::to_string(BarterUI_Copper()));
        c.check("two trades completed", Caravan_TradesCompleted() == 2, std::to_string(Caravan_TradesCompleted()));
        c.check("a buy beyond the ledger is refused", !BarterUI_Buy("stone", 2) && BarterUI_LastReason() == "not enough copper");
        c.check("the refusal moved nothing", inventory.count("stone") == 5 && Caravan_StockOf("stone") == 15 && Caravan_TradesCompleted() == 2);
        return true;
    });
    s.step("the caravan's save text keeps the visit, stock and counter", 5.0, [](ScenarioCtx& c) {
        FILE* f = tmpfile();
        c.check("a scratch file opened", f != nullptr);
        if (!f) return true;
        Caravan_Save(f);
        Caravan_Reset();
        c.check("a reset ends the visit", !Caravan_VisitActive() && Caravan_TradesCompleted() == 0);
        rewind(f);
        char tok[64] = {};
        bool allKnown = true;
        while (fscanf(f, " %63s", tok) == 1) allKnown = Caravan_LoadLine(tok, f) && allKnown;
        fclose(f);
        c.check("every saved line was read", allKnown);
        c.check("the visit is back", Caravan_VisitActive() && Caravan_VisitId() == 7 && Caravan_StandBody() == 1234);
        c.check("the stock is back", Caravan_StockOf("egg") == 20 && Caravan_StockOf("stone") == 15);
        c.check("the counter is back", Caravan_TradesCompleted() == 2, std::to_string(Caravan_TradesCompleted()));
        inventory.remove("egg", inventory.count("egg")); inventory.remove("stone", inventory.count("stone"));
        Caravan_Reset();
        BarterUI_ResetForTests();
        return true;
    });
}
