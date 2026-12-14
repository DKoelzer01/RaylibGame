// world/town-market (#3818 sub-step 2a): the forest stall's fixed prices, checked without a world. Selling pays half the base
// price, buying charges the base price, and a rejected trade leaves both the purse and the bag alone.
#include "scenario.h"
#include "townmarket.h"
#include "inventory.h"
#include <string>

SCENARIO("world/town-market") {
    s.tags = { "world" };
    s.world = ScenarioWorld::Sandbox;
    s.needsWorld = false; // pure logic, no worldgen
    s.timeout = 60.0;

    s.step("trade", 30.0, [](ScenarioCtx& c) {
        TownMarket m;
        std::string err;
        const bool loaded = TownMarket_Load("resources/data/townmarket.txt", &m, &err);
        c.check("load", loaded, err);
        if (!loaded) return true;
        c.eq("three regions", (double)m.regions.size(), 3.0, 0.0);

        inventory.clear();
        int64_t copper = 0;
        inventory.add("coal", 10);

        const TownMarketResult sell = TownMarket_SellItem(m, "forest", inventory, copper, "coal", 3);
        c.check("sell ok", sell.ok, sell.reason);
        c.eq("sell copper", (double)copper, 12.0, 0.0);
        c.eq("coal left", (double)inventory.count("coal"), 7.0, 0.0);

        copper = 100;
        const TownMarketResult buy = TownMarket_BuyItem(m, "forest", inventory, copper, "glass", 2);
        c.check("buy ok", buy.ok, buy.reason);
        c.eq("buy copper", (double)copper, 40.0, 0.0);
        c.eq("glass bought", (double)inventory.count("glass"), 2.0, 0.0);

        copper = 5;
        const TownMarketResult poor = TownMarket_BuyItem(m, "forest", inventory, copper, "glass", 2);
        c.check("buy without enough copper rejected", !poor.ok && poor.reason == "not enough copper", poor.reason);
        c.eq("copper after rejected buy", (double)copper, 5.0, 0.0);
        c.eq("glass after rejected buy", (double)inventory.count("glass"), 2.0, 0.0);

        const TownMarketResult buyEgg = TownMarket_BuyItem(m, "forest", inventory, copper, "egg", 1);
        c.check("buy untraded item rejected", !buyEgg.ok && buyEgg.reason == "item not traded", buyEgg.reason);
        c.eq("copper after untraded buy", (double)copper, 5.0, 0.0);

        const TownMarketResult sellEgg = TownMarket_SellItem(m, "forest", inventory, copper, "egg", 1);
        c.check("sell untraded item rejected", !sellEgg.ok && sellEgg.reason == "item not traded", sellEgg.reason);
        c.eq("copper after untraded sell", (double)copper, 5.0, 0.0);
        c.eq("coal after untraded sell", (double)inventory.count("coal"), 7.0, 0.0);
        return true;
    });
}
