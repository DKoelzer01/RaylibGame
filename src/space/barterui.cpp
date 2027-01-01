#include "barterui.h"
#include "caravan.h"
#include "inventory.h"
#include "itemdata.h"
#include "net.h"
#include "netclient.h"
#include "survival.h"
#include "trader_purse.h"
#include "trader_rel.h"
#include "uicues.h"
#include "world.h"
#include "imgui.h"
#include <algorithm>
#include <string>
#include <vector>

namespace {
    std::string lastReason;
    uint32_t nextReq = 0; // (#3781) a joined player's request counter: the host refuses one it has seen
    NetClient* JoinedClient() { return gNetRole == NetRole::Client && gNetClient && gNetClient->state == NetClient::State::Joined ? gNetClient : nullptr; }

    bool Refuse(std::string* why, const std::string& text) { if (why) *why = text; return false; }
    TradePurse& CaravanPurse() { return TradePurse_Get(kCaravanPurseId, TradeRel_Day(WorldTime())); }
}

// Every refusal comes before any state moves: the caravan's stock, the counter, the wallet, the purse and the inventory.
// Shared by the local player (BarterUI_Buy/Sell) and the host's joined players (their own inventory and wallet).
bool BarterUI_Apply(Inventory& inv, int64_t& copper, const std::string& item, int qty, bool playerBuys, std::string* why,
                    int64_t* filled) {
    if (why) why->clear();
    if (filled) *filled = 0;
    if (qty < 1) return Refuse(why, "bad quantity");
    const TradeGoodsEntry* entry = nullptr;
    const std::vector<TradeGoodsEntry> goods = Caravan_Goods();
    for (const TradeGoodsEntry& e : goods) if (e.item == item) { entry = &e; break; }
    if (!entry) return Refuse(why, "the caravan does not carry it");
    if (playerBuys) {
        if (copper < entry->buyCopper * qty) return Refuse(why, "not enough copper");
        if (Caravan_StockOf(item) < qty) return Refuse(why, "not enough stock");
        // (#3781) Inventory::add drops what does not fit: refuse first so a full inventory pays nothing.
        // Probe on a copy: no capacity API is public, and the probe must not move the real inventory.
        PackTable scratch;
        Inventory probe = inv.trial(scratch);
        probe.journal = false; probe.onAdded = nullptr; ++probe.muted; // (nothing hears of the probe)
        if (probe.addAmount(item, qty) > 0.0) return Refuse(why, "no room");
    } else if (inv.count(item) < qty) {
        return Refuse(why, "you do not have that many");
    }
    // (#5643) The caravan buys only as many as its purse pays for.
    TradePurse& purse = CaravanPurse();
    const int64_t unit = playerBuys ? entry->buyCopper : TradeGoods_SellCopper(*entry);
    if (!playerBuys && unit > 0) {
        qty = (int)std::min<int64_t>(qty, purse.left / unit);
        if (qty < 1) return Refuse(why, "trader has only " + std::to_string(purse.left) + " copper left");
    }
    // nullptr playerItems: the inventory moves below.
    TradeGoodsResult r = Caravan_Deal(&copper, nullptr, playerBuys ? "sell" : "buy", item, qty);
    if (!r.ok) { if (why) *why = r.reason; return false; }
    if (playerBuys) inv.add(item, (int)r.qty);
    else inv.remove(item, (int)r.qty);
    purse.left = playerBuys ? std::min(purse.max, purse.left + unit * r.qty) : purse.left - unit * r.qty;
    if (filled) *filled = r.qty;
    return true;
}

bool BarterUI_Request(NetClient& c, const std::string& item, int qty, bool playerBuys) {
    if (c.state != NetClient::State::Joined || item.empty() || qty < 1) return false;
    lastReason.clear();
    NetClient_Barter(c, ++nextReq, playerBuys ? 0 : 1, item, qty);
    return true; // the answer (applied or why not) comes back through BarterUI_Poll
}
void BarterUI_Poll(NetClient& c) {
    while (!c.barters.empty()) {
        const MsgBarterResult& r = c.barters.front();
        c.wallet.copper = r.copper; c.wallet.caravanPurse = r.purse;
        if (r.applied) UiCue_Play(UiCue::Trade); // (#5256)
        lastReason = r.applied ? std::string() : r.reason;
        c.barters.pop_front();
    }
}
bool BarterUI_Buy(const std::string& item, int qty) {
    if (NetClient* c = JoinedClient()) return BarterUI_Request(*c, item, qty, true);
    const bool ok = BarterUI_Apply(inventory, survival.copper, item, qty, true, &lastReason);
    if (ok) UiCue_Play(UiCue::Trade); // (#5256)
    return ok;
}
bool BarterUI_Sell(const std::string& item, int qty) {
    if (NetClient* c = JoinedClient()) return BarterUI_Request(*c, item, qty, false);
    const bool ok = BarterUI_Apply(inventory, survival.copper, item, qty, false, &lastReason);
    if (ok) UiCue_Play(UiCue::Trade); // (#5256)
    return ok;
}
int64_t BarterUI_Copper() {
    NetClient* c = JoinedClient();
    return c ? c->wallet.copper : survival.copper;
}
const std::string& BarterUI_LastReason() { return lastReason; }

void BarterUI_ResetForTests() {
    survival.copper = 0;
    TradePurse_Reset();
    lastReason.clear();
    nextReq = 0;
}

void BarterUI_Draw() {
    if (NetClient* c = JoinedClient()) BarterUI_Poll(*c);   // (#3781) the host's answers, also while the panel is shut
    if (!Caravan_BarterOpen()) return;
    if (!Caravan_VisitActive()) { Caravan_CloseBarter(); return; }
    bool open = true;
    ImGui::SetNextWindowSize(ImVec2(420.0f, 0.0f), ImGuiCond_FirstUseEver);
    if (ImGui::Begin("Caravan##barter", &open, ImGuiWindowFlags_NoSavedSettings)) {
        NetClient* joined = JoinedClient();
        ImGui::Text("Copper: %lld    Trader has %lld copper", (long long)BarterUI_Copper(),
                    (long long)(joined ? joined->wallet.caravanPurse : CaravanPurse().left));
        ImGui::Separator();
        for (const TradeGoodsEntry& e : Caravan_Goods()) {
            ImGui::PushID(e.item.c_str());
            ImGui::Text("%s  buy %lld cp, sell %lld cp  stock %lld  you %d", e.item.c_str(), (long long)e.buyCopper,
                        (long long)(e.buyCopper / 2), (long long)Caravan_StockOf(e.item), inventory.count(e.item));
            ImGui::SameLine();
            if (ImGui::SmallButton("Buy 1")) BarterUI_Buy(e.item, 1);
            ImGui::SameLine();
            if (ImGui::SmallButton("Sell 1")) BarterUI_Sell(e.item, 1);
            ImGui::PopID();
        }
        if (!lastReason.empty()) ImGui::TextColored(ImVec4(1.0f, 0.5f, 0.4f, 1.0f), "%s", lastReason.c_str());
    }
    ImGui::End();
    if (!open) Caravan_CloseBarter();
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
void CleanSlate() {
    inventory.remove("egg", inventory.count("egg")); inventory.remove("stone", inventory.count("stone"));   // remove() is all or nothing
    Caravan_Reset(); BarterUI_ResetForTests();
    Caravan_SetVisitForTests(-10.0, 300.0, 7, 5000.0);
}
}

TEST(BarterUI, SellThenBuyMovesStockAndInventory) {
    CleanSlate();
    inventory.add("egg", 5);
    // Egg costs 120 cp, so the caravan pays 60 cp a unit: 4 eggs bring 240.
    EXPECT_TRUE(BarterUI_Sell("egg", 4));
    EXPECT_EQ(BarterUI_Copper(), 240);
    EXPECT_EQ(inventory.count("egg"), 1);
    EXPECT_EQ(Caravan_StockOf("egg"), 20);
    EXPECT_EQ(Caravan_TradesCompleted(), 1);
    // Stone costs 4 cp: 5 units take 20, leaving 220.
    EXPECT_TRUE(BarterUI_Buy("stone", 5));
    EXPECT_EQ(BarterUI_Copper(), 220);
    EXPECT_EQ(inventory.count("stone"), 5);
    EXPECT_EQ(Caravan_StockOf("stone"), 15);
    EXPECT_EQ(Caravan_TradesCompleted(), 2);
    EXPECT_EQ(BarterUI_LastReason(), "");
    CleanSlate();
}

TEST(BarterUI, ApplyOnAnotherInventoryAndLedger) { // (#3781) the host's path for a joined player
    CleanSlate();
    Inventory theirs; int64_t copper = 0; std::string why;
    theirs.add("egg", 4);
    int64_t filled = 0;
    EXPECT_TRUE(BarterUI_Apply(theirs, copper, "egg", 4, false, &why, &filled));
    EXPECT_EQ(filled, 4); EXPECT_EQ(copper, 240); EXPECT_EQ(theirs.count("egg"), 0); EXPECT_EQ(why, "");
    EXPECT_TRUE(BarterUI_Apply(theirs, copper, "stone", 6, true, &why));
    EXPECT_EQ(copper, 216); EXPECT_EQ(theirs.count("stone"), 6); EXPECT_EQ(Caravan_StockOf("stone"), 14);
    EXPECT_FALSE(BarterUI_Apply(theirs, copper, "egg", 2, true, &why));
    EXPECT_EQ(why, "not enough copper");
    EXPECT_EQ(copper, 216); EXPECT_EQ(Caravan_TradesCompleted(), 2);
    EXPECT_EQ(BarterUI_Copper(), 0);              // the local ledger and inventory were not touched
    EXPECT_EQ(inventory.count("stone"), 0);
    CleanSlate();
}

TEST(BarterUI, NearStandNeedsAVisitTheBodyAndTheRange) {
    CleanSlate();
    Caravan_SetStandForTests(5, DVec3{ 10.0, 20.0, 30.0 });
    EXPECT_TRUE(Caravan_NearStand(5, DVec3{ 10.0, 20.0, 40.0 }));
    EXPECT_FALSE(Caravan_NearStand(5, DVec3{ 10.0, 20.0, 30.0 + kCaravanNearMeters + 1.0 }));
    EXPECT_FALSE(Caravan_NearStand(6, DVec3{ 10.0, 20.0, 30.0 }));
    Caravan_SetVisitForTests(-10.0, -5.0, 7, 5000.0);   // over
    EXPECT_FALSE(Caravan_NearStand(5, DVec3{ 10.0, 20.0, 30.0 }));
    CleanSlate();
}

TEST(BarterUI, RefusalsLeaveEverything) {
    CleanSlate();
    inventory.add("egg", 2);
    auto untouched = [](const char* why) {
        EXPECT_EQ(BarterUI_LastReason(), why);
        EXPECT_EQ(BarterUI_Copper(), 0);
        EXPECT_EQ(Caravan_TradesCompleted(), 0);
        EXPECT_EQ(Caravan_StockOf("stone"), 20);
        EXPECT_EQ(Caravan_StockOf("egg"), 16);
        EXPECT_EQ(inventory.count("stone"), 0);
        EXPECT_EQ(inventory.count("egg"), 2);
    };
    EXPECT_FALSE(BarterUI_Buy("stone", 1));        untouched("not enough copper");
    EXPECT_FALSE(BarterUI_Sell("egg", 3));         untouched("you do not have that many");
    EXPECT_FALSE(BarterUI_Sell("stone", 1));       untouched("you do not have that many");
    EXPECT_FALSE(BarterUI_Buy("iron_plate", 1));   untouched("the caravan does not carry it");   // tier 2
    EXPECT_FALSE(BarterUI_Sell("stone", 0));       untouched("bad quantity");
    EXPECT_FALSE(BarterUI_Buy("stone", -1));       untouched("bad quantity");
    CleanSlate();
}

TEST(BarterUI, JoinedClientAnswersSetTheReasonAndCopper) { // (#3781)
    CleanSlate();
    NetClient c; c.state = NetClient::State::Joined;
    c.barters.push_back(MsgBarterResult{ 1, true, "", 18 });
    c.barters.push_back(MsgBarterResult{ 2, false, "not enough copper", 18 });
    BarterUI_Poll(c);
    EXPECT_TRUE(c.barters.empty());
    EXPECT_EQ(c.wallet.copper, 18);
    EXPECT_EQ(BarterUI_LastReason(), "not enough copper");
    c.barters.push_back(MsgBarterResult{ 3, true, "", 14 });
    BarterUI_Poll(c);
    EXPECT_EQ(c.wallet.copper, 14);
    EXPECT_EQ(BarterUI_LastReason(), "");              // a success clears the line
    NetClient idle;                                    // not joined: no request goes out
    EXPECT_FALSE(BarterUI_Request(idle, "stone", 1, true));
    EXPECT_EQ(Caravan_TradesCompleted(), 0);
}

TEST(BarterUI, AShortPurseTakesPartOfASale) { // (#5643)
    CleanSlate();
    TradePurse_Get(kCaravanPurseId, TradeRel_Day(WorldTime())).left = 200; // eggs at 60: three of ten
    Inventory theirs; int64_t copper = 0, filled = 0; std::string why;
    theirs.add("egg", 10);
    EXPECT_TRUE(BarterUI_Apply(theirs, copper, "egg", 10, false, &why, &filled));
    EXPECT_EQ(filled, 3); EXPECT_EQ(copper, 180); EXPECT_EQ(theirs.count("egg"), 7); EXPECT_EQ(Caravan_StockOf("egg"), 19);
    EXPECT_FALSE(BarterUI_Apply(theirs, copper, "egg", 1, false, &why, &filled));
    EXPECT_EQ(why, "trader has only 20 copper left");
    EXPECT_EQ(copper, 180); EXPECT_EQ(theirs.count("egg"), 7); EXPECT_EQ(filled, 0);
    CleanSlate();
}

TEST(BarterUI, FullInventoryRefusesBuy) {
    CleanSlate();
    // Egg stacks to 8192 (StackLimit: field 3 of items.txt is the display name, not a stack limit);
    // 60 cells x StackLimit, minus the 60 eggs sold below, fills the inventory.
    inventory.add("egg", 60 * StackLimit("egg") - 60);
    ASSERT_TRUE(BarterUI_Sell("egg", 1));            // 60 cp a unit -> 60 copper in the wallet
    const int64_t copper = BarterUI_Copper();
    const int eggs = inventory.count("egg");
    EXPECT_FALSE(BarterUI_Buy("stone", 1));          // no cell can hold stone
    EXPECT_EQ(BarterUI_LastReason(), "no room");
    EXPECT_EQ(BarterUI_Copper(), copper);            // nothing moved
    EXPECT_EQ(Caravan_TradesCompleted(), 1);         // the sell above; the refused buy adds none
    EXPECT_EQ(Caravan_StockOf("stone"), 20);
    EXPECT_EQ(inventory.count("stone"), 0);
    EXPECT_EQ(inventory.count("egg"), eggs);
    CleanSlate();
}

TEST(BarterUI, ProbeDoesNotDuplicateIntoPacks) {
    CleanSlate();
    Inventory inv; PackTable table;
    const uint32_t n = table.create(0);
    inv.packs = &table;
    inv.grid()[0] = InvSlot{ "pouch", 100 };
    inv.grid()[0].data = ItemData::SetInt("", "pk", (int)n);
    for (int i = 1; i < Inventory::kSlots; ++i) inv.grid()[i] = InvSlot{ "dirt", 100 };
    int64_t copper = 100; std::string why;
    EXPECT_TRUE(BarterUI_Apply(inv, copper, "stone", 5, true, &why)) << why;
    EXPECT_EQ(inv.count("stone"), 5);
    EXPECT_EQ(table.packs[n].cells[0].centi, 500);
    CleanSlate();
}
#endif
