#include "barterui.h"
#include "caravan.h"
#include "inventory.h"
#include "imgui.h"
#include <string>
#include <vector>

namespace {
    int64_t copperLedger = 0;
    std::string lastReason;

    bool Refuse(const char* why) { lastReason = why; return false; }

    // Every refusal comes before any state moves: the caravan's stock, the counter, the ledger and the inventory.
    bool Deal(const std::string& item, int qty, bool playerBuys) {
        if (qty < 1) return Refuse("bad quantity");
        const TradeGoodsEntry* entry = nullptr;
        const std::vector<TradeGoodsEntry> goods = Caravan_Goods();
        for (const TradeGoodsEntry& e : goods) if (e.item == item) { entry = &e; break; }
        if (!entry) return Refuse("the caravan does not carry it");
        if (playerBuys) {
            if (copperLedger < entry->buyCopper * qty) return Refuse("not enough copper");
            if (Caravan_StockOf(item) < qty) return Refuse("not enough stock");
            // (#3781) Inventory::add drops what does not fit: refuse first so a full inventory pays nothing.
            // Probe on a copy: no capacity API is public, and the probe must not move the real inventory.
            Inventory probe = inventory;
            if (probe.addAmount(item, qty) > 0.0) return Refuse("no room");
        } else if (inventory.count(item) < qty) {
            return Refuse("you do not have that many");
        }
        // nullptr playerItems: the inventory moves below, from the global one.
        TradeGoodsResult r = Caravan_Deal(&copperLedger, nullptr, playerBuys ? "sell" : "buy", item, qty);
        if (!r.ok) return Refuse(r.reason.c_str());
        if (playerBuys) inventory.add(item, (int)r.qty);
        else inventory.remove(item, (int)r.qty);
        lastReason.clear();
        return true;
    }
}

bool BarterUI_Buy(const std::string& item, int qty) { return Deal(item, qty, true); }
bool BarterUI_Sell(const std::string& item, int qty) { return Deal(item, qty, false); }
int64_t BarterUI_Copper() { return copperLedger; }
const std::string& BarterUI_LastReason() { return lastReason; }

void BarterUI_ResetForTests() {
    copperLedger = 0;
    lastReason.clear();
}

void BarterUI_Draw() {
    if (!Caravan_BarterOpen()) return;
    if (!Caravan_VisitActive()) { Caravan_CloseBarter(); return; }
    bool open = true;
    ImGui::SetNextWindowSize(ImVec2(420.0f, 0.0f), ImGuiCond_FirstUseEver);
    if (ImGui::Begin("Caravan##barter", &open, ImGuiWindowFlags_NoSavedSettings)) {
        ImGui::Text("Copper: %lld", (long long)copperLedger);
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
    // Egg costs 12 cp, so the caravan pays 6 cp a unit: 4 eggs bring 24.
    EXPECT_TRUE(BarterUI_Sell("egg", 4));
    EXPECT_EQ(BarterUI_Copper(), 24);
    EXPECT_EQ(inventory.count("egg"), 1);
    EXPECT_EQ(Caravan_StockOf("egg"), 20);
    EXPECT_EQ(Caravan_TradesCompleted(), 1);
    // Stone costs 4 cp: 5 units take 20, leaving 4.
    EXPECT_TRUE(BarterUI_Buy("stone", 5));
    EXPECT_EQ(BarterUI_Copper(), 4);
    EXPECT_EQ(inventory.count("stone"), 5);
    EXPECT_EQ(Caravan_StockOf("stone"), 15);
    EXPECT_EQ(Caravan_TradesCompleted(), 2);
    EXPECT_EQ(BarterUI_LastReason(), "");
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

TEST(BarterUI, FullInventoryRefusesBuy) {
    CleanSlate();
    // Egg stacks to 8192 (StackLimit: field 3 of items.txt is the display name, not a stack limit);
    // 60 cells x StackLimit, minus the 60 eggs sold below, fills the inventory.
    inventory.add("egg", 60 * StackLimit("egg") - 60);
    ASSERT_TRUE(BarterUI_Sell("egg", 1));            // 6 cp a unit -> 6 copper in the ledger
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
#endif
