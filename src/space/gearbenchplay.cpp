#include "gearbenchplay.h"
#include "audio.h"
#include "composed.h"
#include "gameui.h"
#include "gear.h"
#include "imgui.h"
#include "inventory.h"
#include "itemdata.h"
#include "player.h"
#include "playersession.h"
#include "plots.h"
#include "world.h"
#include <raylib.h>
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

// (#3353) m from bodyLocal (body-local) to the nearest anvil on body; -1 when there is none. The bench is the anvil: the
// same plot scan as the station distance (skillplay.cpp), counting only anvils.
double GearBenchPlay_AnvilDistanceAt(const Planetoid& body, Vector3 bodyLocal) {
    if (!body.plots) return -1.0;
    double best = -1.0;
    for (auto& plot : body.plots->plots) {
        for (size_t i = 0; i < plot->parts.size(); ++i) {
            const Part& part = plot->parts[i];
            if (part.type != PartType::Anvil) continue;
            const Int3 c = part.origin;
            const Vector3 at = plot->toBody({ (c.x + 1) * kCellSize, (c.y + 1) * kCellSize, (c.z + 1) * kCellSize });
            const double d = Vector3Distance(at, bodyLocal);
            if (best < 0.0 || d < best) best = d;
        }
    }
    return best;
}

// (#3353) m from the local player's feet to the nearest anvil on the body they are on; -1 when none.
double GearBenchPlay_AnvilDistance(Scene& world) {
    Player::NetState feet;
    if (!LocalSession().player.netState(world, feet)) return -1.0;
    const Planetoid* body = Planetoid::findNet(feet.body);
    return body ? GearBenchPlay_AnvilDistanceAt(*body, feet.local.toFloat()) : -1.0;
}

// (#3353) One bench action on the copy `item`/`data` holds (op 5 moves its affixes onto the plain same-or-higher-tier copy
// `item2`/`data2`): op 1 salvages it, op 2 adds `affix` to it, op 3 rerolls the
// affixes, op 4 raises the rarity by one, op 6 adds one socket. The range check comes first (the bench is the anvil), then the copy is found by its
// class and record.
GearBenchResult GearBenchPlay_Apply(Inventory& inv, int op, const std::string& item, const std::string& data, const std::string& affix, double anvilDist, uint64_t seed, const std::string& item2, const std::string& data2) {
    GearBenchResult result;
    if (op < 1 || op > 6) { result.error = "unknown bench action"; return result; }
    if (item.empty() || item.size() > 64 || Gear_KindsOf(item).empty() || (!data.empty() && (data.size() > 255 || !ItemData::Valid(data)))) { result.error = "bad bench request"; return result; }
    if (op == 5) { if (item2.empty() || item2.size() > 64 || Gear_KindsOf(item2).empty() || (!data2.empty() && (data2.size() > 255 || !ItemData::Valid(data2)))) { result.error = "bad bench request"; return result; } }
    if (op == 2) { bool ok = !affix.empty() && affix.size() <= 24; for (char c : affix) if (!(c == '_' || (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9'))) ok = false; if (!ok) { result.error = "bad bench request"; return result; } }
    if (anvilDist < 0.0 || anvilDist > kGearBenchRange) { result.error = "Needs an anvil within 4 m"; return result; }
    const int cell = inv.findInstance(item, data);
    if (cell < 0) { result.error = "no such item"; return result; }
    if (op == 1) return GearBench_Salvage(inv, cell);
    if (op == 2) return GearBench_AddAffix(inv, cell, affix, seed);
    if (op == 3) return GearBench_Reroll(inv, cell, seed);
    if (op == 4) return GearBench_Raise(inv, cell, seed);
    if (op == 6) return GearBench_Socket(inv, cell); // (#3354) one socket, up to the rarity's cap
    if (op == 5) {
        const int cell2 = inv.findInstance(item2, data2);
        if (cell2 < 0) { result.error = "no such item"; return result; }
        return GearBench_Transfer(inv, cell, cell2, seed);
    }
    result.error = "unknown bench action";
    return result;
}

// (#3353) A bench click by the local player. Joined: sends the request. Otherwise: applies locally and toasts the result.
void GearBenchPlay_Do(Scene& world, int op, const std::string& item, const std::string& data, const std::string& affix, const std::string& item2, const std::string& data2) {
    if (gGearBenchRequest) {
        gGearBenchRequest(op, item, data, affix, item2, data2);
        return;
    }
    const double dist = GearBenchPlay_AnvilDistance(world);
    const uint64_t seed = ((uint64_t)(uint32_t)GetRandomValue(0, 0x7FFFFFFF) << 32) | (uint32_t)GetRandomValue(0, 0x7FFFFFFF);
    const GearBenchResult res = GearBenchPlay_Apply(inventory, op, item, data, affix, dist, seed, item2, data2);
    if (!res.ok) {
        GameUI_Toast(res.error.c_str());
        return;
    }
    if (op == 1) {
        const ItemDef* def = itemDB.find(res.shard);
        const char* shardName = def ? def->name.c_str() : res.shard.c_str();
        GameUI_Toast(TextFormat("Salvaged into %d %s", res.shards, shardName));
    } else if (op == 2) {
        const GearRow* row = Gear_Row(res.affix);
        if (row) GameUI_Toast(TextFormat("Added %s", Gear_FormatValue(*row, res.milli).c_str()));
        else GameUI_Toast(TextFormat("Added %s", res.affix.c_str()));
    } else if (op == 3) {
        GameUI_Toast(TextFormat("Rerolled the affixes (%s)", Gear_RarityName(res.rarity)));
    } else if (op == 4) {
        GameUI_Toast(TextFormat("Raised to %s", Gear_RarityName(res.rarity)));
    } else if (op == 5) {
        GameUI_Toast(TextFormat("Transferred the affixes (%s)", Gear_RarityName(res.rarity)));
    } else if (op == 6) {
        // (#3354) GearBench_Socket set the record's k to the sockets this copy held plus one: one more socket than before.
        const int n = Composed_Stats(item, data).sockets + 1;
        GameUI_Toast(TextFormat("Added a socket (%d of %d)", n, GearBench_SocketCap(res.rarity)));
    }
    Audio_Play(Sfx::Craft, 0.5f);
}

// (#3353) The gear bench section of the Crafting tab: the shards held, then each gear copy in the bag. A copy above Common
// offers Salvage (what it yields), Reroll (a new roll of its affixes), Raise (one rarity up, while the rarity below Ancient
// is priced), the Ancient reforge (#3329: a tier 6 or higher Mythic copy, paid in Ancient essence) and Transfer (its affixes
// onto a plain copy of the same kind and the same or a higher tier, the copy used up); a plain one
// lists the affixes it may take with their tier range and the shard cost, or takes the selected copy's affixes.
// Shown near an anvil, or when the bag holds something to salvage (then it says to go to one). The buttons ask the bench
// (GearBenchPlay_Do): the local inventory offline, the server when joined. `Row` copies the record before the click, because
// the click changes the slot it was read from.
namespace { std::string gXferItem, gXferData; } // (#3353) the copy a Transfer takes its affixes from; "" when none is picked
void GearBenchPlay_SelectTransferSource(const std::string& item, const std::string& data) { gXferItem = item; gXferData = data; }

// The Socket button's state for one copy (#3354): greyed once the copy is at its rarity's cap.
static bool SocketAtCap(const std::string& cls, const std::string& data) { return Composed_Stats(cls, data).sockets >= GearBench_SocketCap(Gear_RarityOf(data)); }
// Its text: the shard cost of one socket, or the refusal.
static std::string SocketLabel(const std::string& cls, const std::string& data) { return SocketAtCap(cls, data) ? "Socket: at the cap for " + std::string(Gear_RarityName(Gear_RarityOf(data))) : "Socket (" + std::to_string(GearBench_SocketCost(Gear_RarityOf(data))) + " shards)"; }

// (#3329) Why the Ancient reforge line is disabled for one copy: "" when offered (tier gate passed, bag holds the
// essence the `raise | 5` row prices), else the reason GearBench_Raise refuses with.
static std::string AncientRaiseReason(const std::string& cls, const std::string& data, int essenceHeld) {
    if (Gear_TierOf(cls, data) < 6) return "Ancient reforge needs a tier 6 or higher item"; // the gate GearBench_Raise applies
    const int cost = GearBench_RaiseCost(5);
    if (cost < 1 || essenceHeld < cost) return "Ancient needs Ancient essence";
    return "";
}

void GearBenchPlay_DrawUI(Scene& world) {
    const double dist = GearBenchPlay_AnvilDistance(world);
    const bool near = dist >= 0.0 && dist <= kGearBenchRange;
    struct Row { int cell; std::string id, data; };
    std::vector<Row> rows;
    bool salvageable = false;
    for (int i = 0; i < Inventory::kCells; ++i) {
        const InvSlot& s = inventory.grid()[i];
        if (s.empty() || !s.hasData() || Gear_KindsOf(s.id).empty()) continue;
        const bool plain = GearBench_IsPlain(s.id, s.data);
        if (!plain && Gear_RarityOf(s.data) < 1) continue;
        salvageable = salvageable || !plain;
        rows.push_back({ i, s.id, s.data });
    }
    if (rows.empty() || (!near && !salvageable)) return;
    // The picked source may have been consumed (or salvaged) since: a source that is gone offers nothing.
    if (!gXferItem.empty() && inventory.findInstance(gXferItem, gXferData) < 0) { gXferItem.clear(); gXferData.clear(); }
    const auto colour = [](int rarity) { const unsigned c = Gear_RarityColour(rarity); return ImVec4(((c >> 16) & 255) / 255.0f, ((c >> 8) & 255) / 255.0f, (c & 255) / 255.0f, 1.0f); };
    // A bordered child of at most 45% of the column, so the recipes stay in reach; its lists scroll. A click is acted on after
    // the child ends (the action changes the inventory the lists were built from).
    struct Act { int op = 0; Row row; std::string affix, item2, data2; } act;
    ImGui::BeginChild("gearbench", ImVec2(0.0f, std::min(ImGui::GetContentRegionAvail().y * 0.45f, 22.0f * ImGui::GetTextLineHeightWithSpacing())), true);
    ImGui::PushTextWrapPos(0.0f);
    ImGui::TextUnformatted("Gear bench (anvil)");
    bool anyShard = false;
    for (int r = 1; r <= 5; ++r) {
        const int n = inventory.count(GearBench_ShardId(r));
        if (n <= 0) continue;
        if (anyShard) ImGui::SameLine();
        ImGui::TextColored(colour(r), "%s %d", Gear_RarityName(r), n);
        anyShard = true;
    }
    if (!anyShard) ImGui::TextDisabled("No shards yet: salvage loot gear for them");
    if (!near) ImGui::TextDisabled("Stand within %.0f m of an anvil to use the bench", kGearBenchRange);
    for (const Row& row : rows) {
        const int rarity = Gear_RarityOf(row.data);
        std::string name = Composed_DisplayName(row.id, row.data);
        if (name.empty()) { const ItemDef* d = itemDB.find(row.id); name = d ? d->name : row.id; } // (#3675) a focus
        ImGui::PushID(row.cell);
        if (rarity > 0) {
            const int n = GearBench_SalvageYield(rarity, Gear_TierOf(row.id, row.data));
            ImGui::BeginDisabled(!near);
            const bool go = ImGui::SmallButton("Salvage");
            ImGui::EndDisabled();
            ImGui::SameLine();
            ImGui::TextColored(colour(rarity), "%s (%s)", name.c_str(), Gear_RarityName(rarity));
            ImGui::TextDisabled("    gives %d %s shard%s", n, Gear_RarityName(rarity), n == 1 ? "" : "s");
            // Reroll and Raise are offered only where the bench table prices them (a 0 cost means "not offered").
            const int rr = GearBench_RerollCost(rarity);
            if (rr > 0) {
                const bool canRr = inventory.count(GearBench_ShardId(rarity)) >= rr;
                ImGui::BeginDisabled(!near || !canRr);
                const bool rerollGo = ImGui::SmallButton("Reroll");
                ImGui::EndDisabled();
                ImGui::SameLine();
                ImGui::TextDisabled("%d %s shard%s: new roll of the affixes", rr, Gear_RarityName(rarity), rr == 1 ? "" : "s");
                if (rerollGo) act = { 3, row, "" };
            }
            if (rarity >= 1 && rarity <= 3) {
                const int up = GearBench_RaiseCost(rarity + 1);
                if (up > 0) {
                    const bool canUp = inventory.count(GearBench_ShardId(rarity + 1)) >= up;
                    ImGui::BeginDisabled(!near || !canUp);
                    const bool raiseGo = ImGui::SmallButton("Raise");
                    ImGui::EndDisabled();
                    ImGui::SameLine();
                    ImGui::TextDisabled("%d %s shard%s: raise to %s", up, Gear_RarityName(rarity + 1), up == 1 ? "" : "s", Gear_RarityName(rarity + 1));
                    if (raiseGo) act = { 4, row, "" };
                }
            } else if (rarity == 4) {
                // (#3329) The Ancient reforge: a tier 6 or higher Mythic copy, paid in Ancient essence; cost < 1 (no row
                // prices it) keeps the disabled hint, 0 cost = not offered.
                const int cost = GearBench_RaiseCost(5);
                if (cost < 1) { ImGui::TextDisabled("    Ancient needs Ancient essence"); }
                else {
                    const int essence = inventory.count("ancient_essence");
                    const std::string reason = AncientRaiseReason(row.id, row.data, essence);
                    ImGui::BeginDisabled(!near || !reason.empty());
                    const bool ancientGo = ImGui::SmallButton("Reforge to Ancient");
                    ImGui::EndDisabled();
                    ImGui::SameLine();
                    if (reason.empty()) ImGui::TextDisabled("    %d Ancient essence%s: reforge to Ancient (tier 6 or higher)", cost, cost == 1 ? "" : "s");
                    else ImGui::TextDisabled("    %s", reason.c_str());
                    if (ancientGo) act = { 4, row, "" };
                }
            }
            // Transfer: the copy pays shards of its own rarity and is used up; the destination is picked among the plain copies.
            const int tc = GearBench_TransferCost(rarity);
            if (tc > 0) {
                if (row.id == gXferItem && row.data == gXferData) {
                    ImGui::PushID("xfer");
                    ImGui::BeginDisabled(!near);
                    if (ImGui::SmallButton("Cancel transfer")) GearBenchPlay_SelectTransferSource("", "");
                    ImGui::EndDisabled();
                    ImGui::PopID();
                    ImGui::TextDisabled("    pick a plain item of the same kind and the same or a higher tier below");
                } else {
                    const bool canXfer = inventory.count(GearBench_ShardId(rarity)) >= tc;
                    ImGui::PushID("xfer");
                    ImGui::BeginDisabled(!near || !canXfer);
                    const bool xferGo = ImGui::SmallButton("Transfer");
                    ImGui::EndDisabled();
                    ImGui::PopID();
                    ImGui::SameLine();
                    ImGui::TextDisabled("%d %s shard%s: move the affixes to a plain item of the same or a higher tier (this one is used up)", tc, Gear_RarityName(rarity), tc == 1 ? "" : "s");
                    if (xferGo) GearBenchPlay_SelectTransferSource(row.id, row.data);
                }
            }
            if (go) act = { 1, row, "" };
        } else {
            const int tier = Gear_TierOf(row.id, row.data), cost = GearBench_AffixCost(tier);
            const bool afford = inventory.count("shard_uncommon") >= cost;
            ImGui::TextColored(colour(0), "%s (plain)", name.c_str());
            ImGui::TextDisabled("    one affix for %d Uncommon shards; it becomes Uncommon", cost);
            // The picked source lands its affixes here: the copy keeps its kind and tier and the source is used up.
            if (!gXferItem.empty() && GearBench_TransferError(gXferItem, gXferData, row.id, row.data).empty()) {
                ImGui::PushID("xferhere");
                ImGui::BeginDisabled(!near);
                const bool xferHere = ImGui::SmallButton("Transfer here");
                ImGui::EndDisabled();
                ImGui::PopID();
                ImGui::SameLine();
                ImGui::TextDisabled("gets the affixes of the selected item, re-rolled for tier %d", tier);
                if (xferHere) act = { 5, Row{ -1, gXferItem, gXferData }, "", row.id, row.data };
            }
            ImGui::Indent();
            for (const std::string& id : GearBench_Eligible(row.id, row.data)) {
                const GearRow* gr = Gear_Row(id);
                if (!gr) continue;
                float lo = 0, hi = 0;
                Gear_Range(*gr, tier, lo, hi);
                // The tier range as the tooltip would show it: Uncommon rolls the lower half (kFloor..kCap of rarity 1).
                const float a = lo + (hi - lo) * GearTune::kFloor[1], b = lo + (hi - lo) * GearTune::kCap[1];
                const auto num = [&](float v) { char buf[32]; snprintf(buf, sizeof(buf), "%.1f", v * gr->scale); std::string s = buf; if (s.size() >= 2 && s.compare(s.size() - 2, 2, ".0") == 0) s.erase(s.size() - 2); return s; };
                std::string text = gr->text;
                const size_t at = text.find("{v}");
                if (at != std::string::npos) text.replace(at, 3, num(a) + "-" + num(b));
                ImGui::PushID(id.c_str());
                ImGui::BeginDisabled(!near || !afford);
                const bool go = ImGui::SmallButton("Add");
                ImGui::EndDisabled();
                ImGui::SameLine();
                ImGui::TextUnformatted(text.c_str());
                ImGui::PopID();
                if (go) act = { 2, row, id };
            }
            ImGui::Unindent();
        }
        // One socket per use up to the cap (#3354); the click asks the bench like the others.
        if (Composed_Is(row.id)) { // (#3675) a focus has no sockets
            const bool atCap = SocketAtCap(row.id, row.data);
            const std::string label = SocketLabel(row.id, row.data);
            ImGui::BeginDisabled(!near || atCap);
            const bool socketGo = ImGui::SmallButton(label.c_str());
            ImGui::EndDisabled();
            if (socketGo) act = { 6, row, "" };
        }
        ImGui::PopID();
    }
    ImGui::PopTextWrapPos();
    ImGui::EndChild();
    if (act.op == 5) {
        // The transfer spends the source: drop the selection whatever the bench decided.
        const std::string si = act.row.id, sd = act.row.data;
        GearBenchPlay_SelectTransferSource("", "");
        GearBenchPlay_Do(world, 5, si, sd, "", act.item2, act.data2);
    } else if (act.op != 0) {
        GearBenchPlay_Do(world, act.op, act.row.id, act.row.data, act.affix);
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3353): the bench in play, the anvil's reach and the copy it works on ----
#include "unit_helpers.h"
#include "composed.h"

TEST(GearBenchPlay, NeedsAnAnvilInRange) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    UnitTest::EnsureItemDB();

    Inventory inv;
    const std::string data = ItemData::Set(Composed_MakeData("bronze"), "r", "2");
    const int cell = inv.addInstance("weapon_sword", data);
    ASSERT_GE(cell, 0);

    // Too far (10 m) and off this body (-1): refused, the copy still held.
    GearBenchResult r = GearBenchPlay_Apply(inv, 1, "weapon_sword", data, "", 10.0, 1);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "Needs an anvil within 4 m");
    EXPECT_EQ(inv.findInstance("weapon_sword", data), cell);
    r = GearBenchPlay_Apply(inv, 1, "weapon_sword", data, "", -1.0, 1);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "Needs an anvil within 4 m");
    EXPECT_EQ(inv.findInstance("weapon_sword", data), cell);
}

TEST(GearBenchPlay, SalvageWithinRange) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    UnitTest::EnsureItemDB();

    Inventory inv;
    const std::string data = ItemData::Set(Composed_MakeData("bronze"), "r", "2");
    const int cell = inv.addInstance("weapon_sword", data);
    ASSERT_GE(cell, 0);

    const GearBenchResult r = GearBenchPlay_Apply(inv, 1, "weapon_sword", data, "", 2.0, 1);
    EXPECT_TRUE(r.ok);
    EXPECT_EQ(r.shard, "shard_rare");
    EXPECT_EQ(inv.count("shard_rare"), 2);
    EXPECT_EQ(inv.findInstance("weapon_sword", data), -1);
    EXPECT_TRUE(inv.grid()[cell].empty());
}

TEST(GearBenchPlay, AddAffixWithinRange) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    UnitTest::EnsureItemDB();

    Inventory inv;
    const std::string plain = Composed_MakeData("bronze");
    const int cell = inv.addInstance("weapon_sword", plain);
    ASSERT_GE(cell, 0);
    inv.add("shard_uncommon", 3);

    const GearBenchResult r = GearBenchPlay_Apply(inv, 2, "weapon_sword", plain, "dmg_pct", 2.0, 5);
    ASSERT_TRUE(r.ok) << r.error.c_str();
    EXPECT_EQ(inv.count("shard_uncommon"), 0);
    const std::string newData = inv.grid()[cell].data;
    EXPECT_EQ(Gear_RarityOf(newData), 1);
    EXPECT_EQ(inv.findInstance("weapon_sword", plain), -1);
}

TEST(GearBenchPlay, ReforgeWithinRange) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    UnitTest::EnsureItemDB();

    Inventory inv;
    const std::string copy = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 2, 7);
    const int cell = inv.addInstance("weapon_sword", copy);
    ASSERT_GE(cell, 0);
    inv.add("shard_rare", 2);

    GearBenchResult r = GearBenchPlay_Apply(inv, 3, "weapon_sword", copy, "", 2.0, 5);
    ASSERT_TRUE(r.ok) << r.error.c_str();
    EXPECT_EQ(inv.count("shard_rare"), 0);
    const std::string rerolled = inv.grid()[cell].data;
    EXPECT_EQ(Gear_RarityOf(rerolled), 2);

    inv.add("shard_epic", 4);
    r = GearBenchPlay_Apply(inv, 4, "weapon_sword", rerolled, "", 2.0, 5);
    ASSERT_TRUE(r.ok) << r.error.c_str();
    EXPECT_EQ(Gear_RarityOf(inv.grid()[cell].data), 3);
}

TEST(GearBenchPlay, SocketOpIsDispatched) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    UnitTest::EnsureItemDB();

    Inventory inv;
    const std::string data = Composed_MakeData("iron");
    const int cell = inv.addInstance("weapon_sword", data);
    ASSERT_GE(cell, 0);
    inv.add("shard_uncommon", 4);

    GearBenchResult r = GearBenchPlay_Apply(inv, 6, "weapon_sword", data, "", 2.5, 7);
    ASSERT_TRUE(r.ok) << r.error.c_str();
    EXPECT_EQ(ItemData::GetInt(inv.grid()[cell].data, "k"), 1); // (#3354) the bench writes the record's k= key, one socket
    EXPECT_EQ(inv.count("shard_uncommon"), 2);

    // An unknown op 7 leaves the socketed copy and the shards untouched.
    const std::string socketed = inv.grid()[cell].data;
    r = GearBenchPlay_Apply(inv, 7, "weapon_sword", data, "", 2.5, 7);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "unknown bench action");
    EXPECT_EQ(inv.grid()[cell].data, socketed);
    EXPECT_EQ(inv.count("shard_uncommon"), 2);
}

TEST(GearBenchPlay, SocketButtonLabel) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    UnitTest::EnsureItemDB();

    const std::string iron = Composed_MakeData("iron"); // 0 material sockets: Common, cap 1
    EXPECT_FALSE(SocketAtCap("weapon_sword", iron));
    EXPECT_EQ(SocketLabel("weapon_sword", iron), "Socket (2 shards)");
    const std::string full = ItemData::Set(iron, "k", "1");
    EXPECT_TRUE(SocketAtCap("weapon_sword", full));
    EXPECT_EQ(SocketLabel("weapon_sword", full), "Socket: at the cap for Common");
    const std::string epic = ItemData::Set(Composed_MakeData("bronze"), "r", "3"); // 1 material socket, Epic, cap 2
    EXPECT_FALSE(SocketAtCap("weapon_sword", epic));
    EXPECT_EQ(SocketLabel("weapon_sword", epic), "Socket (4 shards)");
}

TEST(GearBenchPlay, ReforgeNeedsAnvilAndShards) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    UnitTest::EnsureItemDB();

    Inventory inv;
    const std::string copy = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 2, 7);
    const int cell = inv.addInstance("weapon_sword", copy);
    ASSERT_GE(cell, 0);
    inv.add("shard_rare", 2);

    GearBenchResult r = GearBenchPlay_Apply(inv, 3, "weapon_sword", copy, "", 10.0, 5);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "Needs an anvil within 4 m");
    EXPECT_EQ(inv.grid()[cell].data, copy);
    EXPECT_EQ(inv.count("shard_rare"), 2);

    r = GearBenchPlay_Apply(inv, 3, "weapon_sword", copy, "", -1.0, 5);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "Needs an anvil within 4 m");
    EXPECT_EQ(inv.grid()[cell].data, copy);
    EXPECT_EQ(inv.count("shard_rare"), 2);

    r = GearBenchPlay_Apply(inv, 4, "weapon_sword", copy, "", 2.0, 5);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(inv.grid()[cell].data, copy);
}

TEST(GearBenchPlay, AncientRaiseOffered) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    UnitTest::EnsureItemDB();

    Inventory inv;
    const std::string copy = Gear_RollForTest("weapon_sword", Composed_MakeData("titanium"), 4, 7);
    ASSERT_GE(Gear_TierOf("weapon_sword", copy), 6);
    const int cell = inv.addInstance("weapon_sword", copy);
    ASSERT_GE(cell, 0);
    inv.add("ancient_essence", 1);

    EXPECT_EQ(AncientRaiseReason("weapon_sword", copy, 1), "");
    const GearBenchResult r = GearBenchPlay_Apply(inv, 4, "weapon_sword", copy, "", 2.0, 5);
    ASSERT_TRUE(r.ok) << r.error.c_str();
    EXPECT_EQ(Gear_RarityOf(inv.grid()[cell].data), 5);
    EXPECT_EQ(inv.count("ancient_essence"), 0);
}

TEST(GearBenchPlay, AncientRaiseGated) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    UnitTest::EnsureItemDB();

    // (a) the essence in hand, but the copy is too low a tier to reforge: refused, nothing spent
    Inventory inv;
    const std::string bronze = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 4, 7);
    ASSERT_LT(Gear_TierOf("weapon_sword", bronze), 6);
    const int bronzeCell = inv.addInstance("weapon_sword", bronze);
    ASSERT_GE(bronzeCell, 0);
    inv.add("ancient_essence", 2);
    EXPECT_EQ(AncientRaiseReason("weapon_sword", bronze, 2), "Ancient reforge needs a tier 6 or higher item");
    GearBenchResult r = GearBenchPlay_Apply(inv, 4, "weapon_sword", bronze, "", 2.0, 5);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "Ancient reforge needs a tier 6 or higher item");
    EXPECT_EQ(inv.grid()[bronzeCell].data, bronze);
    EXPECT_EQ(inv.count("ancient_essence"), 2);

    // (b) the tier gate passed, but the bag holds no Ancient essence: refused, nothing spent
    Inventory inv2;
    const std::string copy = Gear_RollForTest("weapon_sword", Composed_MakeData("titanium"), 4, 7);
    const int cell = inv2.addInstance("weapon_sword", copy);
    ASSERT_GE(cell, 0);
    EXPECT_EQ(AncientRaiseReason("weapon_sword", copy, 0), "Ancient needs Ancient essence");
    r = GearBenchPlay_Apply(inv2, 4, "weapon_sword", copy, "", 2.0, 5);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "Ancient needs Ancient essence");
    EXPECT_EQ(inv2.grid()[cell].data, copy);
    EXPECT_EQ(inv2.count("ancient_essence"), 0);
}

TEST(GearBenchPlay, UnknownItemOrAction) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    UnitTest::EnsureItemDB();

    Inventory inv;
    const std::string data = ItemData::Set(Composed_MakeData("bronze"), "r", "2");
    inv.addInstance("weapon_sword", data);

    // The record held is not the one asked for: no such copy.
    GearBenchResult r = GearBenchPlay_Apply(inv, 1, "weapon_sword", ItemData::Set(data, "r", "1"), "", 2.0, 1);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "no such item");
    r = GearBenchPlay_Apply(inv, 7, "weapon_sword", data, "", 2.0, 1);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "unknown bench action");
}

TEST(GearBenchPlay, RejectsMalformedFields) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    UnitTest::EnsureItemDB();

    Inventory inv;
    const std::string data = ItemData::Set(Composed_MakeData("bronze"), "r", "2");
    inv.addInstance("weapon_sword", data);
    inv.add("shard_uncommon", 5);

    // Every refused call leaves the held copy and the shards untouched.
    auto refused = [&](int op, const std::string& item, const std::string& rec, const std::string& affix, const char* want) {
        const GearBenchResult r = GearBenchPlay_Apply(inv, op, item, rec, affix, 2.0, 1);
        EXPECT_FALSE(r.ok);
        EXPECT_EQ(r.error, want);
        EXPECT_NE(inv.findInstance("weapon_sword", data), -1);
        EXPECT_EQ(inv.count("shard_uncommon"), 5);
    };
    refused(0, "weapon_sword", data, "", "unknown bench action");
    refused(7, "weapon_sword", data, "", "unknown bench action");
    refused(3, "weapon_sword", "not a record", "", "bad bench request");
    refused(4, "", data, "", "bad bench request");
    refused(1, "", data, "", "bad bench request");
    refused(1, "weapon_sword", "not a record", "", "bad bench request");
    refused(1, "stone", data, "", "bad bench request");
    refused(2, "weapon_sword", data, "", "bad bench request");
    refused(2, "weapon_sword", data, "Dmg Pct;x", "bad bench request");
    refused(2, "weapon_sword", data, std::string(30, 'a'), "bad bench request");
}

TEST(GearBenchPlay, TransferWithinRange) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    UnitTest::EnsureItemDB();

    Inventory inv;
    const std::string src = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 2, 7);
    const std::string dst = Composed_MakeData("iron"); // tier 2, plain
    const int cellSrc = inv.addInstance("weapon_sword", src);
    const int cellDst = inv.addInstance("weapon_sword", dst);
    ASSERT_GE(cellSrc, 0);
    ASSERT_GE(cellDst, 0);
    inv.add("shard_rare", 5);

    GearBenchResult r = GearBenchPlay_Apply(inv, 5, "weapon_sword", src, "", 2.0, 9, "weapon_sword", dst);
    ASSERT_TRUE(r.ok) << r.error.c_str();
    EXPECT_EQ(inv.count("shard_rare"), 2);
    EXPECT_EQ(inv.findInstance("weapon_sword", src), -1);
    const std::string moved = inv.grid()[cellDst].data;
    EXPECT_EQ(Gear_RarityOf(moved), 2);
    const auto srcAffixes = Gear_AffixesOf(src);
    const auto dstAffixes = Gear_AffixesOf(moved);
    ASSERT_EQ(dstAffixes.size(), srcAffixes.size());
    for (size_t i = 0; i < srcAffixes.size(); ++i) EXPECT_EQ(dstAffixes[i].id, srcAffixes[i].id);
}

TEST(GearBenchPlay, TransferRefusals) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    UnitTest::EnsureItemDB();

    Inventory inv;
    const std::string src = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 2, 7);
    const std::string dst = Composed_MakeData("iron");
    const int cellSrc = inv.addInstance("weapon_sword", src);
    const int cellDst = inv.addInstance("weapon_sword", dst);
    ASSERT_GE(cellSrc, 0);
    ASSERT_GE(cellDst, 0);
    inv.add("shard_rare", 5);

    // Refused by range (10 m or off-body): the anvil is not close enough.
    GearBenchResult r = GearBenchPlay_Apply(inv, 5, "weapon_sword", src, "", 10.0, 9, "weapon_sword", dst);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "Needs an anvil within 4 m");
    EXPECT_EQ(inv.grid()[cellSrc].data, src);
    EXPECT_EQ(inv.grid()[cellDst].data, dst);
    EXPECT_EQ(inv.count("shard_rare"), 5);
    r = GearBenchPlay_Apply(inv, 5, "weapon_sword", src, "", -1.0, 9, "weapon_sword", dst);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "Needs an anvil within 4 m");
    EXPECT_EQ(inv.grid()[cellSrc].data, src);
    EXPECT_EQ(inv.grid()[cellDst].data, dst);
    EXPECT_EQ(inv.count("shard_rare"), 5);

    // The target record is not held: no such copy.
    const std::string notHeld = Composed_MakeData("steel");
    r = GearBenchPlay_Apply(inv, 5, "weapon_sword", src, "", 2.0, 9, "weapon_sword", notHeld);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "no such item");
    EXPECT_EQ(inv.grid()[cellSrc].data, src);
    EXPECT_EQ(inv.grid()[cellDst].data, dst);
    EXPECT_EQ(inv.count("shard_rare"), 5);

    // Malformed target fields: bad bench request.
    r = GearBenchPlay_Apply(inv, 5, "weapon_sword", src, "", 2.0, 9, "stone", dst);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "bad bench request");
    EXPECT_EQ(inv.grid()[cellSrc].data, src);
    EXPECT_EQ(inv.grid()[cellDst].data, dst);
    EXPECT_EQ(inv.count("shard_rare"), 5);
    r = GearBenchPlay_Apply(inv, 5, "weapon_sword", src, "", 2.0, 9, "weapon_sword", "not a record");
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "bad bench request");
    EXPECT_EQ(inv.grid()[cellSrc].data, src);
    EXPECT_EQ(inv.grid()[cellDst].data, dst);
    EXPECT_EQ(inv.count("shard_rare"), 5);
}

TEST(GearBenchPlay, EmptyRecordIsNotMalformed) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    UnitTest::EnsureItemDB();

    Inventory inv;
    inv.add("shard_uncommon", 5);

    // An empty record is a plain stack, not a bench copy: it is only refused once the copy is looked for.
    GearBenchResult r = GearBenchPlay_Apply(inv, 1, "weapon_sword", "", "", 2.0, 1);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "no such item");
    r = GearBenchPlay_Apply(inv, 2, "weapon_sword", "", "dmg_pct", 2.0, 1);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "no such item");
    EXPECT_EQ(inv.count("shard_uncommon"), 5);
}
#endif
