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

// (#3353) One bench action on the copy `item`/`data` holds: op 1 salvages it, op 2 adds `affix` to it, op 3 rerolls the
// affixes, op 4 raises the rarity by one. The range check comes first (the bench is the anvil), then the copy is found by its
// class and record.
GearBenchResult GearBenchPlay_Apply(Inventory& inv, int op, const std::string& item, const std::string& data, const std::string& affix, double anvilDist, uint64_t seed) {
    GearBenchResult result;
    if (op < 1 || op > 4) { result.error = "unknown bench action"; return result; }
    if (item.empty() || item.size() > 64 || Gear_KindsOf(item).empty() || (!data.empty() && (data.size() > 255 || !ItemData::Valid(data)))) { result.error = "bad bench request"; return result; }
    if (op == 2) { bool ok = !affix.empty() && affix.size() <= 24; for (char c : affix) if (!(c == '_' || (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9'))) ok = false; if (!ok) { result.error = "bad bench request"; return result; } }
    if (anvilDist < 0.0 || anvilDist > kGearBenchRange) { result.error = "Needs an anvil within 4 m"; return result; }
    const int cell = inv.findInstance(item, data);
    if (cell < 0) { result.error = "no such item"; return result; }
    if (op == 1) return GearBench_Salvage(inv, cell);
    if (op == 2) return GearBench_AddAffix(inv, cell, affix, seed);
    if (op == 3) return GearBench_Reroll(inv, cell, seed);
    if (op == 4) return GearBench_Raise(inv, cell, seed);
    result.error = "unknown bench action";
    return result;
}

// (#3353) A bench click by the local player. Joined: sends the request. Otherwise: applies locally and toasts the result.
void GearBenchPlay_Do(Scene& world, int op, const std::string& item, const std::string& data, const std::string& affix) {
    if (gGearBenchRequest) {
        gGearBenchRequest(op, item, data, affix);
        return;
    }
    const double dist = GearBenchPlay_AnvilDistance(world);
    const uint64_t seed = ((uint64_t)(uint32_t)GetRandomValue(0, 0x7FFFFFFF) << 32) | (uint32_t)GetRandomValue(0, 0x7FFFFFFF);
    const GearBenchResult res = GearBenchPlay_Apply(inventory, op, item, data, affix, dist, seed);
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
    }
    Audio_Play(Sfx::Craft, 0.5f);
}

// (#3353) The gear bench section of the Crafting tab: the shards held, then each gear copy in the bag. A copy above Common
// offers Salvage (what it yields), Reroll (a new roll of its affixes) and Raise (one rarity up, while the rarity below Ancient
// is priced); a plain one lists the affixes it may take with their tier range and the shard cost.
// Shown near an anvil, or when the bag holds something to salvage (then it says to go to one). The buttons ask the bench
// (GearBenchPlay_Do): the local inventory offline, the server when joined. `Row` copies the record before the click, because
// the click changes the slot it was read from.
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
    const auto colour = [](int rarity) { const unsigned c = Gear_RarityColour(rarity); return ImVec4(((c >> 16) & 255) / 255.0f, ((c >> 8) & 255) / 255.0f, (c & 255) / 255.0f, 1.0f); };
    // A bordered child of at most 45% of the column, so the recipes stay in reach; its lists scroll. A click is acted on after
    // the child ends (the action changes the inventory the lists were built from).
    struct Act { int op = 0; Row row; std::string affix; } act;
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
        const std::string name = Composed_DisplayName(row.id, row.data);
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
                // Mythic stops here: the step above is priced in a currency the bench does not spend.
                ImGui::TextDisabled("    Ancient needs Ancient essence");
            }
            if (go) act = { 1, row, "" };
        } else {
            const int tier = Gear_TierOf(row.id, row.data), cost = GearBench_AffixCost(tier);
            const bool afford = inventory.count("shard_uncommon") >= cost;
            ImGui::TextColored(colour(0), "%s (plain)", name.c_str());
            ImGui::TextDisabled("    one affix for %d Uncommon shards; it becomes Uncommon", cost);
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
        ImGui::PopID();
    }
    ImGui::PopTextWrapPos();
    ImGui::EndChild();
    if (act.op != 0) GearBenchPlay_Do(world, act.op, act.row.id, act.row.data, act.affix);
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
    r = GearBenchPlay_Apply(inv, 9, "weapon_sword", data, "", 2.0, 1);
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
    refused(5, "weapon_sword", ItemData::Set(data, "r", "1"), "", "unknown bench action");
    refused(3, "weapon_sword", "not a record", "", "bad bench request");
    refused(4, "", data, "", "bad bench request");
    refused(1, "", data, "", "bad bench request");
    refused(1, "weapon_sword", "not a record", "", "bad bench request");
    refused(1, "stone", data, "", "bad bench request");
    refused(2, "weapon_sword", data, "", "bad bench request");
    refused(2, "weapon_sword", data, "Dmg Pct;x", "bad bench request");
    refused(2, "weapon_sword", data, std::string(30, 'a'), "bad bench request");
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
