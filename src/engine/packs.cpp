#include "packs.h"
#include "inventory.h"
#include "itemdata.h"
#include "utils/logger.h"

#include <algorithm>
#include <cstring>

int Pack_Cells(int tier) {
    static constexpr int kCells[kPackTiers] = { 40, 60, 80, 100 };
    return kCells[std::clamp(tier, 0, kPackTiers - 1)];
}

uint32_t PackTable::create(int tier) {
    const uint32_t n = next++;
    Pack& p = packs[n];
    p.tier = std::clamp(tier, 0, kPackTiers - 1);
    p.cells.resize(Pack_Cells(p.tier));
    return n;
}

void PackTable::lose(uint32_t n, const char* why) {
    const auto it = packs.find(n);
    if (it == packs.end()) return;
    const int stacks = (int)std::count_if(it->second.cells.begin(), it->second.cells.end(), [](const PackCell& c) { return !c.id.empty(); });
    LOG_INFO("Packs", "pack %u destroyed (%s): %d stacks lost with it\n", n, why, stacks);
    packs.erase(it);
}

PackTable& Packs_Host() {
    static PackTable table;
    return table;
}

void Packs_AttachLocal(Inventory& inv) { inv.packs = &Packs_Host(); }
void Packs_Detach(Inventory& inv) { inv.packs = nullptr; }

uint32_t Pack_Number(const std::string& itemData) {
    if (itemData.empty()) return 0;
    return (uint32_t)std::max(0, ItemData::GetInt(itemData, "pk"));
}

const char* Pack_ItemId(int tier) {
    static constexpr const char* kIds[kPackTiers] = { "pouch", "backpack_1", "backpack_2", "backpack_3" };
    return kIds[std::clamp(tier, 0, kPackTiers - 1)];
}

bool Pack_Make(Inventory& inv, PackTable& table, int tier) {
    const uint32_t n = table.create(tier);
    if (inv.addInstance(Pack_ItemId(tier), ItemData::SetInt("", "pk", (int)n)) == -1) {
        table.lose(n, "no free cell"); // no orphan entry if the holder has nowhere to put it
        return false;
    }
    return true;
}

void Packs_Save(const PackTable& t, FILE* f) {
    for (const auto& [n, p] : t.packs) {
        fprintf(f, "pack %u %d %s\n", n, p.tier, p.upgrades.empty() ? "-" : p.upgrades.c_str());
        for (size_t i = 0; i < p.cells.size(); ++i) {
            const PackCell& c = p.cells[i];
            if (!c.id.empty()) fprintf(f, "pack_cell %u %zu %s %lld %lld\n", n, i, c.id.c_str(), (long long)c.centi, (long long)c.freshLeft);
        }
    }
    if (t.next > 1) fprintf(f, "pack_next %u\n", t.next);
}

bool Packs_LoadLine(PackTable& t, const char* tok, FILE* f) {
    if (strcmp(tok, "pack") == 0) {
        unsigned n = 0; int tier = 0; char upgrades[128] = {};
        if (fscanf(f, " %u %d %127s", &n, &tier, upgrades) != 3 || n == 0) return true;
        Pack& p = t.packs[n];
        p.tier = std::clamp(tier, 0, kPackTiers - 1);
        p.cells.assign(Pack_Cells(p.tier), PackCell{});
        p.upgrades = strcmp(upgrades, "-") == 0 ? "" : upgrades;
        t.next = std::max(t.next, n + 1);
        return true;
    }
    if (strcmp(tok, "pack_cell") == 0) {
        unsigned n = 0; int i = -1; char id[64] = {}; long long centi = 0, fresh = -1;
        if (fscanf(f, " %u %d %63s %lld %lld", &n, &i, id, &centi, &fresh) != 5) return true;
        const auto it = t.packs.find(n);
        if (it == t.packs.end() || i < 0 || i >= (int)it->second.cells.size() || centi <= 0) {
            LOG_WARN("Packs", "bad pack_cell line: pack %u cell %d %s\n", n, i, id);
            return true;
        }
        const std::string retired = RetiredItem(id);
        it->second.cells[i] = { retired.empty() ? std::string(id) : retired, std::min<int64_t>(centi, Inventory::kMaxSavedCenti), fresh }; // (#3552)
        return true;
    }
    if (strcmp(tok, "pack_next") == 0) {
        unsigned n = 0;
        if (fscanf(f, " %u", &n) == 1) t.next = std::max(t.next, (uint32_t)n);
        return true;
    }
    return false;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#5638): counting through packs, and no move, copy or reload makes or loses items ----
#include "unit_helpers.h"
#include "composed.h"

namespace {
struct PacksTest : ::testing::Test {
    PackTable table;
    void SetUp() override { UnitTest::EnsureItemDB(); }
    // A holder of a new pack of `tier` in hotbar cell `cell`.
    uint32_t Give(Inventory& inv, int tier, int cell = Inventory::kGrid) {
        const uint32_t n = table.create(tier);
        Hold(inv, n, cell);
        return n;
    }
    void Hold(Inventory& inv, uint32_t n, int cell = Inventory::kGrid) {
        inv.packs = &table;
        inv.grid()[cell] = InvSlot{ "pouch", 100 };
        inv.grid()[cell].data = ItemData::SetInt("", "pk", (int)n);
    }
    // Every `id` there is: in the inventories' own cells and in the table.
    double Total(const std::string& id, std::initializer_list<const Inventory*> invs) const {
        int64_t c = 0;
        for (const Inventory* inv : invs) for (const InvSlot& s : inv->grid()) if (s.id == id) c += s.centi;
        for (const auto& [n, p] : table.packs) for (const PackCell& cell : p.cells) if (cell.id == id) c += cell.centi;
        return c / 100.0;
    }
    std::string Save() const {
        FILE* f = UnitTest::ScratchFile();
        if (!f) { ADD_FAILURE() << "no scratch file"; return {}; }
        Packs_Save(table, f);
        rewind(f);
        std::string out; int c;
        while ((c = fgetc(f)) != EOF) out += (char)c;
        fclose(f);
        return out;
    }
    static PackTable Load(const std::string& text) {
        PackTable t;
        FILE* f = UnitTest::ScratchFile();
        if (!f) { ADD_FAILURE() << "no scratch file"; return t; }
        fputs(text.c_str(), f);
        rewind(f);
        char tok[64];
        while (fscanf(f, " %63s", tok) == 1) EXPECT_TRUE(Packs_LoadLine(t, tok, f)) << tok;
        fclose(f);
        return t;
    }
};
}

TEST_F(PacksTest, MovesInAndOutKeepTheTotal) {
    Inventory inv;
    const uint32_t n = Give(inv, 0);
    inv.add("stone", 250);
    ASSERT_TRUE(inv.packPut(n, 0, 250)); // three cells of at most 100
    EXPECT_EQ(table.packs[n].cells[2].centi, 5000);
    EXPECT_EQ(inv.count("stone"), 250);
    EXPECT_EQ(Total("stone", { &inv }), 250.0);
    EXPECT_FALSE(inv.packTake(n, 0, 101)) << "more than the cell holds";
    ASSERT_TRUE(inv.packTake(n, 0, 100));
    EXPECT_EQ(Total("stone", { &inv }), 250.0);
    EXPECT_EQ(inv.obtainedTotal("stone"), 250.0) << "taking out is not obtaining";
}

TEST_F(PacksTest, AFullTargetRefusesTheWholeMove) {
    Inventory inv;
    const uint32_t n = Give(inv, 0);
    for (PackCell& c : table.packs[n].cells) c = { "stone", kPackCellUnits * 100 - 100, -1 }; // room for 40 more
    inv.add("stone", 41);
    EXPECT_FALSE(inv.packPut(n, 0, 41));
    EXPECT_EQ(inv.grid()[0].centi, 4100);
    EXPECT_EQ(Total("stone", { &inv }), 40 * 99 + 41);
    for (int i = 0; i < Inventory::kSlots; ++i) if (inv.grid()[i].empty()) inv.grid()[i] = InvSlot{ "dirt", 100 };
    inv.grid()[0] = InvSlot{ "dirt", 100 };
    EXPECT_FALSE(inv.packTake(n, 0, 1)) << "no room in the inventory";
    EXPECT_EQ(table.packs[n].cells[0].centi, 9900);
}

TEST_F(PacksTest, PacksTakePlainItemsFromAHolderOnly) {
    Inventory inv, other;
    const uint32_t n = Give(inv, 0);
    other.packs = &table;
    other.add("stone", 5);
    EXPECT_FALSE(other.packPut(n, 0, 5)) << "not holding the pack";
    EXPECT_FALSE(inv.packPut(n, Inventory::kGrid, 1)) << "no pack inside a pack";
    inv.add("stone_pickaxe", 1); // a plain tool
    EXPECT_FALSE(inv.packPut(n, inv.findInstance("stone_pickaxe", ""), 1)) << "no tools yet";
}

TEST_F(PacksTest, OneBackpackAndTwoPouchesAreOpen) {
    Inventory inv;
    std::vector<uint32_t> ns;
    const int tiers[] = { 0, 0, 0, 1, 2 };
    for (int k = 0; k < 5; ++k) { ns.push_back(Give(inv, tiers[k], Inventory::kGrid + k)); table.packs[ns.back()].cells[0] = { "stone", 100 << k, -1 }; }
    EXPECT_EQ(inv.count("stone"), 1 + 2 + 8);
    EXPECT_FALSE(inv.packTake(ns[2], 0, 1)) << "the third pouch stays closed";
    EXPECT_FALSE(inv.packTake(ns[4], 0, 1)) << "the second backpack stays closed";
}

TEST_F(PacksTest, TwoCopiesOfARecordAreOnePack) {
    Inventory inv;
    const uint32_t n = Give(inv, 0);
    Hold(inv, n, Inventory::kGrid + 1);
    table.packs[n].cells[0] = { "stone", 1000, -1 };
    EXPECT_EQ(inv.count("stone"), 10);
    EXPECT_FALSE(inv.remove("stone", 11));
    ASSERT_TRUE(inv.remove("stone", 10));
    EXPECT_EQ(Total("stone", { &inv }), 0.0);
}

// Paying draws from the grid first, then the open packs; the what-if copy canCraft makes never touches the table.
TEST_F(PacksTest, PayingAndCraftingGoThroughPacks) {
    Inventory inv;
    const uint32_t n = Give(inv, 0);
    const Recipe* planks = nullptr;
    for (const Recipe& r : itemDB.recipes()) if (r.inputs.size() == 1 && r.inputs[0].second >= 1 && !Composed_Is(r.output) && !IsWildcardItem(r.inputs[0].first)) { planks = &r; break; }
    ASSERT_NE(planks, nullptr);
    const std::string in = planks->inputs[0].first;
    table.packs[n].cells[0] = { in, planks->inputs[0].second * 100, -1 };
    EXPECT_TRUE(inv.canCraft(*planks));
    EXPECT_TRUE(inv.canCraft(*planks)) << "asking twice";
    EXPECT_EQ(Total(in, { &inv }), planks->inputs[0].second);
    ASSERT_TRUE(inv.craft(*planks));
    EXPECT_EQ(Total(in, { &inv }), 0.0);
    EXPECT_FALSE(inv.craft(*planks));

    inv.add("dirt", 3);
    table.packs[n].cells[1] = { "dirt", 500, -1 };
    ASSERT_TRUE(inv.remove("dirt", 4));
    EXPECT_EQ(table.packs[n].cells[1].centi, 400);
}

// The pack lies in a shared chest and two players act on it in the same tick: the host runs their steps one after the other.
TEST_F(PacksTest, TwoPlayersOnOnePackInAChest) {
    Inventory a, b;
    a.packs = b.packs = &table;
    const uint32_t n = table.create(0);
    table.packs[n].cells[0] = { "stone", 6000, -1 };
    EXPECT_FALSE(a.packTake(n, 0, 60)) << "in the chest: nobody holds it";
    EXPECT_FALSE(b.packTake(n, 0, 60));
    Hold(a, n); // a takes it out of the chest first; b's request for the same pack is refused
    EXPECT_TRUE(a.packTake(n, 0, 60));
    EXPECT_FALSE(b.packTake(n, 0, 60));
    EXPECT_EQ(Total("stone", { &a, &b }), 60.0);
}

// Both hold a handle (a copied record): the second step sees what the first left.
TEST_F(PacksTest, TwoPlayersWithCopiesShareOneContent) {
    Inventory a, b;
    const uint32_t n = Give(a, 0);
    Hold(b, n);
    table.packs[n].cells[0] = { "stone", 6000, -1 };
    EXPECT_TRUE(a.packTake(n, 0, 60));
    EXPECT_FALSE(b.packTake(n, 0, 60));
    EXPECT_EQ(Total("stone", { &a, &b }), 60.0);
}

// (#3552) A pack_cell count near 2^63 is clamped like a slot's.
TEST_F(PacksTest, CellCountAtTheIntLimitIsClamped) {
    PackTable back = Load("pack 1 0 -\npack_cell 1 0 stone 9223372036854775807 -1\npack_cell 1 1 stone 1234 -1\n");
    ASSERT_EQ(back.packs.count(1u), 1u);
    EXPECT_EQ(back.packs[1].cells[0].centi, Inventory::kMaxSavedCenti);
    EXPECT_EQ(back.packs[1].cells[1].centi, 1234);
}

TEST_F(PacksTest, SaveAndReloadKeepsEveryCell) {
    const uint32_t n = table.create(2), gone = table.create(0);
    table.packs[n].cells[79] = { "stone", 1234, -1 };
    table.packs[n].cells[0] = { "berries", 200, 5000 };
    table.packs.erase(gone);
    const std::string text = Save();
    PackTable back = Load(text);
    ASSERT_EQ(back.packs.size(), 1u);
    EXPECT_EQ(back.packs[n].tier, 2);
    EXPECT_EQ(back.packs[n].cells[79].centi, 1234);
    EXPECT_EQ(back.packs[n].cells[0].freshLeft, 5000);
    EXPECT_EQ(back.create(0), gone + 1) << "a number is never used twice";
    back.packs.erase(gone + 1); back.next = table.next;
    table = back;
    EXPECT_EQ(Save(), text);
}

// The host dies after a move and before the next save: table and holder both come back from the same save.
TEST_F(PacksTest, ACrashBeforeTheSaveRollsBothSidesBack) {
    for (const bool in : { true, false }) {
        table = PackTable{};
        Inventory inv;
        const uint32_t n = Give(inv, 0);
        inv.add("stone", 50);
        table.packs[n].cells[0] = { "stone", 3000, -1 };
        const std::string saved = Save();
        const Inventory savedInv = inv;
        ASSERT_TRUE(in ? inv.packPut(n, 0, 50) : inv.packTake(n, 0, 30));
        table = Load(saved);
        inv = savedInv;
        EXPECT_EQ(Total("stone", { &inv }), 80.0);
    }
}

TEST_F(PacksTest, ADestroyedPackTakesItsContentsWithIt) {
    Inventory inv;
    const uint32_t n = Give(inv, 0);
    table.packs[n].cells[0] = { "stone", 100, -1 };
    table.lose(n, "test");
    EXPECT_EQ(table.packs.count(n), 0u);
    EXPECT_EQ(inv.count("stone"), 0);
}

TEST_F(PacksTest, MakingAPackMintsAFreshPkRecord) {
    Inventory inv;
    ASSERT_TRUE(Pack_Make(inv, table, 0));
    ASSERT_TRUE(Pack_Make(inv, table, 2));
    const InvSlot* pouch = nullptr; const InvSlot* pack2 = nullptr;
    for (const InvSlot& s : inv.grid()) {
        if (s.id == "pouch") pouch = &s;
        if (s.id == "backpack_2") pack2 = &s;
    }
    ASSERT_NE(pouch, nullptr);
    ASSERT_NE(pack2, nullptr);
    const uint32_t n0 = Pack_Number(pouch->data), n2 = Pack_Number(pack2->data);
    EXPECT_NE(n0, 0u); EXPECT_NE(n2, 0u); EXPECT_NE(n0, n2);
    ASSERT_EQ(table.packs.count(n0), 1u); ASSERT_EQ(table.packs.count(n2), 1u);
    EXPECT_EQ(table.packs[n0].tier, 0);
    EXPECT_EQ(table.packs[n2].tier, 2);
    EXPECT_EQ((int)table.packs[n0].cells.size(), Pack_Cells(0));
    EXPECT_EQ((int)table.packs[n2].cells.size(), Pack_Cells(2));
    EXPECT_EQ(Pack_Cells(0), 40); EXPECT_EQ(Pack_Cells(2), 80);
    EXPECT_STREQ(Pack_ItemId(9), "backpack_3");
    EXPECT_STREQ(Pack_ItemId(-1), "pouch");
}

TEST_F(PacksTest, AttachLocalAndDetach) {
    Inventory inv;
    EXPECT_EQ(inv.packs, nullptr);
    Packs_AttachLocal(inv);
    EXPECT_EQ(inv.packs, &Packs_Host());
    Packs_Detach(inv);
    EXPECT_EQ(inv.packs, nullptr);
}

TEST_F(PacksTest, PlainAddNeverMintsAPack) {
    Inventory inv;
    inv.add("pouch", 1);
    EXPECT_EQ(table.packs.size(), 0u);
    const InvSlot* pouch = nullptr;
    for (const InvSlot& s : inv.grid()) if (s.id == "pouch") pouch = &s;
    ASSERT_NE(pouch, nullptr);
    EXPECT_TRUE(pouch->data.empty());
    EXPECT_EQ(Pack_Number(pouch->data), 0u);
}

TEST_F(PacksTest, MakingAPackInAFullInventoryLeavesNoOrphan) {
    Inventory inv;
    for (int i = 0; i < Inventory::kSlots; ++i) inv.grid()[i] = InvSlot{ "dirt", 100 };
    EXPECT_FALSE(Pack_Make(inv, table, 1));
    EXPECT_EQ(table.packs.size(), 0u);
}
#endif
