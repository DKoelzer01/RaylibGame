// The gear tooltip's compare lines (#3351): see geartip.h.
#include "geartip.h"
#include "armour.h"
#include "composed.h"
#include "damage.h"
#include "itemdata.h"

#include <cmath>
#include <cstdio>

namespace {
constexpr unsigned kBetter = 0x5AC85A, kWorse = 0xE65A5A; // green up, red down
// The resistance rows in DamageType's own order; a type with no label here gets no row.
const char* const kResLabel[(int)DamageType::Count] = { "Blunt", "Slash", "Pierce", "Heat", "Cold", "Energy" };

// One row: the delta under `fmt`, kept only when |delta| passes `thr`. `lowerIsBetter` flips the colour (weight).
void AddRow(std::vector<GearLine>& out, const std::string& prefix, const std::string& what, const char* fmt, double delta, double thr, bool lowerIsBetter) {
    if (std::fabs(delta) < thr) return;
    const bool good = lowerIsBetter ? delta < 0.0 : delta > 0.0;
    char buf[64];
    snprintf(buf, sizeof(buf), fmt, delta);
    out.push_back(GearLine{ prefix + what + " " + buf, good ? kBetter : kWorse });
}

// Durability is the one row a weapon shares with armour: strokes, a whole number.
void AddDurability(std::vector<GearLine>& out, const std::string& prefix, int mine, int other) {
    const int d = mine - other;
    if (std::abs(d) < 1) return;
    char buf[64];
    snprintf(buf, sizeof(buf), "%+d", d);
    out.push_back(GearLine{ prefix + "Durability " + buf, d > 0 ? kBetter : kWorse });
}

// The rows of two pieces of the same slot, in the order the tooltip reads them: armour, poise, the six resistances, weight,
// durability. `worn` picks the words ("vs worn:" for the piece on the body, "vs held:" for the one in hand).
std::vector<GearLine> ArmourLines(const std::string& id, const std::string& data, const std::string& otherData, bool worn) {
    const ArmourStatBlock a = ArmourStatsOf(id, data), b = ArmourStatsOf(id, otherData);
    std::vector<GearLine> out;
    const std::string prefix = std::string(worn ? "vs worn: " : "vs held: ");
    AddRow(out, prefix, "Armour", "%+.1f", a.flat - b.flat, 0.05, false);
    AddRow(out, prefix, "Poise", "%+.1f", a.poise - b.poise, 0.05, false);
    for (int i = 0; i < (int)DamageType::Count; ++i)
        if (kResLabel[i]) AddRow(out, prefix, kResLabel[i], "%+.0f%%", (a.res[i] - b.res[i]) * 100.0, 0.5, false); // % points
    AddRow(out, prefix, "Weight", "%+.1f kg", a.weight - b.weight, 0.05, true);
    AddDurability(out, prefix, a.durability, b.durability);
    return out;
}

std::vector<GearLine> WeaponLines(const std::string& id, const std::string& data, const std::string& otherId, const std::string& otherData) {
    const ComposedStats a = Composed_Stats(id, data), b = Composed_Stats(otherId, otherData);
    std::vector<GearLine> out;
    const std::string prefix = "vs held: ";
    AddRow(out, prefix, "Damage", "%+.1f", a.damage - b.damage, 0.05, false);
    AddDurability(out, prefix, a.durability, b.durability);
    return out;
}
} // namespace

std::vector<GearLine> GearTip_Lines(const std::string& id, const std::string& data, const std::string& otherId, const std::string& otherData) {
    if (otherId.empty()) return {}; // nothing to compare with
    if (id.rfind("armour_", 0) == 0) { // two pieces of the same slot: their blocks decide whether they can be compared
        if (otherId != id) return {};
        const ArmourStatBlock a = ArmourStatsOf(id, data), b = ArmourStatsOf(id, otherData);
        return a.valid && b.valid ? ArmourLines(id, data, otherData, true) : std::vector<GearLine>{};
    }
    if (id.rfind("weapon_", 0) == 0 && otherId.rfind("weapon_", 0) == 0) { // any two weapons (a sword against the mace in hand)
        const ComposedStats a = Composed_Stats(id, data), b = Composed_Stats(otherId, otherData);
        return a.valid && b.valid ? WeaponLines(id, data, otherId, otherData) : std::vector<GearLine>{};
    }
    return {}; // neither armour nor a weapon (a tool, a block, ...): nothing to compare
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
struct GearTipTablesGuard { // the default tables back after a test loads them
    ~GearTipTablesGuard() { Armour_Load(); Composed_Load(); }
};
}

TEST(GearTip, CompareLines) {
    GearTipTablesGuard g;
    Armour_Load(); Composed_Load();
    const std::string rare = ItemData::Set(ItemData::Set(Armour_DefaultData("bronze"), "r", "2"), "a", "res_slash:60,flat_armour:1200");
    const std::vector<GearLine> lines = GearTip_Lines("armour_chest", rare, "armour_chest", Armour_DefaultData("bronze"));
    ASSERT_EQ(lines.size(), 2u);
    EXPECT_EQ(lines[0].text, "vs worn: Armour +0.5"); EXPECT_EQ(lines[0].rgb, 0x5AC85A);
    EXPECT_EQ(lines[1].text, "vs worn: Slash +2%"); EXPECT_EQ(lines[1].rgb, 0x5AC85A);
}

TEST(GearTip, WeaponCompare) {
    GearTipTablesGuard g;
    Armour_Load(); Composed_Load();
    const std::string sword = Composed_MakeData("bronze");
    const std::string better = ItemData::Set(ItemData::Set(sword, "r", "2"), "a", "dmg_pct:111");
    const std::vector<GearLine> lines = GearTip_Lines("weapon_sword", better, "weapon_sword", sword);
    ASSERT_EQ(lines.size(), 1u);
    EXPECT_EQ(lines[0].text, "vs held: Damage +1.0"); EXPECT_EQ(lines[0].rgb, 0x5AC85A);
}

TEST(GearTip, WorseWeightIsRed) {
    GearTipTablesGuard g;
    Armour_Load(); Composed_Load();
    const std::string plain = Armour_DefaultData("bronze");
    const std::string lighter = ItemData::Set(plain, "a", "lighter:100"); // 6.4 kg -> 5.76 kg
    const std::vector<GearLine> lines = GearTip_Lines("armour_chest", plain, "armour_chest", lighter);
    ASSERT_EQ(lines.size(), 1u);
    EXPECT_EQ(lines[0].text, "vs worn: Weight +0.6 kg"); EXPECT_EQ(lines[0].rgb, 0xE65A5A);
}

TEST(GearTip, Nothing) {
    GearTipTablesGuard g;
    Armour_Load(); Composed_Load();
    const std::string chest = Armour_DefaultData("bronze"), sword = Composed_MakeData("bronze");
    EXPECT_TRUE(GearTip_Lines("armour_chest", chest, "armour_chest", chest).empty());
    EXPECT_TRUE(GearTip_Lines("weapon_sword", sword, "armour_chest", chest).empty());
    EXPECT_TRUE(GearTip_Lines("armour_chest", chest, "", "").empty());
}
#endif // RAYLIBGAME_UNIT_TESTS
