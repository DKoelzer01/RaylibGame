// Armour worn over the suit (#1220): see armour.h.
#include "armour.h"
#include "composed.h"
#include "gear.h"
#include "inventory.h"
#include "itemdata.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>

namespace {
std::vector<ArmourMaterial> table;
bool loaded = false;

std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n"), b = s.find_last_not_of(" \t\r\n");
    return a == std::string::npos ? std::string() : s.substr(a, b - a + 1);
}
std::vector<std::string> SplitOn(const std::string& s, char sep) {
    std::vector<std::string> out;
    size_t start = 0, at;
    while ((at = s.find(sep, start)) != std::string::npos) { out.push_back(Trim(s.substr(start, at - start))); start = at + 1; }
    out.push_back(Trim(s.substr(start)));
    return out;
}
// A number is the whole value: strtof leaves `*end == '\0'`, so "1.5kg" is no number.
bool ToFloat(const std::string& v, float& out) { char* end = nullptr; out = strtof(v.c_str(), &end); return end && end != v.c_str() && *end == '\0'; }
bool IsRole(const std::string& r) { return r == "plate" || r == "lining" || r == "fittings"; }
void EnsureLoaded() { if (!loaded) Armour_Load(); }
}

bool Armour_ParseLine(const std::string& line, ArmourMaterial& out, std::string* err) {
    ArmourMaterial m;
    const auto parts = SplitOn(line, '|');
    if (parts.size() < 3 || parts[0].empty()) { if (err) *err = "expected 'material | role | key=value ...'"; return false; }
    m.id = parts[0]; m.role = parts[1];
    if (!IsRole(m.role)) { if (err) *err = m.id + ": unknown role '" + m.role + "'"; return false; }
    if (!Composed_Material(m.id)) { if (err) *err = m.id + ": not a part material (part_materials.txt)"; return false; }
    std::istringstream is(parts[2]);
    std::string tok;
    while (is >> tok) {
        const size_t eq = tok.find('=');
        if (eq == std::string::npos) { if (err) *err = m.id + ": expected key=value, got '" + tok + "'"; return false; }
        const std::string key = tok.substr(0, eq), v = tok.substr(eq + 1);
        float f = 0.0f;
        if (key == "flat" || key == "poise" || key == "kg") {
            if (!ToFloat(v, f) || f < 0.0f) { if (err) *err = m.id + ": bad value for " + key + ": '" + v + "'"; return false; }
            (key == "flat" ? m.flat : key == "poise" ? m.poise : m.kg) = f;
        } else if (key == "resist") { // type:share,type:share; share 0..1
            for (const std::string& p : SplitOn(v, ',')) {
                const size_t colon = p.find(':');
                bool found = false;
                if (colon != std::string::npos && ToFloat(Trim(p.substr(colon + 1)), f) && f >= 0.0f && f <= 1.0f)
                    for (int t = 0; t < (int)DamageType::Count; ++t)
                        if (Trim(p.substr(0, colon)) == DamageType_Name((DamageType)t)) { m.res[t] = f; found = true; }
                if (!found) { if (err) *err = m.id + ": bad resist entry '" + p + "'"; return false; }
            }
        } else { if (err) *err = m.id + ": unknown key '" + key + "'"; return false; }
    }
    out = m;
    return true;
}

bool Armour_LoadText(const std::string& text) {
    std::vector<ArmourMaterial> out;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        ArmourMaterial m; std::string err;
        if (!Armour_ParseLine(line, m, &err)) return false;
        for (const ArmourMaterial& o : out) if (o.id == m.id && o.role == m.role) return false; // a material once per role
        out.push_back(m);
    }
    table = std::move(out);
    loaded = true;
    return true;
}

bool Armour_Load(const char* path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    std::stringstream ss; ss << f.rdbuf();
    return Armour_LoadText(ss.str());
}

const ArmourMaterial* Armour_Material(const std::string& id, const std::string& role) {
    EnsureLoaded();
    for (const ArmourMaterial& m : table) if (m.id == id && m.role == role) return &m;
    return nullptr;
}

const char* ArmourSlot_Name(ArmourSlot s) {
    switch (s) {
        case ArmourSlot::Head: return "head";
        case ArmourSlot::Chest: return "chest";
        case ArmourSlot::Legs: return "legs";
        case ArmourSlot::Feet: return "feet";
        default: return "?";
    }
}
const char* LoadClass_Name(LoadClass c) {
    switch (c) {
        case LoadClass::Light: return "light";
        case LoadClass::Medium: return "medium";
        case LoadClass::Heavy: return "heavy";
        default: return "?";
    }
}
const char* Armour_ClassOf(ArmourSlot s) {
    switch (s) {
        case ArmourSlot::Head: return "armour_head";
        case ArmourSlot::Chest: return "armour_chest";
        case ArmourSlot::Legs: return "armour_legs";
        case ArmourSlot::Feet: return "armour_feet";
        default: return "";
    }
}
int Armour_SlotOfClass(const std::string& cls) {
    for (int i = 0; i < kArmourSlots; ++i) if (cls == Armour_ClassOf((ArmourSlot)i)) return i;
    return -1;
}

ArmourStatBlock ArmourStats(ArmourSlot slot, const std::string& plate, const std::string& lining, const std::string& fittings, int qualityPct) {
    ArmourStatBlock b;
    const int si = (int)slot;
    const ArmourMaterial* P = Armour_Material(plate, "plate");
    const ArmourMaterial* L = Armour_Material(lining, "lining");
    const ArmourMaterial* F = Armour_Material(fittings, "fittings");
    const PartMaterial* cp = Composed_Material(plate);
    const PartMaterial* cl = Composed_Material(lining);
    const PartMaterial* cf = Composed_Material(fittings);
    if (si < 0 || si >= kArmourSlots || !P || !L || !F || !cp || !cl || !cf) return b;
    b.valid = true;
    const float q = std::clamp(qualityPct, kComposedQualityMin, kComposedQualityMax) / 100.0f;
    const float share = ArmourTune::kSlotShare[si];
    b.flat = share * q * (P->flat + L->flat + F->flat);
    for (int i = 0; i < (int)DamageType::Count; ++i) b.res[i] = share * q * (P->res[i] + L->res[i] + F->res[i]);
    b.poise = share * q * (P->poise + L->poise + F->poise);
    b.weight = share * (P->kg + L->kg + F->kg);
    b.durability = (int)std::lround(25.0f * cp->toughness * cl->factor * cf->factor * q);
    return b;
}

ArmourStatBlock ArmourStatsOf(const std::string& cls, const std::string& data) {
    const int s = Armour_SlotOfClass(cls);
    if (s < 0 || data.empty()) return ArmourStatBlock{};
    ArmourStatBlock b = ArmourStats((ArmourSlot)s, ItemData::Get(data, "h"), ItemData::Get(data, "g"), ItemData::Get(data, "b"), ItemData::GetInt(data, "q", 100));
    b.wear = std::max(0, ItemData::GetInt(data, "w", 0));
    const GearMods m = Gear_ModsOf(cls, data);
    if (b.valid) b.durability = (int)std::lround(b.durability * (1.0f + m.get("durability")));
    if (b.broken()) { // worn out: it keeps its weight and protects nothing
        b.flat = 0.0f; b.poise = 0.0f; b.coldRelief = 0.0f;
        for (float& r : b.res) r = 0.0f;
    } else if (b.valid) {
        b.flat += m.get("flat_armour");
        for (int i = 0; i < (int)DamageType::Count; ++i) {
            b.resBonus[i] = m.get(std::string("res_") + DamageType_Name((DamageType)i)) + m.get("res_all");
            b.res[i] += b.resBonus[i];
        }
        b.weight *= 1.0f - m.get("lighter");
        b.heat = m.get("depth_heat") > 0.0f ? 1 : 0;
        b.gasFilter = m.get("gas_filter") > 0.0f;
        b.vacuum = m.get("vacuum_seal") > 0.0f;
        if (!b.vacuum) { // no gear row for vacuum_seal yet, so Gear_ModsOf drops it: read the raw affixes directly
            for (const GearAffix& a : Gear_AffixesOf(data)) if (a.id == "vacuum_seal" && a.milli > 0) b.vacuum = true;
        }
        b.coldRelief = std::clamp(m.get("cold_share"), 0.0f, 1.0f);
    }
    return b;
}

std::vector<std::string> Armour_Sets() {
    EnsureLoaded();
    std::vector<std::string> sets;
    for (const ArmourMaterial& m : table) if (m.role == "plate") sets.push_back(m.id);
    return sets;
}
std::string Armour_DefaultData(const std::string& plate, int qualityPct) { return Composed_MakeData(plate, "fibre", plate, qualityPct); }
void Armour_Dress(ArmourWorn& w, const std::string& set) {
    const bool known = Armour_Material(set, "plate") != nullptr;
    for (int i = 0; i < kArmourSlots; ++i) {
        w.id[i] = known ? Armour_ClassOf((ArmourSlot)i) : "";
        w.data[i] = known ? Armour_DefaultData(set) : "";
    }
}
Resistances Armour_SetResist(const std::string& set) {
    ArmourWorn w;
    Armour_Dress(w, set);
    return Armour_Totals(w).res;
}

ArmourTotals Armour_Totals(const ArmourWorn& w) {
    ArmourTotals t;
    float bonus[(int)DamageType::Count] = {};
    float coldRelief = 0.0f;
    for (int s = 0; s < kArmourSlots; ++s) {
        if (w.id[s].empty()) continue;
        const ArmourStatBlock b = ArmourStatsOf(w.id[s], w.data[s]);
        if (!b.valid) continue;
        t.res.armour += b.flat;
        t.poise += b.poise;
        t.weight += b.weight;
        t.heat = std::max(t.heat, b.heat);
        t.gasFilter = t.gasFilter || b.gasFilter;
        t.vacuum = t.vacuum || b.vacuum;
        coldRelief += b.coldRelief;
        for (int i = 0; i < (int)DamageType::Count; ++i) { t.res.r[i] += b.res[i] - b.resBonus[i]; bonus[i] += b.resBonus[i]; }
    }
    // (#3687) the materials' sum is held at the soft cap, then the bonuses add past it up to the hard cap
    for (int i = 0; i < (int)DamageType::Count; ++i)
        t.res.r[i] = std::clamp(std::min(t.res.r[i], ArmourTune::kResistSoftCap) + bonus[i], -1.0f, ArmourTune::kResistCap);
    t.coldShare = 1.0f - std::min(coldRelief, ArmourTune::kColdReliefCap); // (#3668) one cap for every piece, never 0
    return t;
}
LoadClass Armour_LoadClassOf(float kg) {
    if (kg < ArmourTune::kLightMaxKg) return LoadClass::Light;
    if (kg < ArmourTune::kMediumMaxKg) return LoadClass::Medium;
    return LoadClass::Heavy;
}
float Armour_StaminaScale(LoadClass c) {
    if (c == LoadClass::Medium) return ArmourTune::kStaminaMedium;
    if (c == LoadClass::Heavy) return ArmourTune::kStaminaHeavy;
    return 1.0f;
}
bool Armour_AddWear(ArmourWorn& w, int strokes) {
    bool broke = false;
    for (int s = 0; s < kArmourSlots; ++s) {
        if (w.id[s].empty()) continue;
        const ArmourStatBlock b = ArmourStatsOf(w.id[s], w.data[s]);
        if (!b.valid || b.broken()) continue;
        w.data[s] = ItemData::SetInt(w.data[s], "w", std::min(b.durability, b.wear + std::max(0, strokes)));
        broke = broke || b.wear + std::max(0, strokes) >= b.durability;
    }
    return broke;
}

bool Armour_Wear(ArmourWorn& w, Inventory& inv, const std::string& id, const std::string& data) {
    const int slot = Armour_SlotOfClass(id);
    if (slot < 0 || !ArmourStatsOf(id, data).valid) return false;
    const int cell = inv.findInstance(id, data);
    if (cell < 0) return false;
    inv.takeInstance(cell); // the freed cell takes the piece it replaces
    if (!w.id[slot].empty() && inv.addInstance(w.id[slot], w.data[slot]) < 0) { // (cannot happen: a cell was just freed)
        inv.addInstance(id, data);
        return false;
    }
    w.id[slot] = id;
    w.data[slot] = data;
    return true;
}

bool Armour_TakeOff(ArmourWorn& w, Inventory& inv, ArmourSlot slot) {
    const int i = (int)slot;
    if (i < 0 || i >= kArmourSlots || w.id[i].empty()) return false;
    if (inv.addInstance(w.id[i], w.data[i]) < 0) return false; // no free cell: it stays worn (the bag warns it is full)
    w.id[i].clear();
    w.data[i].clear();
    return true;
}

void Armour_Save(FILE* f, const ArmourWorn& w) {
    bool any = false;
    for (int i = 0; i < kArmourSlots; ++i) if (!w.id[i].empty()) any = true;
    if (!any) return;
    fprintf(f, "armour_worn");
    for (int i = 0; i < kArmourSlots; ++i) {
        if (w.id[i].empty()) fprintf(f, " -");
        else fprintf(f, " %s@%s", w.id[i].c_str(), w.data[i].c_str());
    }
    fprintf(f, "\n");
}

bool Armour_LoadLine(const char* tok, FILE* f, ArmourWorn& w) {
    if (std::strcmp(tok, "armour_worn") != 0) return false;
    char buf[256];
    for (int i = 0; i < kArmourSlots; ++i) {
        if (fscanf(f, " %255s", buf) != 1) break;
        w.id[i].clear(); w.data[i].clear();
        const char* at = std::strchr(buf, '@');
        if (!at) continue; // "-" or junk: empty
        const std::string id(buf, at - buf), data(at + 1);
        if (Armour_SlotOfClass(id) != i || !ArmourStatsOf(id, data).valid) continue; // a piece for another slot, or unknown parts
        w.id[i] = id; w.data[i] = data;
    }
    return true;
}

std::string Armour_Text(const std::string& cls, const std::string& data) {
    const ArmourStatBlock b = ArmourStatsOf(cls, data);
    if (!b.valid) return std::string();
    auto nameOf = [](const std::string& m) { const PartMaterial* p = Composed_Material(m); return p ? p->name : m; };
    std::string name = Composed_DisplayName(cls, data);
    if (name.empty()) name = cls;
    char buf[320];
    std::ostringstream out;
    out << name << "\n";
    snprintf(buf, sizeof(buf), "%s armour, quality %d%%\n", ArmourSlot_Name((ArmourSlot)Armour_SlotOfClass(cls)),
             std::clamp(ItemData::GetInt(data, "q", 100), kComposedQualityMin, kComposedQualityMax));
    out << buf;
    snprintf(buf, sizeof(buf), "Armour %.1f  Poise +%.1f  Weight %.1f kg\n", b.flat, b.poise, b.weight);
    out << buf;
    out << "Resists: ";
    bool any = false;
    for (int i = 0; i < (int)DamageType::Count; ++i) {
        if (b.res[i] <= 0.0f) continue;
        snprintf(buf, sizeof(buf), "%s%s %.0f%%", any ? ", " : "", DamageType_Name((DamageType)i), b.res[i] * 100.0f);
        out << buf;
        any = true;
    }
    if (!any) out << "none";
    out << "\nPlate: " << nameOf(ItemData::Get(data, "h")) << "  Lining: " << nameOf(ItemData::Get(data, "g")) << "  Fittings: " << nameOf(ItemData::Get(data, "b")) << "\n";
    if (b.broken()) out << "Worn out: it protects nothing\n";
    else { snprintf(buf, sizeof(buf), "Durability %d/%d\n", b.durability - b.wear, b.durability); out << buf; }
    return out.str();
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "playersession.h"
#include "survival.h"

namespace {
struct ArmourTablesGuard { // the default table back after a test swaps it
    ~ArmourTablesGuard() { Armour_Load(); }
};
}

TEST(Armour, ParsesAMaterialRow) {
    ArmourTablesGuard g;
    ArmourMaterial m; std::string err;
    ASSERT_TRUE(Armour_ParseLine("bronze | plate | flat=1.5 poise=2 kg=3 resist=blunt:0.2,slash:0.1", m, &err)) << err;
    EXPECT_EQ(m.id, "bronze"); EXPECT_EQ(m.role, "plate");
    EXPECT_FLOAT_EQ(m.flat, 1.5f); EXPECT_FLOAT_EQ(m.poise, 2.0f); EXPECT_FLOAT_EQ(m.kg, 3.0f);
    EXPECT_FLOAT_EQ(m.res[(int)DamageType::Blunt], 0.2f);
    EXPECT_FLOAT_EQ(m.res[(int)DamageType::Slash], 0.1f);
    EXPECT_FLOAT_EQ(m.res[(int)DamageType::Pierce], 0.0f);
    EXPECT_FALSE(Armour_ParseLine("bronze | cape | flat=1", m, &err)) << "unknown role";
    EXPECT_FALSE(Armour_ParseLine("unobtainium | plate | flat=1", m, &err)) << "no such part material";
    EXPECT_FALSE(Armour_ParseLine("bronze | plate | colour=red", m, &err)) << "unknown key";
    EXPECT_FALSE(Armour_ParseLine("bronze | plate | resist=blunt:1.5", m, &err)) << "share over 1";
    EXPECT_FALSE(Armour_LoadText("bronze | plate | flat=1\nbronze | plate | flat=2\n")) << "a material once per role";
}

TEST(Armour, DefaultFileLoadsFourSets) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_Load());
    const std::vector<std::string> sets = Armour_Sets();
    ASSERT_EQ(sets.size(), 5u);
    EXPECT_EQ(sets[0], "leather"); EXPECT_EQ(sets[1], "bronze"); EXPECT_EQ(sets[2], "iron"); EXPECT_EQ(sets[3], "steel");
    EXPECT_EQ(sets[4], "chitin");
    EXPECT_EQ(Armour_SlotOfClass("armour_legs"), 2);
    EXPECT_EQ(Armour_SlotOfClass("weapon_sword"), -1);
    EXPECT_STREQ(Armour_ClassOf(ArmourSlot::Feet), "armour_feet");
}

TEST(Armour, ChitinPlateShips) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_Load());
    ASSERT_NE(Composed_Material("chitin"), nullptr) << "part_materials.txt has no chitin row";
    const ArmourMaterial* m = Armour_Material("chitin", "plate");
    ASSERT_NE(m, nullptr) << "armour_materials.txt has no chitin plate row";
    EXPECT_GT(m->flat, 1.0f) << "more protection than the leather plate (flat 1.0)";
    EXPECT_LT(m->flat, 1.8f) << "less protection than bronze (flat 1.8)";
    EXPECT_LT(m->kg, 4.5f) << "lighter than the leather plate (4.5 kg)";
}

TEST(Armour, BridgingMetalPartMaterialRows) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_Load());
    const char* ids[] = {"copper", "gold", "aluminium", "brass", "invar", "electrum"};
    for (const char* id : ids) {
        const PartMaterial* m = Composed_Material(id);
        ASSERT_NE(m, nullptr) << id << " has no part_materials.txt row";
        EXPECT_GE(m->tier, 1) << id;
        EXPECT_LE(m->tier, 4) << id << " tool tier clamps to 1..4";
        EXPECT_GT(m->hardness, 0.0f) << id;
        EXPECT_GT(m->toughness, 0.0f) << id;
        EXPECT_GT(m->density, 0.0f) << id;
    }
}

// The hide set (leather plate, fibre lining, leather fittings) keeps the numbers the data-only slice had: flat 1, 6 kg,
// blunt .45 slash .30 pierce .35 heat .10 cold .30; against an 8 slash hit that is 8 x .7 - 1 = 4.6 (42% stopped).
TEST(Armour, HideSetKeepsItsNumbers) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_Load());
    ArmourWorn w; Armour_Dress(w, "leather");
    const ArmourTotals t = Armour_Totals(w);
    EXPECT_NEAR(t.res.armour, 1.0f, 0.01f);
    EXPECT_NEAR(t.weight, 6.0f, 0.05f);
    EXPECT_NEAR(t.poise, 0.0f, 0.01f);
    EXPECT_NEAR(t.res.r[(int)DamageType::Blunt], 0.45f, 0.005f);
    EXPECT_NEAR(t.res.r[(int)DamageType::Slash], 0.30f, 0.005f);
    EXPECT_NEAR(t.res.r[(int)DamageType::Pierce], 0.35f, 0.005f);
    EXPECT_EQ(Armour_LoadClassOf(t.weight), LoadClass::Light);
    ArmourWorn s; Armour_Dress(s, "steel");
    const ArmourTotals ts = Armour_Totals(s);
    EXPECT_NEAR(ts.res.armour, 4.0f, 0.01f);
    EXPECT_NEAR(ts.poise, 10.0f, 0.01f);
    EXPECT_NEAR(ts.weight, 26.0f, 0.05f);
    EXPECT_EQ(Armour_LoadClassOf(ts.weight), LoadClass::Heavy);
    Armour_Dress(s, "");
    EXPECT_FLOAT_EQ(Armour_Totals(s).weight, 0.0f);
}

TEST(Armour, StatsFollowPartsQualityAndWear) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_Load());
    const ArmourStatBlock a = ArmourStats(ArmourSlot::Chest, "leather", "fibre", "leather", 100);
    const ArmourStatBlock b = ArmourStats(ArmourSlot::Chest, "leather", "fibre", "leather", 130);
    ASSERT_TRUE(a.valid && b.valid);
    EXPECT_NEAR(a.res[(int)DamageType::Blunt], 0.40f * 0.45f, 0.001f);
    EXPECT_NEAR(b.res[(int)DamageType::Blunt], 0.40f * 0.45f * 1.3f, 0.001f) << "quality multiplies protection";
    EXPECT_NEAR(b.weight, a.weight, 0.001f) << "and not the weight";
    EXPECT_GT(b.durability, a.durability) << "it multiplies durability";
    EXPECT_FALSE(ArmourStats(ArmourSlot::Chest, "fibre", "fibre", "leather", 100).valid) << "fibre is no plate";
    EXPECT_FALSE(ArmourStats(ArmourSlot::Chest, "leather", "iron", "leather", 100).valid) << "iron is no lining";
    const ArmourStatBlock good = ArmourStatsOf("armour_chest", Armour_DefaultData("iron"));
    ASSERT_TRUE(good.valid);
    EXPECT_FALSE(good.broken());
    const ArmourStatBlock worn = ArmourStatsOf("armour_chest", ItemData::SetInt(Armour_DefaultData("iron"), "w", 99999));
    EXPECT_TRUE(worn.broken());
    EXPECT_FLOAT_EQ(worn.flat, 0.0f);
    EXPECT_FLOAT_EQ(worn.res[(int)DamageType::Slash], 0.0f);
    EXPECT_FLOAT_EQ(worn.weight, good.weight);
    EXPECT_FALSE(ArmourStatsOf("weapon_sword", Armour_DefaultData("iron")).valid);
}

TEST(Armour, TotalsAreCappedAndWearAges) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_LoadText("steel | plate | flat=1 resist=blunt:1.0\nfibre | lining | flat=0\nsteel | fittings | flat=0\n"));
    ArmourWorn w; Armour_Dress(w, "steel");
    for (int i = 0; i < kArmourSlots; ++i) w.data[i] = ItemData::SetInt(w.data[i], "q", 130);
    EXPECT_NEAR(Armour_Totals(w).res.r[(int)DamageType::Blunt], ArmourTune::kResistSoftCap, 1e-5f) << "materials alone: 1.3 held at the soft cap";
    for (int i = 0; i < kArmourSlots; ++i) w.data[i] = ItemData::Set(w.data[i], "a", "res_blunt:9000");
    EXPECT_NEAR(Armour_Totals(w).res.r[(int)DamageType::Blunt], ArmourTune::kResistCap, 1e-5f) << "affixes raise it, to the hard cap";
    ASSERT_TRUE(Armour_Load());
    Armour_Dress(w, "leather");
    const int dur = ArmourStatsOf(w.id[0], w.data[0]).durability;
    Armour_AddWear(w, 1);
    EXPECT_EQ(ArmourStatsOf(w.id[0], w.data[0]).wear, 1);
    Armour_AddWear(w, dur + 50);
    EXPECT_TRUE(ArmourStatsOf(w.id[0], w.data[0]).broken());
    EXPECT_EQ(ArmourStatsOf(w.id[0], w.data[0]).wear, dur) << "wear stops at the durability";
}

TEST(Armour, WearSwapsTakesOffAndNeverLosesAPiece) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_Load());
    const std::string d1 = Armour_DefaultData("leather"), d2 = Armour_DefaultData("iron", 120);
    Inventory inv;
    inv.addInstance("armour_head", d1);
    inv.addInstance("armour_head", d2);
    ArmourWorn w;
    EXPECT_FALSE(Armour_Wear(w, inv, "armour_head", "h=nonsense")) << "not in the bag, no parts";
    EXPECT_TRUE(Armour_Wear(w, inv, "armour_head", d1));
    EXPECT_EQ(w.data[0], d1);
    EXPECT_EQ(inv.findInstance("armour_head", d1), -1);
    EXPECT_TRUE(Armour_Wear(w, inv, "armour_head", d2)) << "a swap";
    EXPECT_EQ(w.data[0], d2);
    EXPECT_GE(inv.findInstance("armour_head", d1), 0) << "the first piece is back in the bag";
    EXPECT_FALSE(Armour_TakeOff(w, inv, ArmourSlot::Chest)) << "nothing worn there";
    EXPECT_FALSE(Armour_Wear(w, inv, "armour_chest", d1)) << "a head piece's record is no chest piece in the bag";
    // A full bag: fill every cell, wear is a swap (no loss), take-off refuses.
    Inventory full;
    for (int i = 0; i < Inventory::kCells; ++i) if (full.addInstance("armour_head", ItemData::SetInt(d1, "w", i + 1)) < 0) break;
    ArmourWorn w2; Armour_Dress(w2, "bronze");
    EXPECT_FALSE(Armour_TakeOff(w2, full, ArmourSlot::Chest)) << "no free cell: refuses";
    EXPECT_FALSE(w2.id[1].empty()) << "and it stays worn";
    const std::string held = ItemData::SetInt(d1, "w", 1);
    const int before = full.countInstances("armour_head");
    EXPECT_TRUE(Armour_Wear(w2, full, "armour_head", held));
    EXPECT_EQ(full.countInstances("armour_head"), before) << "one piece out of the bag, the worn head piece takes its cell";
    EXPECT_EQ(w2.data[0], held);
}

TEST(Armour, SaveAndLoadKeepTheRecords) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_Load());
    ArmourWorn w;
    w.id[0] = "armour_head"; w.data[0] = Armour_DefaultData("bronze", 110);
    w.id[3] = "armour_feet"; w.data[3] = ItemData::SetInt(Armour_DefaultData("leather"), "w", 4);
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    Armour_Save(f, w);
    rewind(f);
    char tok[64];
    ASSERT_EQ(fscanf(f, "%63s", tok), 1);
    ArmourWorn r;
    ASSERT_TRUE(Armour_LoadLine(tok, f, r));
    for (int i = 0; i < kArmourSlots; ++i) { EXPECT_EQ(r.id[i], w.id[i]); EXPECT_EQ(r.data[i], w.data[i]); }
    fclose(f);
    f = tmpfile();
    Armour_Save(f, ArmourWorn{});
    EXPECT_EQ(ftell(f), 0) << "nothing worn: no line";
    fclose(f);
    f = tmpfile();
    fprintf(f, " - armour_head@%s - -\n", Armour_DefaultData("iron").c_str());
    rewind(f);
    ArmourWorn bad;
    ASSERT_TRUE(Armour_LoadLine("armour_worn", f, bad));
    EXPECT_TRUE(bad.id[1].empty()) << "a head piece in the chest position loads as empty";
    fclose(f);
    EXPECT_FALSE(Armour_LoadLine("suit", f = tmpfile(), r));
    fclose(f);
}

TEST(Armour, TextNamesThePartsAndStats) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_Load());
    const std::string t = Armour_Text("armour_chest", Armour_DefaultData("bronze"));
    EXPECT_NE(t.find("Bronze"), std::string::npos) << t;
    EXPECT_NE(t.find("Resists:"), std::string::npos) << t;
    EXPECT_NE(t.find("Plate: Bronze"), std::string::npos) << t;
    EXPECT_NE(t.find("Durability"), std::string::npos) << t;
    EXPECT_NE(Armour_Text("armour_chest", ItemData::SetInt(Armour_DefaultData("bronze"), "w", 99999)).find("Worn out"), std::string::npos);
    EXPECT_EQ(Armour_Text("weapon_sword", Armour_DefaultData("bronze")), "");
}

TEST(Armour, AffixesAddToTheBlock) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_Load());
    const std::string c = Armour_DefaultData("bronze");
    const ArmourStatBlock plain = ArmourStatsOf("armour_chest", c);
    ASSERT_TRUE(plain.valid);
    EXPECT_NEAR(plain.flat, 0.8f, 0.001f);
    EXPECT_NEAR(plain.res[(int)DamageType::Blunt], 0.08f, 0.001f);
    EXPECT_NEAR(plain.res[(int)DamageType::Slash], 0.18f, 0.001f);
    EXPECT_NEAR(plain.res[(int)DamageType::Pierce], 0.14f, 0.001f);
    EXPECT_NEAR(plain.res[(int)DamageType::Heat], 0.04f, 0.001f);
    EXPECT_NEAR(plain.poise, 1.2f, 0.001f);
    EXPECT_NEAR(plain.weight, 6.4f, 0.001f);
    EXPECT_EQ(plain.durability, 440);

    const ArmourStatBlock resSlash = ArmourStatsOf("armour_chest", ItemData::Set(c, "a", "res_slash:60,flat_armour:1200"));
    EXPECT_NEAR(resSlash.flat, 1.28f, 0.001f);
    EXPECT_NEAR(resSlash.res[(int)DamageType::Slash], 0.204f, 0.001f);
    EXPECT_NEAR(resSlash.res[(int)DamageType::Blunt], 0.08f, 0.001f);
    EXPECT_NEAR(resSlash.res[(int)DamageType::Pierce], 0.14f, 0.001f);
    EXPECT_NEAR(resSlash.weight, 6.4f, 0.001f);
    EXPECT_NEAR(resSlash.poise, 1.2f, 0.001f);

    const ArmourStatBlock resAll = ArmourStatsOf("armour_chest", ItemData::Set(c, "a", "res_all:30"));
    for (int i = 0; i < (int)DamageType::Count; ++i) EXPECT_NEAR(resAll.res[i], plain.res[i] + 0.012f, 0.001f);
    EXPECT_NEAR(resAll.res[(int)DamageType::Blunt], 0.092f, 0.001f);
    EXPECT_NEAR(resAll.res[(int)DamageType::Slash], 0.192f, 0.001f);

    const ArmourStatBlock lighter = ArmourStatsOf("armour_chest", ItemData::Set(c, "a", "lighter:100"));
    EXPECT_NEAR(lighter.weight, 5.76f, 0.001f);

    const ArmourStatBlock dur = ArmourStatsOf("armour_chest", ItemData::Set(c, "a", "durability:250"));
    EXPECT_EQ(dur.durability, 550);
    const ArmourStatBlock w440 = ArmourStatsOf("armour_chest", ItemData::SetInt(ItemData::Set(c, "a", "durability:250"), "w", 440));
    EXPECT_FALSE(w440.broken()) << "440 would break the plain piece, not the lengthened one";
    EXPECT_NEAR(w440.flat, 0.8f, 0.001f);
    EXPECT_FALSE(ArmourStatsOf("armour_chest", ItemData::SetInt(ItemData::Set(c, "a", "durability:250"), "w", 549)).broken());
    const ArmourStatBlock w550 = ArmourStatsOf("armour_chest", ItemData::SetInt(ItemData::Set(c, "a", "durability:250"), "w", 550));
    EXPECT_TRUE(w550.broken());
    EXPECT_FLOAT_EQ(w550.flat, 0.0f);
    EXPECT_FLOAT_EQ(w550.poise, 0.0f);
    for (int i = 0; i < (int)DamageType::Count; ++i) EXPECT_FLOAT_EQ(w550.res[i], 0.0f);
    EXPECT_NEAR(w550.weight, 6.4f, 0.001f);

    const ArmourStatBlock legsPlain = ArmourStatsOf("armour_legs", c);
    const ArmourStatBlock legsFlat = ArmourStatsOf("armour_legs", ItemData::Set(c, "a", "flat_armour:1000"));
    EXPECT_NEAR(legsFlat.flat - legsPlain.flat, 0.3f, 0.001f);
}

TEST(Armour, AffixTotalsKeepTheCap) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_Load());
    ArmourWorn w;
    Armour_Dress(w, "bronze");
    const std::string base[kArmourSlots] = { w.data[0], w.data[1], w.data[2], w.data[3] };
    for (int i = 0; i < kArmourSlots; ++i) w.data[i] = ItemData::Set(base[i], "a", "res_slash:200");
    const ArmourTotals t = Armour_Totals(w);
    EXPECT_NEAR(t.res.r[(int)DamageType::Slash], 0.45f + 0.2f, 1e-4f) << "each piece adds its share of 0.2: the four shares sum to 1";
    EXPECT_NEAR(t.res.r[(int)DamageType::Blunt], 0.20f, 1e-4f);
    for (int i = 0; i < kArmourSlots; ++i) w.data[i] = ItemData::Set(base[i], "a", "res_slash:9000");
    EXPECT_NEAR(Armour_Totals(w).res.r[(int)DamageType::Slash], 0.45f + 0.22f, 1e-4f) << "a hostile value reads clamped to 0.22 per piece";
    for (int i = 0; i < kArmourSlots; ++i) EXPECT_FLOAT_EQ(GearTune::kSlotShare[i], ArmourTune::kSlotShare[i]);
}

// (#3668) The explore answer to depth heat: one piece with the affix stands the middle band, and two don't stack.
TEST(Armour, TheDepthHeatAffixGivesAHeatRating) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_Load());
    ArmourWorn w;
    Armour_Dress(w, "leather");
    EXPECT_EQ(Armour_Totals(w).heat, 0) << "plain armour";
    w.data[0] = ItemData::Set(w.data[0], "a", "depth_heat:1000");
    EXPECT_EQ(Armour_Totals(w).heat, 1) << "one piece is enough";
    w.data[1] = ItemData::Set(w.data[1], "a", "depth_heat:1000");
    EXPECT_EQ(Armour_Totals(w).heat, 1) << "no stacking";

    const ArmourWorn before = LocalSession().survival.worn;
    LocalSession().survival.worn = ArmourWorn{};
    const int bare = Survival_HudHeatRating();
    LocalSession().survival.worn = w;
    EXPECT_EQ(Survival_HudHeatRating(), std::max(bare, 1)) << "the rating the survival step uses";
    LocalSession().survival.worn = before;

    for (int i = 0; i < 2; ++i) w.data[i] = ItemData::SetInt(w.data[i], "w", 99999);
    EXPECT_EQ(Armour_Totals(w).heat, 0) << "a worn-out piece protects nothing";
}

// (#3687) Materials stop at the soft cap (steel at 130% quality: 0.78 slash); affixes and uniques add past it, to 0.95.
TEST(Armour, BonusesRaiseTheSoftCap) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_Load());
    ASSERT_TRUE(Gear_Load());        // the shipped affix and unique rows, whatever an earlier Gear test left loaded
    ASSERT_TRUE(Gear_LoadUniques());
    ArmourWorn w;
    Armour_Dress(w, "steel");
    for (int i = 0; i < kArmourSlots; ++i) w.data[i] = ItemData::SetInt(w.data[i], "q", 130);
    const ArmourWorn plain = w;
    const int slash = (int)DamageType::Slash, heat = (int)DamageType::Heat;
    EXPECT_NEAR(Armour_Totals(w).res.r[slash], ArmourTune::kResistSoftCap, 1e-5f);
    for (int i = 0; i < kArmourSlots; ++i) w.data[i] = ItemData::Set(plain.data[i], "a", "res_all:60");
    EXPECT_NEAR(Armour_Totals(w).res.r[slash], ArmourTune::kResistSoftCap + 0.06f, 1e-4f) << "added to the soft cap, not to the 0.78 under it";
    for (int i = 0; i < kArmourSlots; ++i) w.data[i] = ItemData::Set(plain.data[i], "a", "res_slash:200");
    EXPECT_NEAR(Armour_Totals(w).res.r[slash], ArmourTune::kResistCap, 1e-5f);
    for (int i = 0; i < kArmourSlots; ++i) w.data[i] = ItemData::Set(plain.data[i], "u", "aegis"); // +0.20 heat a piece
    EXPECT_NEAR(Armour_Totals(w).res.r[heat], ArmourTune::kResistCap, 1e-5f) << "0.195 + 0.8 held at the hard cap";
}

// (#3668) The explore answer to gas: one piece with the affix filters; a worn-out one does not.
TEST(Armour, TheGasFilterAffixFilters) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_Load());
    ArmourWorn w;
    Armour_Dress(w, "leather");
    EXPECT_FALSE(Armour_Totals(w).gasFilter) << "plain armour";
    w.data[2] = ItemData::Set(w.data[2], "a", "gas_filter:1000");
    EXPECT_TRUE(Armour_Totals(w).gasFilter) << "one piece is enough";
    w.data[2] = ItemData::SetInt(w.data[2], "w", 99999);
    EXPECT_FALSE(Armour_Totals(w).gasFilter) << "a worn-out piece protects nothing";
}

 // (#3668) One cold_share piece slows the cold's extra hunger; three stop at the 0.5 cap and still cost something.
TEST(Armour, TheColdShareAffixCapsAtHalf) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_Load());
    ArmourWorn w;
    Armour_Dress(w, "leather");
    EXPECT_FLOAT_EQ(Armour_Totals(w).coldShare, 1.0f) << "plain armour";
    w.data[0] = ItemData::Set(w.data[0], "a", "cold_share:200");
    EXPECT_NEAR(Armour_Totals(w).coldShare, 0.8f, 1e-4f) << "one piece removes 0.20";
    w.data[1] = ItemData::Set(w.data[1], "a", "cold_share:200");
    w.data[2] = ItemData::Set(w.data[2], "a", "cold_share:200");
    EXPECT_NEAR(Armour_Totals(w).coldShare, 0.5f, 1e-4f) << "three pieces stop at the cap, not 0.4";
    w.data[3] = ItemData::Set(w.data[3], "a", "cold_share:200");
    EXPECT_NEAR(Armour_Totals(w).coldShare, 0.5f, 1e-4f) << "a fourth piece adds nothing";
    w.data[0] = ItemData::SetInt(w.data[0], "w", 99999);
    EXPECT_NEAR(Armour_Totals(w).coldShare, 0.5f, 1e-4f) << "the other three still cap it";
    for (int i = 0; i < kArmourSlots; ++i) w.data[i] = ItemData::SetInt(w.data[i], "w", 99999);
    EXPECT_FLOAT_EQ(Armour_Totals(w).coldShare, 1.0f) << "worn-out pieces protect nothing";
}

TEST(Armour, VacuumSealAffixRatesOnePiece) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_Load());
    ArmourWorn w;
    Armour_Dress(w, "leather");
    EXPECT_FALSE(Armour_Totals(w).vacuum) << "plain armour";
    w.data[1] = ItemData::Set(w.data[1], "a", "vacuum_seal:1000");
    EXPECT_TRUE(Armour_Totals(w).vacuum) << "one piece is enough";
    w.data[0] = ItemData::Set(w.data[0], "a", "vacuum_seal:1000");
    EXPECT_TRUE(Armour_Totals(w).vacuum);
    w.data[1] = ItemData::SetInt(w.data[1], "w", 99999);
    EXPECT_TRUE(Armour_Totals(w).vacuum) << "the other piece rates";
    w.data[0] = ItemData::SetInt(w.data[0], "w", 99999);
    EXPECT_FALSE(Armour_Totals(w).vacuum) << "worn-out pieces protect nothing";
}

TEST(Survival, VacuumRatedIsTheOneRule) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_Load());
    SuitStats stats;
    ArmourWorn bare;
    EXPECT_FALSE(Survival_VacuumRated(stats, bare));
    ArmourWorn w;
    Armour_Dress(w, "leather");
    w.data[1] = ItemData::Set(w.data[1], "a", "vacuum_seal:1000");
    EXPECT_TRUE(Survival_VacuumRated(stats, w)) << "one vacuum_seal piece rates";
    SuitStats rated;
    rated.vacuum = true;
    EXPECT_TRUE(Survival_VacuumRated(rated, bare)) << "the suit module rates";
}

TEST(Armour, SaveKeepsAffixes) {
    ArmourTablesGuard g;
    ASSERT_TRUE(Armour_Load());
    ArmourWorn w;
    w.id[1] = "armour_chest";
    w.data[1] = ItemData::Set(ItemData::Set(Armour_DefaultData("bronze"), "r", "2"), "a", "res_slash:60,flat_armour:1200");
    ASSERT_LT(w.data[1].size(), 255u);
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    Armour_Save(f, w);
    rewind(f);
    char tok[64];
    ASSERT_EQ(fscanf(f, "%63s", tok), 1);
    ArmourWorn r;
    ASSERT_TRUE(Armour_LoadLine(tok, f, r));
    for (int i = 0; i < kArmourSlots; ++i) { EXPECT_EQ(r.id[i], w.id[i]); EXPECT_EQ(r.data[i], w.data[i]); }
    fclose(f);
}
#endif
