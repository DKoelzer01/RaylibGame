// Armour worn over the suit (#1220): see armour.h.
#include "armour.h"
#include "inventory.h"

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>

namespace {
std::vector<ArmourSpec> table;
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
bool ToInt(const std::string& v, int& out) { char* end = nullptr; const long n = strtol(v.c_str(), &end, 10); if (!end || end == v.c_str() || *end != '\0') return false; out = (int)n; return true; }
int SlotIndex(const std::string& s) {
    static const char* const names[] = { "head", "chest", "legs", "feet" };
    for (int i = 0; i < kArmourSlots; ++i) if (s == names[i]) return i;
    return -1;
}
}

bool Armour_ParseLine(const std::string& line, ArmourSpec& out, std::string* err) {
    ArmourSpec s;
    const auto parts = SplitOn(line, '|');
    if (parts.size() < 2 || parts[0].empty()) { if (err) *err = "expected 'id | slot | key=value ...'"; return false; }
    s.id = parts[0];
    const int slot = SlotIndex(parts[1]);
    if (slot < 0) { if (err) *err = s.id + ": unknown slot '" + parts[1] + "'"; return false; }
    s.slot = (ArmourSlot)slot;
    bool hasSet = false;
    std::vector<std::string> toks; // the third field: whitespace-separated key=value tokens
    for (size_t k = 2; k < parts.size(); ++k) { std::istringstream is(parts[k]); std::string t; while (is >> t) toks.push_back(t); }
    for (const std::string& tok : toks) {
        std::string key = tok, v;
        const size_t eq = key.find('=');
        if (eq != std::string::npos) { v = key.substr(eq + 1); key = key.substr(0, eq); }
        else { if (err) *err = s.id + ": expected key=value, got '" + tok + "'"; return false; }
        key = Trim(key); v = Trim(v);
        float f = 0.0f;
        int n = 0;
        if (key == "set") { s.set = v; hasSet = !v.empty(); }
        else if (key == "tier") { if (!ToInt(v, n) || n < 0) { if (err) *err = s.id + ": bad value for tier: '" + v + "'"; return false; } s.tier = n; }
        else if (key == "armour") { if (!ToFloat(v, f) || f < 0.0f) { if (err) *err = s.id + ": bad value for armour: '" + v + "'"; return false; } s.armour = f; }
        else if (key == "weight") { if (!ToFloat(v, f) || f < 0.0f) { if (err) *err = s.id + ": bad value for weight: '" + v + "'"; return false; } s.weight = f; }
        else if (key == "poise") { if (!ToFloat(v, f) || f < 0.0f) { if (err) *err = s.id + ": bad value for poise: '" + v + "'"; return false; } s.poise = f; }
        else if (key == "resist") { // type:share,type:share; share -1..1
            for (const std::string& p : SplitOn(v, ',')) {
                const size_t colon = p.find(':');
                bool found = false;
                if (colon != std::string::npos && ToFloat(Trim(p.substr(colon + 1)), f) && f >= -1.0f && f <= 1.0f)
                    for (int t = 0; t < (int)DamageType::Count; ++t)
                        if (Trim(p.substr(0, colon)) == DamageType_Name((DamageType)t)) { s.res[t] = f; found = true; }
                if (!found) { if (err) *err = s.id + ": bad resist entry '" + p + "'"; return false; }
            }
        }
        else { if (err) *err = s.id + ": unknown key '" + key + "'"; return false; }
    }
    if (!hasSet) { if (err) *err = s.id + ": no set"; return false; }
    out = s;
    return true;
}
bool Armour_LoadText(const std::string& text) {
    std::vector<ArmourSpec> out;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        ArmourSpec s; std::string err;
        if (!Armour_ParseLine(line, s, &err)) return false;
        for (const ArmourSpec& o : out) if (o.id == s.id) return false;
        out.push_back(s);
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

const ArmourSpec* Armour_Find(const std::string& id) {
    if (!loaded) Armour_Load();
    for (const ArmourSpec& s : table) if (s.id == id) return &s;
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

std::vector<std::string> Armour_Sets() {
    if (!loaded) Armour_Load();
    std::vector<std::string> sets;
    for (const ArmourSpec& s : table) {
        bool seen = false;
        for (const std::string& n : sets) if (n == s.set) { seen = true; break; }
        if (!seen) sets.push_back(s.set);
    }
    return sets;
}
std::vector<std::string> Armour_SetPieces(const std::string& set) {
    if (!loaded) Armour_Load();
    std::vector<std::string> ids;
    for (const ArmourSpec& s : table) if (s.set == set) ids.push_back(s.id);
    return ids;
}
Resistances Armour_SetResist(const std::string& set) {
    if (!loaded) Armour_Load();
    ArmourWorn w;
    for (int i = 0; i < kArmourSlots; ++i) {
        const std::string best = ArmourSlot_Name((ArmourSlot)i);
        float bestWeight = -1.0f;
        for (const ArmourSpec& s : table) {
            if (s.set != set || ArmourSlot_Name(s.slot) != best) continue;
            if (s.weight >= bestWeight) { bestWeight = s.weight; w.id[i] = s.id; }
        }
    }
    return Armour_Totals(w).res;
}
ArmourTotals Armour_Totals(const ArmourWorn& w) {
    ArmourTotals t;
    for (const std::string& id : w.id) {
        const ArmourSpec* s = id.empty() ? nullptr : Armour_Find(id);
        if (!s) continue;
        t.res.armour += s->armour;
        t.poise += s->poise;
        t.weight += s->weight;
        for (int i = 0; i < (int)DamageType::Count; ++i) t.res.r[i] += s->res[i];
    }
    for (int i = 0; i < (int)DamageType::Count; ++i) t.res.r[i] = std::clamp(t.res.r[i], -1.0f, ArmourTune::kResistCap);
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

bool Armour_Wear(ArmourWorn& w, Inventory& inv, const std::string& id) {
    const ArmourSpec* spec = Armour_Find(id);
    if (!spec) return false;
    if (inv.count(id) < 1) return false;
    // Remove the item from inventory FIRST, then swap if needed
    inv.remove(id, 1);
    const int slot = (int)spec->slot;
    // If slot is occupied, return old item to inventory
    if (!w.id[slot].empty()) {
        inv.add(w.id[slot], 1);
    }
    w.id[slot] = id;
    return true;
}

bool Armour_TakeOff(ArmourWorn& w, Inventory& inv, ArmourSlot slot) {
    const int i = (int)slot;
    if (w.id[i].empty()) return false;
    inv.add(w.id[i], 1);
    w.id[i].clear();
    return true;
}

void Armour_Save(FILE* f, const ArmourWorn& w) {
    // Check if all slots are empty
    bool allEmpty = true;
    for (int i = 0; i < kArmourSlots; ++i) {
        if (!w.id[i].empty()) { allEmpty = false; break; }
    }
    if (allEmpty) return;
    // Write the line: armour_worn <head> <chest> <legs> <feet>
    fprintf(f, "armour_worn");
    for (int i = 0; i < kArmourSlots; ++i) {
        fprintf(f, " %s", w.id[i].empty() ? "-" : w.id[i].c_str());
    }
    fprintf(f, "\n");
}

bool Armour_LoadLine(const char* tok, FILE* f, ArmourWorn& w) {
    if (std::strcmp(tok, "armour_worn") != 0) return false;
    char buf[64];
    // Read four words
    for (int i = 0; i < kArmourSlots; ++i) {
        if (fscanf(f, " %63s", buf) != 1) break;
        if (std::strcmp(buf, "-") == 0) {
            w.id[i].clear();
            continue;
        }
        const ArmourSpec* spec = Armour_Find(buf);
        if (!spec) {
            w.id[i].clear();
            continue;
        }
        // Check that the spec's slot matches this position
        if ((int)spec->slot != i) {
            w.id[i].clear();
            continue;
        }
        w.id[i] = buf;
    }
    return true;
}

std::string Armour_Text(const ArmourSpec& s) {
    std::ostringstream out;
    // First line: "<Slot> armour, <set> set (tier N)\n"
    out << ArmourSlot_Name(s.slot) << " armour, " << s.set << " set (tier " << s.tier << ")\n";
    // Second line: "Armour %.1f  Poise +%.1f  Weight %.1f kg\n"
    char buf[256];
    snprintf(buf, sizeof(buf), "Armour %.1f  Poise +%.1f  Weight %.1f kg\n", s.armour, s.poise, s.weight);
    out << buf;
    // Third line: list nonzero resists or "none"
    bool hasResist = false;
    out << "Resists: ";
    for (int i = 0; i < (int)DamageType::Count; ++i) {
        if (s.res[i] != 0.0f) {
            if (hasResist) out << ", ";
            char pct[32];
            snprintf(pct, sizeof(pct), "%.0f", s.res[i] * 100.0f);
            out << DamageType_Name((DamageType)i) << " " << pct << "%";
            hasResist = true;
        }
    }
    if (!hasResist) out << "none";
    out << "\n";
    return out.str();
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(Armour, ParsesALine) {
    ArmourSpec s; std::string err;
    ASSERT_TRUE(Armour_ParseLine("leather_cap | head | set=leather tier=1 armour=2 weight=3 poise=4 resist=blunt:0.2,slash:0.1", s, &err)) << err;
    EXPECT_EQ(s.id, "leather_cap");
    EXPECT_EQ(s.set, "leather");
    EXPECT_EQ(s.slot, ArmourSlot::Head);
    EXPECT_EQ(s.tier, 1);
    EXPECT_FLOAT_EQ(s.armour, 2.0f);
    EXPECT_FLOAT_EQ(s.weight, 3.0f);
    EXPECT_FLOAT_EQ(s.poise, 4.0f);
    EXPECT_FLOAT_EQ(s.res[(int)DamageType::Blunt], 0.2f);
    EXPECT_FLOAT_EQ(s.res[(int)DamageType::Slash], 0.1f);
    EXPECT_FLOAT_EQ(s.res[(int)DamageType::Pierce], 0.0f);
}

TEST(Armour, RejectsBadLines) {
    ArmourSpec s; std::string err;
    EXPECT_FALSE(Armour_ParseLine("a | head | set=x colour=red", s, &err)) << "unknown key";
    EXPECT_FALSE(Armour_ParseLine("a | hat | set x", s, &err)) << "unknown slot";
    EXPECT_FALSE(Armour_ParseLine("a | head | tier=1", s, &err)) << "missing set";
    EXPECT_FALSE(Armour_LoadText("a | head | set x\na | chest | set x\n")) << "duplicate id";
}

TEST(Armour, TotalsSumAndCap) {
    ASSERT_TRUE(Armour_LoadText(
        "h1 | head | set=s armour=1 weight=1 poise=1 resist=blunt:0.7\n"
        "c1 | chest | set=s armour=2 weight=2 poise=2\n"
        "l1 | legs | set=s armour=3 weight=3 poise=3\n"
        "f1 | feet | set=s armour=4 weight=4 poise=4\n"
        "h2 | head | set=s armour=1 weight=1 poise=1 resist=blunt:0.5\n"));
    const ArmourWorn full = { { "h1", "c1", "l1", "f1" } };
    const ArmourTotals t = Armour_Totals(full);
    EXPECT_FLOAT_EQ(t.res.armour, 10.0f);
    EXPECT_FLOAT_EQ(t.poise, 10.0f);
    EXPECT_FLOAT_EQ(t.weight, 10.0f);
    EXPECT_FLOAT_EQ(t.res.r[(int)DamageType::Blunt], 0.7f);
    const ArmourWorn twoHeads = { { "h1", "c1", "l1", "h2" } };
    const ArmourTotals capped = Armour_Totals(twoHeads);
    EXPECT_FLOAT_EQ(capped.res.r[(int)DamageType::Blunt], ArmourTune::kResistCap);
    EXPECT_FLOAT_EQ(capped.res.armour, 7.0f) << "flat armour sums unchanged";
}

TEST(Armour, LoadClassBoundaries) {
    EXPECT_EQ(Armour_LoadClassOf(14.9f), LoadClass::Light);
    EXPECT_EQ(Armour_LoadClassOf(15.0f), LoadClass::Medium);
    EXPECT_EQ(Armour_LoadClassOf(24.9f), LoadClass::Medium);
    EXPECT_EQ(Armour_LoadClassOf(25.0f), LoadClass::Heavy);
    EXPECT_FLOAT_EQ(Armour_StaminaScale(LoadClass::Light), 1.0f);
    EXPECT_FLOAT_EQ(Armour_StaminaScale(LoadClass::Medium), ArmourTune::kStaminaMedium);
    EXPECT_FLOAT_EQ(Armour_StaminaScale(LoadClass::Heavy), ArmourTune::kStaminaHeavy);
}

TEST(Armour, WearSwapsAndTakesOff) {
    ASSERT_TRUE(Armour_LoadText(
        "t_helm | head | set=t armour=1 weight=1\n"
        "t_helm2 | head | set=t armour=2 weight=1\n"
        "t_chest | chest | set=t armour=1 weight=1\n"));
    Inventory inv;
    inv.add("t_helm", 1);
    inv.add("t_helm2", 1);
    ArmourWorn w;
    // Wear t_helm: should succeed
    EXPECT_TRUE(Armour_Wear(w, inv, "t_helm"));
    EXPECT_EQ(inv.count("t_helm"), 0);
    EXPECT_EQ(w.id[(int)ArmourSlot::Head], "t_helm");
    // Wear t_helm2: should swap, putting t_helm back in inventory
    EXPECT_TRUE(Armour_Wear(w, inv, "t_helm2"));
    EXPECT_EQ(inv.count("t_helm"), 1);
    EXPECT_EQ(w.id[(int)ArmourSlot::Head], "t_helm2");
    // Take off chest: should fail (empty)
    EXPECT_FALSE(Armour_TakeOff(w, inv, ArmourSlot::Chest));
    // Take off head: should succeed
    EXPECT_TRUE(Armour_TakeOff(w, inv, ArmourSlot::Head));
    EXPECT_EQ(inv.count("t_helm2"), 1);
    // Wear "nope": should fail (not in table)
    EXPECT_FALSE(Armour_Wear(w, inv, "nope"));
    // Wear "t_chest" (not in bag): should fail
    EXPECT_FALSE(Armour_Wear(w, inv, "t_chest"));
}

TEST(Armour, SaveLoadRoundTrips) {
    ASSERT_TRUE(Armour_LoadText(
        "t_helm | head | set=t armour=1 weight=1\n"
        "t_helm2 | head | set=t armour=2 weight=1\n"
        "t_chest | chest | set=t armour=1 weight=1\n"));
    // Test 1: Save with head t_helm and chest t_chest, then load
    {
        FILE* f = tmpfile();
        ASSERT_NE(f, nullptr);
        ArmourWorn w;
        w.id[(int)ArmourSlot::Head] = "t_helm";
        w.id[(int)ArmourSlot::Chest] = "t_chest";
        Armour_Save(f, w);
        rewind(f);
        char tok[64];
        ASSERT_EQ(fscanf(f, "%63s", tok), 1);
        ArmourWorn w2;
        EXPECT_TRUE(Armour_LoadLine(tok, f, w2));
        EXPECT_EQ(w2.id[(int)ArmourSlot::Head], "t_helm");
        EXPECT_EQ(w2.id[(int)ArmourSlot::Chest], "t_chest");
        EXPECT_EQ(w2.id[(int)ArmourSlot::Legs], "");
        EXPECT_EQ(w2.id[(int)ArmourSlot::Feet], "");
        fclose(f);
    }
    // Test 2: Save with all empty slots: should write nothing
    {
        FILE* f = tmpfile();
        ASSERT_NE(f, nullptr);
        ArmourWorn w;
        Armour_Save(f, w);
        ASSERT_EQ(ftell(f), 0);
        fclose(f);
    }
    // Test 3: Load line with chest id in head position: should stay empty
    {
        FILE* f = tmpfile();
        ASSERT_NE(f, nullptr);
        fprintf(f, "armour_worn t_chest - - -\n");
        rewind(f);
        char tok[64];
        ASSERT_EQ(fscanf(f, "%63s", tok), 1);
        ArmourWorn w;
        EXPECT_TRUE(Armour_LoadLine(tok, f, w));
        // t_chest is a chest slot, but position 0 is head, so it should stay empty
        EXPECT_EQ(w.id[(int)ArmourSlot::Head], "");
        EXPECT_EQ(w.id[(int)ArmourSlot::Chest], "");
        fclose(f);
    }
}
#endif // RAYLIBGAME_UNIT_TESTS
