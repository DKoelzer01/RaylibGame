#include "spells.h"
#include "mana.h"

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <set>
#include <sstream>

namespace {
std::vector<SpellShape> shapes;
std::vector<SpellEffect> effects;
std::vector<SpellModifier> modifiers;

std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    return s.substr(a, s.find_last_not_of(" \t\r\n") - a + 1);
}
}

bool Spells_LoadText(const std::string& text, std::string& error) {
    std::vector<SpellShape> sh;
    std::vector<SpellEffect> ef;
    std::vector<SpellModifier> mo;
    std::istringstream in(text);
    int lineNo = 0;
    for (std::string line; std::getline(in, line);) {
        ++lineNo;
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        const std::string at = "spells.txt line " + std::to_string(lineNo) + ": ";
        std::vector<std::string> fields;
        { std::istringstream fs(line); for (std::string f; std::getline(fs, f, '|');) fields.push_back(Trim(f)); }
        std::istringstream head(fields[0]);
        std::string what, id;
        head >> what >> id;
        if (fields.size() < 2 || id.empty()) { error = at + "expected '<kind> <id> | <name> | ...'"; return false; }
        const std::string& name = fields[1];
        // The "key value..." fields after the name.
        auto key = [&](size_t k, std::string& rest) {
            std::istringstream fs(fields[k]);
            std::string kw; fs >> kw;
            std::getline(fs, rest); rest = Trim(rest);
            return kw;
        };
        if (what == "shape") {
            SpellShape s; s.id = id; s.name = name;
            for (size_t k = 2; k < fields.size(); ++k) {
                std::string r; const std::string kw = key(k, r);
                if (kw == "cost") s.cost = atoi(r.c_str());
                else { error = at + "unknown shape field '" + kw + "'"; return false; }
            }
            sh.push_back(s);
        } else if (what == "effect") {
            SpellEffect e; e.id = id; e.name = name;
            for (size_t k = 2; k < fields.size(); ++k) {
                std::string r; const std::string kw = key(k, r);
                if (kw == "kind") e.kind = Mana_Find(r);
                else if (kw == "cost") e.cost = atoi(r.c_str());
                else if (kw == "damage") { std::istringstream ds(r); ds >> e.damageType >> e.damage; }
                else if (kw == "status") e.status = r;
                else { error = at + "unknown effect field '" + kw + "'"; return false; }
                if (kw == "kind" && e.kind < 0) { error = at + "unknown mana kind '" + r + "'"; return false; }
            }
            ef.push_back(e);
        } else if (what == "modifier") {
            SpellModifier m; m.id = id; m.name = name;
            for (size_t k = 2; k < fields.size(); ++k) {
                std::string r; const std::string kw = key(k, r);
                if (kw == "factor") m.factor = atoi(r.c_str());
                else { error = at + "unknown modifier field '" + kw + "'"; return false; }
            }
            mo.push_back(m);
        } else { error = at + "unknown line kind '" + what + "'"; return false; }
    }
    shapes = std::move(sh); effects = std::move(ef); modifiers = std::move(mo);
    return true;
}

bool Spells_Load(const char* path) {
    std::ifstream f(path);
    if (!f) return false;
    std::stringstream ss; ss << f.rdbuf();
    std::string error;
    if (!Spells_LoadText(ss.str(), error)) { printf("spells: %s\n", error.c_str()); return false; }
    const std::string problems = Spells_Validate();
    if (!problems.empty()) printf("spells: %s", problems.c_str());
    return true;
}

const std::vector<SpellShape>& Spells_Shapes() { return shapes; }
const std::vector<SpellEffect>& Spells_Effects() { return effects; }
const std::vector<SpellModifier>& Spells_Modifiers() { return modifiers; }
int Spells_FindShape(const std::string& id) { for (size_t i = 0; i < shapes.size(); ++i) if (shapes[i].id == id) return (int)i; return -1; }
int Spells_FindEffect(const std::string& id) { for (size_t i = 0; i < effects.size(); ++i) if (effects[i].id == id) return (int)i; return -1; }
int Spells_FindModifier(const std::string& id) { for (size_t i = 0; i < modifiers.size(); ++i) if (modifiers[i].id == id) return (int)i; return -1; }

std::string Spells_Validate() {
    std::string out;
    std::set<std::string> ids; // shapes, effects and modifiers share one namespace: a spell part is named by its id alone
    auto dup = [&](const std::string& id) { if (!ids.insert(id).second) out += "'" + id + "': the id is used twice\n"; };
    for (const SpellShape& s : shapes) { dup(s.id); if (s.cost <= 0) out += "shape " + s.id + ": needs a cost above 0\n"; }
    for (const SpellEffect& e : effects) {
        dup(e.id);
        if (e.cost <= 0) out += "effect " + e.id + ": needs a cost above 0\n";
        if (e.kind < 0 || e.kind >= Mana_Count()) out += "effect " + e.id + ": needs a mana kind that exists\n";
    }
    for (const SpellModifier& m : modifiers) { dup(m.id); if (m.factor <= 0) out += "modifier " + m.id + ": needs a factor above 0\n"; }
    return out;
}

int Spell_CostTenths(const Spell& s, int kindUsed) {
    if (s.shape < 0 || s.shape >= (int)shapes.size()) return -1;
    int cost = shapes[s.shape].cost;
    for (int e : s.effects) {
        if (e < 0 || e >= (int)effects.size()) return -1;
        if (kindUsed >= 0 && Mana_Cancels(kindUsed, effects[e].kind)) return -1; // the inverse of what the effect is made of
        cost += effects[e].cost;
    }
    for (int m : s.modifiers) {
        if (m < 0 || m >= (int)modifiers.size()) return -1;
        cost = cost * modifiers[m].factor / 1000;
    }
    if (kindUsed >= 0 && kindUsed == Mana_Aether()) cost = cost * 1500 / 1000;
    return cost;
}

int Spell_Parts(const Spell& s) { return 1 + (int)s.effects.size() + (int)s.modifiers.size(); }

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2401): the shipped table validates, the cost function gives the pinned values ----
#include <gtest/gtest.h>

namespace {
void LoadShipped() {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(Spells_Load());
}
Spell Make(const char* shape, std::vector<const char*> eff, std::vector<const char*> mod = {}) {
    Spell s; s.shape = Spells_FindShape(shape);
    for (const char* e : eff) s.effects.push_back(Spells_FindEffect(e));
    for (const char* m : mod) s.modifiers.push_back(Spells_FindModifier(m));
    return s;
}
}

TEST(Spells, TheShippedTableLoadsAndValidates) {
    LoadShipped();
    EXPECT_EQ(Spells_Validate(), "");
    EXPECT_EQ(Spells_Shapes().size(), 3u);
    EXPECT_EQ(Spells_Effects().size(), 4u);
    EXPECT_EQ(Spells_Modifiers().size(), 2u);
    const SpellEffect& burn = Spells_Effects()[Spells_FindEffect("burn")];
    EXPECT_EQ(burn.kind, Mana_Find("fire"));
    EXPECT_EQ(burn.damageType, "heat");
    EXPECT_EQ(burn.damage, 12);
    EXPECT_EQ(burn.status, "burn");
}

TEST(Spells, CostsFollowTheShapeEffectsModifiersAndTheKindUsed) {
    LoadShipped();
    const int fire = Mana_Find("fire");
    const Spell touchBurn = Make("touch", { "burn" });
    EXPECT_EQ(Spell_CostTenths(touchBurn, fire), 80);
    EXPECT_EQ(Spell_CostTenths(touchBurn, Mana_Aether()), 120) << "Aether costs half as much again";
    EXPECT_EQ(Spell_CostTenths(touchBurn, Mana_Find("frost")), -1) << "Frost is Fire's inverse";
    const Spell powered = Make("touch", { "burn" }, { "power" });
    EXPECT_EQ(Spell_CostTenths(powered, fire), 112);
    const Spell ranged = Make("touch", { "burn" }, { "power", "range" });
    EXPECT_EQ(Spell_CostTenths(ranged, fire), 145) << "112 x 1.3 = 145.6, floored";
    EXPECT_EQ(Spell_Parts(ranged), 4);
    EXPECT_EQ(Spell_CostTenths(Spell{}, fire), -1) << "no shape";
}

TEST(Spells, ValidationCatchesBadTables) {
    ASSERT_TRUE(Mana_Load());
    std::string err;
    EXPECT_FALSE(Spells_LoadText("effect x | X | kind nonsense | cost 10\n", err)) << "an unknown mana kind is refused";
    EXPECT_NE(err.find("nonsense"), std::string::npos);
    ASSERT_TRUE(Spells_LoadText("shape a | A | cost 10\nshape a | A again | cost 20\n", err)) << err;
    EXPECT_NE(Spells_Validate().find("used twice"), std::string::npos) << "a duplicate id";
    ASSERT_TRUE(Spells_LoadText("shape a | A | cost 0\n", err)) << err;
    EXPECT_NE(Spells_Validate().find("cost above 0"), std::string::npos);
    EXPECT_FALSE(Spells_LoadText("wand a | A | cost 10\n", err)) << "an unknown line kind";
}
#endif
