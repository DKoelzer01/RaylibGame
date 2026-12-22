#include "spelltokens.h"
#include "damage.h"
#include "mana.h"

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <set>
#include <sstream>

namespace {
std::vector<SpellToken> tokens;

std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    return s.substr(a, s.find_last_not_of(" \t\r\n") - a + 1);
}

// DamageType and StatusKind by lower-case name, as the table spells them (damage.h order; the arrays follow the enums).
int DamageTypeIndex(const std::string& n) {
    static const char* const names[] = { "blunt", "slash", "pierce", "heat", "cold", "energy" };
    static_assert(sizeof(names) / sizeof(names[0]) == (size_t)DamageType::Count, "damage.h gained a DamageType: add its name");
    for (int i = 0; i < (int)DamageType::Count; ++i) if (n == names[i]) return i;
    return -1;
}
int StatusIndex(const std::string& n) {
    static const char* const names[] = { "none", "burn", "chill", "bleed", "poison", "shock" };
    static_assert(sizeof(names) / sizeof(names[0]) == (size_t)StatusKind::Shock + 1, "damage.h gained a StatusKind: add its name");
    for (int i = 0; i < (int)(sizeof(names) / sizeof(names[0])); ++i) if (n == names[i]) return i;
    return -1;
}

// "creature point" -> kFind* bits; false on a word that is none of them.
bool ParseKinds(const std::string& r, uint8_t& bits) {
    std::istringstream is(r);
    bits = 0;
    for (std::string w; is >> w;) {
        if (w == "creature") bits |= kFindCreature;
        else if (w == "player") bits |= kFindPlayer;
        else if (w == "point") bits |= kFindPoint;
        else return false;
    }
    return bits != 0;
}

bool ValidCode(const std::string& c) { return c.size() == 2 && c[0] >= 'a' && c[0] <= 'z' && c[1] >= 'a' && c[1] <= 'z'; }
}

bool SpellTokens_LoadText(const std::string& text, std::string& error) {
    std::vector<SpellToken> tok;
    std::vector<std::vector<std::string>> carrierNames; // per token: the carrier ids a trigger lists, resolved once all are read
    std::vector<int> lineOf;
    std::istringstream in(text);
    int lineNo = 0;
    for (std::string line; std::getline(in, line);) {
        ++lineNo;
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        const std::string at = "spelltokens.txt line " + std::to_string(lineNo) + ": ";
        std::vector<std::string> fields;
        { std::istringstream fs(line); for (std::string f; std::getline(fs, f, '|');) fields.push_back(Trim(f)); }
        std::istringstream head(fields[0]);
        std::string what, id;
        head >> what >> id;
        if (what != "token") { error = at + "unknown line kind '" + what + "'"; return false; }
        if (fields.size() < 4 || id.empty()) { error = at + "expected 'token <id> | <code> | <class> | <name> | ...'"; return false; }
        SpellToken t; t.id = id; t.code = fields[1]; t.name = fields[3];
        if (!ValidCode(t.code)) { error = at + "the code '" + t.code + "' is not 2 lower-case letters"; return false; }
        const std::string& cls = fields[2];
        if (cls == "root") t.cls = TokenClass::Root;
        else if (cls == "carrier") t.cls = TokenClass::Carrier;
        else if (cls == "effect") t.cls = TokenClass::Effect;
        else if (cls == "modifier") t.cls = TokenClass::Modifier;
        else if (cls == "trigger") t.cls = TokenClass::Trigger;
        else if (cls == "multi") t.cls = TokenClass::Multi;
        else if (cls == "control") t.cls = TokenClass::Control;
        else { error = at + "unknown class '" + cls + "'"; return false; }
        std::vector<std::string> carriers;
        bool hasFinds = false, hasKind = false, hasFactor = false, hasOuts = false;
        bool hasFlies = false, hasSpeed = false, hasArea = false;
        for (size_t k = 4; k < fields.size(); ++k) {
            std::istringstream fs(fields[k]);
            std::string kw; fs >> kw;
            std::string r; std::getline(fs, r); r = Trim(r);
            const TokenClass c = t.cls;
            if (kw == "cost" && (c == TokenClass::Carrier || c == TokenClass::Effect)) t.cost = atoi(r.c_str());
            else if (kw == "reach" && c == TokenClass::Carrier) t.reachDm = atoi(r.c_str());
            else if (kw == "reach" && c == TokenClass::Modifier) t.reachMul = atoi(r.c_str());
            else if (kw == "flies" && c == TokenClass::Carrier) {
                hasFlies = true;
                t.flies = r;
            } else if (kw == "speed" && c == TokenClass::Carrier) {
                hasSpeed = true;
                t.speedDm = atoi(r.c_str());
            } else if (kw == "area" && c == TokenClass::Carrier) {
                hasArea = true;
                t.area = atoi(r.c_str());
            } else if (kw == "speed" && c == TokenClass::Modifier) {   // (#2899) permille of the carrier's speed
                t.speedMul = atoi(r.c_str());
                if (t.speedMul < 500 || t.speedMul > 3000) { error = at + "speed is 500 to 3000 permille"; return false; }
            } else if (kw == "area" && c == TokenClass::Modifier) {    // (#2899) extra targets for a burst
                t.areaAdd = atoi(r.c_str());
                if (t.areaAdd < 0 || t.areaAdd > 8) { error = at + "area is 0 to 8 targets"; return false; }
            } else if (kw == "duration" && c == TokenClass::Modifier) {   // (#2899) permille of an effect's lasting
                t.durationMul = atoi(r.c_str());
                if (t.durationMul < 500 || t.durationMul > 3000) { error = at + "duration is 500 to 3000 permille"; return false; }
            } else if (kw == "seek" && c == TokenClass::Modifier) {   // (#2900) metres a bolt looks for something to turn toward
                t.seekM = atoi(r.c_str());
                if (t.seekM < 1 || t.seekM > 30) { error = at + "seek is 1 to 30 metres"; return false; }
            } else if (kw == "chain" && c == TokenClass::Modifier) {   // (#2900) jumps to the next creature
                t.chainAdd = atoi(r.c_str());
                if (t.chainAdd < 1 || t.chainAdd > 3) { error = at + "chain is 1 to 3 jumps"; return false; }
            } else if (kw == "bounce" && c == TokenClass::Modifier) {   // (#2786, #2899) surfaces a bolt bounces off
                t.bounceAdd = atoi(r.c_str());
                if (t.bounceAdd < 1 || t.bounceAdd > 4) { error = at + "bounce is 1 to 4 surfaces"; return false; }
            } else if (kw == "eachbounce" && c == TokenClass::Trigger) t.eachBounce = true;
            else if (kw == "pierce" && c == TokenClass::Modifier) {   // (#2899) creatures a bolt flies through
                t.pierceAdd = atoi(r.c_str());
                if (t.pierceAdd < 1 || t.pierceAdd > 4) { error = at + "pierce is 1 to 4 creatures"; return false; }
            } else if (kw == "flat" && c == TokenClass::Modifier) t.flat = true;   // (#2899) no gravity
            else if (kw == "finds" && c == TokenClass::Carrier) {
                if (!ParseKinds(r, t.finds)) { error = at + "'finds' needs creature, player or point, got '" + r + "'"; return false; }
                hasFinds = true;
            } else if (kw == "targets" && c == TokenClass::Effect) {
                if (!ParseKinds(r, t.finds)) { error = at + "'targets' needs creature, player or point, got '" + r + "'"; return false; }
                hasFinds = true;
            } else if (kw == "kind" && c == TokenClass::Effect) {
                t.kind = Mana_Find(r);
                if (t.kind < 0) { error = at + "unknown mana kind '" + r + "'"; return false; }
                hasKind = true;
            } else if (kw == "damage" && c == TokenClass::Effect) {
                std::istringstream ds(r); std::string type; ds >> type >> t.damage;
                t.damageType = DamageTypeIndex(type);
                if (t.damageType < 0) { error = at + "unknown damage type '" + type + "'"; return false; }
            } else if (kw == "status" && c == TokenClass::Effect) {
                t.status = StatusIndex(r);
                if (t.status < 0) { error = at + "unknown status '" + r + "'"; return false; }
            } else if (kw == "heal" && c == TokenClass::Effect) t.heal = atoi(r.c_str());
            else if (kw == "light" && c == TokenClass::Effect) { std::istringstream ls(r); ls >> t.lightDm >> t.lightTenths; }
            else if (kw == "conjure" && c == TokenClass::Effect) t.area = 1;   // (#5127) conjure marker; radius and life are constants in spelleffects.cpp (Effect tokens never read area)
            else if (kw == "factor" && c == TokenClass::Modifier) { t.factor = atoi(r.c_str()); hasFactor = true; }
            else if (kw == "power" && c == TokenClass::Modifier) t.powerMul = atoi(r.c_str());
            else if (kw == "pulse" && c == TokenClass::Trigger) {   // (#2898) pulse <times> <ticks apart>
                std::istringstream ps(r); ps >> t.pulses >> t.pulseTicks;
                if (t.pulses < 2 || t.pulses > 8 || t.pulseTicks < 1 || t.pulseTicks > 120) { error = at + "pulse is 2 to 8 times, 1 to 120 ticks apart"; return false; }
            } else if (kw == "fan" && c == TokenClass::Modifier) {  // (#2899) fan <carriers> <tenths of a degree between neighbours>
                std::istringstream ps(r); ps >> t.split >> t.fanTenths;
                if (t.split < 2 || t.split > 5 || t.fanTenths < 10 || t.fanTenths > 900) { error = at + "fan is 2 to 5 carriers, 10 to 900 tenths of a degree apart"; return false; }
            } else if (kw == "carriers" && c == TokenClass::Trigger) { std::istringstream cs(r); for (std::string w; cs >> w;) carriers.push_back(w); }
            else if (kw == "param" && (c == TokenClass::Trigger || c == TokenClass::Control)) {
                std::istringstream ps(r); ps >> t.paramMin >> t.paramMax >> t.paramDefault;
                if (t.paramMin > t.paramDefault || t.paramDefault > t.paramMax) { error = at + "param needs min <= default <= max"; return false; }
                t.hasParam = true;
            } else if (kw == "outs" && c == TokenClass::Multi) {
                t.outs = atoi(r.c_str()); hasOuts = true;
                if (t.outs < 2 || t.outs > 4) { error = at + "outs is 2 to 4"; return false; }
            } else if (kw == "cond" && c == TokenClass::Control) {
                if (r == "hurt") t.cond = SpellCond::Hurt;
                else if (r == "creature") t.cond = SpellCond::Creature;
                else if (r == "ground") t.cond = SpellCond::Ground;   // (#2902)
                else if (r == "wet") t.cond = SpellCond::Wet;
                else if (r == "dark") t.cond = SpellCond::Dark;
                else if (r == "ley") t.cond = SpellCond::Ley;
                else { error = at + "unknown cond '" + r + "'"; return false; }
            } else { error = at + "unknown key '" + kw + "' for a " + cls; return false; }
        }
        if ((t.cls == TokenClass::Carrier || t.cls == TokenClass::Effect) && t.cost <= 0) { error = at + "needs a cost above 0"; return false; }
        if ((t.cls == TokenClass::Carrier || t.cls == TokenClass::Effect) && !hasFinds) { error = at + (t.cls == TokenClass::Carrier ? "a carrier needs 'finds'" : "an effect needs 'targets'"); return false; }
        if (t.cls == TokenClass::Effect && !hasKind) { error = at + "an effect needs a mana kind"; return false; }
        if (t.cls == TokenClass::Modifier && (!hasFactor || t.factor <= 0)) { error = at + "a modifier needs a factor above 0"; return false; }
        if (t.cls == TokenClass::Multi && !hasOuts) { error = at + "a multi needs 'outs'"; return false; }
        if (t.cls == TokenClass::Carrier) {
            // Validate carrier keys
            if (hasFlies && (t.reachDm <= 0 || !hasSpeed)) { error = at + "'flies' needs a reach and a speed"; return false; }
            if (hasFlies && hasArea) { error = at + "a carrier flies or has an area, not both"; return false; }
            if (hasArea && t.reachDm <= 0) { error = at + "'area' needs a reach"; return false; }
            if (hasSpeed && (t.speedDm < 10 || t.speedDm > 1200)) { error = at + "speed is 10 to 1200"; return false; }
            if (hasArea && (t.area < 1 || t.area > 16)) { error = at + "area is 1 to 16"; return false; }
            if (hasFlies && t.flies.find_first_not_of("abcdefghijklmnopqrstuvwxyz0123456789_") != std::string::npos) { error = at + "bad 'flies' row id"; return false; }
        }
        tok.push_back(t); carrierNames.push_back(carriers); lineOf.push_back(lineNo);
    }
    if (tok.size() > 250) { error = "spelltokens.txt: more than 250 tokens"; return false; }
    std::set<std::string> ids, codes;
    int roots = 0;
    for (size_t i = 0; i < tok.size(); ++i) {
        const std::string at = "spelltokens.txt line " + std::to_string(lineOf[i]) + ": ";
        if (!ids.insert(tok[i].id).second) { error = at + "the id '" + tok[i].id + "' is used twice"; return false; }
        if (!codes.insert(tok[i].code).second) { error = at + "the code '" + tok[i].code + "' is used twice"; return false; }
        if (tok[i].cls == TokenClass::Root && ++roots > 1) { error = at + "a second root"; return false; }
    }
    for (size_t i = 0; i < tok.size(); ++i) {
        for (const std::string& n : carrierNames[i]) {
            int found = -1;
            for (size_t j = 0; j < tok.size(); ++j) if (tok[j].id == n && tok[j].cls == TokenClass::Carrier) found = (int)j;
            if (found < 0) { error = "spelltokens.txt line " + std::to_string(lineOf[i]) + ": '" + n + "' is not a carrier"; return false; }
            tok[i].carriers.push_back(found);
        }
    }
    tokens = std::move(tok);
    return true;
}

bool SpellTokens_Load(const char* path) {
    std::ifstream f(path);
    if (!f) return false;
    std::stringstream ss; ss << f.rdbuf();
    std::string error;
    if (!SpellTokens_LoadText(ss.str(), error)) { printf("spelltokens: %s\n", error.c_str()); return false; }
    const std::string problems = SpellTokens_Validate();
    if (!problems.empty()) printf("spelltokens: %s", problems.c_str());
    return true;
}

const std::vector<SpellToken>& SpellTokens_All() { return tokens; }
int SpellTokens_Find(const std::string& id) { for (size_t i = 0; i < tokens.size(); ++i) if (tokens[i].id == id) return (int)i; return -1; }
int SpellTokens_FindCode(const std::string& code) { for (size_t i = 0; i < tokens.size(); ++i) if (tokens[i].code == code) return (int)i; return -1; }
int SpellTokens_Root() { for (size_t i = 0; i < tokens.size(); ++i) if (tokens[i].cls == TokenClass::Root) return (int)i; return -1; }

bool SpellToken::Is(const char* key) const {
    const std::string k = key;
    if (k == "damage") return damage > 0;
    if (k == "heal") return heal > 0;
    if (k == "light") return lightDm > 0;
    if (k == "status") return status != 0;
    if (k == "conjure") return cls == TokenClass::Effect && area > 0;   // (#5127)
    return false;
}

CarrierShape SpellToken::Shape() const {
    if (!flies.empty()) return CarrierShape::Bolt;
    if (area > 0) return CarrierShape::Burst;
    if (reachDm > 0) return CarrierShape::Touch;
    return CarrierShape::Self;
}

std::string SpellTokens_Validate() {
    std::string out;
    if (SpellTokens_Root() < 0) out += "no root token\n";
    for (const SpellToken& t : tokens) {
        if (t.cls == TokenClass::Effect && (t.kind < 0 || t.kind >= Mana_Count())) out += "effect " + t.id + ": needs a mana kind that exists\n";
        for (int c : t.carriers) if (c < 0 || c >= (int)tokens.size()) out += "trigger " + t.id + ": a carrier that does not exist\n";
    }
    return out;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2591): the shipped table loads and validates, a bad table is refused with its line ----
#include <gtest/gtest.h>

namespace {
void LoadShipped() {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
}
const SpellToken& Tok(const char* id) { return SpellTokens_All()[SpellTokens_Find(id)]; }
struct ShippedTokensAfter { ~ShippedTokensAfter() { EXPECT_TRUE(SpellTokens_Load()); } };   // later tests see the shipped table
}

TEST(SpellTokens, LoadsTheShippedTable) {
    LoadShipped();
    EXPECT_EQ(SpellTokens_Validate(), "");
    EXPECT_EQ(SpellTokens_All().size(), 40u);   // (#2898, #2899, #2901) with orb, on_end, pulse, split, and the 3B modifiers (#5127) with conjure
    EXPECT_EQ(Tok("burn").kind, Mana_Find("fire"));
    EXPECT_EQ(Tok("burn").damage, 12);
    ASSERT_EQ(Tok("on_hit").carriers.size(), 3u);
    EXPECT_EQ(Tok("on_hit").carriers[0], SpellTokens_Find("touch"));
    EXPECT_EQ(Tok("on_hit").carriers[1], SpellTokens_Find("bolt")) << "(#2767) a bolt's hit releases a payload too";
    EXPECT_EQ(Tok("on_hit").carriers[2], SpellTokens_Find("orb"));
    EXPECT_EQ(SpellTokens_Find("bolt"), 19) << "appended: the tokens before it keep their indices";
}

TEST(SpellTokens, ConjureTokenShipped) {
    LoadShipped();
    ASSERT_GE(SpellTokens_Find("conjure"), 0);
    EXPECT_EQ(SpellTokens_Find("conjure"), (int)SpellTokens_All().size() - 1) << "appended: earlier tokens keep their indices";
    const SpellToken& cj = Tok("conjure");
    EXPECT_EQ(cj.cls, TokenClass::Effect);
    EXPECT_EQ(cj.code, "cj");
    EXPECT_EQ(cj.cost, 40);
    EXPECT_EQ(cj.kind, Mana_Find("fire"));
    EXPECT_TRUE(cj.Is("conjure"));
    EXPECT_FALSE(cj.Is("damage"));
    EXPECT_FALSE(Tok("burn").Is("conjure")) << "an effect without the conjure marker";
    std::string err;
    EXPECT_FALSE(SpellTokens_LoadText("token c | cz | carrier | C | cost 10 | finds point | area 3 | conjure\n", err)) << "'conjure' is an effect key only";
    LoadShipped();
}

TEST(SpellTokens, PhaseThreeRows) {
    LoadShipped();
    EXPECT_EQ(SpellTokens_Find("orb"), 21);
    EXPECT_EQ(SpellTokens_Find("on_end"), 22);
    EXPECT_EQ(SpellTokens_Find("pulse"), 23);
    EXPECT_EQ(SpellTokens_Find("split"), 24);
    EXPECT_EQ(Tok("orb").code, "ob");
    EXPECT_EQ(Tok("on_end").code, "oe");
    EXPECT_EQ(Tok("pulse").code, "pu");
    EXPECT_EQ(Tok("split").code, "sp");
    EXPECT_EQ(Tok("orb").cls, TokenClass::Carrier);
    EXPECT_EQ(Tok("orb").cost, 60);
    EXPECT_EQ(Tok("orb").reachDm, 120);
    EXPECT_EQ(Tok("orb").speedDm, 20);
    EXPECT_EQ(Tok("orb").flies, "spell_orb");
    EXPECT_EQ(Tok("orb").Shape(), CarrierShape::Bolt);
    EXPECT_EQ(Tok("on_end").cls, TokenClass::Trigger);
    EXPECT_EQ(Tok("on_end").carriers.size(), 2u);
    EXPECT_EQ(Tok("on_end").carriers[0], SpellTokens_Find("bolt"));
    EXPECT_EQ(Tok("on_end").carriers[1], SpellTokens_Find("orb"));
    EXPECT_EQ(Tok("on_end").pulses, 0);
    EXPECT_EQ(Tok("on_end").hasParam, false);
    EXPECT_EQ(Tok("pulse").cls, TokenClass::Trigger);
    EXPECT_EQ(Tok("pulse").pulses, 4);
    EXPECT_EQ(Tok("pulse").pulseTicks, 15);
    EXPECT_EQ(Tok("pulse").carriers.size(), 2u);
    EXPECT_EQ(Tok("split").cls, TokenClass::Modifier);
    EXPECT_EQ(Tok("split").split, 3);
    EXPECT_EQ(Tok("split").fanTenths, 100);
    EXPECT_EQ(Tok("split").factor, 1000);
    EXPECT_EQ(Tok("split").powerMul, 1000);
    EXPECT_EQ(Tok("split").reachMul, 1000);
    EXPECT_EQ(Tok("power").split, 0);
    std::string err;
    EXPECT_FALSE(SpellTokens_LoadText("token p | pp | trigger | P | pulse 1 15\n", err));
    EXPECT_FALSE(SpellTokens_LoadText("token p | pp | trigger | P | pulse 4 0\n", err));
    EXPECT_FALSE(SpellTokens_LoadText("token s | ss | modifier | S | factor 1000 | fan 1 100\n", err));
    EXPECT_FALSE(SpellTokens_LoadText("token s | ss | modifier | S | factor 1000 | fan 3 5\n", err));
    EXPECT_FALSE(SpellTokens_LoadText("token s | ss | carrier | S | cost 10 | finds point | fan 3 100\n", err));
    LoadShipped();
}

TEST(SpellTokens, FindAndFindCodeAgree) {
    LoadShipped();
    for (size_t i = 0; i < SpellTokens_All().size(); ++i) {
        EXPECT_EQ(SpellTokens_Find(SpellTokens_All()[i].id), (int)i);
        EXPECT_EQ(SpellTokens_FindCode(SpellTokens_All()[i].code), (int)i);
    }
    EXPECT_EQ(SpellTokens_Find("nonsense"), -1);
    EXPECT_EQ(SpellTokens_FindCode("zz"), -1);
}

TEST(SpellTokens, RootIsUnique) {
    LoadShipped();
    int roots = 0;
    for (const SpellToken& t : SpellTokens_All()) roots += t.cls == TokenClass::Root;
    EXPECT_EQ(roots, 1);
    EXPECT_EQ(SpellTokens_All()[SpellTokens_Root()].code, "rt");
}

TEST(SpellTokens, TouchHasReach30DmAndFindsCreaturePlayerAndPoint) {
    LoadShipped();
    EXPECT_EQ(Tok("touch").reachDm, 30) << "3 m";
    EXPECT_EQ(Tok("touch").finds, kFindCreature | kFindPlayer | kFindPoint) << "(#2820) a touch finds players too";
    EXPECT_EQ(Tok("self").finds, kFindPlayer);
}

TEST(SpellTokens, ModifierFactorsArePermille) {
    LoadShipped();
    EXPECT_EQ(Tok("power").factor, 1400);
    EXPECT_EQ(Tok("power").powerMul, 1500);
    EXPECT_EQ(Tok("range").factor, 1300);
    EXPECT_EQ(Tok("range").reachMul, 1500);
}

TEST(SpellTokens, RejectsDuplicateCodeAndNamesTheLine) {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    const size_t before = SpellTokens_All().size();
    std::string err;
    EXPECT_FALSE(SpellTokens_LoadText("token a | aa | root | A\ntoken b | aa | modifier | B | factor 1000\n", err));
    EXPECT_NE(err.find("line 2"), std::string::npos) << err;
    EXPECT_EQ(SpellTokens_All().size(), before) << "a failed load leaves the table alone";
}

TEST(SpellTokens, RejectsBadCodeLength) {
    ASSERT_TRUE(Mana_Load());
    std::string err;
    EXPECT_FALSE(SpellTokens_LoadText("token a | abc | root | A\n", err));
    EXPECT_NE(err.find("line 1"), std::string::npos) << err;
    EXPECT_FALSE(SpellTokens_LoadText("token a | A1 | root | A\n", err)) << "upper case and digits are not codes";
}

TEST(SpellTokens, RejectsMissingCost) {
    ASSERT_TRUE(Mana_Load());
    std::string err;
    EXPECT_FALSE(SpellTokens_LoadText("token t | tt | carrier | T | finds point\n", err));
    EXPECT_NE(err.find("cost"), std::string::npos) << err;
}

TEST(SpellTokens, RejectsUnknownKeyAndUnknownKind) {
    ASSERT_TRUE(Mana_Load());
    std::string err;
    EXPECT_FALSE(SpellTokens_LoadText("token t | tt | carrier | T | cost 10 | finds point | speed 3\n", err));
    EXPECT_NE(err.find("speed"), std::string::npos) << err;
    EXPECT_FALSE(SpellTokens_LoadText("token e | ee | effect | E | kind nonsense | cost 10 | targets point\n", err));
    EXPECT_NE(err.find("nonsense"), std::string::npos) << err;
}

TEST(SpellTokens, Phase2EffectsLoad) {
    LoadShipped();
    EXPECT_EQ(SpellTokens_Validate(), "");
    const SpellToken& sk = Tok("shock");
    EXPECT_EQ(sk.code, "sk");
    EXPECT_EQ(sk.kind, Mana_Find("storm"));
    EXPECT_EQ(sk.damageType, (int)DamageType::Energy);
    EXPECT_EQ(sk.damage, 10);
    EXPECT_EQ(sk.status, (int)StatusKind::Shock);
    EXPECT_EQ(sk.finds, kFindCreature);
    const SpellToken& bl = Tok("bleed");
    EXPECT_EQ(bl.kind, Mana_Find("shard"));
    EXPECT_EQ(bl.damageType, (int)DamageType::Slash);
    EXPECT_EQ(bl.damage, 6);
    EXPECT_EQ(bl.status, (int)StatusKind::Bleed);
    const SpellToken& po = Tok("poison");
    EXPECT_EQ(po.kind, Mana_Find("rot"));
    EXPECT_EQ(po.damageType, (int)DamageType::Pierce);
    EXPECT_EQ(po.damage, 4);
    EXPECT_EQ(po.status, (int)StatusKind::Poison);
}

TEST(SpellTokens, CondCreatureParses) {
    LoadShipped();
    EXPECT_EQ(Tok("if_creature").code, "ic");
    EXPECT_EQ(Tok("if_creature").cls, TokenClass::Control);
    EXPECT_EQ(Tok("if_creature").cond, SpellCond::Creature);
    EXPECT_EQ(Tok("if_hurt").cond, SpellCond::Hurt);
    EXPECT_EQ(Tok("if_ground").cond, SpellCond::Ground);   // (#2902)
    EXPECT_EQ(Tok("if_wet").cond, SpellCond::Wet);
    EXPECT_EQ(Tok("if_dark").cond, SpellCond::Dark);
    EXPECT_EQ(Tok("if_ley").cond, SpellCond::Ley);
    EXPECT_EQ(Tok("triple").outs, 3);
    std::string err;
    EXPECT_FALSE(SpellTokens_LoadText("token c | cc | control | C | cond nonsense\n", err));
    EXPECT_NE(err.find("nonsense"), std::string::npos) << err;
    ASSERT_TRUE(SpellTokens_Load()); // (the shipped table back)
}

TEST(SpellTokens, RejectsTwoRoots) {
    ASSERT_TRUE(Mana_Load());
    std::string err;
    EXPECT_FALSE(SpellTokens_LoadText("token a | aa | root | A\ntoken b | bb | root | B\n", err));
    EXPECT_NE(err.find("root"), std::string::npos) << err;
}

TEST(SpellTokens, CarrierKeysParse) {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    ShippedTokensAfter reload;
    const std::string shipped = "token root | rt | root | Root\n";
    std::string text = shipped +
        "token bolt | bo | carrier | Bolt | cost 40 | reach 900 | speed 300 | flies spell_bolt | finds creature player point\n"
        "token burst | br | carrier | Burst | cost 50 | reach 40 | area 8 | finds creature player point\n"
        "token touch | to | carrier | Touch | cost 20 | reach 30 | finds creature player point\n"
        "token self | se | carrier | Self | cost 5 | finds point\n";
    std::string err;
    EXPECT_TRUE(SpellTokens_LoadText(text, err));
    EXPECT_EQ(err, "");
    const SpellToken& bolt = SpellTokens_All()[SpellTokens_Find("bolt")];
    EXPECT_EQ(bolt.reachDm, 900);
    EXPECT_EQ(bolt.speedDm, 300);
    EXPECT_EQ(bolt.flies, "spell_bolt");
    EXPECT_EQ(bolt.Shape(), CarrierShape::Bolt);
    const SpellToken& burst = SpellTokens_All()[SpellTokens_Find("burst")];
    EXPECT_EQ(burst.area, 8);
    EXPECT_EQ(burst.Shape(), CarrierShape::Burst);
    const SpellToken& touch = SpellTokens_All()[SpellTokens_Find("touch")];
    EXPECT_EQ(touch.Shape(), CarrierShape::Touch);
    const SpellToken& self = SpellTokens_All()[SpellTokens_Find("self")];
    EXPECT_EQ(self.Shape(), CarrierShape::Self);
}

TEST(SpellTokens, CarrierKeysRejected) {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    const std::string shipped = "token root | rt | root | Root\n";
    std::string text = shipped +
        "token t | tt | carrier | T | cost 10 | reach 30 | finds creature | flies foo\n";
    std::string err;
    EXPECT_FALSE(SpellTokens_LoadText(text, err));
    EXPECT_NE(err.find("'flies' needs a reach and a speed"), std::string::npos) << err;
    EXPECT_NE(err.find("line 2"), std::string::npos) << err;
    text = shipped +
        "token t | tt | carrier | T | cost 10 | reach 30 | finds creature | flies foo | speed 5\n";
    err.clear();
    EXPECT_FALSE(SpellTokens_LoadText(text, err));
    EXPECT_NE(err.find("speed is 10 to 1200"), std::string::npos) << err;
    text = shipped +
        "token t | tt | carrier | T | cost 10 | reach 30 | finds creature | flies foo | speed 1300\n";
    err.clear();
    EXPECT_FALSE(SpellTokens_LoadText(text, err));
    EXPECT_NE(err.find("speed is 10 to 1200"), std::string::npos) << err;
    text = shipped +
        "token t | tt | carrier | T | cost 10 | reach 30 | finds creature | area 0\n";
    err.clear();
    EXPECT_FALSE(SpellTokens_LoadText(text, err));
    EXPECT_NE(err.find("area is 1 to 16"), std::string::npos) << err;
    text = shipped +
        "token t | tt | carrier | T | cost 10 | reach 30 | finds creature | area 17\n";
    err.clear();
    EXPECT_FALSE(SpellTokens_LoadText(text, err));
    EXPECT_NE(err.find("area is 1 to 16"), std::string::npos) << err;
    text = shipped +
        "token t | tt | carrier | T | cost 10 | reach 30 | finds creature | flies foo | speed 300 | area 8\n";
    err.clear();
    EXPECT_FALSE(SpellTokens_LoadText(text, err));
    EXPECT_NE(err.find("a carrier flies or has an area, not both"), std::string::npos) << err;
    text = shipped +
        "token t | tt | carrier | T | cost 10 | finds creature | area 8\n";
    err.clear();
    EXPECT_FALSE(SpellTokens_LoadText(text, err));
    EXPECT_NE(err.find("'area' needs a reach"), std::string::npos) << err;
}
#endif
