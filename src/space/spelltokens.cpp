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
        for (size_t k = 4; k < fields.size(); ++k) {
            std::istringstream fs(fields[k]);
            std::string kw; fs >> kw;
            std::string r; std::getline(fs, r); r = Trim(r);
            const TokenClass c = t.cls;
            if (kw == "cost" && (c == TokenClass::Carrier || c == TokenClass::Effect)) t.cost = atoi(r.c_str());
            else if (kw == "reach" && c == TokenClass::Carrier) t.reachDm = atoi(r.c_str());
            else if (kw == "reach" && c == TokenClass::Modifier) t.reachMul = atoi(r.c_str());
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
            else if (kw == "factor" && c == TokenClass::Modifier) { t.factor = atoi(r.c_str()); hasFactor = true; }
            else if (kw == "power" && c == TokenClass::Modifier) t.powerMul = atoi(r.c_str());
            else if (kw == "carriers" && c == TokenClass::Trigger) { std::istringstream cs(r); for (std::string w; cs >> w;) carriers.push_back(w); }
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
                else { error = at + "unknown cond '" + r + "'"; return false; }
            } else { error = at + "unknown key '" + kw + "' for a " + cls; return false; }
        }
        if ((t.cls == TokenClass::Carrier || t.cls == TokenClass::Effect) && t.cost <= 0) { error = at + "needs a cost above 0"; return false; }
        if ((t.cls == TokenClass::Carrier || t.cls == TokenClass::Effect) && !hasFinds) { error = at + (t.cls == TokenClass::Carrier ? "a carrier needs 'finds'" : "an effect needs 'targets'"); return false; }
        if (t.cls == TokenClass::Effect && !hasKind) { error = at + "an effect needs a mana kind"; return false; }
        if (t.cls == TokenClass::Modifier && (!hasFactor || t.factor <= 0)) { error = at + "a modifier needs a factor above 0"; return false; }
        if (t.cls == TokenClass::Multi && !hasOuts) { error = at + "a multi needs 'outs'"; return false; }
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
    return false;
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
}

TEST(SpellTokens, LoadsTheShippedTable) {
    LoadShipped();
    EXPECT_EQ(SpellTokens_Validate(), "");
    EXPECT_EQ(SpellTokens_All().size(), 19u);
    EXPECT_EQ(Tok("burn").kind, Mana_Find("fire"));
    EXPECT_EQ(Tok("burn").damage, 12);
    EXPECT_EQ(Tok("on_hit").carriers.size(), 1u);
    EXPECT_EQ(Tok("on_hit").carriers[0], SpellTokens_Find("touch"));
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

TEST(SpellTokens, TouchHasReach30DmAndFindsCreatureAndPoint) {
    LoadShipped();
    EXPECT_EQ(Tok("touch").reachDm, 30) << "3 m";
    EXPECT_EQ(Tok("touch").finds, kFindCreature | kFindPoint);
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
#endif
