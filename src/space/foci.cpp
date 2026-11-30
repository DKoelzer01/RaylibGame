#include "foci.h"

#include "spellcast.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>

namespace {
std::vector<FocusType> types;

std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    return s.substr(a, s.find_last_not_of(" \t\r\n") - a + 1);
}
}

bool Foci_LoadText(const std::string& text, std::string& error) {
    std::vector<FocusType> out;
    std::istringstream in(text);
    int lineNo = 0;
    for (std::string line; std::getline(in, line);) {
        ++lineNo;
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        const std::string at = "foci.txt line " + std::to_string(lineNo) + ": ";
        std::vector<std::string> fields;
        { std::istringstream fs(line); for (std::string f; std::getline(fs, f, '|');) fields.push_back(Trim(f)); }
        std::istringstream head(fields[0]);
        std::string what, id;
        head >> what >> id;
        if (what != "focus" || id.empty() || fields.size() < 2) { error = at + "expected 'focus <id> | <name> | parts N | ...'"; return false; }
        FocusType f; f.id = id; f.name = fields[1];
        for (size_t k = 2; k < fields.size(); ++k) {
            std::istringstream fs(fields[k]);
            std::string kw; int v = 0;
            fs >> kw >> v;
            if (kw == "parts") f.maxParts = v;
            else if (kw == "effects") f.maxEffects = v;
            else if (kw == "slots") f.slots = v;
            else if (kw == "windup") f.windupPermille = v;
            else if (kw == "nodes") f.maxNodes = v;
            else if (kw == "expanded") f.maxExpanded = v;
            else if (kw == "depth") f.maxDepth = v;
            else if (kw == "delay") f.delayMs = v;
            else if (kw == "recharge") f.rechargeMs = v;
            else { error = at + "unknown focus field '" + kw + "'"; return false; }
        }
        if (f.maxParts < 2 || f.maxEffects < 1 || f.slots < 1 || f.windupPermille < 1) { error = at + "parts >= 2, effects >= 1, slots >= 1, windup >= 1"; return false; }
        if (f.maxNodes < 0 || f.maxExpanded < 0 || f.maxDepth < 0 || f.delayMs < 0 || f.rechargeMs < 0) { error = at + "nodes, expanded, depth, delay and recharge can't be negative"; return false; }
        for (const FocusType& o : out) if (o.id == id) { error = at + "duplicate focus '" + id + "'"; return false; }
        out.push_back(f);
    }
    types = std::move(out);
    return true;
}

bool Foci_Load(const char* path) {
    std::ifstream f(path);
    if (!f) return false;
    std::stringstream ss; ss << f.rdbuf();
    std::string error;
    if (!Foci_LoadText(ss.str(), error)) { printf("foci: %s\n", error.c_str()); return false; }
    return true;
}

const std::vector<FocusType>& Foci_Types() { return types; }
int Foci_Find(const std::string& id) { for (size_t i = 0; i < types.size(); ++i) if (types[i].id == id) return (int)i; return -1; }

FocusFit Focus_Fits(const FocusType& f, const Spell& sp) {
    if (sp.shape < 0 || sp.effects.empty()) return FocusFit::Empty;
    if (Spell_Parts(sp) > f.maxParts) return FocusFit::TooManyParts;
    if ((int)sp.effects.size() > f.maxEffects) return FocusFit::TooManyEffects;
    return FocusFit::Fits;
}

const char* Focus_FitText(FocusFit fit) {
    switch (fit) {
        case FocusFit::Fits: return "";
        case FocusFit::Empty: return "A spell needs a shape and at least one effect.";
        case FocusFit::TooManyParts: return "Too complex for this focus: a bigger focus holds more parts.";
        case FocusFit::TooManyEffects: return "This focus can't carry that many effects.";
        case FocusFit::BadSlot: return "No such slot.";
    }
    return "";
}

FocusState Focus_Make(int type) {
    FocusState s;
    if (type < 0 || type >= (int)types.size()) return s;
    s.type = type;
    s.spells.assign(types[type].slots, Spell{});
    return s;
}

FocusFit Focus_SetSpell(FocusState& s, int slot, const Spell& sp) {
    if (s.type < 0 || s.type >= (int)types.size() || slot < 0 || slot >= (int)s.spells.size()) return FocusFit::BadSlot;
    const FocusFit fit = Focus_Fits(types[s.type], sp);
    if (fit == FocusFit::Fits) s.spells[slot] = sp;
    return fit;
}

const Spell* Focus_Active(const FocusState& s) {
    if (s.active < 0 || s.active >= (int)s.spells.size()) return nullptr;
    const Spell& sp = s.spells[s.active];
    return sp.shape < 0 || sp.effects.empty() ? nullptr : &sp;
}

bool Focus_Select(FocusState& s, int slot) {
    if (slot < 0 || slot >= (int)s.spells.size()) return false;
    s.active = slot;
    return true;
}

bool Focus_Cycle(FocusState& s, int dir) {
    const int n = (int)s.spells.size();
    if (n == 0 || dir == 0) return false;
    const int step = dir > 0 ? 1 : -1;
    for (int k = 1; k <= n; ++k) {
        const int i = ((s.active + step * k) % n + n) % n;
        const Spell& sp = s.spells[i];
        if (sp.shape >= 0 && !sp.effects.empty()) { s.active = i; return true; }
    }
    return false;
}

float Focus_WindupSeconds(const FocusState& s, const Spell& sp) {
    const float f = s.type >= 0 && s.type < (int)types.size() ? types[s.type].windupPermille / 1000.0f : 1.0f;
    return Cast_WindupSeconds(sp) * f;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1253 slice c): the table, the tier caps, slots, switching, the wind-up factor ----
#include <gtest/gtest.h>
#include "mana.h"

namespace {
void LoadShipped() {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(Spells_Load());
    ASSERT_TRUE(Foci_Load());
}
Spell P(const char* text) { Spell sp; EXPECT_TRUE(Spell_Parse(text, sp)) << text; return sp; }
}

TEST(Foci, TheShippedTableLoadsInTierOrder) {
    LoadShipped();
    ASSERT_EQ(Foci_Types().size(), 3u);
    EXPECT_EQ(Foci_Types()[0].id, "wand");
    EXPECT_EQ(Foci_Types()[2].id, "scepter");
    for (size_t i = 1; i < 3; ++i) {
        EXPECT_GT(Foci_Types()[i].maxParts, Foci_Types()[i - 1].maxParts) << "each tier holds more";
        EXPECT_GE(Foci_Types()[i].slots, Foci_Types()[i - 1].slots);
        EXPECT_GT(Foci_Types()[i].windupPermille, Foci_Types()[i - 1].windupPermille) << "and winds up slower";
    }
}

TEST(Foci, BadTablesAreRefusedAndTheOldOneStays) {
    LoadShipped();
    std::string err;
    EXPECT_FALSE(Foci_LoadText("focus x | X | parts 1 | effects 1 | slots 1\n", err)) << "parts < 2";
    EXPECT_FALSE(Foci_LoadText("focus x | X | parts 3 | effects 1 | slots 1 | colour red\n", err));
    EXPECT_FALSE(Foci_LoadText("focus x | X | parts 3 | effects 1 | slots 1\nfocus x | Y | parts 3 | effects 1 | slots 1\n", err)) << "duplicate";
    EXPECT_EQ(Foci_Types().size(), 3u);
}

TEST(Foci, TheTierCapsComplexity) {
    LoadShipped();
    const FocusType& wand = Foci_Types()[Foci_Find("wand")];
    const FocusType& staff = Foci_Types()[Foci_Find("staff")];
    const FocusType& scepter = Foci_Types()[Foci_Find("scepter")];
    EXPECT_EQ(Focus_Fits(wand, P("touch:burn:power")), FocusFit::Fits) << "3 parts";
    EXPECT_EQ(Focus_Fits(wand, P("touch:burn:power+range")), FocusFit::TooManyParts) << "4 parts";
    EXPECT_EQ(Focus_Fits(staff, P("touch:burn:power+range")), FocusFit::Fits);
    EXPECT_EQ(Focus_Fits(wand, P("touch:burn+light")), FocusFit::TooManyEffects);
    EXPECT_EQ(Focus_Fits(staff, P("projectile:burn+light:power+range")), FocusFit::Fits) << "5 parts, 2 effects";
    EXPECT_EQ(Focus_Fits(staff, P("projectile:burn+light+heal")), FocusFit::TooManyEffects);
    EXPECT_EQ(Focus_Fits(scepter, P("projectile:burn+light+heal+dig:power+range")), FocusFit::Fits) << "7 parts";
    EXPECT_EQ(Focus_Fits(scepter, Spell{}), FocusFit::Empty);
    EXPECT_EQ(Focus_Fits(scepter, P("touch")), FocusFit::Empty) << "a shape alone does nothing";
    for (FocusFit f : { FocusFit::Empty, FocusFit::TooManyParts, FocusFit::TooManyEffects, FocusFit::BadSlot })
        EXPECT_STRNE(Focus_FitText(f), "") << "the editor always says why";
}

TEST(Foci, SlotsHoldSpellsAndRefuseWhatDoesNotFit) {
    LoadShipped();
    FocusState f = Focus_Make(Foci_Find("wand"));
    ASSERT_EQ(f.spells.size(), 2u);
    EXPECT_EQ(Focus_Active(f), nullptr) << "empty slots cast nothing";
    EXPECT_EQ(Focus_SetSpell(f, 0, P("touch:burn")), FocusFit::Fits);
    EXPECT_EQ(Focus_SetSpell(f, 1, P("self:heal")), FocusFit::Fits);
    EXPECT_EQ(Focus_SetSpell(f, 2, P("self:heal")), FocusFit::BadSlot);
    EXPECT_EQ(Focus_SetSpell(f, -1, P("self:heal")), FocusFit::BadSlot);
    EXPECT_EQ(Focus_SetSpell(f, 0, P("projectile:burn+light:power+range")), FocusFit::TooManyParts);
    ASSERT_NE(Focus_Active(f), nullptr);
    EXPECT_EQ(Focus_Active(f)->effects, P("touch:burn").effects) << "a refused spell leaves the slot as it was";
    EXPECT_EQ(Focus_SetSpell(f, 0, P("touch:burn")), FocusFit::Fits);
    EXPECT_EQ(Focus_Make(99).type, -1);
}

TEST(Foci, SpellKeysSelectAndCycleSkipsEmptySlots) {
    LoadShipped();
    FocusState f = Focus_Make(Foci_Find("scepter"));
    ASSERT_EQ(f.spells.size(), 6u);
    EXPECT_EQ(Focus_SetSpell(f, 0, P("touch:burn")), FocusFit::Fits);
    EXPECT_EQ(Focus_SetSpell(f, 3, P("self:heal")), FocusFit::Fits);
    EXPECT_EQ(Focus_SetSpell(f, 5, P("touch:dig")), FocusFit::Fits);
    EXPECT_TRUE(Focus_Select(f, 3));
    EXPECT_EQ(f.active, 3);
    EXPECT_FALSE(Focus_Select(f, 6));
    EXPECT_FALSE(Focus_Select(f, -1));
    EXPECT_EQ(f.active, 3) << "a bad key changes nothing";
    EXPECT_TRUE(Focus_Cycle(f, +1));
    EXPECT_EQ(f.active, 5) << "slots 4 is empty";
    EXPECT_TRUE(Focus_Cycle(f, +1));
    EXPECT_EQ(f.active, 0) << "wraps";
    EXPECT_TRUE(Focus_Cycle(f, -1));
    EXPECT_EQ(f.active, 5);
    FocusState empty = Focus_Make(Foci_Find("wand"));
    EXPECT_FALSE(Focus_Cycle(empty, +1));
    EXPECT_TRUE(Focus_Select(f, 4)) << "an empty slot can be selected (it casts nothing)";
    EXPECT_EQ(Focus_Active(f), nullptr);
}

TEST(Foci, BiggerFociWindUpSlower) {
    LoadShipped();
    const Spell sp = P("touch:burn");
    const FocusState wand = Focus_Make(Foci_Find("wand")), scepter = Focus_Make(Foci_Find("scepter"));
    EXPECT_FLOAT_EQ(Focus_WindupSeconds(wand, sp), Cast_WindupSeconds(sp));
    EXPECT_FLOAT_EQ(Focus_WindupSeconds(scepter, sp), Cast_WindupSeconds(sp) * 1.3f);
    EXPECT_FLOAT_EQ(Focus_WindupSeconds(FocusState{}, sp), Cast_WindupSeconds(sp)) << "no focus: the base";
}
#endif
