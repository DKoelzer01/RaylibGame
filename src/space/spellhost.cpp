#include "spellhost.h"

#include "focusbooks.h"
#include "foci.h"
#include "inventory.h"
#include "mana.h"
#include "spellcompile.h"
#include "spellgraph.h"
#include "spelltokens.h"

namespace {
SpellEditResult Refuse(const char* why) { SpellEditResult r; r.error = why; return r; }

// The first error of a failed compile, as the editor would word it.
std::string FirstError(const std::vector<SpellIssue>& issues) {
    for (const SpellIssue& i : issues) if (!i.warning) return i.text.empty() ? SpellError_Name(i.code) : i.text;
    return "invalid";
}
}

bool SpellHost_EnsureTables() {
    if (!Mana_Loaded() && !Mana_Load()) return false;          // (effects name a mana kind: first)
    if (SpellTokens_All().empty() && !SpellTokens_Load()) return false;
    if (Foci_Types().empty() && !Foci_Load()) return false;
    return true;
}

SpellEditResult SpellHost_ApplyEdit(Inventory& inv, const std::string& item, uint32_t book, int slot, const std::string& program,
                                    const TomeState& team, bool allTokens, bool winding) {
    if (!SpellHost_EnsureTables()) return Refuse("spells are not available");
    const int type = Foci_Find(item);
    if (type < 0) return Refuse("that is not a focus");
    const FocusType& focus = Foci_Types()[type];
    if (slot < 0 || slot >= focus.slots) return Refuse("this focus has no such slot");
    if (winding) return Refuse("a cast is under way");

    // The program first: nothing is touched (no book, no conversion) unless it is good.
    std::string canonical;
    if (!program.empty()) {
        SpellGraph graph;
        std::string perr;
        if (!SpellGraph_Parse(program, graph, &perr)) return Refuse(perr.empty() ? "the spell is malformed" : perr.c_str());
        std::vector<bool> unlocked(SpellTokens_All().size());
        for (size_t t = 0; t < unlocked.size(); ++t) unlocked[t] = SpellTokens_Unlocked(team, SpellTokens_All()[t].id, allTokens);
        CompileInput in;
        in.graph = &graph; in.focus = &focus; in.unlocked = &unlocked;
        SpellPlan plan;
        std::vector<SpellIssue> issues;
        if (!Spell_Compile(in, plan, issues)) return Refuse(FirstError(issues).c_str());
        canonical = SpellGraph_Text(graph);
    }

    SpellEditResult r;
    if (book == 0) {
        if (inv.count(item) < 1) return Refuse("you do not hold that focus");
        const uint32_t fresh = FocusBooks_New();
        if (focus.id == "wand") FocusBooks_Set(fresh, 0, SpellGraph_Text(SpellGraph_Starter()));   // what the plain wand cast
        if (!inv.removeAmount(item, 1)) return Refuse("you do not hold that focus");
        if (inv.addInstance(item, Focus_Record(fresh)) < 0) {
            inv.addAmount(item, 1);                        // no free cell for the inscribed copy: the plain one comes back
            return Refuse("no room in your pack");
        }
        r.book = fresh; r.converted = true;
    } else {
        if (!FocusBooks_Has(book) || inv.findInstance(item, Focus_Record(book)) < 0) return Refuse("you do not hold that focus");
        r.book = book;
    }
    if (!FocusBooks_Set(r.book, slot, canonical)) return Refuse("the spell cannot be stored");
    r.ok = true;
    return r;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

#include "mana.h"

namespace {
const char* kHeal = "g1/rt@1_4,se@8_4,he@15_4/0.0-1,1.0-2";
const char* kChill = "g1/rt@1_4,to@8_4,ch@15_4/0.0-1,1.0-2";
const char* kBurn = "g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2";

void Fresh() {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    ASSERT_TRUE(Foci_Load());
    ASSERT_TRUE(Tome_Load());
    FocusBooks_Clear();
}
TomeState Spellcraft() { TomeState t; t.pages.insert("spellcraft"); return t; }
}

TEST(SpellHost, FirstEditOfPlainWandMakesABook) {
    Fresh();
    Inventory inv; inv.add("wand", 1);
    const SpellEditResult r = SpellHost_ApplyEdit(inv, "wand", 0, 1, kHeal, Spellcraft(), false, false);
    ASSERT_TRUE(r.ok) << r.error;
    EXPECT_TRUE(r.converted);
    EXPECT_GT(r.book, 0u);
    EXPECT_EQ(inv.count("wand"), 0) << "the plain copy is gone";
    EXPECT_EQ(inv.findInstance("wand", Focus_Record(r.book)) >= 0, true);
    EXPECT_EQ(FocusBooks_Get(r.book, 0), SpellGraph_Text(SpellGraph_Starter())) << "slot 0 keeps the starter";
    EXPECT_EQ(FocusBooks_Get(r.book, 1), kHeal);
}

TEST(SpellHost, EditWritesCanonicalText) {
    Fresh();
    Inventory inv; inv.add("staff", 1);
    // wires out of order: the book keeps them sorted by (from, pin)
    const SpellEditResult r = SpellHost_ApplyEdit(inv, "staff", 0, 0, "g1/rt@1_4,to@8_4,bu@15_4/1.0-2,0.0-1", Spellcraft(), false, false);
    ASSERT_TRUE(r.ok) << r.error;
    EXPECT_EQ(FocusBooks_Get(r.book, 0), kBurn);
}

TEST(SpellHost, ClearLastSlotKeepsItem) {
    Fresh();
    Inventory inv; inv.add("staff", 1);
    SpellEditResult a = SpellHost_ApplyEdit(inv, "staff", 0, 2, kBurn, Spellcraft(), false, false);
    ASSERT_TRUE(a.ok) << a.error;
    const SpellEditResult b = SpellHost_ApplyEdit(inv, "staff", a.book, 2, "", Spellcraft(), false, false);
    ASSERT_TRUE(b.ok) << b.error;
    EXPECT_FALSE(b.converted);
    EXPECT_EQ(b.book, a.book);
    EXPECT_EQ(FocusBooks_Get(a.book, 2), "");
    EXPECT_GE(inv.findInstance("staff", Focus_Record(a.book)), 0) << "an empty book stays an item";
}

TEST(SpellHost, EditRefusedWhenLocked) {
    Fresh();
    Inventory inv; inv.add("staff", 1);
    const SpellEditResult r = SpellHost_ApplyEdit(inv, "staff", 0, 0, kChill, Spellcraft(), false, false);
    EXPECT_FALSE(r.ok);
    EXPECT_FALSE(r.error.empty());
    EXPECT_EQ(inv.count("staff"), 1) << "nothing converted";
    EXPECT_EQ(FocusBooks_Count(), 0) << "no book made";
    EXPECT_TRUE(SpellHost_ApplyEdit(inv, "staff", 0, 0, kChill, Spellcraft(), true, false).ok) << "creative opens every token";
}

TEST(SpellHost, EditRefusedWhileWinding) {
    Fresh();
    Inventory inv; inv.add("wand", 1);
    EXPECT_FALSE(SpellHost_ApplyEdit(inv, "wand", 0, 1, kHeal, Spellcraft(), false, true).ok);
    EXPECT_EQ(inv.count("wand"), 1);
}

TEST(SpellHost, EditOfForeignBookRefused) {
    Fresh();
    Inventory inv; inv.add("staff", 1);
    const uint32_t foreign = FocusBooks_New();
    EXPECT_FALSE(SpellHost_ApplyEdit(inv, "staff", foreign, 0, kBurn, Spellcraft(), false, false).ok);
    EXPECT_EQ(FocusBooks_Get(foreign, 0), "");
    EXPECT_FALSE(SpellHost_ApplyEdit(inv, "stick", 0, 0, kBurn, Spellcraft(), false, false).ok) << "not a focus";
    EXPECT_FALSE(SpellHost_ApplyEdit(inv, "staff", 0, 4, kBurn, Spellcraft(), false, false).ok) << "a staff has 4 slots";
}
#endif
