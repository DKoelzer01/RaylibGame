#include "recipebook.h"
#include "assemblywin.h"
#include "researchgate.h"
#include "tome.h"
#include "playerinput.h"
#include "playersession.h"
#include "simclock.h"
#include "gameui.h"
#include "inventory.h"
#include "survival.h"
#include "terraintool.h"
#include "audio.h"
#include <algorithm>

#include <raylib.h>
#include <cctype>
#include <cstdio>
#include <map>
#include <set>

namespace {
    struct Unlock { std::string kind, target; double n = 1.0; };
    std::map<std::string, Unlock> unlocks; // output -> its extra condition
    bool loaded = false;
    RecipeBookState& R() { return LocalSession().recipes; } // the local player's (#313)

    void Load() {
        if (loaded) return;
        loaded = true;
        FILE* f = fopen("resources/data/recipe_unlocks.txt", "r");
        if (!f) return;
        char buf[512];
        while (fgets(buf, sizeof buf, f)) {
            if (buf[0] == '#' || buf[0] == '\n' || buf[0] == '\r') continue;
            char out[64] = {}, kind[32] = {}, target[64] = {};
            double n = 1.0;
            const int got = sscanf(buf, " %63[^ |] | %31s %63s %lf", out, kind, target, &n);
            if (got >= 2) unlocks[out] = { kind, got >= 3 ? target : "", got >= 4 ? n : 1.0 };
        }
        fclose(f);
    }
    std::string Lower(std::string s) { for (char& c : s) c = (char)tolower((unsigned char)c); return s; }
}

int RecipeBook_UnlockTier(const std::string& output) {
    Load();
    auto it = unlocks.find(output);
    return it != unlocks.end() && it->second.kind == "tier" ? atoi(it->second.target.c_str()) : -1;
}

bool RecipeBook_Discovered(const std::string& item) { return inventory.obtainedTotal(item) > 0.0 || inventory.count(item) > 0; }

bool RecipeBook_Known(const Recipe& r) {
    if (terrainTool.creative) return true;
    Load();
    for (const auto& in : r.inputs) if (!RecipeBook_Discovered(in.first)) return false;
    return RecipeBook_Unlocked(r); // its recipe_unlocks condition, and (#1271, off until L6) its research node
}

bool RecipeBook_Matches(const Recipe& r, const std::string& q) {
    if (q.empty()) return true;
    auto has = [&](const std::string& id) {
        if (Lower(id).find(q) != std::string::npos) return true;
        const ItemDef* d = itemDB.find(id);
        return d && Lower(d->name).find(q) != std::string::npos;
    };
    if (has(r.output)) return true;
    for (const auto& in : r.inputs) if (has(in.first)) return true;
    return false;
}

void RecipeBook_Reset() { R().known.clear(); R().primed = false; R().lastCheck = -10.0; }

int RecipeBook_KnownCount() { int n = 0; for (const Recipe& r : itemDB.recipes()) n += RecipeBook_Known(r) ? 1 : 0; return n; }

void RecipeBook_Update() {
    if (SimTime() - R().lastCheck < 1.0 || terrainTool.creative) return;
    R().lastCheck = SimTime();
    std::set<std::string> now;
    for (const Recipe& r : itemDB.recipes()) if (RecipeBook_Known(r)) now.insert(r.output);
    for (const std::string& cls : AssemblyWin_Classes()) if (AssemblyWin_Known(cls)) now.insert(cls); // (#5530)
    if (R().primed) {
        std::string list;
        int fresh = 0;
        for (const std::string& o : now)
            if (!R().known.count(o)) {
                if (fresh < 3) { const ItemDef* d = itemDB.find(o); list += (list.empty() ? "" : ", ") + (d ? d->name : o); }
                ++fresh;
            }
        if (fresh > 0) { const std::string key = PlayerInput_KeyName(PlayerInput_Binding(Act::Crafting)); GameUI_Toast(TextFormat("New recipe%s: %s%s (%s: crafting)", fresh > 1 ? "s" : "", list.c_str(), fresh > 3 ? TextFormat(" and %d more", fresh - 3) : "", key.c_str())); } // (#827: the key as bound)
    }
    R().known.swap(now);
    R().primed = true;
}

bool RecipeBook_Unlocked(const Recipe& r) {
    Load();
    if (ResearchGate_On() && !ResearchGate_RecipeAllowed(ResearchGate_Team(), r.output)) return false; // (#1271) its research node
    if (ResearchGate_TomeBlocksRecipe(r.output)) return false; // (#1348) its tome page
    auto it = unlocks.find(r.output);
    if (it != unlocks.end() && !QuestBook_Met(it->second.kind, it->second.target, it->second.n)) return false;
    if (r.variant.empty()) return true;
    // (#1614) a blueprint variant: its own recipe_unlocks entry "<output>#<blueprint>" (a "get <blueprint> 1": the team book's
    // obtained map keeps it, so losing the item never re-locks the recipe). No entry = never unlocked (a blueprint is earned).
    auto bp = unlocks.find(r.output + "#" + r.variant);
    return bp != unlocks.end() && QuestBook_Met(bp->second.kind, bp->second.target, bp->second.n);
}

bool RecipeBook_LockedByResearch(const Recipe& r) {
    if (terrainTool.creative) return false;
    const bool research = ResearchGate_On() && !ResearchGate_RecipeAllowed(ResearchGate_Team(), r.output);
    if (!research && !ResearchGate_TomeBlocksRecipe(r.output)) return false;
    Load();
    for (const auto& in : r.inputs) if (!RecipeBook_Discovered(in.first)) return false; // (not found yet: still to discover)
    auto it = unlocks.find(r.output);
    return it == unlocks.end() || QuestBook_Met(it->second.kind, it->second.target, it->second.n);
}

std::string RecipeBook_LockReason(const Recipe& r) {
    if (!RecipeBook_LockedByResearch(r)) return "";
    if (ResearchGate_TomeBlocksRecipe(r.output)) { // (#1348) the page that lists it
        const TomePage* pg = Tome_PageFor("recipe:" + r.output);
        if (!pg) pg = Tome_PageFor("machine:" + r.output);
        return pg ? "Locked: write the page " + pg->name + " in the Tome" : "Locked: write its page in the Tome";
    }
    const ResearchNode* n = ResearchGate_NodeForRecipe(r.output);
    if (!n) n = ResearchGate_NodeForMachineItem(r.output);
    return n ? "Locked: research " + n->name + " (tier " + std::to_string(n->tier) + ", Research tab)" : "Locked: research it first";
}

bool Crafting_Request(int index, int count) {
    const auto& recipes = itemDB.recipes();
    if (index < 0 || index >= (int)recipes.size() || count < 1) return false;
    const Recipe& r = recipes[index];
    if (gCraftRequest) { gCraftRequest(index, r.output, std::min(count, 64), true, false); return true; } // (#854: from nearby chests too, as the screen counts them) // the server crafts and says so
    int made = 0;
    while (made < count && inventory.canCraft(r) && inventory.craft(r)) ++made;
    if (made > 0) Audio_Play(Sfx::Craft);
    return made > 0;
}

bool Crafting_RequestRecursive(int index, int count) {
    const auto& recipes = itemDB.recipes();
    if (!gCraftRequest || index < 0 || index >= (int)recipes.size() || count < 1) return false;
    gCraftRequest(index, recipes[index].output, std::min(count, 64), false, true); // (#946) one request: the server plans it whole
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

// (#1614, Q5) The motor blueprint: its cheaper recipe is known once the team's book has obtained the blueprint, stays known when the
// item is gone (the obtained map keeps it), is the team's (another team's book does not have it), and is never free.
TEST(RecipeBook, TheMotorBlueprintUnlocksTheCheaperRecipeForTheTeamForGood) {
    UnitTest::EnsureItemDB();
    const Recipe* base = nullptr; const Recipe* cheap = nullptr;
    for (const Recipe& r : itemDB.recipes()) if (r.output == "lv_motor") (r.variant.empty() ? base : cheap) = &r;
    ASSERT_NE(base, nullptr); ASSERT_NE(cheap, nullptr) << "recipes.txt has no lv_motor blueprint variant";
    EXPECT_EQ(cheap->variant, "blueprint_lv_motor");
    int baseWire = 0, cheapWire = 0;
    for (const auto& in : base->inputs) if (in.first == "copper_wire") baseWire = in.second;
    for (const auto& in : cheap->inputs) if (in.first == "copper_wire") cheapWire = in.second;
    EXPECT_EQ(baseWire - cheapWire, 2) << "a motor with 2 fewer wire";
    EXPECT_GT(cheapWire, 0) << "never free";
    QuestBookState a, b; // two teams' books, as the server keeps them
    a.ownObtained = b.ownObtained = true;
    QuestBook_Select(&a);
    EXPECT_FALSE(RecipeBook_Unlocked(*cheap)) << "locked without the blueprint";
    EXPECT_TRUE(RecipeBook_Unlocked(*base)) << "the base recipe is never gated by it";
    a.obtained["blueprint_lv_motor"] += 1.0; // TeamQuests_Obtained: what a member's pick-up adds on the server
    EXPECT_TRUE(RecipeBook_Unlocked(*cheap)) << "unlocked once obtained";
    EXPECT_TRUE(RecipeBook_Unlocked(*cheap)) << "stays unlocked (a team book's obtained map is never taken from)";
    QuestBook_Select(&b);
    EXPECT_FALSE(RecipeBook_Unlocked(*cheap)) << "another team's book has not got it";
    // The local book reads the inventory's obtained totals: the item added, then dropped or consumed, leaves the recipe known.
    QuestBook_Select(nullptr);
    const auto savedObtained = inventory.obtained;
    inventory.obtained.clear();
    EXPECT_FALSE(RecipeBook_Unlocked(*cheap));
    inventory.add("blueprint_lv_motor", 1);
    EXPECT_TRUE(RecipeBook_Unlocked(*cheap));
    EXPECT_TRUE(inventory.remove("blueprint_lv_motor", 1)) << "dropped or consumed";
    EXPECT_EQ(inventory.count("blueprint_lv_motor"), 0);
    EXPECT_TRUE(RecipeBook_Unlocked(*cheap)) << "the recipe does not re-lock";
    inventory.obtained = savedObtained;
}

// (#1614) The three further assembly blueprints: each item exists, its variant recipe costs fewer inputs than the base (never free),
// and its recipe_unlocks "get" entry exists (without an entry the variant never unlocks).
TEST(RecipeBook, ThreeMoreAssemblyBlueprintsCutTheirBaseRecipes) {
    UnitTest::EnsureItemDB();
    const struct { const char* out; const char* bp; } k[] = {
        { "lv_hull", "blueprint_lv_hull" }, { "lv_pump", "blueprint_lv_pump" }, { "lv_heating_coil", "blueprint_lv_heating_coil" } };
    for (const auto& c : k) {
        EXPECT_NE(itemDB.find(c.bp), nullptr) << c.bp << " has no items.txt row";
        const Recipe* base = nullptr; const Recipe* cheap = nullptr;
        for (const Recipe& r : itemDB.recipes()) if (r.output == c.out) (r.variant.empty() ? base : cheap) = &r;
        ASSERT_NE(base, nullptr); ASSERT_NE(cheap, nullptr) << c.out << " has no blueprint variant in recipes.txt";
        EXPECT_EQ(cheap->variant, c.bp);
        int bt = 0, ct = 0;
        for (const auto& in : base->inputs) bt += in.second;
        for (const auto& in : cheap->inputs) ct += in.second;
        EXPECT_LT(ct, bt) << c.out << ": the variant must cost fewer inputs than the base";
        EXPECT_GT(ct, 0) << c.out << " variant must not be free";
        QuestBookState s; s.ownObtained = true; QuestBook_Select(&s);
        EXPECT_FALSE(RecipeBook_Unlocked(*cheap)) << c.out << " variant unlocked without the blueprint";
        s.obtained[c.bp] += 1.0;
        EXPECT_TRUE(RecipeBook_Unlocked(*cheap)) << c.out << ": recipe_unlocks.txt has no \"" << c.out << "#" << c.bp << "\" entry";
        QuestBook_Select(nullptr);
    }
}
#endif
