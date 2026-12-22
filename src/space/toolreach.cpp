#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

#include "assemblywin.h"
#include "composed.h"
#include "forge.h"
#include "inventory.h"
#include "machinetiers.h"
#include "recipebook.h"
#include "recipereach.h"
#include "terraintool.h"

#include <algorithm>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

// (#5530) Every tool and weapon, stone to steel, can be had by a new survival player: raw materials the world gives (no
// loot), hand recipes and machines, then the Crafting screen's cell (RecipeBook_Known) and the assembly window's own
// options, fill and Assemble. No head, handle or binding is assumed. The tiers are walked in order, and a tier's step may
// use no higher metal (a stone pickaxe that needs a titanium recipe to show its cell is not reachable). Not modelled:
// which tool mines which ore, research on machines and intermediates, fuel and power.

namespace {

// Class/material pairs with no head part item (bronze has no shovel or hoe); a listed one that can be made fails the test.
const std::set<std::string> kNoSuchTool = { "bronze tool_shovel", "bronze tool_hoe" };

std::vector<std::string> ToolAndWeaponClasses() {
    std::vector<std::string> out;
    std::ifstream f("resources/data/composed_classes.txt");
    std::string line;
    while (std::getline(f, line)) {
        std::istringstream ss(line);
        std::string id, bar, role;
        if (ss >> id >> bar >> role && id[0] != '#' && role != "armour") out.push_back(id);
    }
    return out;
}

struct Player {
    std::set<std::string> have; // item ids obtainable so far
    int hammerTier = 0;         // the best smith's hammer assembled so far

    // An item `want` (an id or a wildcard) stands for, among what the player can get.
    std::string Concrete(const std::string& want) const {
        for (const std::string& id : have) if (id.rfind("any_", 0) != 0 && ItemMatches(want, id) && !Composed_Is(id) && itemDB.find(id)) return id;
        return "";
    }

    // `n` of `part` into the (global) inventory: by the window's sub-craft button and the recipe page when a hand recipe
    // makes it, else as made at a machine. "" when done, else why not.
    std::string Get(const AssemblyWin& w, AssemblyPartSlot slot, const std::string& part, int n) const {
        const int r = AssemblyWin_PartRecipe(part);
        if (r < 0) {
            if (!have.count(part)) return "no hand recipe for " + part + " and no machine chain makes it";
            inventory.add(part.c_str(), n);
            return "";
        }
        const Recipe& rc = itemDB.recipes()[r];
        for (int made = 0; inventory.held(part) < n && made < n; ++made) {
            for (const auto& in : rc.inputs) {
                const std::string id = Concrete(in.first);
                if (id.empty()) return "nothing gives " + in.first + " for " + part;
                inventory.add(id.c_str(), in.second);
            }
            if (inventory.held(part) == 0) { // the window's button: listed, not greyed
                bool usable = false;
                for (const AssemblyPartOption& o : AssemblyWin_Options(w.cls, slot, inventory)) usable = usable || (o.id == part && o.craftable);
                if (!usable || !AssemblyWin_SubCraft(part)) return "the window's " + part + " button is greyed";
            } else if (!RecipeBook_Known(rc) || !Crafting_Request(r, 1)) { // a further batch comes from the recipe list
                return "the recipe list cannot craft a further " + part;
            }
        }
        return inventory.held(part) >= n ? "" : "cannot craft " + std::to_string(n) + " " + part;
    }

    // Assembles one `material` `cls` as the player would; "" on success, else the first thing that stops them.
    std::string Assemble(const std::string& cls, const std::string& material) {
        inventory = Inventory{};
        for (const std::string& id : have) inventory.noteObtained(id, 1.0); // discovered, not held
        bool cell = false; // the Crafting screen draws a clickable cell for a known recipe of the class (gameui.cpp DrawCrafting)
        for (const Recipe& r : itemDB.recipes()) cell = cell || (r.output == cls && RecipeBook_Known(r));
        if (!cell) return "no cell on the Crafting screen (no known recipe puts out " + cls + ")";
        std::string headPart;
        int counts[3] = {};
        if (!AssemblyWin_SlotDef(cls, headPart, counts[0], counts[1], counts[2])) return "no assembly_slots.txt row";
        const AssemblyPartSlot slots[3] = { AssemblyPartSlot::Head, AssemblyPartSlot::Handle, AssemblyPartSlot::Binding };
        const char* slotName[3] = { "head", "handle", "binding" };
        AssemblyWin w;
        w.cls = cls;
        for (int s = 0; s < 3; ++s) {
            if (counts[s] <= 0) continue;
            std::string why = std::string("the window lists no ") + slotName[s] + " option";
            bool filled = false;
            for (const AssemblyPartOption& o : AssemblyWin_Options(cls, slots[s], inventory)) {
                if (s == 0 && o.id != material + "_" + headPart) continue;
                why = Get(w, slots[s], o.id, counts[s]);
                if (why.empty() && AssemblyWin_FillFromPart(w, slots[s], o.id, inventory)) { filled = true; break; }
            }
            if (!filled) return why;
        }
        InvSlot out;
        AssemblyWhy why = AssemblyWhy::Ok;
        if (!AssemblyWin_Assemble(w, inventory, out, &why)) return "Assemble: " + AssemblyWin_WhyText(why);
        if (Composed_HeadOf(cls, out.data) != material) return "assembled with the wrong head";
        have.insert(cls);
        const std::string legacy = Composed_LegacyId(cls, out.data);
        if (!legacy.empty()) have.insert(legacy);
        hammerTier = std::max(hammerTier, Composed_HammerTier(cls, out.data));
        return "";
    }

    // Recipes and machines until nothing new, using no metal above `tier` (Forge_MetalTier).
    bool Grow(const std::vector<RecipeReach::Rule>& rules, int tier) {
        bool any = false;
        for (bool grew = true; grew;) {
            grew = false;
            for (const RecipeReach::Rule& u : rules) {
                bool ok = true;
                for (const std::string& o : u.out) // composed classes come from the window only
                    ok = ok && !Composed_Is(o) && Forge_MetalTier(o) <= tier;
                for (const std::string& in : u.in) ok = ok && have.count(in) > 0;
                if (!ok) continue;
                if (u.machine == "#farmland") { // tilled ground: needs a hoe
                    if (!have.count("stone_hoe") && !have.count("iron_hoe")) continue;
                } else if (!u.machine.empty() && u.machine[0] != '#' && !have.count(u.machine)) continue;
                if (u.machine == "anvil") // striking needs a hammer of the job's tier (buildtool.cpp AnvilHammerGate)
                    for (const std::string& o : u.out) ok = ok && hammerTier > 0 && hammerTier >= Forge_JobTier(o);
                if (!ok) continue;
                for (const std::string& o : u.out) if (have.insert(o).second) grew = any = true;
            }
        }
        return any;
    }
};

} // namespace

TEST(ToolReach, EveryToolAndWeaponFromStoneToSteelCanBeMadeFromNothing) {
    ItemDB db; // the game's tables, as RecipeReach.EveryRecipeInputIsObtainable loads them
    ASSERT_TRUE(db.load("resources/data/items.txt", "resources/data/recipes.txt"));
    ASSERT_TRUE(db.loadExtraText(MachineTiers_ItemsText()));
    ASSERT_TRUE(db.loadExtra("resources/data/machine_tier_recipes.txt"));
    ASSERT_TRUE(db.loadExtra("resources/data/magic_items.txt"));
    ASSERT_TRUE(Composed_Load());

    const ItemDB savedDB = itemDB;
    const Inventory savedInventory = inventory;
    const bool savedCreative = terrainTool.creative;
    itemDB = db;
    terrainTool.creative = false;

    const RecipeReach reach = RecipeReach_Compute(itemDB);
    const std::vector<std::string> classes = ToolAndWeaponClasses();
    EXPECT_GE(classes.size(), 10u) << "composed_classes.txt was read";

    Player player;
    player.have = reach.seeds;
    const char* materials[] = { "stone", "bronze", "iron", "steel" }; // tier = index
    std::set<std::string> made;
    for (int tier = 0; tier < 4; ++tier) {
        std::map<std::string, std::string> why; // pair -> what stopped it last
        for (bool grew = true; grew;) {
            grew = player.Grow(reach.rules, tier);
            for (int m = 0; m <= tier; ++m)
                for (const std::string& cls : classes) {
                    const std::string pair = std::string(materials[m]) + " " + cls;
                    if (made.count(pair)) continue;
                    const std::string err = player.Assemble(cls, materials[m]);
                    if (err.empty()) { made.insert(pair); grew = true; }
                    else why[pair] = err;
                }
        }
        for (const std::string& cls : classes) {
            const std::string pair = std::string(materials[tier]) + " " + cls;
            if (!made.count(pair) && !kNoSuchTool.count(pair)) ADD_FAILURE() << pair << ": " << why[pair];
        }
    }
    for (const std::string& pair : kNoSuchTool) EXPECT_FALSE(made.count(pair)) << pair << " can be made now: drop it from kNoSuchTool";

    itemDB = savedDB;
    inventory = savedInventory;
    terrainTool.creative = savedCreative;
}
#endif
