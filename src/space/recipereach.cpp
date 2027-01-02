#include "recipereach.h"

#include "alchemy.h"
#include "assemblywin.h"
#include "composed.h"
#include "inventory.h"
#include "laddermigrate.h"
#include "machinetiers.h"
#include "orefamilies.h"
#include "ores.h"
#include "plots.h"

#include <cstdio>
#include <cstring>

RecipeReach RecipeReach_Compute(const ItemDB& db) {
    RecipeReach out;
    using Rule = RecipeReach::Rule;
    auto split = [](const std::string& s, char sep) {
        std::vector<std::string> out; size_t a = 0, b;
        while ((b = s.find(sep, a)) != std::string::npos) { out.push_back(s.substr(a, b - a)); a = b + 1; }
        out.push_back(s.substr(a));
        for (auto& c : out) { const size_t x = c.find_first_not_of(" \t"), y = c.find_last_not_of(" \t\r\n"); c = x == std::string::npos ? "" : c.substr(x, y - x + 1); }
        return out;
    };
    auto ids = [&](const std::string& list) { std::vector<std::string> out; for (const std::string& e : split(list, ',')) { char id[64] = {}; if (e != "-" && sscanf(e.c_str(), "%63s", id) == 1) out.push_back(id); } return out; };
    std::set<std::string>& have = out.have;
    have = { "anorthite", "nickel_iron_ore", "platinum_ore", "iridium_ore", "cobalt_ore", "maple_log", "spruce_log", "fibre", "berries", "bitterroot", "grain_seeds", "root_seeds", "flax_seeds", "dirt", "gravel", "stone", "sand", "clay",
                                   "ice", "regolith", "telescope", "map", "basic_suit",
                                   "oak_log", "birch_log", "pine_log", "granite", "basalt", "sandstone", "limestone", "marble" };
    // (#1474) The gems: every member of a gem formation (gem_formations.txt)
    for (const OreFamily& fam : GemFormations_All())
        for (const OreFamilyMember& m : fam.members) if (const OreDef* o = Ores_Get(m.kind)) have.insert(o->item);
    // (#1467) The ores the world places: ores.txt kinds with a deposit or pocket share of their own, and
    // every member of an ore family (ore_families.txt)
    for (const OreDef& o : Ores_All()) if (o.deposit > 0.0f || o.pocket > 0.0f) have.insert(o.item);
    for (const OreFamily& fam : OreFamilies_All())
        for (const OreFamilyMember& m : fam.members) if (const OreDef* o = Ores_Get(m.kind)) have.insert(o->item);
    have.insert("mana_steel_ore"); // (#4308) no share in either file: pockets under mana nodes, by the ore hook (manasteel.cpp)
    have.insert("sapling"); // (#4325) every felled wild tree gives one (terraintool.cpp:958); tree_farm needs it as input
    std::vector<Rule>& rules = out.rules;
    for (const Recipe& r : db.recipes()) { Rule u; u.out = { r.output }; for (const auto& in : r.inputs) u.in.push_back(in.first); rules.push_back(u); }
    // (#5530) The assembly window's shapes have no recipe line: each is had from a head, wood handles and fibre binding.
    for (const std::string& cls : AssemblyWin_Classes()) {
        if (!db.find(cls)) continue;
        for (const std::string& m : Composed_MaterialIds()) {
            const Recipe shape = AssemblyWin_ShapeRecipe(cls, m);
            if (shape.inputs.empty() || !db.find(shape.inputs[0].first)) continue;
            Rule u; u.out = { cls }; for (const auto& in : shape.inputs) u.in.push_back(in.first); rules.push_back(u);
        }
    }
    for (const ItemDef& d : db.items()) // wildcards: any planks (any log) is had once one kind is
        for (const char* w : { "any_planks", "any_log", "any_stone" }) if (d.id != w && ItemMatches(w, d.id)) { Rule u; u.in = { d.id }; u.out = { w }; rules.push_back(u); }
    { Rule u; u.in = { "bucket" }; u.out = { "water_bucket" }; rules.push_back(u); } // scooping water
    { Rule u; u.in = { "bucket" }; u.out = { "lava_bucket" }; rules.push_back(u); } // (#1469) RMB scoops lava: the empty bucket becomes the full one (terraintool.cpp:186)
    // (#1449 T1) an old per-material tool (stone_shovel) is its class with that head now: had with the class
    for (const ItemDef& d : db.items()) { std::string cls, data; if (Composed_FromLegacy(d.id, cls, data)) { Rule u; u.in = { cls }; u.out = { d.id }; rules.push_back(u); } }
    // Plan 5 biome resources: oil seeps (a bucket), desert scrub, jungle trees, swamp digging.
    { Rule u; u.in = { "bucket" }; u.out = { "crude_oil" }; rules.push_back(u); }
    { Rule u; u.in = {}; u.out = { "cactus", "rubber", "peat" }; rules.push_back(u); }
    { Rule u; u.in = {}; u.out = { "salt", "nitre" }; rules.push_back(u); } // (#1471) dug from the salt_crust / nitre_crust terrain materials (terrain_materials.txt:44-45), no recipe yet
    { Rule u; u.in = {}; u.out = { "resonant_crystal" }; rules.push_back(u); } // (#1549) found in rock on a ley line (magic world-gen); the wand/staff/scepter recipes of magic_items.txt need it
    { Rule u; u.in = { "fishing_rod" }; u.out = { "raw_cod", "raw_trout", "raw_catfish" }; rules.push_back(u); } // fishing (#176)
    char buf[1024];
    if (FILE* f = fopen("resources/data/machine_recipes.txt", "r")) {
        while (fgets(buf, sizeof buf, f)) {
            if (buf[0] == '#' || buf[0] == '\n' || buf[0] == '\r') continue;
            const auto c = split(buf, '|');
            if (c.size() < 3) continue;
            Rule u; u.machine = c[0] == "furnace" ? "electric_furnace" : c[0]; u.out = ids(c[1]); u.in = ids(c[2]);
            rules.push_back(u);
        }
        fclose(f);
    }
    if (FILE* f = fopen("resources/data/animals.txt", "r")) { // drops; products need their tool
        while (fgets(buf, sizeof buf, f)) {
            if (buf[0] == '#' || buf[0] == '\n' || buf[0] == '\r') continue;
            const auto c = split(buf, '|');
            if (c.size() < 13) continue;
            for (const std::string& d : ids(c[8])) have.insert(d);
            char prod[64] = {}, tool[64] = {};
            if (sscanf(c[9].c_str(), "%63s %63s", prod, tool) >= 1 && strcmp(prod, "-") != 0) { Rule u; u.out = { prod }; if (tool[0] && strcmp(tool, "-") != 0) u.in = { tool }; u.machine = "#tool"; rules.push_back(u); }
            for (const std::string& d : ids(c[7])) out.animalFeed.insert(d);
        }
        fclose(f);
    }
    if (FILE* f = fopen("resources/data/creatures.txt", "r")) { // (#1549) rare drops: rare=item:count:chance,...
        while (fgets(buf, sizeof buf, f)) {
            if (buf[0] == '#') continue;
            const char* r = strstr(buf, "rare=");
            if (!r) continue;
            std::string list(r + 5);
            list = list.substr(0, list.find_first_of(" \t\r\n"));
            for (const std::string& e : split(list, ',')) { const std::string id = e.substr(0, e.find(':')); if (!id.empty()) have.insert(id); }
        }
        fclose(f);
    }
    if (FILE* f = fopen("resources/data/crops.txt", "r")) {
        while (fgets(buf, sizeof buf, f)) {
            if (buf[0] == '#' || buf[0] == '\n' || buf[0] == '\r') continue;
            const auto c = split(buf, '|');
            if (c.size() < 3) continue;
            Rule u; u.in = { c[1] }; u.out = ids(c[2]); u.machine = "#farmland"; rules.push_back(u);
        }
        fclose(f);
    }
    out.seeds = have; // before loot: what a player can count on (toolreach.cpp)
    // (#939) World structures' loot (#164): what a ruin, wreck or dungeon holds is had from the world.
    std::set<std::string>& loot = out.loot;
    if (FILE* f = fopen("resources/data/loot.txt", "r")) {
        while (fgets(buf, sizeof buf, f)) {
            if (buf[0] == '#' || buf[0] == '\n' || buf[0] == '\r') continue;
            const auto c = split(buf, '|');
            for (size_t k = 1; k < c.size(); ++k) { char id[64] = {}; if (sscanf(c[k].c_str(), "%63s", id) == 1) { have.insert(id); loot.insert(id); } }
        }
        fclose(f);
    }
    for (bool grew = true; grew;) {
        grew = false;
        for (const Rule& u : rules) {
            if (!u.machine.empty() && u.machine[0] != '#' && !have.count(u.machine)) continue;
            if (u.machine == "#farmland" && !have.count("farmland")) { // (#1142) farmland is tilled ground (#1085): a hoe makes it
                bool till = false;
                for (const char* t : { "stone_hoe", "iron_hoe" }) till = till || have.count(t) > 0; // (#1085: hoes only)
                if (!till) continue;
                have.insert("farmland");
            }
            bool ok = true;
            for (const std::string& in : u.in) ok = ok && (u.machine == "#tool" ? have.count(in) > 0 : have.count(in) > 0);
            if (!ok) continue;
            for (const std::string& o : u.out) if (have.insert(o).second) grew = true;
        }
    }
    // (#1549) items whose only source is a code system the bench does not model; each with its source.
    std::set<std::string>& codeSourced = out.codeSourced;
    for (const ItemDef& d : db.items()) {
        // Alchemy (#1254): essence_/phial_<aspect> (aspects.txt), potion_* (alchemy.txt): the distillery/cauldron/mana-mixer
        // Factory recipes (Alchemy_Recipes, alchemy.cpp:187, gFactoryExtraRecipes :391) the bench never reads; phials fill by
        // RMB on a vessel (alchemy.h:94).
        if (!Alchemy_AspectOfItem(d.id).empty() || Alchemy_PotionOfItem(d.id) != nullptr) codeSourced.insert(d.id);
        // jar_<mana kind> (magic_items.txt:13-21): filled from ley nodes by the mana siphon (code), never crafted.
        if (d.id.rfind("jar_", 0) == 0) codeSourced.insert(d.id);
        // rot: fresh food turns to it as it spoils (factory.cpp:2041, #3802).
        if (d.id == "rot") codeSourced.insert(d.id);
        // shard_*: salvaged from rarity gear at the gear bench (GearBench_Salvage, gearbench.cpp:147, #3353);
        // ancient_essence: reforging a Mythic copy to Ancient pays it (gearbench.cpp:332, #3329).
        if (d.id.rfind("shard_", 0) == 0 || d.id == "ancient_essence") codeSourced.insert(d.id);
    }
    return out;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

// (#2386) Every recipe and machine recipe input can be had by a player, not only named in items.txt. A real gap goes in
// kGaps with its reason; a listed id that became reachable fails, so the list stays current.
TEST(RecipeReach, EveryRecipeInputIsObtainable) {
    ItemDB db;
    ASSERT_TRUE(db.load("resources/data/items.txt", "resources/data/recipes.txt"));
    ASSERT_TRUE(db.loadExtraText(MachineTiers_ItemsText()));
    ASSERT_TRUE(db.loadExtra("resources/data/machine_tier_recipes.txt"));
    ASSERT_TRUE(db.loadExtra("resources/data/magic_items.txt"));
    // A dropped line never reaches db.recipes(), so the closure below cannot see it.
    for (const std::string& line : db.rejected()) ADD_FAILURE() << "recipe line dropped (unknown item or no inputs): " << line;
    const RecipeReach reach = RecipeReach_Compute(db);
    ASSERT_TRUE(reach.have.count("iron_ingot")) << "the closure ran";
    const std::set<std::string> kGaps = {}; // known unobtainable inputs: none
    std::set<std::string> gaps;
    for (const RecipeReach::Rule& u : reach.rules)
        for (const std::string& in : u.in)
            if (!reach.have.count(in) && !reach.codeSourced.count(in)) {
                gaps.insert(in);
                EXPECT_TRUE(kGaps.count(in)) << "nothing gives '" << in << "', an input of " << (u.out.empty() ? "?" : u.out[0])
                                             << (u.machine.empty() ? std::string(" (by hand)") : " (" + u.machine + ")");
            }
    for (const std::string& g : kGaps) EXPECT_TRUE(gaps.count(g)) << "'" << g << "' is obtainable now: drop it from kGaps";
}
#endif
