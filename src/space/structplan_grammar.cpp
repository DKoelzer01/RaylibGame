// The GBNF grammar of one structplan file, for the constrained sampler that drafts plans.
// The rules mirror StructPlan_Parse line for line, so what the sampler can say is what the parser reads.
#include "structplan.h"

#include <string>
#include <vector>

namespace {

// Join names with " | ", each name quoted as its own GBNF literal.
std::string SpJoinAlt(const std::vector<std::string>& names) {
    std::string out;
    for (size_t i = 0; i < names.size(); ++i) {
        if (i) out += " | ";
        out += "\"" + names[i] + "\"";
    }
    return out;
}

// One rule: `name ::= body`, each ending in the newline GBNF wants between rules.
std::string SpRule(const std::string& name, const std::string& body) {
    return name + " ::= " + body + "\n";
}

} // namespace

std::string StructPlan_Grammar(const std::string& kind) {
    const SpVocab& vocab = StructPlan_Vocab();
    std::string g;

    g += SpRule("root", "\"plan 1\\n\" name kind biomes style footprint floors roof story rooms links damages decay? bury? loots cache? guards hooks");
    g += SpRule("name", "\"name \" [A-Z] [A-Za-z' -]{2,58} \"\\n\"");
    g += SpRule("kind", kind == "camp" ? "\"kind camp\\n\"" : "\"kind ruin\\n\""); // every plan line ends in a newline
    g += SpRule("biomes", "\"biomes\" (\" \" biome){1,6} \"\\n\"");
    g += SpRule("biome", SpJoinAlt({ "Jungle", "Savanna", "Desert", "Badlands", "Forest", "Meadow", "Swamp", "Taiga", "Tundra", "Alpine", "Polar" }));
    g += SpRule("style", "\"style \" wallmat \" \" floormat \"\\n\"");
    g += SpRule("wallmat", SpJoinAlt({ "stone_brick", "granite_brick", "sandstone_brick", "limestone_brick", "basalt_brick", "marble_brick", "brick", "oak_planks", "pine_planks", "spruce_planks" }));
    g += SpRule("floormat", SpJoinAlt({ "oak_planks", "pine_planks", "spruce_planks", "birch_planks", "stone_brick" }));
    g += SpRule("footprint", "\"footprint \" even \" \" even \"\\n\"");
    g += SpRule("even", "[8] | \"1\" [02468] | \"2\" [02468]");
    g += SpRule("floors", "\"floors \" [1-3] \"\\n\"");
    g += SpRule("roof", "\"roof \" (\"none\" | \"flat\") \"\\n\"");
    g += SpRule("story", "\"story \" purpose \" \\\"\" [A-Za-z0-9 ,.'@_-]{10,160} \"\\\"\\n\"");
    g += SpRule("purpose", SpJoinAlt({ "granary", "house", "hall", "watchpost", "shrine", "workshop", "tomb", "store", "camp" }));
    g += SpRule("rooms", "room{1,12}");
    g += SpRule("room", "\"room \" id \" \" [0-2] \" \" even \" \" even \" \" tag \"\\n\"");
    g += SpRule("id", "[a-z] [a-z0-9_]{0,11}");
    g += SpRule("tag", SpJoinAlt({ "entry", "hall", "storage", "sleeping", "hearth", "shrine", "workshop", "empty" }));
    g += SpRule("links", "link{1,20}");
    g += SpRule("link", "\"link \" (id | \"outside\") \" \" id \" \" (\"door\" | \"open\" | \"gate\" | \"ladder\") \"\\n\"");
    g += SpRule("damages", "damage{0,4}");
    g += SpRule("damage", "\"damage \" id \" \" (\"collapsed\" | \"burnt\" | \"looted\") \" 0.\" [0-9] (\" fact=\" slot)? \"\\n\"");
    g += SpRule("slot", SpJoinAlt({ "@founder", "@culture", "@era", "@builder", "@fall", "@event1", "@event2", "@age" }));
    g += SpRule("decay", "\"decay 0.\" [0-9] \"\\n\"");
    g += SpRule("bury", "\"bury 0.\" [0-9] [05]? \"\\n\"");
    g += SpRule("loots", "loot{0,3}");
    g += SpRule("loot", "\"loot \" id \" \" table \"\\n\"");
    g += SpRule("table", SpJoinAlt(vocab.lootTables)); // from loot.txt, so the sampler only names tables the check knows
    g += SpRule("cache", "\"cache \" id \" \" (\"small\" | \"vault\") \"\\n\"");
    g += SpRule("guards", "guard{0,2}");
    g += SpRule("guard", "\"guard \" species \" \" [1-3] \"\\n\"");
    // Species: the same animals.txt list StructPlan_CheckPlan checks a guard against
    g += SpRule("species", SpJoinAlt(vocab.species));
    g += SpRule("hooks", "hook{0,2}");
    g += SpRule("hook", "\"hook \" id \" journal \" slot \"\\n\"");

    return g;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(StructPlanGrammar, KeywordsAndTables) {
    const std::string g = StructPlan_Grammar("ruin");
    const char* kWords[] = { "plan", "name", "kind", "biomes", "style", "footprint", "floors", "roof", "story", "room", "link", "damage",
                             "decay", "bury", "loot", "cache", "guard", "hook", "journal",
                             "Jungle", "Savanna", "Desert", "Badlands", "Forest", "Meadow", "Swamp", "Taiga", "Tundra", "Alpine", "Polar",
                             "stone_brick", "granite_brick", "sandstone_brick", "limestone_brick", "basalt_brick", "marble_brick", "brick",
                             "oak_planks", "pine_planks", "spruce_planks", "birch_planks",
                             "granary", "house", "hall", "watchpost", "shrine", "workshop", "tomb", "store", "camp",
                             "entry", "storage", "sleeping", "hearth", "empty",
                             "door", "open", "gate", "ladder",
                             "collapsed", "burnt", "looted",
                             "@founder", "@culture", "@era", "@builder", "@fall", "@event1", "@event2", "@age",
                             "small", "vault" };
    for (const char* w : kWords) EXPECT_NE(g.find(w), std::string::npos) << w;

    const SpVocab& vocab = StructPlan_Vocab();
    for (const std::string& t : vocab.lootTables) EXPECT_NE(g.find("\"" + t + "\""), std::string::npos) << t;
    for (const std::string& s : vocab.species) EXPECT_NE(g.find("\"" + s + "\""), std::string::npos) << s;
}

TEST(StructPlanGrammar, KindParameter) {
    const std::string ruin = StructPlan_Grammar("ruin");
    const std::string camp = StructPlan_Grammar("camp");
    EXPECT_NE(ruin.find("kind ::= \"kind ruin\\n\""), std::string::npos);
    EXPECT_EQ(ruin.find("kind camp"), std::string::npos);
    EXPECT_NE(camp.find("kind ::= \"kind camp\\n\""), std::string::npos);
    EXPECT_NE(ruin, camp);
}

#endif // RAYLIBGAME_UNIT_TESTS
