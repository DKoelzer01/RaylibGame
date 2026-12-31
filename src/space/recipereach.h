#pragma once

#include <set>
#include <string>
#include <vector>

class ItemDB;

// What a player can get (--test-recipes and the RecipeReach unit test): from what the world gives (the data files, plus
// the code grants listed in recipereach.cpp) through hand recipes and machines.
struct RecipeReach {
    struct Rule { std::string machine; std::vector<std::string> in, out; };
    std::vector<Rule> rules;                 // db's recipes, machine_recipes.txt and the code grants
    std::set<std::string> have;              // reachable item ids (wildcards too)
    std::set<std::string> seeds;             // what the closure starts from, without loot (the ToolReach test)
    std::set<std::string> loot;              // what loot.txt holds
    std::set<std::string> animalFeed;        // what animals.txt's diets eat (a use, for the bench's "nothing uses" list)
    std::set<std::string> codeSourced;       // items of db given by a code system the closure does not model
};
RecipeReach RecipeReach_Compute(const ItemDB& db); // reads resources/data: run from the repo root
