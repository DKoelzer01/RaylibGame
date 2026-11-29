#pragma once
// The spell data model (#2401, Magic pass 2 U2): shapes, effects and modifiers from resources/data/spells.txt, and what a
// spell costs. Casting itself is #1253. Needs the mana table (mana.h) loaded: an effect's kind is a mana kind.
#include <string>
#include <vector>

struct SpellShape { std::string id, name; int cost = 0; };                  // cost in tenths of a measure
struct SpellEffect {
    std::string id, name;
    int kind = -1;                                                          // the mana kind it is made of (Mana_Find)
    int cost = 0;                                                           // tenths
    std::string damageType;                                                 // "" none
    int damage = 0;
    std::string status;                                                     // "" none
};
struct SpellModifier { std::string id, name; int factor = 1000; };          // permille

// The table: loaded once from resources/data/spells.txt (or a test's text). Load replaces the table only on success.
bool Spells_LoadText(const std::string& text, std::string& error);
bool Spells_Load(const char* path = "resources/data/spells.txt");
const std::vector<SpellShape>& Spells_Shapes();
const std::vector<SpellEffect>& Spells_Effects();
const std::vector<SpellModifier>& Spells_Modifiers();
int Spells_FindShape(const std::string& id);    // -1 if none
int Spells_FindEffect(const std::string& id);
int Spells_FindModifier(const std::string& id);
// Unique ids, effect kinds that exist in the mana table, shapes and effects with a positive cost, factors above 0.
// The problems, one a line ("" none).
std::string Spells_Validate();

// A spell: indices into the tables above.
struct Spell { int shape = -1; std::vector<int> effects, modifiers; };
// Mana cost in tenths when cast on mana kind `kindUsed`: (shape + effects) x each modifier's factor / 1000 in order
// (each step floored), x1500/1000 on Aether. -1 when `kindUsed` is the inverse of any effect's kind, or the spell is empty.
int Spell_CostTenths(const Spell& s, int kindUsed);
// How many parts the spell has (shape + effects + modifiers): what it takes up in a focus.
int Spell_Parts(const Spell& s);
