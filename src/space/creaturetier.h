#ifndef CREATURETIER_H
#define CREATURETIER_H

// (#3355, PR A) Creature tiers: the tier of every species in animals.txt (resources/data/creature_tiers.txt).
// Creature_Tier is what combat skills read (with Animal::elite) for kill XP (#3433): a species the file lists takes
// the tier written there, any other species falls back to its max-health band (Skills_CreatureTier, skills.h).
// Pure data: the table holds no game state and never touches the world.

#include <string>

bool CreatureTiers_LoadText(const std::string& text, std::string& error); // into a fresh table; an error keeps the previous one
bool CreatureTiers_Load(const char* path = "resources/data/creature_tiers.txt"); // false when unreadable or bad (empty table: every species falls back)
bool CreatureTiers_Has(const std::string& speciesId);
int Creature_Tier(const std::string& speciesId, float maxHealth); // the file's tier when listed, else Skills_CreatureTier(maxHealth)

#endif
