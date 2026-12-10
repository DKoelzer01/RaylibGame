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
// (#3355) The loot tier of a kill, for gear drops: the species' creature row in loot_rarity.txt, else -1 with an empty
// sourceId. An elite of a species with no loot row still drops from creature_t1/t2 (only those two sources exist):
// Creature_LootTier falls back to Creature_Tier's tier, source "creature_t" + clamp(tier, 1, 2), so a tier 3 elite
// drops from creature_t2 out of the tier 3 pool.
int Creature_LootTier(const std::string& speciesId, float maxHealth, bool elite, std::string& sourceId);

#endif
