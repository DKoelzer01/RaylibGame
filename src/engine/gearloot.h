#ifndef GEARLOOT_H
#define GEARLOOT_H

// (#3352) Gear drops from creatures and caches: a source's chance per roll, the rarity weights it rolls with, the
// tier pools its drops come from and the odds a player's combat level and difficulty bend them by. Pure data and
// pure rolls: the same seed, source, tier, player and odds always roll the same.

#include "gear.h"

#include <cstdint>
#include <string>
#include <vector>

struct LootSource { std::string id; int chance = 0; double w[6] = {}; int floor = 0; bool endgame = false; int uniquePct = 0; }; // chance: percent of a source's rolls that carry gear; w: rarity weights Common..Ancient; uniquePct: percent chance to drop a unique
struct LootPoolItem { std::string cls, head, handle, binding; };
struct LootOdds { int combatLevel = 0; int difficulty = 1; int elite = 0; }; // difficulty as survival.h worldDifficulty: 2 = hard; elite: 0 = none, otherwise the elite modifier id
struct GearDrop { std::string cls, data; int rarity = 0; }; // cls empty = no gear
bool GearLoot_LoadText(const std::string& text, std::string& error);
bool GearLoot_Load(const char* path = "resources/data/loot_rarity.txt");
const LootSource* GearLoot_Source(const std::string& id);
int GearLoot_CreatureTier(const std::string& species, std::string& sourceId); // -1 when the species drops no gear
const std::vector<LootPoolItem>& GearLoot_Pool(int tier); // the pool line with the highest tier <= tier (none: empty)
void GearLoot_Weights(const LootSource& s, const LootOdds& o, double out[6]);
int GearLoot_PickRarity(const LootSource& s, const LootOdds& o, GearRng& rng);
uint64_t GearLoot_Seed(uint64_t worldSeed, const std::string& sourceKey, uint32_t player);
GearDrop GearLoot_Roll(const std::string& sourceId, int tier, uint64_t worldSeed, const std::string& sourceKey, uint32_t player, const LootOdds& odds);
std::string GearLoot_Text(const GearDrop& d);

// (#3421) Who damaged a creature, so each rolls their own drop. Runtime only, on the authority; never saved or sent.
constexpr float kGearContribShare = 0.10f; // GUESS: the share of the creature's max health that earns a roll
struct GearContrib { uint32_t player = 0; float dealt = 0.0f; }; // player: 0 = the local or host player, else the session id
void GearContrib_Add(std::vector<GearContrib>& c, uint32_t player, float dealt);
// The players besides the killer (hasKiller false: no player struck the killing blow) who dealt at least the share.
std::vector<uint32_t> GearContrib_Others(const std::vector<GearContrib>& c, float maxHealth, bool hasKiller, uint32_t killer);

#endif
