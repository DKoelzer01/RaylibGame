#ifndef FACTIONMEMORY_H
#define FACTIONMEMORY_H
// (#3295) Faction memory of players: what a faction remembers of players it saw fight, across fights.
// Witness rule: only factions whose members were near the fight update their memory. Data only for now.
#include <cstdint>
#include <vector>

// GUESS constants (#3295, not user-confirmed; U3's 50% prior cap is the consumer's).
constexpr double kFactionMemHalfLifeDays = 5.0;   // GUESS: halves after 5 game days without a new fight
constexpr float kFactionMemWitnessRadius = 24.0f; // GUESS m: cave creature sight (creatures.txt cave_scavenger)
constexpr double kFactionMemDecayFloor = 0.01;    // GUESS: drop a record below this weight

struct HabitCounts { // one fight's habits (#3281 kinds), tallied per faction per player
    int light = 0, heavy = 0, block = 0, parry = 0, dodge = 0;
};
struct PlayerMemory { // what one faction remembers of one player
    int fights = 0;            // fights this faction saw of this player
    float aggression = 0.5f;   // 0..1 running mean of how aggressively the player fought; 0.5 = unknown
    float light = 0.0f, heavy = 0.0f, block = 0.0f, parry = 0.0f, dodge = 0.0f; // habit counts, decayed
    int forbiddenCasts = 0;    // forbidden casts this faction saw of this player (#3799), decayed
    int lastForbiddenDay = -1; // game day of the last forbidden cast (-1: never)
    double lastSeenDays = -1e9; // game day of the last fight seen (-1e9: never)
};
struct PlayerEntry { uint64_t playerId = 0; PlayerMemory mem; };
struct FactionMemory { std::vector<PlayerEntry> entries; }; // one faction's memory, keyed by player net id

PlayerMemory* FactionMemory_Find(FactionMemory& m, uint64_t playerId);
struct FightWitness { int factionIdx; float dist; }; // candidate witness: its faction and its distance to the fight (m)
// Indices (into cands, in order) of the factions within radius metres of the fight; default kFactionMemWitnessRadius.
std::vector<int> FactionMemory_Witnesses(const std::vector<FightWitness>& cands, float radius = kFactionMemWitnessRadius);
// Record one witnessed fight of playerId at game day nowDays: fights +1, aggression becomes the running mean,
// each habit counter += h's, lastSeenDays = nowDays. Creates the entry when absent.
void FactionMemory_Record(FactionMemory& m, uint64_t playerId, double nowDays, float aggression, const HabitCounts& h);
// Record one witnessed forbidden cast of playerId on day `day`: forbiddenCasts +1,
// lastForbiddenDay = day, lastSeenDays = day. Creates the entry when absent. (#3799)
void FactionMemory_RecordForbidden(FactionMemory& m, uint64_t playerId, int day);
// Exponential decay: habits *= w, aggression moves w of the way to 0.5, w = 0.5^(max(0, nowDays-lastSeenDays)/halfLifeDays);
// fights unchanged; forbiddenCasts loses 1 per decay step with nowDays > lastSeenDays, min 0; records with w < kFactionMemDecayFloor are dropped.
// Not idempotent (lastSeenDays is not advanced): call once per load/step, not every frame.
void FactionMemory_Decay(FactionMemory& m, double nowDays, double halfLifeDays = kFactionMemHalfLifeDays);
#endif
