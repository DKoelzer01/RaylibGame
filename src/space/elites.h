#ifndef ELITES_H
#define ELITES_H

// (#3355) Elite creature mods: a plain creature that rolls an elite turns it into something harder - faster, armoured,
// venomous, vampiric, shielded, splitting, volatile or a tracker. The table is data, resources/data/elites.txt:
//   elite <key> | <Name> | r g b | <key> <value> | ...   the mod's numbers (its id is the file order, from 1)
//   elite_chance <source> | pct <0-100> | hard <>=1>     how often a spawn of that kind rolls an elite at all
//   elite_drop <item> | pct <0-100>                     an elite's own drop, one of the item at that chance
// The name and the colour are what the HUD and the creature's tint read; the numbers are read by the combat sim.

#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

struct EliteMod { // one row of elites.txt
    int id = 0;                                  // 1..Elites_Count(), in file order: never renumbered once played
    std::string key, name;                       // the file's key, and the name the HUD shows
    unsigned char r = 255, g = 255, b = 255;     // its colour (0-255 each): the creature's elite tint
    std::map<std::string, float> nums;           // the mod's numbers: speed, cooldown, resist_all, poison_chance, ...
    float Num(const char* k, float def = 0.0f) const; // the mod's value for k, def when the row writes none
};
enum class EliteSource : uint8_t { Surface, Cave, PoiT1, PoiT3, Trial }; // the five spawn kinds a row names
struct EliteSite { EliteSource source = EliteSource::Surface; bool hard = false; }; // where it spawned, and hard difficulty

bool Elites_LoadText(const std::string& text, std::string& error); // a test's own table; false and an error keep the old one
bool Elites_Load(const char* path = "resources/data/elites.txt");
int Elites_Count();
const EliteMod* Elites_Mod(int id); // 1..Count, null outside it
const char* Elites_Label(int id);   // the mod's name: "" for 0 or an unknown id
float Elites_ChancePct(const EliteSite& s); // the source's percent, x hard's, at most 40
// (#3669) The elite_drop lines: {item id, percent}.
const std::vector<std::pair<std::string, float>>& Elites_Drops();
// (#3355, later slice) Which mod a spawn rolls: 0 = plain, else an id in 1..Count. Declared here, defined when the
// spawn path reads it.
uint8_t Elite_Roll(uint64_t worldSeed, uint64_t netId, const EliteSite& s);

#endif
