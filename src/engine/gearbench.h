#ifndef GEARBENCH_H
#define GEARBENCH_H

// (#3353) Gear bench: salvage an item into shards, add a chosen affix to a plain item.
// See docs/project/design/gear-rarity.md Crafting loop.
#include <cstdint>
#include <string>
#include <vector>

class Inventory;

struct GearBenchResult { bool ok = false; std::string error; std::string shard; int shards = 0; std::string affix; int milli = 0; int rarity = 0; };

bool GearBench_Load(const char* path = "resources/data/gear_bench.txt");
bool GearBench_LoadText(const std::string& text); // false (tables unchanged) on a bad line
const char* GearBench_ShardId(int rarity);        // "shard_uncommon","shard_rare","shard_epic","shard_mythic","shard_ancient" for 1..5, else ""
int GearBench_SalvageYield(int rarity, int tier); // 0 for rarity outside 1..5; tier clamped 0..7; lround(y0 + (y7-y0)*tier/7)
int GearBench_AffixCost(int tier);                // Uncommon shards; same interpolation of the `affix` row
int GearBench_RerollCost(int rarity);   // shards of `rarity` a reroll costs; 0 when rarity is outside 1..5 or has no row
int GearBench_RaiseCost(int toRarity);  // shards of toRarity a raise to it costs; 0 when outside 2..5; raise to 5 costs ancient_essence (#3329)
int GearBench_SocketCap(int rarity);  // NEW: sockets a copy of this rarity may hold; 0 outside 0..5
int GearBench_SocketCost(int rarity); // NEW: shards for one socket; 0 when the table has no row
int GearBench_TransferCost(int rarity);  // shards of rarity an affix transfer from a copy of that rarity costs; 0 when outside 1..5 or no row
std::string GearBench_TransferError(const std::string& srcCls, const std::string& srcData, const std::string& dstCls, const std::string& dstData); // "" when dst may take src's affixes (shards not checked)
GearBenchResult GearBench_Transfer(Inventory& inv, int srcCell, int dstCell, uint64_t seed);
bool GearBench_IsPlain(const std::string& cls, const std::string& data); // cls is a gear class (Gear_KindsOf non-empty), Gear_RarityOf==0 and Gear_AffixesOf empty
std::vector<std::string> GearBench_Eligible(const std::string& cls, const std::string& data); // {} unless plain; else Gear_EligibleIds(cls, data, 1)
GearBenchResult GearBench_Salvage(Inventory& inv, int cell);
GearBenchResult GearBench_AddAffix(Inventory& inv, int cell, const std::string& affixId, uint64_t seed);
GearBenchResult GearBench_Reroll(Inventory& inv, int cell, uint64_t seed);
GearBenchResult GearBench_Raise(Inventory& inv, int cell, uint64_t seed);
GearBenchResult GearBench_Socket(Inventory& inv, int cell); // NEW (#3354): one socket added at the bench

#endif
