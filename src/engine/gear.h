#ifndef GEAR_H
#define GEAR_H

// (#3351) Rarity and affixes of an item copy. Record keys: r=<0..5>, a=<id>:<milli>,..., u=<id>.
// See docs/project/design/gear-rarity.md.
#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace GearTune {
constexpr int kRarities = 6;
constexpr int kCount[kRarities] = { 0, 1, 2, 3, 4, 4 };            // affixes per rarity
constexpr float kFloor[kRarities] = { 0.0f, 0.0f, 0.20f, 0.40f, 0.60f, 0.85f };
constexpr float kCap[kRarities] = { 0.50f, 0.50f, 0.70f, 0.85f, 1.00f, 1.10f };
constexpr unsigned kColour[kRarities] = { 0xAAAAAA, 0x5AC85A, 0x508CF0, 0xAA5ADC, 0xF09628, 0xE63C3C };
constexpr int kLootWeight[kRarities] = { 1000, 400, 120, 30, 6, 0 };  // for #3352, unused now
constexpr float kSlotShare[4] = { 0.15f, 0.40f, 0.30f, 0.15f };     // armour head, chest, legs, feet (same as ArmourTune::kSlotShare)
constexpr unsigned kInactiveColour = 0x787878;
constexpr float kMaxOver = 1.1f;                                    // a read value is clamped to max(hi0,hi7) * this
}
struct GearAffix { std::string id; int milli = 0; };
struct GearRow { std::string id, group, text; std::vector<std::string> kinds; int minRarity = 0, weight = 0, minTier = 0; bool live = false; float scale = 1, lo0 = 0, hi0 = 0, lo7 = 0, hi7 = 0; };
struct GearMods { std::map<std::string, float> v; float get(const std::string& id) const; };  // 0 when absent
struct GearRng { virtual ~GearRng() {} virtual double next() = 0; };  // uniform [0,1)
struct GearSplitMix : GearRng { uint64_t state; explicit GearSplitMix(uint64_t seed) : state(seed) {} double next() override; };
struct GearLine { std::string text; unsigned rgb = 0xFFFFFF; };
struct GearUnique { std::string id, text, setId; std::vector<std::string> kinds; std::vector<GearAffix> mods; };  // setId "-" when no set
struct GearSetDef { std::string id; int pieces = 0; std::vector<GearAffix> bonus[3]; };  // [0]=2 pieces, [1]=3, [2]=4; empty above pieces

int Gear_RarityOf(const std::string& data);
std::vector<GearAffix> Gear_AffixesOf(const std::string& data);
unsigned Gear_RarityColour(int rarity);
const char* Gear_RarityName(int rarity);
bool Gear_Load(const char* affixes = "resources/data/affixes.txt", const char* tiers = "resources/data/gear_tiers.txt");
bool Gear_LoadText(const std::string& affixText, const std::string& tierText);
const GearRow* Gear_Row(const std::string& id);
const std::vector<GearRow>& Gear_Rows();
int Gear_TierOfMaterial(const std::string& material);
int Gear_TierOf(const std::string& cls, const std::string& data);
std::vector<std::string> Gear_KindsOf(const std::string& cls);
void Gear_Range(const GearRow& r, int tier, float& lo, float& hi);
std::vector<std::string> Gear_EligibleIds(const std::string& cls, const std::string& data, int rarity);
std::string Gear_Roll(const std::string& cls, const std::string& data, int rarity, GearRng& rng);
std::string Gear_RollForTest(const std::string& cls, const std::string& data, int rarity, uint64_t seed);
GearMods Gear_ModsOf(const std::string& cls, const std::string& data);
std::string Gear_FormatValue(const GearRow& r, int milli);
GearLine Gear_HeaderLine(const std::string& name, const std::string& data);
std::vector<GearLine> Gear_AffixLines(const std::string& cls, const std::string& data, bool active);
bool Gear_LoadUniques(const char* uniques = "resources/data/uniques.txt", const char* sets = "resources/data/sets.txt");
bool Gear_LoadUniquesText(const std::string& uniquesText, const std::string& setsText);
const GearUnique* Gear_Unique(const std::string& id);
const GearUnique* Gear_UniqueOf(const std::string& data); // (#3357) unique named by `u=`
const std::vector<GearUnique>& Gear_Uniques();
const GearSetDef* Gear_Set(const std::string& id);
const std::vector<GearSetDef>& Gear_Sets();

#endif
