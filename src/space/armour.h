#ifndef ARMOUR_H
#define ARMOUR_H

// Armour worn over the suit (#1220). A piece is a COMPOSED item (composed.h) of class armour_head, armour_chest, armour_legs or
// armour_feet: its record holds the plate (h), lining (g) and fittings (b) materials, the anvil's quality (q) and the wear (w),
// like a tool's. What each material gives is a row of resources/data/armour_materials.txt (a material in a role: plate,
// lining or fittings). ArmourStats is the ONE function that turns (slot, parts, quality) into a stat block; Armour_Totals sums
// the worn pieces' blocks. Later layers (rarity, affixes) add to the block, never around it.

#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>
#include "damage.h"

class Inventory;

enum class ArmourSlot : uint8_t { Head, Chest, Legs, Feet, Count };
constexpr int kArmourSlots = (int)ArmourSlot::Count;

enum class LoadClass : uint8_t { Light, Medium, Heavy };

// One material in one role. flat/res/poise are for a whole set at 100% quality (a slot takes its share); kg likewise.
struct ArmourMaterial {
    std::string id, role; // role: plate, lining, fittings
    float flat = 0.0f;
    float res[(int)DamageType::Count] = {};
    float poise = 0.0f, kg = 0.0f;
};

// The stat block of one piece. A worn-out piece (wear >= durability) keeps its weight and gives nothing else.
struct ArmourStatBlock {
    bool valid = false;
    float flat = 0.0f;
    float res[(int)DamageType::Count] = {};
    float resBonus[(int)DamageType::Count] = {}; // (#3687) the part of res from affixes and uniques: it may pass the soft cap
    float poise = 0.0f, weight = 0.0f;
    int durability = 0, wear = 0;
    int heat = 0; // (#3668) depth heat rating from the depth_heat affix
    bool gasFilter = false; // (#3668) the gas_filter affix
    bool vacuum = false; // (#3668) the vacuum_seal affix
    float coldRelief = 0.0f; // (#3668) cold_share affix on this piece: share of the cold's extra hunger removed
    bool broken() const { return valid && wear >= durability; }
};

// Worn pieces: the class id and the copy's record per slot ("" = empty).
struct ArmourWorn { std::string id[kArmourSlots], data[kArmourSlots]; };

struct ArmourTotals { Resistances res; float poise = 0.0f, weight = 0.0f; int heat = 0; bool gasFilter = false; bool vacuum = false; float coldShare = 1.0f; }; // heat: the best piece's, no stacking; gasFilter: any piece has it; vacuum: any piece has it; coldShare: 1 - capped total coldRelief, never below 1 - kColdReliefCap

namespace ArmourTune {
    // (#3687) Resistance caps: materials alone stop at the soft cap; affixes, uniques, perks (and later wards) add past it,
    // up to the hard cap.
    constexpr float kColdReliefCap = 0.5f; // (#3668) GUESS: all cold_share pieces together remove at most half the cold's extra hunger
    constexpr float kResistSoftCap = 0.75f;
    constexpr float kResistCap = 0.95f, kLightMaxKg = 15.0f, kMediumMaxKg = 25.0f, kStaminaMedium = 1.25f, kStaminaHeavy = 1.6f;
    constexpr float kSlotShare[kArmourSlots] = { 0.15f, 0.40f, 0.30f, 0.15f }; // GUESS: head, chest, legs, feet; they sum to 1
}

bool Armour_ParseLine(const std::string& line, ArmourMaterial& out, std::string* err);
bool Armour_LoadText(const std::string& text);   // replaces the material table; false (table unchanged) on a bad line
bool Armour_Load(const char* path = "resources/data/armour_materials.txt");
const ArmourMaterial* Armour_Material(const std::string& id, const std::string& role); // loads the default file on first use
const char* ArmourSlot_Name(ArmourSlot s);       // "head","chest","legs","feet"
const char* LoadClass_Name(LoadClass c);         // "light","medium","heavy"
int Armour_SlotOfClass(const std::string& cls);  // "armour_head" -> 0 ... "armour_feet" -> 3, else -1
const char* Armour_ClassOf(ArmourSlot s);        // 0 -> "armour_head"

// THE stat function: a slot, the three part materials and the quality % (clamped to the anvil's 75..130). Invalid (valid=false)
// when a part has no row in its role or is no part material. durability = 25 x plate toughness x lining and fittings factors x quality.
ArmourStatBlock ArmourStats(ArmourSlot slot, const std::string& plate, const std::string& lining, const std::string& fittings, int qualityPct);
ArmourStatBlock ArmourStatsOf(const std::string& cls, const std::string& data); // from a copy's record (h, g, b, q, w)

// Sets: the plate materials in file order; a default piece is that plate, a fibre lining and the same material's fittings.
std::vector<std::string> Armour_Sets();
std::string Armour_DefaultData(const std::string& plate, int qualityPct = 100);
void Armour_Dress(ArmourWorn& w, const std::string& set); // the four default pieces of a set ("" or unknown: nothing worn)
Resistances Armour_SetResist(const std::string& set);     // Armour_Totals of the dressed set (flat armour in .armour)

ArmourTotals Armour_Totals(const ArmourWorn& w);
LoadClass Armour_LoadClassOf(float kg);          // kg < kLightMaxKg Light, < kMediumMaxKg Medium, else Heavy
float Armour_StaminaScale(LoadClass c);          // 1.0, kStaminaMedium, kStaminaHeavy
bool Armour_AddWear(ArmourWorn& w, int strokes); // every worn piece wears (a hit taken); a worn-out piece stays worn and protects nothing. True: a piece broke now

// Wear a piece from the bag (the copy with exactly this record); a worn piece goes back into the bag (a swap: the freed cell is
// taken). False if it is no armour or not in the bag. TakeOff refuses (false, the piece stays worn) when the bag has no free cell.
bool Armour_Wear(ArmourWorn& w, Inventory& inv, const std::string& id, const std::string& data);
bool Armour_TakeOff(ArmourWorn& w, Inventory& inv, ArmourSlot slot);
void Armour_Save(FILE* f, const ArmourWorn& w);   // "armour_worn <t0> <t1> <t2> <t3>", a token "-" or "<class>@<record>"; nothing when bare
bool Armour_LoadLine(const char* tok, FILE* f, ArmourWorn& w);
std::string Armour_Text(const std::string& cls, const std::string& data); // tooltip: name, quality, stats, resists, parts, durability

#endif // ARMOUR_H
