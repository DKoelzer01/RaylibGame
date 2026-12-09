#ifndef ARMOUR_H
#define ARMOUR_H

// Armour worn over the suit (#1220): four slots (head, chest, legs, feet), each piece a row of
// resources/data/armour.txt. A piece adds flat armour (Resistances::armour), poise and weight, and
// resists damage types by share. The worn pieces' totals are capped at ArmourTune::kResistCap per
// type; the load class (by total weight) scales stamina spend.

#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>
#include "damage.h"

class Inventory;

enum class ArmourSlot : uint8_t { Head, Chest, Legs, Feet, Count };
constexpr int kArmourSlots = (int)ArmourSlot::Count;

enum class LoadClass : uint8_t { Light, Medium, Heavy };

struct ArmourSpec {
    std::string id, set;
    ArmourSlot slot = ArmourSlot::Head;
    int tier = 0;
    float armour = 0.0f;
    float res[(int)DamageType::Count] = {};
    float poise = 0.0f, weight = 0.0f;
};

struct ArmourWorn { std::string id[kArmourSlots]; }; // "" = empty

struct ArmourTotals { Resistances res; float poise = 0.0f, weight = 0.0f; };

namespace ArmourTune {
    constexpr float kResistCap = 0.95f, kLightMaxKg = 15.0f, kMediumMaxKg = 25.0f, kStaminaMedium = 1.25f, kStaminaHeavy = 1.6f;
}

bool Armour_ParseLine(const std::string& line, ArmourSpec& out, std::string* err);
bool Armour_LoadText(const std::string& text);   // replaces the table; false (table unchanged) on a bad line
bool Armour_Load(const char* path = "resources/data/armour.txt");
const ArmourSpec* Armour_Find(const std::string& id); // loads the default file on first use
const char* ArmourSlot_Name(ArmourSlot s);       // "head","chest","legs","feet"
const char* LoadClass_Name(LoadClass c);         // "light","medium","heavy"
std::vector<std::string> Armour_Sets();          // set names in file order
std::vector<std::string> Armour_SetPieces(const std::string& set); // ids in file order
Resistances Armour_SetResist(const std::string& set); // all four pieces' Totals res (flat armour in .armour)
ArmourTotals Armour_Totals(const ArmourWorn& w);
LoadClass Armour_LoadClassOf(float kg);          // kg < kLightMaxKg Light, < kMediumMaxKg Medium, else Heavy
float Armour_StaminaScale(LoadClass c);          // 1.0, kStaminaMedium, kStaminaHeavy
// (declared here, implemented by a later chunk:)
bool Armour_Wear(ArmourWorn& w, Inventory& inv, const std::string& id);
bool Armour_TakeOff(ArmourWorn& w, Inventory& inv, ArmourSlot slot);
void Armour_Save(FILE* f, const ArmourWorn& w);
bool Armour_LoadLine(const char* tok, FILE* f, ArmourWorn& w);
std::string Armour_Text(const ArmourSpec& s);

#endif // ARMOUR_H
