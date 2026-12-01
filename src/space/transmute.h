#pragma once

// Transmutation (#2389): a data table for transmutation circles and chambers.
// Rates are permille, gem_cap limits gem-to-gem conversion, aether_per_point is the cost.

#include <string>

bool Transmute_LoadText(const std::string& text, std::string& error);
bool Transmute_Load(const char* path = "resources/data/transmute.txt");
int Transmute_Set(const std::string& name);  // 0 if unknown
bool Transmute_IsGem(const std::string& item);
int Transmute_Points(const std::string& item);
bool Transmute_Allowed(const std::string& from, const std::string& to, std::string* why = nullptr);
int Transmute_OutPer1000In(const std::string& from, const std::string& to, int ratePermille);
int Transmute_AetherCost(const std::string& to, int count);
// (#2391) The strain of taking `count` of `to` out of a transmutation circle by hand (the chambers cost none): the output's
// aspect points times strain_tenths_per_point / 10 (GUESS 1 a point). Burden follows from Strain_Add's own rule.
float Transmute_HandStrain(const std::string& to, int count);
