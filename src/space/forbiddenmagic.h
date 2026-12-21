#pragma once

#include <cstdint>
#include <vector>

// Forbidden magic #3799 -- glyphs aimed at living things are taboo; taint rises, decays, multiplies mana strain; rules only.

enum class ForbiddenLevel { None, Marked, Tainted, Condemned };
struct ForbiddenState { float taint = 0.0f; }; // 0..100
struct ForbiddenCastEvent { uint64_t casterId = 0; int day = 0; int rings = 1; std::vector<uint64_t> witnessCreatures; };
struct ForbiddenCosts { float strain = 0.0f; float burden = 0.0f; };

// The rules (pure).
void Forbidden_Record(ForbiddenState& s, float severity); // <=0 ignored
void Forbidden_Tick(ForbiddenState& s, float dt);        // dt <= 0 ignored
float Forbidden_BurdenMul(const ForbiddenState& s);      // 1.0 at taint 0
ForbiddenLevel Forbidden_Level(const ForbiddenState& s);
const char* Forbidden_LevelName(ForbiddenLevel l);
ForbiddenCosts Forbidden_Costs(int rings); // (#3799) strain and burden a cast of `rings` forbidden rings costs (GUESS values)

class Scene;
struct MagicPlayerState;
void ForbiddenMagic_Report(Scene& world, MagicPlayerState& caster, ForbiddenState& taint, const ForbiddenCastEvent& ev);
