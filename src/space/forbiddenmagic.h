#pragma once

// Forbidden magic #3799 -- glyphs aimed at living things are taboo; taint rises, decays, multiplies mana strain; rules only.

enum class ForbiddenLevel { None, Marked, Tainted, Condemned };
struct ForbiddenState { float taint = 0.0f; }; // 0..100

// The rules (pure).
void Forbidden_Record(ForbiddenState& s, float severity); // <=0 ignored
void Forbidden_Tick(ForbiddenState& s, float dt);        // dt <= 0 ignored
float Forbidden_BurdenMul(const ForbiddenState& s);      // 1.0 at taint 0
ForbiddenLevel Forbidden_Level(const ForbiddenState& s);
const char* Forbidden_LevelName(ForbiddenLevel l);
