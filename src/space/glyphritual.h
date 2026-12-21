#pragma once

// Glyph -> ritual binding (#3793 step 4a): pure logic, no scene access.

#include <string>

#include "glyphs.h" // GlyphReading

struct GlyphRitual {
    std::string effect;   // verb family: "push","draw","bind","shape","mend","ward"
    std::string sigil;    // aspect id ("fire", ...)
    float strain = 0.0f;  // set by BindRitual: (10 + 5*rings) * (1 - GlyphPrecisionBonus(precision)) GUESS
    float rangeM = 0.0f, strengthMul = 1.0f, durationS = 0.0f;
    int target = 0;       // 0 self, 1 touch, 2 area
};

bool BindRitual(const GlyphReading& r, int tier, GlyphRitual& out, std::string& why);
