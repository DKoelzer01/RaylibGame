#pragma once

// Glyph -> ritual binding (#3793 step 4a): pure logic, no scene access.

#include <string>

#include "glyphs.h" // GlyphReading

struct GlyphRitual {
    std::string effect;   // verb family: "push","draw","bind","shape","mend","ward"
    std::string sigil;    // aspect id ("fire", ...)
    float strain = 0.0f;  // set by BindRitual: (10 + 5*rings) * (1 - 0.25*GlyphPrecisionBonus(precision)) GUESS
    float rangeM = 0.0f, strengthMul = 1.0f, durationS = 0.0f;
    int target = 0;       // 0 self, 1 touch, 2 area
};

bool BindRitual(const GlyphReading& r, int tier, GlyphRitual& out, std::string& why);

class Scene; // forward: Ritual_StartFromGlyph (#3793 step 4b) takes one by reference

// Start a glyph-bound ritual (#3793 step 4b): BindRitual, find the ritual whose aspect == sigil
// and verb == effect, apply the glyph strain via Strain_Add, then Ritual_StartLocal. No UI.
// A started cast with a creature in the circle is reported as forbidden magic (#3799).
bool Ritual_StartFromGlyph(Scene& world, const GlyphReading& r, int tier, std::string& why);
