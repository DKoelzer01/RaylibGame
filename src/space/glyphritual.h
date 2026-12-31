#pragma once

// Glyph -> ritual binding (#3793 step 4a): pure logic, no scene access.

#include <functional>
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
class Planetoid;
struct RitualDef;

// (#5443) The rules of a glyph cast for any caster: BindRitual, the rite for its sigil and verb, the glyph's strain,
// then start (the rite's own gates, costs and effect). A refused start charges no glyph strain. why "backlash": the
// strain broke over the caster.
using GlyphStart = std::function<bool(const RitualDef& def, float precision, std::string& why)>;
bool Glyph_Perform(MagicPlayerState& me, float& health, const GlyphReading& r, int tier, const GlyphStart& start, std::string& why);

// (#5443) The server's reading of a joined player's cast: its drawing, or its quick picks among the signs it unlocked.
GlyphReading Glyph_ReadCast(const MsgGlyphCast& m, const MagicPlayerState& me, int tier);

// (#3799) A glyph cast at the circle or shrine by bodyLocal with a creature on it is drawn on a living thing: record the
// forbidden cast on this caster. True: it was.
bool Glyph_ReportIfDrawnOnLiving(Scene& world, MagicPlayerState& caster, float& health, const Planetoid& body,
                                 const DVec3& bodyLocal,
                                 uint64_t casterId, long long day, int rings, bool localQuest);

// Start a glyph-bound ritual (#3793 step 4b): BindRitual, find the ritual whose aspect == sigil
// and verb == effect, apply the glyph strain via Strain_Add, then Ritual_StartLocal. No UI.
// A started cast with a creature in the circle is reported as forbidden magic (#3799).
bool Ritual_StartFromGlyph(Scene& world, const GlyphReading& r, int tier, std::string& why);
