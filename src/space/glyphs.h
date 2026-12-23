#pragma once

// Game-facing glyph layer (#3793 step 2): a thin layer over the seal recogniser (sealrecognizer.h).

#include <string>
#include <vector>

#include "magicsight.h" // MagicPlayerState
#include "netproto.h"   // NetGlyphStroke, MsgGlyphCast
#include "sealrecognizer.h" // Stroke, AnalyzeSeal

struct GlyphReading {
    bool ok = false;                    // pass/fail first (rough but valid = ok)
    std::string problem;                // player-facing reason when !ok ("" when valid)
    std::string sigil;                  // aspect id ("fire", ...); required
    std::string verb;                   // "" or "push","draw","bind","shape","mend","ward"
    std::vector<std::string> modifiers; // "range","strength","duration","target", ring order
    int dots = 0;                       // power dots
    float precision = 0.0f;             // 0..1 = SealAnalysis.quality
};

// Read a drawn seal at tier 1..3 (ring cap: T1 one, T2 two, T3 three rings).
GlyphReading ReadGlyph(const std::vector<Stroke>& strokes, int tier);

// (#5443) Host and joined client read the same quantised drawing, so both get the same verb and precision. The points
// are moved to the drawing's own corner, scaled to fill 0..255 (under 40 px: left as drawn), repeats dropped, and thinned to the
// message's bounds (netproto.h).
std::vector<NetGlyphStroke> Glyph_Quantise(const std::vector<Stroke>& strokes);
GlyphReading ReadGlyphWire(const std::vector<NetGlyphStroke>& strokes, int tier);

// (#5443) A quick pick on the wire: its place in SigilSigns, VerbSigns, ModifierSigns, in that order.
uint8_t Glyph_SignCode(const std::string& sign); // 255: not a sign
std::string Glyph_SignName(uint8_t code);        // "": not a sign

constexpr float kGlyphSigilPoints = 10.0f; // GUESS (#3793, ruling 2026-12-11): aspect points that unlock a sigil

// Quick-pick list: sigils with me.aspects[sigil] >= kGlyphSigilPoints (SigilSigns order), then all six verbs, then all four modifiers (from T1); empty below tier 1.
std::vector<std::string> Glyphs_Unlocked(const MagicPlayerState& me, int tier);

// Precision bonus 0..1: max(0, precision - 0.5) / 0.5 (0 at 0.5, 1 at 1.0). A quick-picked glyph counts as precision 0.5 (average, ruling 2026-12-11) so it gets no cut; BindRitual cuts 25% of the strain times this (GUESS).
float GlyphPrecisionBonus(float precision);
