#include "glyphritual.h"

#include <string>

bool BindRitual(const GlyphReading& r, int tier, GlyphRitual& out, std::string& why) {
    why = "";
    if (!r.ok) { why = r.problem; return false; }
    if (r.sigil.empty()) { why = "the glyph has no sigil at its centre"; return false; } // GUESS message
    if (r.verb.empty()) {
        if (tier < 2) { out = GlyphRitual{}; out.sigil = r.sigil; return true; } // practice glyph, effect stays ""
        else { why = "a verb ring is required for a T2 circle"; return false; } // GUESS message
    } else {
        out = GlyphRitual{}; out.effect = r.verb; out.sigil = r.sigil; return true;
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS

#include <gtest/gtest.h>

TEST(GlyphRitual, BindsOkReading) {
    GlyphReading r;
    r.ok = true; r.sigil = "fire"; r.verb = "push"; r.precision = 0.5f;
    GlyphRitual out;
    std::string why;
    EXPECT_TRUE(BindRitual(r, 2, out, why));
    EXPECT_EQ(why, "");
    EXPECT_EQ(out.effect, "push");
    EXPECT_EQ(out.sigil, "fire");
    EXPECT_EQ(out.rangeM, 0.0f);
    EXPECT_EQ(out.strengthMul, 1.0f);
    EXPECT_EQ(out.durationS, 0.0f);
    EXPECT_EQ(out.target, 0);
}

TEST(GlyphRitual, FailsWhenNotOk) {
    GlyphReading r;
    r.ok = false; r.problem = "The seal has no core sign at its centre"; r.sigil = "fire";
    GlyphRitual out;
    std::string why;
    EXPECT_FALSE(BindRitual(r, 1, out, why));
    EXPECT_EQ(why, r.problem);
}

TEST(GlyphRitual, FailsOnEmptySigil) {
    GlyphReading r;
    r.ok = true; r.sigil = ""; r.verb = "push";
    GlyphRitual out;
    std::string why;
    EXPECT_FALSE(BindRitual(r, 1, out, why));
    EXPECT_EQ(why, "the glyph has no sigil at its centre");
}

TEST(GlyphRitual, EmptyVerbAllowedAtT1) {
    GlyphReading r;
    r.ok = true; r.sigil = "fire"; r.verb = "";
    GlyphRitual out;
    std::string why;
    EXPECT_TRUE(BindRitual(r, 1, out, why));
    EXPECT_EQ(out.effect, "");
    EXPECT_EQ(out.sigil, "fire");
}

TEST(GlyphRitual, EmptyVerbFailsAtT2) {
    GlyphReading r;
    r.ok = true; r.sigil = "fire"; r.verb = "";
    GlyphRitual out;
    std::string why;
    EXPECT_FALSE(BindRitual(r, 2, out, why));
    EXPECT_EQ(why, "a verb ring is required for a T2 circle");
}

#endif // RAYLIBGAME_UNIT_TESTS
