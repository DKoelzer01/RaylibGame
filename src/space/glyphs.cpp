#include "glyphs.h"

#include <algorithm>
#include <cmath>

GlyphReading ReadGlyph(const std::vector<Stroke>& strokes, int tier) {
    GlyphReading r;
    const SealAnalysis a = AnalyzeSeal(strokes, tier);
    r.problem = a.problem;
    r.ok = a.problem.empty();
    if (a.core >= 0) r.sigil = a.glyphs[a.core].sign;
    if (a.verb >= 0) r.verb = a.glyphs[a.verb].sign;
    r.modifiers.reserve(a.modifiers.size());
    for (int i : a.modifiers) r.modifiers.push_back(a.glyphs[i].sign);
    r.dots = a.dots;
    r.precision = a.quality;
    return r;
}

std::vector<NetGlyphStroke> Glyph_Quantise(const std::vector<Stroke>& strokes) {
    float x0 = 1e9f, y0 = 1e9f, x1 = -1e9f, y1 = -1e9f;
    for (const Stroke& s : strokes)
        for (const Vector2& p : s) { x0 = std::min(x0, p.x); y0 = std::min(y0, p.y); x1 = std::max(x1, p.x); y1 = std::max(y1, p.y); }
    // The whole 0..255 range, so a small drawing keeps its detail. One under 40 px stays as drawn: its ring is below the
    // recogniser's 20 px minimum radius and must stay so.
    const float extent = std::max(x1 - x0, y1 - y0);
    const float scale = extent < 40.0f ? 1.0f : 255.0f / extent;
    std::vector<NetGlyphStroke> out;
    size_t total = 0;
    for (const Stroke& s : strokes) {
        NetGlyphStroke q;
        for (const Vector2& p : s) {
            const std::array<uint8_t, 2> g = { (uint8_t)std::clamp(std::lround((p.x - x0) * scale), 0L, 255L),
                                               (uint8_t)std::clamp(std::lround((p.y - y0) * scale), 0L, 255L) };
            if (q.empty() || q.back() != g) q.push_back(g);
        }
        if (q.empty()) continue;
        total += q.size();
        out.push_back(std::move(q));
        if (out.size() == kNetGlyphMaxStrokes) break;
    }
    // Keep n points of a stroke, evenly spaced, both ends among them.
    const auto thin = [](NetGlyphStroke& s, size_t n) {
        if (s.size() <= n) return;
        NetGlyphStroke t(n);
        for (size_t i = 0; i < n; ++i) t[i] = s[i * (s.size() - 1) / (n - 1)];
        s = std::move(t);
    };
    const size_t spare = kNetGlyphMaxPoints - 2 * kNetGlyphMaxStrokes; // (room for the two-point floor)
    for (NetGlyphStroke& s : out) {
        if (total > kNetGlyphMaxPoints) thin(s, std::max<size_t>(2, s.size() * spare / total));
        thin(s, kNetGlyphMaxStrokePoints);
    }
    return out;
}

GlyphReading ReadGlyphWire(const std::vector<NetGlyphStroke>& strokes, int tier) {
    std::vector<Stroke> drawn;
    drawn.reserve(strokes.size());
    for (const NetGlyphStroke& s : strokes) {
        Stroke d;
        d.reserve(s.size());
        for (const auto& p : s) d.push_back({ (float)p[0], (float)p[1] });
        drawn.push_back(std::move(d));
    }
    return ReadGlyph(drawn, tier);
}

uint8_t Glyph_SignCode(const std::string& sign) {
    uint8_t code = 0;
    for (const auto* band : { &SigilSigns(), &VerbSigns(), &ModifierSigns() })
        for (const std::string& s : *band) { if (s == sign) return code; ++code; }
    return 255;
}

std::string Glyph_SignName(uint8_t code) {
    size_t i = code;
    for (const auto* band : { &SigilSigns(), &VerbSigns(), &ModifierSigns() }) {
        if (i < band->size()) return (*band)[i];
        i -= band->size();
    }
    return "";
}

std::vector<std::string> Glyphs_Unlocked(const MagicPlayerState& me, int tier) {
    std::vector<std::string> out;
    if (tier < 1) return out; // nothing is quick-pickable below T1
    for (const std::string& s : SigilSigns()) {
        const auto it = me.aspects.find(s);
        if (it != me.aspects.end() && it->second >= kGlyphSigilPoints) out.push_back(s);
    }
    for (const std::string& v : VerbSigns()) out.push_back(v);     // all six from T1
    for (const std::string& m : ModifierSigns()) out.push_back(m); // all four from T1
    return out;
}

float GlyphPrecisionBonus(float precision) {
    return std::clamp((precision - 0.5f) / 0.5f, 0.0f, 1.0f);
}

#ifdef RAYLIBGAME_UNIT_TESTS

#include <gtest/gtest.h>
#include <random>

namespace {

std::vector<Stroke> Seal(const std::string& core, const std::string& verb, const std::vector<std::string>& mods, int dots, float sloppy, int seed) {
    std::mt19937 rng(seed);
    return SynthesizeSeal(core, verb, mods, dots, sloppy, Vector2{ 250.0f, 250.0f }, 100.0f, rng);
}

} // namespace

TEST(Glyphs, BareSigilIsAValidMark) {
    const std::vector<std::string> cores = { "fire", "water" };
    for (int seed = 1; seed <= 3; ++seed) {
        for (const std::string& s : cores) {
            const GlyphReading r = ReadGlyph(Seal(s, "", {}, 0, 0.15f, seed), 3);
            EXPECT_TRUE(r.ok);
            EXPECT_EQ(r.problem, "");
            EXPECT_EQ(r.sigil, s);
            EXPECT_EQ(r.verb, "");
            EXPECT_TRUE(r.modifiers.empty());
            EXPECT_EQ(r.dots, 0);
            EXPECT_GE(r.precision, 0.0f);
            EXPECT_LE(r.precision, 1.0f);
        }
    }
}

TEST(Glyphs, FullSealReads) {
    const GlyphReading r = ReadGlyph(Seal("water", "push", { "range" }, 2, 0.15f, 1), 3);
    EXPECT_TRUE(r.ok);
    EXPECT_EQ(r.problem, "");
    EXPECT_EQ(r.sigil, "water");
    EXPECT_EQ(r.verb, "push");
    const std::vector<std::string> expected = { "range" };
    EXPECT_EQ(r.modifiers, expected);
    EXPECT_EQ(r.dots, 2);
    EXPECT_GE(r.precision, 0.0f);
    EXPECT_LE(r.precision, 1.0f);
}

TEST(Glyphs, RingCapOverTierFails) {
    const std::vector<Stroke> strokes = Seal("fire", "push", { "range" }, 0, 0.15f, 1);
    const GlyphReading r1 = ReadGlyph(strokes, 1);
    EXPECT_FALSE(r1.ok);
    EXPECT_EQ(r1.problem, "Too many rings for a T1 circle: one ring at T1");
    const GlyphReading r2 = ReadGlyph(strokes, 2);
    EXPECT_TRUE(r2.ok);
    EXPECT_EQ(r2.problem, "");
}

TEST(Glyphs, MissingCoreFails) {
    const GlyphReading r = ReadGlyph(Seal("", "", {}, 0, 0.1f, 1), 3);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.problem, "The seal has no core sign at its centre");
    const GlyphReading empty = ReadGlyph({}, 3);
    EXPECT_FALSE(empty.ok);
    EXPECT_EQ(empty.problem, "No seal ring: draw a closed circle around your signs");
}

TEST(Glyphs, ModifiersInRingOrder) {
    for (int seed = 1; seed <= 3; ++seed) {
        const GlyphReading r = ReadGlyph(Seal("fire", "push", { "range", "strength" }, 0, 0.15f, seed), 3);
        EXPECT_TRUE(r.ok);
        EXPECT_EQ(r.verb, "push");
        const std::vector<std::string> expected = { "range", "strength" };
        EXPECT_EQ(r.modifiers, expected);
    }
}

TEST(Glyphs, PrecisionRewardsCleanDrawing) {
    float clean = 0.0f;
    float sloppy = 0.0f;
    for (int seed = 1; seed <= 8; ++seed) {
        const GlyphReading c = ReadGlyph(Seal("fire", "", {}, 0, 0.02f, seed), 3);
        const GlyphReading s = ReadGlyph(Seal("fire", "", {}, 0, 0.7f, seed), 3);
        clean += c.precision;
        sloppy += s.precision;
        EXPECT_GE(c.precision, 0.0f);
        EXPECT_LE(c.precision, 1.0f);
        EXPECT_GE(s.precision, 0.0f);
        EXPECT_LE(s.precision, 1.0f);
    }
    EXPECT_GT(clean, sloppy);
}

TEST(Glyphs, UnlockedSigilNeedsPoints) {
    MagicPlayerState me;
    me.aspects["fire"] = 10.0f;
    me.aspects["water"] = 9.5f;
    const std::vector<std::string> expected = { "fire", "push", "draw", "bind", "shape", "mend", "ward", "range", "strength", "duration", "target" };
    EXPECT_EQ(Glyphs_Unlocked(me, 1), expected);
}

TEST(Glyphs, UnlockedBelowTierEmpty) {
    MagicPlayerState me;
    me.aspects["fire"] = 100.0f;
    EXPECT_TRUE(Glyphs_Unlocked(me, 0).empty());
}

TEST(Glyphs, PrecisionBonusScalesCut) {
    EXPECT_FLOAT_EQ(GlyphPrecisionBonus(0.0f), 0.0f);
    EXPECT_FLOAT_EQ(GlyphPrecisionBonus(0.25f), 0.0f);
    EXPECT_FLOAT_EQ(GlyphPrecisionBonus(0.5f), 0.0f);
    EXPECT_FLOAT_EQ(GlyphPrecisionBonus(0.75f), 0.5f);
    EXPECT_FLOAT_EQ(GlyphPrecisionBonus(1.0f), 1.0f);
    EXPECT_FLOAT_EQ(GlyphPrecisionBonus(1.5f), 1.0f); // clamped
}

#endif // RAYLIBGAME_UNIT_TESTS
