#pragma once
// Drawing input for drawn glyphs (#3793 step 3): stroke recorder + quick-pick state. Pure logic; no rendering.
#include <string>
#include <vector>
#include "glyphs.h"         // GlyphReading, ReadGlyph
#include "sealrecognizer.h" // Stroke, SynthesizeSeal, Vector2 (raylib)
#include "magicsight.h"     // MagicPlayerState

constexpr int kGlyphDrawKeyDefault = 71; // GUESS (#3793): default draw key = raylib KEY_G
constexpr float kGlyphMinPointDistPx = 2.0f; // GUESS (#3793): drop points closer than this to the stroke's last point
constexpr int kGlyphMaxPointsPerStroke = 500; // GUESS (#3793): point cap per stroke
constexpr int kGlyphMaxStrokes = 12; // GUESS (#3793): stroke cap
constexpr float kGlyphQuickPickPrecision = 0.5f; // ruling 2026-12-11: quick-picked glyph = average precision

struct GlyphRecorder {
    void Begin(); // start a stroke; no-op while drawing
    void AddPoint(Vector2 p); // while drawing; drops a point within kGlyphMinPointDistPx of the last point or when at kGlyphMaxPointsPerStroke
    void End(); // push current_ if non-empty and strokes_.size() < kGlyphMaxStrokes; no-op while not drawing
    void Cancel(); // discard current_, stop drawing
    bool Drawing() const;
    const std::vector<Stroke>& Strokes() const;
private:
    std::vector<Stroke> strokes_;
    Stroke current_;
    bool drawing_ = false;
};

GlyphReading GlyphReadFromRecorder(const GlyphRecorder& recorder, int tier); // returns ReadGlyph(recorder.Strokes(), tier)
