#pragma once
// Drawing input for drawn glyphs (#3793 step 3): stroke recorder + quick-pick state. Pure logic; no rendering.
#include <string>
#include <vector>
#include "glyphs.h"         // GlyphReading, ReadGlyph, Glyphs_Unlocked
#include "sealrecognizer.h" // Stroke, SynthesizeSeal, Vector2 (raylib)
#include "magicsight.h"     // MagicPlayerState

constexpr int kGlyphDrawKeyDefault = 96; // GUESS (#3793): raylib KEY_GRAVE (`); G is build mode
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
    const Stroke& Current() const { return current_; } // the stroke being drawn (empty when not drawing)
private:
    std::vector<Stroke> strokes_;
    Stroke current_;
    bool drawing_ = false;
};

GlyphReading GlyphReadFromRecorder(const GlyphRecorder& recorder, int tier); // returns ReadGlyph(recorder.Strokes(), tier)

struct GlyphQuickPick {
    void Build(const MagicPlayerState& me, int tier); // items_ = Glyphs_Unlocked(me, tier); cursor_ = 0
    void MoveNext(); // cursor_ = (cursor_ + 1) % items_.size(); no-op when empty
    void MovePrev(); // cursor_ = (cursor_ + items_.size() - 1) % items_.size(); no-op when empty
    int Cursor() const;
    std::string Current() const; // "" when items_ empty
    GlyphReading Confirm() const; // empty: GlyphReading{} (ok=false). Else ok=true, precision=kGlyphQuickPickPrecision; entry in SigilSigns() -> sigil, VerbSigns() -> verb, ModifierSigns() -> modifiers.push_back(e).
private:
    std::vector<std::string> items_;
    int cursor_ = 0;
};
