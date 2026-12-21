#include "glyphdraw.h"
#include <vector>

void GlyphRecorder::Begin() {
    if (drawing_) return; // no-op while drawing
    current_.clear();
    drawing_ = true;
}

void GlyphRecorder::AddPoint(Vector2 p) {
    if (!drawing_) return; // only while drawing
    if (static_cast<int>(current_.size()) >= kGlyphMaxPointsPerStroke) return; // at the per-stroke cap
    if (!current_.empty()) {
        // Squared distance to the stroke's last point: no sqrt, and kGlyphMinPointDistPx
        // squared so both sides of the comparison stay in px^2.
        const Vector2& last = current_.back();
        const float dx = p.x - last.x;
        const float dy = p.y - last.y;
        if (dx * dx + dy * dy < kGlyphMinPointDistPx * kGlyphMinPointDistPx) return; // too close
    }
    current_.push_back(p);
}

void GlyphRecorder::End() {
    if (!drawing_) return; // no-op while not drawing
    drawing_ = false;
    // A stroke with no points (a tap) is dropped; so is anything past the stroke cap.
    if (!current_.empty() && static_cast<int>(strokes_.size()) < kGlyphMaxStrokes) strokes_.push_back(current_);
    current_.clear();
}

void GlyphRecorder::Cancel() {
    current_.clear();
    drawing_ = false;
}

bool GlyphRecorder::Drawing() const {
    return drawing_;
}

const std::vector<Stroke>& GlyphRecorder::Strokes() const {
    return strokes_;
}

GlyphReading GlyphReadFromRecorder(const GlyphRecorder& recorder, int tier) {
    return ReadGlyph(recorder.Strokes(), tier);
}

#ifdef RAYLIBGAME_UNIT_TESTS

#include <gtest/gtest.h>
#include <random>

TEST(GlyphDraw, DedupeDropsClosePoints) {
    GlyphRecorder rec;
    rec.Begin();
    rec.AddPoint({ 0.0f, 0.0f });
    rec.AddPoint({ 1.0f, 0.0f });   // within kGlyphMinPointDistPx of (0,0): dropped
    rec.AddPoint({ 1.5f, 0.0f });   // within kGlyphMinPointDistPx of (0,0) too: dropped
    rec.AddPoint({ 10.0f, 0.0f });
    rec.End();
    ASSERT_EQ(rec.Strokes().size(), 1u);
    EXPECT_EQ(rec.Strokes()[0].size(), 2u);
    EXPECT_FLOAT_EQ(rec.Strokes()[0][0].x, 0.0f);
    EXPECT_FLOAT_EQ(rec.Strokes()[0][0].y, 0.0f);
    EXPECT_FLOAT_EQ(rec.Strokes()[0][1].x, 10.0f);
    EXPECT_FLOAT_EQ(rec.Strokes()[0][1].y, 0.0f);
}

TEST(GlyphDraw, StrokeCap) {
    {
        GlyphRecorder rec;
        rec.Begin();
        for (int i = 0; i < 600; ++i) rec.AddPoint({ i * 3.0f, 0.0f });
        rec.End();
        ASSERT_EQ(rec.Strokes().size(), 1u);
        EXPECT_EQ(rec.Strokes()[0].size(), kGlyphMaxPointsPerStroke);
    }
    {
        GlyphRecorder rec;
        for (int i = 0; i < 13; ++i) {
            rec.Begin();
            rec.AddPoint({ 0.0f, 0.0f });
            rec.End();
        }
        EXPECT_EQ(rec.Strokes().size(), kGlyphMaxStrokes);
    }
}

TEST(GlyphDraw, CancelClears) {
    GlyphRecorder rec;
    rec.Begin();
    rec.AddPoint({ 0.0f, 0.0f });
    rec.AddPoint({ 5.0f, 5.0f });
    rec.Cancel();
    EXPECT_FALSE(rec.Drawing());
    EXPECT_TRUE(rec.Strokes().empty());
    rec.Begin();
    rec.AddPoint({ 0.0f, 0.0f });
    rec.AddPoint({ 5.0f, 5.0f });
    rec.End();
    EXPECT_EQ(rec.Strokes().size(), 1u);
}

TEST(GlyphDraw, EmptyReadsNotOk) {
    GlyphRecorder rec;
    const GlyphReading r = GlyphReadFromRecorder(rec, 3);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.problem, "No seal ring: draw a closed circle around your signs");
}

TEST(GlyphDraw, SynthesizedSealReads) {
    std::mt19937 rng(7);
    // SynthesizeSeal emits kGlyphMaxStrokes+? strokes; keep only what the recorder would accept so the
    // dedupe cap does not decide the test.
    const std::vector<Stroke> seal = SynthesizeSeal("fire", "", {}, 0, 0.15f, Vector2{ 250.0f, 250.0f }, 100.0f, rng);
    GlyphRecorder rec;
    int kept = 0;
    for (const Stroke& s : seal) {
        if (kept++ >= kGlyphMaxStrokes) break;
        rec.Begin();
        for (const Vector2& p : s) rec.AddPoint(p);
        rec.End();
    }
    const GlyphReading r = GlyphReadFromRecorder(rec, 3);
    EXPECT_TRUE(r.ok);
    EXPECT_EQ(r.sigil, "fire");
}

#endif // RAYLIBGAME_UNIT_TESTS
