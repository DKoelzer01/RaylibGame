#include "burdensymptoms.h"

#include "burden.h"
#include "envflag.h"
#include "gameui.h"
#include "magic.h"
#include "magicsight.h"
#include "playersession.h"
#include "world.h"

#include <raylib.h>
#include <raymath.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>

// ---- The rules (pure) ----

float Burden_ShimmerStrength(float burden) {
    if (Burden_Band(burden) < BurdenBand::Unsettled) return 0.0f;
    return 0.25f + 0.75f * std::clamp((burden - 20.0f) / 80.0f, 0.0f, 1.0f);
}

namespace {
    float Roll(BurdenWisp& w) { // 0..1, xorshift32: the wisp's own stream, so it never disturbs the world's random numbers
        w.rng ^= w.rng << 13; w.rng ^= w.rng >> 17; w.rng ^= w.rng << 5;
        return (w.rng & 0xFFFFFF) / 16777216.0f;
    }
    void StartFade(BurdenWisp& w) { if (w.present && w.fadeOut <= 0.0f) w.fadeOut = kWispFade; }
}

void Wisp_Update(BurdenWisp& w, float burden, float dt, const BurdenQuiet& quiet) {
    const bool marked = Burden_Band(burden) >= BurdenBand::Marked;
    if (w.present) {
        if (quiet.any() || !marked) StartFade(w);
        w.age += dt;
        if (w.fadeOut > 0.0f) {
            w.fadeOut -= dt;
            if (w.fadeOut <= 0.0f) { w.present = false; w.fadeOut = 0.0f; w.untilNext = kWispChanceEvery; }
        } else if (w.age > kWispStays) StartFade(w);
        return;
    }
    if (!marked || quiet.any()) return; // the clock only runs while it could show
    w.untilNext -= dt;
    if (w.untilNext > 0.0f) return;
    w.untilNext = kWispChanceEvery;
    if (Roll(w) < kWispChance) { w.present = true; w.age = 0.0f; w.fadeOut = 0.0f; }
}

void Wisp_Shoo(BurdenWisp& w) { StartFade(w); }

float Wisp_Alpha(const BurdenWisp& w) {
    if (!w.present) return 0.0f;
    const float in = std::min(w.age / kWispFade, 1.0f);
    const float out = w.fadeOut > 0.0f ? std::clamp(w.fadeOut / kWispFade, 0.0f, 1.0f) : 1.0f;
    return in * out;
}

void Wisp_Offset(const BurdenWisp& w, float& right, float& up, float& fwd) {
    const float t = w.age;
    right = 0.7f + 0.15f * sinf(t * 0.9f);          // off to the right, at the edge of view (~25 degrees)
    up = 0.1f + 0.12f * sinf(t * 1.7f + 1.0f);      // bobbing around eye height
    fwd = 1.5f + 0.25f * sinf(t * 0.6f + 2.0f);     // a little ahead, drifting
}

// ---- The game (the local player) ----

namespace {
    BurdenWisp gWisp;

    BurdenQuiet LocalQuiet() {
        BurdenQuiet q;
        q.menu = GameUI_InventoryOpen();
        // Not yet wired: asleep, fight, shrine ward, pause (no shrine until U4 #2402; the others have no shared flag).
        return q;
    }
}

void BurdenSymptoms_Update(Scene& world, float dt) {
    (void)world;
    if (!Magic_Enabled()) return;
    // Captures: RAYLIBGAME_MAGIC_BURDEN=<0-100> sets the burden once; RAYLIBGAME_MAGIC_WISP=1 brings the wisp at once.
    static bool seeded = false;
    if (!seeded) {
        seeded = true;
        if (const char* b = getenv("RAYLIBGAME_MAGIC_BURDEN")) LocalSession().magic.burden = std::clamp((float)atof(b), 0.0f, 100.0f);
        if (EnvFlag("RAYLIBGAME_MAGIC_WISP")) { gWisp.present = true; gWisp.age = 0.0f; }
    }
    Wisp_Update(gWisp, LocalSession().magic.burden, dt, LocalQuiet());
}

void BurdenSymptoms_Shoo() { Wisp_Shoo(gWisp); }

void BurdenSymptoms_DrawHUD() {
    if (!Magic_Enabled()) return;
    const float k = Burden_ShimmerStrength(LocalSession().magic.burden);
    if (k <= 0.0f || LocalQuiet().any()) return;
    const int W = GetScreenWidth(), H = GetScreenHeight();
    // A slow, uneven breathing: two sines that never line up.
    const float t = (float)GetTime();
    const float pulse = 0.65f + 0.2f * sinf(t * 1.3f) + 0.15f * sinf(t * 2.9f + 1.7f);
    const unsigned char a = (unsigned char)std::clamp(150.0f * k * pulse, 0.0f, 255.0f);
    const Color edge{ 190, 160, 255, a }, clear{ 190, 160, 255, 0 };
    const int bx = (int)(W * (0.04f + 0.06f * k)), by = (int)(H * (0.04f + 0.06f * k)); // the reach grows with the burden
    DrawRectangleGradientH(0, 0, bx, H, edge, clear);
    DrawRectangleGradientH(W - bx, 0, bx, H, clear, edge);
    DrawRectangleGradientV(0, 0, W, by, edge, clear);
    DrawRectangleGradientV(0, H - by, W, by, clear, edge);
}

void BurdenSymptoms_Draw3D(Scene& world) {
    if (!Magic_Enabled()) return;
    const float alpha = Wisp_Alpha(gWisp);
    if (alpha <= 0.0f || LocalQuiet().any()) return;
    const Camera3D& cam = world.camera;
    const Vector3 fwd = Vector3Normalize(Vector3Subtract(cam.target, cam.position));
    const Vector3 right = Vector3Normalize(Vector3CrossProduct(fwd, cam.up));
    float r, u, f;
    Wisp_Offset(gWisp, r, u, f);
    const Vector3 p = Vector3Add(cam.position, Vector3Add(Vector3Scale(right, r), Vector3Add(Vector3Scale(cam.up, u), Vector3Scale(fwd, f))));
    DrawSphere(p, 0.02f, Color{ 220, 200, 255, (unsigned char)(230 * alpha) });
    DrawSphere(p, 0.045f, Color{ 190, 160, 255, (unsigned char)(60 * alpha) }); // the glow
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2403): the shimmer's strength, when a wisp comes, stays, fades and is shooed ----
#include <gtest/gtest.h>

TEST(BurdenSymptoms, ShimmerStartsAtUnsettledAndGrows) {
    EXPECT_FLOAT_EQ(Burden_ShimmerStrength(0.0f), 0.0f);
    EXPECT_FLOAT_EQ(Burden_ShimmerStrength(19.9f), 0.0f);
    EXPECT_FLOAT_EQ(Burden_ShimmerStrength(20.0f), 0.25f);
    EXPECT_GT(Burden_ShimmerStrength(60.0f), Burden_ShimmerStrength(30.0f));
    EXPECT_FLOAT_EQ(Burden_ShimmerStrength(100.0f), 1.0f);
}

namespace {
    // Runs the wisp for `seconds` at a burden; returns whether it was ever present.
    bool EverPresent(BurdenWisp& w, float burden, float seconds, const BurdenQuiet& q = {}) {
        bool seen = false;
        for (float t = 0.0f; t < seconds; t += 0.5f) { Wisp_Update(w, burden, 0.5f, q); seen = seen || w.present; }
        return seen;
    }
}

TEST(BurdenSymptoms, NoWispBelowMarked) {
    BurdenWisp w;
    EXPECT_FALSE(EverPresent(w, 39.0f, 3600.0f)) << "Unsettled only shimmers";
}

TEST(BurdenSymptoms, WispComesAtMarkedAndFadesOnItsOwn) {
    BurdenWisp w;
    EXPECT_TRUE(EverPresent(w, 45.0f, 3600.0f)) << "an hour at Marked: it came";
    // Once present it leaves again within its stay plus the fade.
    BurdenWisp v; v.present = true; v.age = 0.0f;
    EverPresent(v, 45.0f, kWispStays + kWispFade + 1.0f);
    EXPECT_FALSE(v.present);
    EXPECT_FLOAT_EQ(Wisp_Alpha(v), 0.0f);
}

TEST(BurdenSymptoms, WispLeavesWhenBurdenFallsOrAShrineQuietsIt) {
    BurdenWisp w; w.present = true; w.age = 5.0f;
    EverPresent(w, 10.0f, 3.0f); // cured: fades out
    EXPECT_FALSE(w.present);
    BurdenWisp v; v.present = true; v.age = 5.0f;
    BurdenQuiet ward; ward.inWard = true;
    EverPresent(v, 45.0f, 3.0f, ward);
    EXPECT_FALSE(v.present) << "inside a ward symptoms pause";
}

TEST(BurdenSymptoms, NothingStartsWhileQuiet) {
    for (int bit = 0; bit < 6; ++bit) {
        BurdenQuiet q;
        (&q.loading)[bit] = true;
        BurdenWisp w;
        EXPECT_FALSE(EverPresent(w, 90.0f, 7200.0f, q)) << "quiet reason " << bit;
        EXPECT_FLOAT_EQ(w.untilNext, 60.0f) << "and its clock does not run";
    }
}

TEST(BurdenSymptoms, ACastShoosIt) {
    BurdenWisp w; w.present = true; w.age = 10.0f;
    Wisp_Shoo(w);
    EXPECT_GT(w.fadeOut, 0.0f);
    EverPresent(w, 45.0f, kWispFade + 0.5f);
    EXPECT_FALSE(w.present);
    EXPECT_GT(w.untilNext, kWispChanceEvery - 1.0f) << "and it does not come straight back (the clock restarted)";
}

TEST(BurdenSymptoms, WispFadesInAndStaysNearTheShoulder) {
    BurdenWisp w; w.present = true; w.age = 0.0f;
    EXPECT_FLOAT_EQ(Wisp_Alpha(w), 0.0f);
    w.age = kWispFade; EXPECT_FLOAT_EQ(Wisp_Alpha(w), 1.0f);
    for (float t = 0.0f; t < 60.0f; t += 0.7f) {
        w.age = t;
        float r, u, f; Wisp_Offset(w, r, u, f);
        EXPECT_LT(std::fabs(r) + std::fabs(u) + std::fabs(f), 3.0f);
    }
}
#endif
