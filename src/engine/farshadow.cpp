#include "farshadow.h"
#include <raymath.h>
#include <atomic>
#include <cmath>

static std::atomic<uint32_t> gCasters{ 0 };
void FarShadow_CastersChanged() { gCasters.fetch_add(1, std::memory_order_relaxed); }
uint32_t FarShadow_CasterVersion() { return gCasters.load(std::memory_order_relaxed); }

FarShadowAction FarShadow_Step(FarShadowSched& s, const FarShadowPose& want, uint32_t casters, float halfExtent) {
    constexpr float kLightStepCos = 0.9999985f; // 0.1 deg: under the light's 0.12 deg step
    constexpr double kBoxStep = 0.1;            // of the half extent (20 m of 200)
    constexpr long long kSettle = 15;           // frames: remeshes and tree batches land after the edit
    ++s.frame;
    if (casters != s.seenDirty) { s.seenDirty = casters; s.dirtyFrame = s.frame; }
    if (s.slice >= 0 && want.body != s.back.body) s.slice = -1; // left the body mid-redraw: start over
    if (s.slice < 0) {
        const bool need = !s.valid || want.body != s.front.body
            || Vector3DotProduct(want.sun, s.front.sun) < kLightStepCos
            || (want.centre - s.front.centre).length() > kBoxStep * halfExtent
            || (s.dirtyFrame >= 0 && s.frontStart <= s.dirtyFrame + kSettle);
        if (!need) return {};
        s.back = want;
        s.backStart = s.frame;
        s.slice = 0;
    }
    FarShadowAction a;
    a.render = s.slice++;
    a.pose = s.back;
    if (s.slice == kFarShadowSlices) {
        a.swap = true;
        s.front = s.back;
        s.frontStart = s.backStart;
        s.valid = true;
        s.slice = -1;
    }
    return a;
}

bool FarShadow_Compose(FarShadowSched& s, bool swapped, bool movers) {
    if (!s.valid) return false;
    const bool copy = swapped || movers || s.moversInCopy;
    s.moversInCopy = movers;
    return copy;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(FarShadow, MovingCastersAreRecomposedEveryFrame) {
    FarShadowSched s;
    FarShadowPose want;
    for (int i = 0; i < kFarShadowSlices; ++i) {
        const FarShadowAction a = FarShadow_Step(s, want, 0, 200.0f);
        EXPECT_EQ(FarShadow_Compose(s, a.swap, true), a.swap); // nothing to copy before the first map
    }
    for (int i = 0; i < 10; ++i) {
        const FarShadowAction a = FarShadow_Step(s, want, 0, 200.0f);
        EXPECT_EQ(a.render, -1); // the static map is kept
        EXPECT_TRUE(FarShadow_Compose(s, a.swap, true));
    }
    EXPECT_TRUE(FarShadow_Compose(s, false, false));  // the last movers are wiped once
    EXPECT_FALSE(FarShadow_Compose(s, false, false));
    EXPECT_TRUE(FarShadow_Compose(s, true, false));   // a new static map
}

TEST(FarShadow, RedrawIsSlicedThenKept) {
    FarShadowSched s;
    FarShadowPose want;
    for (int i = 0; i < kFarShadowSlices; ++i) {
        EXPECT_FALSE(s.valid);
        const FarShadowAction a = FarShadow_Step(s, want, 0, 200.0f);
        EXPECT_EQ(a.render, i);
        EXPECT_EQ(a.swap, i == kFarShadowSlices - 1);
    }
    EXPECT_TRUE(s.valid);
    want.centre.x = 19.0; // inside the box step
    for (int i = 0; i < 100; ++i) EXPECT_EQ(FarShadow_Step(s, want, 0, 200.0f).render, -1);
    want.centre.x = 21.0;
    EXPECT_EQ(FarShadow_Step(s, want, 0, 200.0f).render, 0);
}

TEST(FarShadow, LightStepAndBodyChangeRedraw) {
    FarShadowSched s;
    FarShadowPose want;
    for (int i = 0; i < kFarShadowSlices; ++i) FarShadow_Step(s, want, 0, 200.0f);
    const float a = 0.12f * DEG2RAD;
    want.sun = { sinf(a), cosf(a), 0.0f };
    EXPECT_EQ(FarShadow_Step(s, want, 0, 200.0f).render, 0);
    want.body = 7; // mid-redraw: starts over
    EXPECT_EQ(FarShadow_Step(s, want, 0, 200.0f).render, 0);
}

TEST(FarShadow, FastFlightRedrawsOncePerSliceCount) {
    FarShadowSched s;
    FarShadowPose want;
    int swaps = 0;
    for (int i = 0; i < 40; ++i) {
        want.centre.x += 100.0;
        const FarShadowAction a = FarShadow_Step(s, want, 0, 200.0f);
        EXPECT_EQ(a.render, i % kFarShadowSlices);
        swaps += a.swap;
    }
    EXPECT_EQ(swaps, 40 / kFarShadowSlices);
}

TEST(FarShadow, EditRedrawsAgainUntilSettledThenStops) {
    FarShadowSched s;
    FarShadowPose want;
    for (int i = 0; i < 20; ++i) FarShadow_Step(s, want, 0, 200.0f);
    EXPECT_EQ(FarShadow_Step(s, want, 1, 200.0f).render, 0); // at once
    int renders = 1;
    for (int i = 0; i < 100; ++i) renders += FarShadow_Step(s, want, 1, 200.0f).render >= 0;
    EXPECT_GT(renders, kFarShadowSlices); // one more for what lands late
    EXPECT_LE(renders, 5 * kFarShadowSlices);
    EXPECT_EQ(FarShadow_Step(s, want, 1, 200.0f).render, -1);
}
#endif
