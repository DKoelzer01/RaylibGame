// Combat animation easing (#3240). See animcurves.h.
#include "animcurves.h"

#include <algorithm>
#include <cmath>

namespace anim {

namespace {
constexpr float kMinSpan = 1e-4f; // shortest rise/fall a Pulse may take (s): a zero span would divide by it
}

float Smooth(float t) {
    t = std::clamp(t, 0.0f, 1.0f);
    return t * t * (3.0f - 2.0f * t);
}

float EaseOutCubic(float t) {
    t = std::clamp(t, 0.0f, 1.0f);
    const float u = 1.0f - t;
    return 1.0f - u * u * u;
}

float EaseInBack(float t, float k) {
    t = std::clamp(t, 0.0f, 1.0f);
    return t * t * ((k + 1.0f) * t - k);
}

float EaseOutBack(float t, float k) {
    t = std::clamp(t, 0.0f, 1.0f);
    const float u = t - 1.0f;
    return 1.0f + (k + 1.0f) * u * u * u + k * u * u;
}

float Damped(float t, float freq, float decay) {
    constexpr float PI_F = 3.14159265f;
    t = std::max(t, 0.0f); // not clamped to 1: the ring keeps ringing until the decay hides it
    return expf(-decay * t) * sinf(2.0f * PI_F * freq * t);
}

float Pulse(float t, float rise, float fall) {
    t = std::max(t, 0.0f); // not clamped to 1: the tail decays for as long as it takes
    rise = std::max(rise, kMinSpan);
    fall = std::max(fall, kMinSpan);
    return t < rise ? Smooth(t / rise) : expf(-(t - rise) / fall);
}

} // namespace anim

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3240): every easing ends where an animation expects it, and the two envelopes behave ----
#include <gtest/gtest.h>

using namespace anim;

TEST(AnimCurves, Ends) {
    EXPECT_NEAR(Smooth(0.0f), 0.0f, 1e-5f);
    EXPECT_NEAR(Smooth(1.0f), 1.0f, 1e-5f);
    EXPECT_NEAR(EaseOutCubic(0.0f), 0.0f, 1e-5f);
    EXPECT_NEAR(EaseOutCubic(1.0f), 1.0f, 1e-5f);
    EXPECT_NEAR(EaseInBack(0.0f), 0.0f, 1e-5f);
    EXPECT_NEAR(EaseInBack(1.0f), 1.0f, 1e-5f);
    EXPECT_NEAR(EaseOutBack(0.0f), 0.0f, 1e-5f);
    EXPECT_NEAR(EaseOutBack(1.0f), 1.0f, 1e-5f);
}

TEST(AnimCurves, InBackAnticipates) {
    EXPECT_LT(EaseInBack(0.2f), 0.0f) << "the wind-up dips under 0 before it runs";
}

TEST(AnimCurves, OutBackOvershoots) {
    EXPECT_GT(EaseOutBack(0.7f), 1.0f) << "the strike passes its mark, then settles";
}

TEST(AnimCurves, DampedSettles) {
    EXPECT_NEAR(Damped(0.0f, 3.0f, 5.0f), 0.0f, 1e-6f);            // starts at rest
    EXPECT_LT(fabsf(Damped(2.0f, 3.0f, 5.0f)), 1e-3f) << "2 s on, the ring is gone";
}

TEST(AnimCurves, PulseRisesAndFalls) {
    EXPECT_NEAR(Pulse(0.0f, 0.1f, 0.2f), 0.0f, 1e-5f);
    EXPECT_NEAR(Pulse(0.1f, 0.1f, 0.2f), 1.0f, 1e-5f);             // the peak, at the end of the rise
    EXPECT_LT(Pulse(1.0f, 0.1f, 0.2f), 0.05f) << "0.9 s of fall (4.5 time constants) is all but gone";
}
#endif
