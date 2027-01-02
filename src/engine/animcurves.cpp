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

Spring::Spring(float omega_, float zeta_, float value_)
    : value(value_), velocity(0.0f), omega(std::max(omega_, 1e-4f)), zeta(std::max(zeta_, 0.0f)) {}

void Spring::reset(float v) {
    value = v;
    velocity = 0.0f;
}

float Spring::step(float target, float dt) {
    if (dt <= 0.0f) return value; // no time passes, so nothing moves
    const float d = value - target; // displacement from target; the ODE is linear in d
    const float v = velocity;
    const float w = std::max(omega, 1e-4f); // guard against a degenerate frequency
    const float z = std::max(zeta, 0.0f);   // guard against negative damping
    if (z < 1.0f) {
        // Underdamped: d(t) = e^{-zwt} (d cos(wd t) + B sin(wd t)), wd the damped frequency.
        const float wd = w * sqrtf(1.0f - z * z);
        const float e = expf(-z * w * dt);
        const float cosT = cosf(wd * dt);
        const float sinT = sinf(wd * dt);
        const float b = (v + z * w * d) / wd; // sine coefficient, chosen so d'(0) = v
        value = target + e * (d * cosT + b * sinT);
        velocity = e * (v * cosT - (z * w * b + d * wd) * sinT); // d/dt of the above (cos coeff reduces to v)
    } else if (z == 1.0f) {
        // Critically damped: repeated root -w, so d(t) = e^{-wt} (d + c t).
        const float e = expf(-w * dt);
        const float c = v + w * d; // coefficient of t, chosen so d'(0) = v
        value = target + e * (d + c * dt);
        velocity = e * (v - w * c * dt);
    } else {
        // Overdamped: two distinct real roots -r1, -r2 (r1 < r2).
        const float s = w * sqrtf(z * z - 1.0f);
        const float r1 = z * w - s;
        const float r2 = z * w + s;
        const float e1 = expf(-r1 * dt);
        const float e2 = expf(-r2 * dt);
        const float a = (v + r2 * d) / (r2 - r1); // coefficient of exp(-r1*dt)
        const float b = (v + r1 * d) / (r1 - r2); // coefficient of exp(-r2*dt)
        value = target + a * e1 + b * e2;
        velocity = -r1 * a * e1 - r2 * b * e2;
    }
    return value;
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

TEST(AnimCurves, SpringConverges) {
    Spring s(6.0f, 1.0f, 0.0f);
    const float dt = 1.0f / 60.0f;
    for (int i = 0; i < 120; ++i) s.step(1.0f, dt); // 2 s at 60 Hz
    EXPECT_NEAR(s.value, 1.0f, 0.01f);
    EXPECT_LT(fabsf(s.velocity), 0.01f);
}

TEST(AnimCurves, SpringStableAtLargeDt) {
    for (const float dt : {0.1f, 0.5f}) { // 10 s total either way
        Spring s(10.0f, 0.3f, 0.0f);
        const int steps = static_cast<int>(std::lround(10.0f / dt));
        for (int i = 0; i < steps; ++i) {
            const float v = s.step(1.0f, dt);
            EXPECT_TRUE(std::isfinite(v));
            EXPECT_LT(fabsf(v), 3.0f);
        }
        EXPECT_NEAR(s.value, 1.0f, 0.05f);
    }
}

TEST(AnimCurves, SpringFrameRateIndependent) {
    Spring a(8.0f, 0.7f, 0.0f), b(8.0f, 0.7f, 0.0f);
    for (int i = 0; i < 15; ++i) a.step(1.0f, 1.0f / 30.0f);    // 0.5 s at 30 Hz
    for (int i = 0; i < 72; ++i) b.step(1.0f, 1.0f / 144.0f);   // 0.5 s at 144 Hz
    EXPECT_NEAR(a.value, b.value, 0.02f);
}

TEST(AnimCurves, SpringUnderdampedOvershoots) {
    Spring s(10.0f, 0.2f, 0.0f);
    const float dt = 1.0f / 60.0f;
    bool overshot = false;
    for (int i = 0; i < 60; ++i) overshot = overshot || s.step(1.0f, dt) > 1.05f; // first 1 s
    EXPECT_TRUE(overshot);
    for (int i = 0; i < 120; ++i) s.step(1.0f, dt); // 2 more s, 3 s total
    EXPECT_NEAR(s.value, 1.0f, 0.02f);
}

TEST(AnimCurves, PulseRisesAndFalls) {
    EXPECT_NEAR(Pulse(0.0f, 0.1f, 0.2f), 0.0f, 1e-5f);
    EXPECT_NEAR(Pulse(0.1f, 0.1f, 0.2f), 1.0f, 1e-5f);             // the peak, at the end of the rise
    EXPECT_LT(Pulse(1.0f, 0.1f, 0.2f), 0.05f) << "0.9 s of fall (4.5 time constants) is all but gone";
}
#endif
