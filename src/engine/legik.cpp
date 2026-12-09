#include "legik.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace legik {
namespace {

// The bend hint: `pole` minus its component along `dir`, or a stand-in when that is degenerate
// (a pole along the leg). Fallbacks follow the spec: +X, then +Z.
Vector3 BendDirection(Vector3 pole, Vector3 dir) {
    Vector3 bend = Vector3Subtract(pole, Vector3Scale(dir, Vector3DotProduct(pole, dir)));
    if (Vector3Length(bend) < 1e-5f) bend = Vector3CrossProduct(dir, Vector3{ 1, 0, 0 });
    if (Vector3Length(bend) < 1e-5f) bend = Vector3CrossProduct(dir, Vector3{ 0, 0, 1 });
    return Vector3Normalize(bend);
}

float Lerp(float a, float b, float t) { return a + (b - a) * t; }

// The gait table rows, walked in order by run (see QuadGait).
struct GaitRow { float duty; float offset[4]; };
constexpr GaitRow kWalk   { 0.65f, { 0.00f, 0.50f, 0.25f, 0.75f } };
constexpr GaitRow kTrot   { 0.50f, { 0.00f, 0.50f, 0.50f, 1.00f } };
constexpr GaitRow kGallop { 0.35f, { 0.00f, 0.10f, 0.55f, 0.65f } };

} // namespace

TwoBone SolveTwoBone(Vector3 hip, Vector3 target, float upper, float lower, Vector3 pole) {
    const Vector3 d = Vector3Subtract(target, hip);
    const float dist = Vector3Length(d);
    // Stay just inside both limits: a fully stretched leg has no bend direction to work with.
    const float c = std::clamp(dist, fabsf(upper - lower) + 1e-4f, upper + lower - 1e-4f);
    TwoBone out{};
    out.reached = (c == dist);
    const Vector3 dir = dist < 1e-6f ? Vector3{ 0, -1, 0 } : Vector3Scale(d, 1.0f / dist);
    out.foot = Vector3Add(hip, Vector3Scale(dir, c));
    const float a = (upper * upper - lower * lower + c * c) / (2.0f * c); // hip-to-knee along the leg
    const float h = sqrtf(std::max(0.0f, upper * upper - a * a));        // knee's offset off the leg
    out.knee = Vector3Add(Vector3Add(hip, Vector3Scale(dir, a)), Vector3Scale(BendDirection(pole, dir), h));
    return out;
}

StridePhase StrideCycle(float phase, float duty) {
    const float p = phase - floorf(phase);
    const float d = std::clamp(duty, 0.05f, 0.95f);
    StridePhase out{};
    if (p < d) {
        out.planted = true;
        out.t = p / d;
        out.along = 0.5f - out.t; // the foot travels backwards over the body at ground speed
    } else {
        out.t = (p - d) / (1.0f - d);
        const float s = out.t * out.t * (3.0f - 2.0f * out.t); // smoothstep: the swing's ease
        out.along = -0.5f + s;
        out.lift = sinf(PI * out.t);
    }
    return out;
}

Gait QuadGait(float run) {
    const float r = std::clamp(run, 0.0f, 1.0f);
    const GaitRow& a = r <= 0.5f ? kWalk : kTrot;
    const GaitRow& b = r <= 0.5f ? kTrot : kGallop;
    const float t = r <= 0.5f ? r / 0.5f : (r - 0.5f) / 0.5f;
    Gait out{};
    out.duty = Lerp(a.duty, b.duty, t);
    for (int i = 0; i < 4; ++i) out.offset[i] = Lerp(a.offset[i], b.offset[i], t);
    return out;
}
} // namespace legik

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests: the leg IK's reach, clamp, bend, the stride's foot lock and the gait ends ----
#include <gtest/gtest.h>

using legik::TwoBone;

namespace {
float Length(const Vector3 v) { return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z); }
}

TEST(LegIk, ReachesATargetInReach) {
    const TwoBone s = legik::SolveTwoBone({ 0, 1, 0 }, { 0.3f, 0.2f, 0.4f }, 0.6f, 0.55f, { 0, 0, 1 });
    EXPECT_NEAR(s.foot.x, 0.3f, 1e-4f);
    EXPECT_NEAR(s.foot.y, 0.2f, 1e-4f);
    EXPECT_NEAR(s.foot.z, 0.4f, 1e-4f);
    EXPECT_NEAR(Length(Vector3Subtract(s.knee, Vector3{ 0, 1, 0 })), 0.6f, 1e-4f);
    EXPECT_NEAR(Length(Vector3Subtract(s.foot, s.knee)), 0.55f, 1e-4f);
    EXPECT_TRUE(s.reached);
}

TEST(LegIk, ClampsOutOfReach) {
    const TwoBone far = legik::SolveTwoBone({ 0, 0, 0 }, { 0, -5, 0 }, 0.5f, 0.5f, { 0, 0, 1 });
    EXPECT_NEAR(far.foot.y, -0.9999f, 1e-3f);
    EXPECT_FALSE(far.reached);
    const TwoBone near = legik::SolveTwoBone({ 0, 0, 0 }, { 0, -0.01f, 0 }, 0.5f, 0.3f, { 0, 0, 1 });
    EXPECT_NEAR(Length(Vector3Subtract(near.foot, Vector3{ 0, 0, 0 })), 0.2f, 1e-3f);
    EXPECT_FALSE(near.reached);
}

TEST(LegIk, KneeBendsTowardThePole) {
    const TwoBone front = legik::SolveTwoBone({ 0, 0, 0 }, { 0, -0.8f, 0 }, 0.5f, 0.5f, { 0, 0, 1 });
    EXPECT_GT(front.knee.z, 0.1f);
    const TwoBone back = legik::SolveTwoBone({ 0, 0, 0 }, { 0, -0.8f, 0 }, 0.5f, 0.5f, { 0, 0, -1 });
    EXPECT_LT(back.knee.z, -0.1f);
}

TEST(LegIk, FootLockHoldsOverTheStance) {
    const float L = 1.2f, duty = 0.6f, S = duty * L; // stride length: metres
    float world = 0.0f;
    for (int i = 0; i <= 59; ++i) {
        const float p = i * 0.01f;
        const legik::StridePhase c = legik::StrideCycle(p, duty);
        EXPECT_TRUE(c.planted);
        const float w = p * L + c.along * S;
        if (i == 0) world = w;
        EXPECT_NEAR(w, world, 1e-4f);
    }
    const legik::StridePhase swing = legik::StrideCycle(0.8f, duty);
    EXPECT_FALSE(swing.planted);
    EXPECT_GT(swing.lift, 0.0f);
}

TEST(LegIk, QuadGaitEnds) {
    EXPECT_NEAR(legik::QuadGait(0.0f).duty, 0.65f, 1e-6f);
    EXPECT_NEAR(legik::QuadGait(0.5f).offset[3], 1.0f, 1e-6f);
    EXPECT_NEAR(legik::QuadGait(1.0f).offset[1], 0.1f, 1e-6f);
}
#endif // RAYLIBGAME_UNIT_TESTS
