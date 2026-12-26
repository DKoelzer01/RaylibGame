#include "wheelreach.h"

#include <raymath.h>

#include <algorithm>
#include <cmath>

namespace WheelReach {

namespace {
struct Column { bool wet = false; float surfM = 0, depthM = 0, along = 0; };

// The column under `p`, with the water's speed along t a little under its surface.
bool ReadColumn(const Read& read, Vector3 p, Vector3 up, Vector3 t, Column& out) {
    s0spot::Sample s;
    if (!read(p, s)) return false;
    out = Column{};
    if (!(s.surfM > s.bedM)) return true; // dry (surfM is NaN) or nothing over the bed
    out.wet = true;
    out.surfM = s.surfM;
    out.depthM = s.surfM - s.bedM;
    const float z = s.surfM - std::min(0.1f, 0.5f * out.depthM);
    s0spot::Sample w;
    if (read(Vector3Add(p, Vector3Scale(up, z - s.heightM)), w) && w.underwater) out.along = Vector3DotProduct(w.velocity, t);
    return true;
}

// The column under `p` for its surface alone, read from as little over `p` as S0 answers: under a high fall or a spill the
// bed upstream stands over the hub, and a point more than 0.5 m under its column's bed is unanswered (s0world::Query).
bool ReadSurface(const Read& read, Vector3 p, Vector3 up, Vector3 t, Column& out) {
    constexpr float kOverHubM = 256.0f; // how far over the point a bed is looked for
    for (float h = 0.0f; h <= kOverHubM; h += 0.5f)
        if (ReadColumn(read, Vector3Add(p, Vector3Scale(up, h)), up, t, out)) return true;
    return false;
}
} // namespace

Section Ask(const Read& read, Vector3 at, Vector3 axis, Vector3 up, float radius) {
    Section out;
    const Vector3 t = Vector3CrossProduct(axis, up);
    s0spot::Sample here;
    out.s0 = read(at, here);
    if (!out.s0 || Vector3Length(t) < 0.5f) return out; // not S0's, or a wheel lying flat

    // Probed from the hub's height, so that a column whose water stands over the dip point is read too.
    const Vector3 hub = Vector3Add(at, Vector3Scale(up, radius));
    const Vector3 across = Vector3Normalize(axis);
    Column mid;
    if (!ReadColumn(read, hub, up, t, mid) || !mid.wet) return out;
    float q = mid.depthM * mid.along; // over 1 m of width
    for (float side : { 1.0f, -1.0f })
        for (int k = 1; k <= kMaxHalfM; ++k) {
            Column c;
            if (!ReadColumn(read, Vector3Add(hub, Vector3Scale(across, side * (float)k)), up, t, c) || !c.wet) break; // the bank
            q += c.depthM * c.along;
        }
    out.dischargeM3s = q;
    if (q == 0.0f) return out;

    const Vector3 down = Vector3Scale(t, (q > 0 ? 2.0f : -2.0f) * radius); // a wheel's width each way
    Column a, b;
    if (ReadSurface(read, Vector3Subtract(hub, down), up, t, a) && ReadSurface(read, Vector3Add(hub, down), up, t, b) && a.wet && b.wet) {
        out.upSurfM = a.surfM;
        out.downSurfM = b.surfM;
    }
    return out;
}

float Speed(const Section& s, float alongMps, float areaM2, float stillMps) {
    if (s.dischargeM3s == 0.0f || !(areaM2 > 0) || fabsf(alongMps) < stillMps) return 0.0f;
    const float head = sqrtf(alongMps * alongMps + 2.0f * 9.81f * s.dropM());
    const float v = std::min(head, fabsf(s.dischargeM3s) / areaM2);
    return s.dischargeM3s > 0 ? v : -v;
}

float PowerM4s(const Section& s, float alongMps, float areaM2, float stillMps, float maxHeadM) {
    if (s.dischargeM3s == 0.0f || !(areaM2 > 0) || fabsf(alongMps) < stillMps) return 0.0f;
    const float head = std::min(alongMps * alongMps / (2.0f * 9.81f) + s.dropM(), maxHeadM);
    return std::min(fabsf(s.dischargeM3s), areaM2 * sqrtf(2.0f * 9.81f * head)) * head;
}

} // namespace WheelReach

#ifdef RAYLIBGAME_UNIT_TESTS
#include "rotation.h"
#include "rotationsources.h"

#include <gtest/gtest.h>

namespace {
constexpr Vector3 kUp{ 0, 1, 0 }, kAxis{ 0, 0, 1 }; // axis x up = -x: water toward -x is positive

// A made-up channel along x, |z| <= halfWidth, its bed level at y = -0.5 and its water `depth` deep at x = 0, the surface
// falling `slope` m per m toward -x and the water running that way at `speed`.
WheelReach::Read Channel(float speed, float slope, float depth = 1.0f, float halfWidth = 2.5f) {
    return [=](Vector3 p, s0spot::Sample& out) {
        out = s0spot::Sample{};
        const bool in = fabsf(p.z) <= halfWidth;
        out.bedM = in ? -0.5f : 5.0f;
        out.surfM = in ? -0.5f + depth + slope * p.x : NAN;
        out.heightM = p.y;
        out.underwater = in && p.y < out.surfM && p.y >= out.bedM;
        if (out.underwater) out.velocity = { -speed, 0, 0 };
        return true;
    };
}

int Rpm(const WheelReach::Read& read) {
    const WheelReach::Section s = WheelReach::Ask(read, { 0, 0, 0 }, kAxis, kUp, RotationSources::kWheelRadius);
    s0spot::Sample dip;
    read({ 0, 0, 0 }, dip);
    const float v = WheelReach::Speed(s, -dip.velocity.x, RotationSources::kWheelDipArea, RotationSources::kStillMps);
    // the rim goes against axis x up's RPM sign: negated, so that positive is with the water toward -x
    return -RotationSources::WaterWheelRpm(Vector3Scale(Vector3CrossProduct(kAxis, kUp), v), kAxis, kUp);
}
} // namespace

TEST(WheelReach, TheSectionsDischargeAndTheSurfacesEitherSide) {
    const WheelReach::Section s = WheelReach::Ask(Channel(0.5f, 0.02f), { 0, 0, 0 }, kAxis, kUp, 0.75f);
    EXPECT_TRUE(s.s0);
    EXPECT_NEAR(s.dischargeM3s, 5 * 1.0f * 0.5f, 1e-4f) << "five 1 m columns, 1 m deep";
    EXPECT_NEAR(s.dropM(), 0.06f, 1e-4f) << "1.5 m upstream to 1.5 m downstream";
    EXPECT_GT(s.upSurfM, s.downSurfM);
}

TEST(WheelReach, StillWaterGivesNothingEvenWithAStepInItsSurface) {
    EXPECT_EQ(Rpm(Channel(0.0f, 0.0f)), 0);
    EXPECT_EQ(Rpm(Channel(0.0f, 0.1f)), 0) << "a drop without flow";
    EXPECT_EQ(Rpm(Channel(0.009f, 0.001f)), 0) << "a pool's creep and ripple";
}

TEST(WheelReach, AHigherDropTurnsTheSameWheelFaster) {
    const int flat = Rpm(Channel(0.6f, 0.0f)), low = Rpm(Channel(0.6f, 0.01f)), high = Rpm(Channel(0.6f, 0.04f));
    EXPECT_GT(flat, 0);
    EXPECT_GT(low, flat);
    EXPECT_GT(high, low);
    EXPECT_EQ(Rpm(Channel(-0.6f, -0.04f)), -high) << "the other way";
}

TEST(WheelReach, AStepWhoseLipBedIsOverTheHubStillCounts) {
    // Channel's river with its bed and surface `step` m higher from 1 m upstream on, unanswered as s0world::Query is:
    // more than 0.5 m under the bed.
    const auto stepped = [](float step) -> WheelReach::Read {
        const WheelReach::Read flat = Channel(0.6f, 0.0f);
        return [=](Vector3 p, s0spot::Sample& out) {
            const float rise = p.x > 1.0f ? step : 0.0f;
            if (!flat({ p.x, p.y - rise, p.z }, out) || p.y < out.bedM + rise - 0.5f) return false;
            out.bedM += rise;
            out.surfM += rise;
            out.heightM = p.y;
            return true;
        };
    };
    const WheelReach::Section s = WheelReach::Ask(stepped(5.0f), { 0, 0, 0 }, kAxis, kUp, 0.75f);
    EXPECT_NEAR(s.dropM(), 5.0f, 1e-4f);
    EXPECT_GT(Rpm(stepped(5.0f)), Rpm(stepped(0.0f)));
    EXPECT_GE(Rpm(stepped(5.0f)), Rpm(stepped(0.05f))) << "a higher fall, no fewer turns than a small step";
}

// (#6008) Both rivers turn the wheel at its cap, so today's RPM-based capacity is the same for both: the fall adds power.
TEST(WheelReach, AFallGivesClearlyMorePowerThanFlatWaterAtTheSameRpm) {
    const auto su = [](const WheelReach::Read& read) {
        const WheelReach::Section s = WheelReach::Ask(read, { 0, 0, 0 }, kAxis, kUp, RotationSources::kWheelRadius);
        s0spot::Sample dip;
        read({ 0, 0, 0 }, dip);
        return RotationSources::WheelPowerSu(s, -dip.velocity.x);
    };
    ASSERT_EQ(Rpm(Channel(2.0f, 0.0f)), Rpm(Channel(2.0f, 0.3f)));
    const int floorSu = std::abs(Rpm(Channel(2.0f, 0.0f))) * Rotation::kWaterWheel.suPerRpm;
    EXPECT_LT(su(Channel(2.0f, 0.0f)), floorSu) << "flat water stays on the floor";
    EXPECT_GT(su(Channel(2.0f, 0.3f)), 2 * floorSu);
    EXPECT_EQ(su(Channel(2.0f, 3.0f, 5.0f)), su(Channel(2.0f, 1.0f, 5.0f))) << "no more head than the wheel is high";
    EXPECT_LT(su(Channel(2.0f, 0.3f, 0.6f, 0.4f)), su(Channel(2.0f, 0.3f))) << "no more flow than the river has";
    EXPECT_EQ(su(Channel(0.0f, 0.3f)), 0) << "a drop without flow";
}

TEST(WheelReach, ATrickleTurnsItNoFasterThanItsFlow) {
    const int river = Rpm(Channel(0.6f, 0.04f)), trickle = Rpm(Channel(0.6f, 0.04f, 0.6f, 0.4f));
    EXPECT_LT(trickle, river); // 0.36 m^3/s through 0.75 m^2: 0.48 m/s
    EXPECT_GT(trickle, 0);
}

TEST(WheelReach, WhereS0DoesNotAnswerItSaysSo) {
    const WheelReach::Section s = WheelReach::Ask([](Vector3, s0spot::Sample&) { return false; }, { 0, 0, 0 }, kAxis, kUp, 0.75f);
    EXPECT_FALSE(s.s0);
    EXPECT_EQ(s.dischargeM3s, 0.0f);
}
#endif
