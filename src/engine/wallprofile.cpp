#include "wallprofile.h"
#include "detmath.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace {
constexpr float kDeg = 3.14159265f / 180.0f;

float Ramp(float a, float b, float v) { return std::clamp((v - a) / (b - a), 0.0f, 1.0f); }
float Cot(float deg) { return 1.0f / det::Tanf(deg * kDeg); }
// Rock that stands as a cliff when cemented.
bool Cliffing(RockType r) {
    return r == RockType::Granite || r == RockType::Basalt || r == RockType::Sandstone || r == RockType::Limestone || r == RockType::Marble;
}
float JointUni(uint64_t k) { // 0..1
    k += 0x9E3779B97F4A7C15ull;
    k = (k ^ (k >> 30)) * 0xBF58476D1CE4E5B9ull;
    k = (k ^ (k >> 27)) * 0x94D049BB133111EBull;
    return (float)((k ^ (k >> 31)) >> 40) / 16777216.0f;
}
} // namespace

int Wall_Beds(const RockColumn& c, float floorY, float topY, float hScale, unsigned int seed, WallBed* out, int cap) {
    const float scale = hScale > 0.0f ? hScale : 1.0f;
    const float end = topY / scale;
    float h = floorY / scale;
    int n = 0;
    while (n < cap) {
        const StrataBed b = Strata_BedAt(c, h, seed);
        const float top = std::max(h + 0.01f, h + (1.0f - b.frac) * b.thick);
        // The rock at the bed's own middle, not the visible part's: a floor moving up through a bed keeps its rock.
        const float mid = top - 0.5f * std::max(b.thick, 0.01f);
        out[n++] = { Strata_RockAt(c, mid, seed), top * scale, Strata_HardnessAt(c, mid, seed) };
        if (top >= end) break;
        h = top + 0.001f;
    }
    return n;
}

float Wall_FaceAngle(RockType rock, float hardness) {
    if (rock == RockType::Shale) return 35.0f;
    if (!Cliffing(rock)) return 50.0f + 10.0f * Ramp(0.05f, 0.25f, hardness);
    if (hardness < 0.5f) return 55.0f + 25.0f * Ramp(0.25f, 0.5f, hardness); // a weak cap, shattered rock
    return 80.0f + 7.0f * Ramp(0.55f, 1.0f, hardness);
}

WallProfile Wall_Build(const WallBed* beds, int count, float floorY, float height, float talus) {
    WallProfile p;
    float x = 0.0f, y = 0.0f;
    const auto push = [&](float nx, float ny) {
        x = nx; y = ny;
        if (p.n < WallProfile::kMax) { p.x[p.n] = x; p.y[p.n] = y; ++p.n; }
    };
    push(0.0f, 0.0f);
    // The apron: up to a fifth of the wall, 10 m at most (GUESS). The rock face starts behind its head.
    const float apron = std::clamp(talus, 0.0f, 1.0f) * std::clamp(0.2f * height, 0.0f, 10.0f);
    if (apron > 0.0f) push(apron * Cot(kWallTalusDeg), apron);
    float slope = det::Tanf(kWallTalusDeg * kDeg);
    for (int i = 0; i < count && p.n + 2 <= WallProfile::kMax; ++i) {
        const float deg = Wall_FaceAngle(beds[i].rock, beds[i].hardness);
        slope = det::Tanf(deg * kDeg);
        const float rise = (beds[i].top - floorY) - y;
        if (rise <= 0.0f) continue; // under the apron or the floor
        push(x + rise / slope, beds[i].top - floorY);
        // A narrow ledge on a cemented cap. Granite has few beds and big joints: its stacked beds make one face, and a
        // ledge only where other rock follows. The width grows with the bed's visible part, so it never appears at once.
        const bool stacked = beds[i].rock == RockType::Granite && i + 1 < count && beds[i + 1].rock == RockType::Granite;
        if (Cliffing(beds[i].rock) && beds[i].hardness >= 0.5f && !stacked && i + 1 < count) push(x + std::min(2.0f, 0.25f * rise), y);
    }
    p.topSlope = slope;
    return p;
}

float Wall_HeightAt(const WallProfile& p, float x) {
    if (p.n == 0 || x <= 0.0f) return 0.0f;
    if (x >= p.x[p.n - 1]) return p.y[p.n - 1] + (x - p.x[p.n - 1]) * p.topSlope;
    const int i = (int)(std::upper_bound(p.x, p.x + p.n, x) - p.x); // the first point past x: 1..n-1
    const float w = p.x[i] - p.x[i - 1];
    return p.y[i - 1] + (p.y[i] - p.y[i - 1]) * (w > 0.0f ? (x - p.x[i - 1]) / w : 1.0f);
}

float Wall_Cut(const WallProfile& p, float h, float floorY, float x) {
    return std::max(0.0f, h - (floorY + Wall_HeightAt(p, x)));
}

float Wall_JointOffset(Vector3 s, float height, unsigned int seed) {
    const float amp = std::clamp(0.2f * height, 3.0f, 8.0f) * Ramp(4.0f, 10.0f, height);
    const float len = Vector3Length(s);
    if (amp <= 0.0f || len < 1.0f) return 0.0f;
    const Vector3 up = Vector3Scale(s, 1.0f / len);
    // Three sets of planes across the whole planet (no region edge to step at), directions from the seed; a set counts
    // less where it lies nearly flat. The furthest block wins, so the outline steps rather than waves.
    const float spacing[3] = { 14.0f, 19.0f, 27.0f }; // m
    float best = 0.0f;
    for (int set = 0; set < 3; ++set) {
        const uint64_t k = ((uint64_t)seed << 32) ^ (0x101Dull + (uint64_t)set * 0x9E37ull);
        const float z = 2.0f * JointUni(k) - 1.0f, a = 6.2831853f * JointUni(k ^ 1), r = sqrtf(std::max(0.0f, 1.0f - z * z));
        const Vector3 normal = { r * det::Cosf(a), z, r * det::Sinf(a) };
        const float t = Vector3DotProduct(s, normal) / spacing[set];
        const float cell = floorf(t);
        const auto block = [&](float c) { return JointUni(k ^ ((uint64_t)(int64_t)c * 0xD1B54A32D192ED03ull)); };
        // One block to the next over 1 m: at most a steep face on the joint, never a hole in the heightfield.
        const float edge = Ramp(1.0f - 1.0f / spacing[set], 1.0f, t - cell);
        const float v = block(cell) + (block(cell + 1.0f) - block(cell)) * edge;
        const float flat = Vector3DotProduct(normal, up);
        best = std::max(best, v * Ramp(0.0f, 0.5f, 1.0f - flat * flat));
    }
    return amp * best;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <vector>

namespace {
// A made-up column with shale, which today's StrataColumn cannot give: heights above a floor at 100 m.
const WallBed kMade[] = {
    { RockType::Shale, 112.0f, 0.15f },     // 0-12
    { RockType::Sandstone, 124.0f, 0.65f }, // 12-24
    { RockType::Soft, 132.0f, 0.10f },      // 24-32 (siltstone)
    { RockType::Shale, 140.0f, 0.15f },     // 32-40
    { RockType::Limestone, 156.0f, 0.55f }, // 40-56
};
constexpr int kMadeN = 5;

// Degrees of the profile between two heights of one face (no ledge between them).
float AngleBetween(const WallProfile& p, float y0, float y1) {
    auto at = [&](float y) {
        float lo = 0.0f, hi = 1000.0f;
        for (int i = 0; i < 60; ++i) { const float m = 0.5f * (lo + hi); (Wall_HeightAt(p, m) < y ? lo : hi) = m; }
        return hi;
    };
    return std::atan((y1 - y0) / (at(y1) - at(y0))) / kDeg;
}
float FlatLength(const WallProfile& p, float y) {
    float sum = 0.0f;
    for (int i = 1; i < p.n; ++i)
        if (p.y[i] == p.y[i - 1] && std::fabs(p.y[i] - y) < 0.01f) sum += p.x[i] - p.x[i - 1];
    return sum;
}
} // namespace

TEST(WallProfile, SoftBedsLieBackAndHardBedsStand) {
    const WallProfile p = Wall_Build(kMade, kMadeN, 100.0f, 56.0f, 0.0f);
    EXPECT_NEAR(AngleBetween(p, 2.0f, 10.0f), 35.0f, 0.1f) << "shale";
    EXPECT_NEAR(AngleBetween(p, 34.0f, 38.0f), 35.0f, 0.1f) << "shale";
    const float silt = AngleBetween(p, 25.0f, 31.0f);
    EXPECT_GE(silt, 50.0f); EXPECT_LE(silt, 60.0f);
    for (const float a : { AngleBetween(p, 13.0f, 23.0f), AngleBetween(p, 41.0f, 55.0f) }) { EXPECT_GE(a, 75.0f); EXPECT_LE(a, 87.0f); }
    EXPECT_GT(FlatLength(p, 24.0f), 1.0f) << "a ledge on the sandstone";
    EXPECT_EQ(FlatLength(p, 12.0f), 0.0f) << "none on shale";
    EXPECT_EQ(FlatLength(p, 32.0f), 0.0f) << "none on siltstone";
    EXPECT_EQ(FlatLength(p, 56.0f), 0.0f) << "none at the top of the list";
}

TEST(WallProfile, FaceAnglesByRock) {
    for (const RockType r : { RockType::Granite, RockType::Basalt, RockType::Sandstone, RockType::Limestone, RockType::Marble }) {
        const float a = Wall_FaceAngle(r, Strata_Hardness(r));
        EXPECT_GE(a, 75.0f) << (int)r; EXPECT_LE(a, 87.0f) << (int)r;
        EXPECT_LT(Wall_FaceAngle(r, 0.35f), 75.0f) << "a weak cap " << (int)r;
    }
    EXPECT_EQ(Wall_FaceAngle(RockType::Shale, 0.15f), 35.0f);
    EXPECT_GE(Wall_FaceAngle(RockType::Soft, 0.1f), 50.0f);
    EXPECT_LE(Wall_FaceAngle(RockType::Soft, 0.1f), 60.0f);
    for (float h = 0.25f; h < 1.0f; h += 0.001f) // continuous in hardness
        EXPECT_NEAR(Wall_FaceAngle(RockType::Sandstone, h), Wall_FaceAngle(RockType::Sandstone, h + 0.001f), 0.2f) << h;
}

TEST(WallProfile, TalusAtTheFoot) {
    const WallProfile with = Wall_Build(kMade + 1, 1, 112.0f, 40.0f, 1.0f); // a sandstone face alone
    EXPECT_NEAR(AngleBetween(with, 1.0f, 7.0f), kWallTalusDeg, 0.1f);
    EXPECT_GT(AngleBetween(with, 8.5f, 11.0f), 75.0f);
    const WallProfile none = Wall_Build(kMade + 1, 1, 112.0f, 40.0f, 0.0f);
    EXPECT_GT(AngleBetween(none, 1.0f, 7.0f), 75.0f);
    for (float x = 0.0f; x < 30.0f; x += 0.1f) EXPECT_LE(Wall_HeightAt(with, x), Wall_HeightAt(none, x) + 1e-3f) << "set back, " << x;
}

TEST(WallProfile, ContinuousMonotoneAndNeverAboveTheUncutGround) {
    const float steepest = std::tan(87.0f * kDeg);
    for (const float talus : { 0.0f, 0.5f, 1.0f }) {
        const WallProfile p = Wall_Build(kMade, kMadeN, 100.0f, 45.0f, talus);
        EXPECT_EQ(Wall_HeightAt(p, -5.0f), 0.0f);
        float last = 0.0f;
        for (int i = 0; i <= 12000; ++i) {
            const float x = 0.01f * (float)i, y = Wall_HeightAt(p, x);
            ASSERT_GE(y, last - 1e-4f) << x;
            ASSERT_LE(y - last, steepest * 0.01f + 1e-3f) << x;
            last = y;
            for (const float h : { 90.0f, 100.0f, 117.0f, 150.0f, 400.0f }) {
                const float cut = Wall_Cut(p, h, 100.0f, x);
                ASSERT_GE(cut, 0.0f);
                ASSERT_GE(h - cut, std::min(h, 100.0f) - 1e-4f) << "below the floor";
                ASSERT_LE(h - cut, h);
            }
        }
        EXPECT_GT(last, 56.0f) << "the top face goes on past the list";
    }
}

// Neighbouring columns differ by a little in floor height and wall height: the wall must not jump. A ledge's edge or an
// apron's head crossing a bed top moves the face a little, never at once.
TEST(WallProfile, ContinuousInFloorAndHeight) {
    for (int i = 0; i < 4000; ++i) {
        const float d = 0.01f * (float)i;
        const WallProfile a = Wall_Build(kMade, kMadeN, 100.0f + d, 20.0f + d, 0.7f);
        const WallProfile b = Wall_Build(kMade, kMadeN, 100.01f + d, 20.01f + d, 0.7f);
        for (float x = 0.5f; x < 60.0f; x += 0.73f)
            ASSERT_NEAR(Wall_HeightAt(a, x), Wall_HeightAt(b, x), 0.4f) << "floor " << 100.0f + d << " x " << x;
    }
}

TEST(WallProfile, JointsStepTheFootThreeToEightMetres) {
    const float R = 60000.0f;
    const Vector3 up = Vector3Normalize({ 0.6f, 0.5f, 0.62f }), side = Vector3Normalize(Vector3CrossProduct(up, { 0, 1, 0 }));
    for (const float height : { 3.0f, 15.0f, 40.0f, 120.0f }) {
        float lo = 1e9f, hi = -1e9f, last = 0.0f;
        for (int i = 0; i < 40000; ++i) {
            const Vector3 s = Vector3Scale(Vector3Normalize(Vector3Add(up, Vector3Scale(side, 0.05f * (float)i / R))), R);
            const float o = Wall_JointOffset(s, height, 42u);
            lo = std::min(lo, o); hi = std::max(hi, o);
            if (i) ASSERT_LT(std::fabs(o - last), 1.0f) << "a jump at " << 0.05f * (float)i;
            last = o;
        }
        const float amp = height < 4.0f ? 0.0f : std::clamp(0.2f * height, 3.0f, 8.0f);
        EXPECT_GE(lo, 0.0f);
        EXPECT_LE(hi, amp);
        EXPECT_GE(hi - lo, 0.6f * amp) << height;
    }
}

TEST(WallProfile, BedsFromTodaysColumnReachTheRimInOrder) {
    std::vector<WallBed> beds(64);
    for (int province = 0; province < 4; ++province) {
        RockColumn c;
        c.province = (uint8_t)province;
        for (int k = 0; k < 200; ++k) {
            const float floorY = -50.0f + 3.7f * (float)k, hScale = 1.3f;
            const int n = Wall_Beds(c, floorY, floorY + 170.0f, hScale, 42u, beds.data(), (int)beds.size());
            ASSERT_GT(n, 0);
            ASSERT_LT(n, (int)beds.size());
            ASSERT_GE(beds[n - 1].top, floorY + 170.0f - 0.01f);
            float last = floorY;
            for (int i = 0; i < n; ++i) {
                ASSERT_GT(beds[i].top, last) << province << " " << floorY;
                const float mid = 0.5f * (last + beds[i].top) / hScale;
                // (the first bed is cut off by the floor, so its visible middle is not its own)
                if (i > 0 && beds[i].top - last > 0.5f) ASSERT_EQ((int)beds[i].rock, (int)Strata_RockAt(c, mid, 42u)) << province << " " << mid;
                ASSERT_EQ(beds[i].hardness, Strata_Hardness(beds[i].rock));
                last = beds[i].top;
            }
        }
    }
}
#endif
