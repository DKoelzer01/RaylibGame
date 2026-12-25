#include "wallprofile.h"
#include "detmath.h"
#include <raymath.h>
#include <algorithm>
#include <cassert>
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
WallFace FaceOf(const WallBed* beds, int count, int i) {
    const float soft = std::clamp(beds[i].soft, 0.0f, 1.0f);
    const float hardDeg = Wall_FaceAngle(beds[i].rock, beds[i].hardness);
    const float deg = hardDeg + (Wall_FaceAngle(RockType::Soft, Strata_Hardness(RockType::Soft)) - hardDeg) * soft;
    // A narrow ledge on a cemented cap. Granite has few beds and big joints: its stacked beds make one face, and a
    // ledge only where other rock follows. The width grows with the bed's visible part, so it never appears at once.
    const bool stacked = beds[i].rock == RockType::Granite && i + 1 < count && beds[i + 1].rock == RockType::Granite;
    const float ledge = Cliffing(beds[i].rock) ? (1.0f - soft) * Ramp(0.4f, 0.5f, beds[i].hardness) : 0.0f;
    return { det::Tanf(deg * kDeg), !stacked && !beds[i].joined && i + 1 < count ? ledge : 0.0f };
}
constexpr int kSet = 4;          // Strata_BedAt's sets of beds: a set's base and total thickness ignore the hard flags
constexpr int kShareWindow = 12; // of 255: hardShare is averaged over this much either side (GUESS)

int SetOf(int32_t index) { return index >= 0 ? index / kSet : -((-index - 1) / kSet) - 1; }

// How far past a bed boundary to probe (strata units): several float steps at any height.
float Past(float h) { return 0.01f + 2e-6f * std::fabs(h); }

// One set of beds as a column with one hardShare has it.
struct SetBeds {
    float top[kSet];        // strata height units
    float split[kSet];      // the share of the bed, from its base, that is `foot`
    RockType foot[kSet], upper[kSet];
    int hard = 0;           // bit k: bed k is a resistant one
};

SetBeds ReadSet(const StrataColumn& c, int set, float base, unsigned int seed) {
    SetBeds s;
    float h = base + Past(base), below = base;
    int next = 0;
    while (next < kSet) {
        const StrataBed b = Strata_BedAt(c, h, seed);
        const int k = b.index - set * kSet;
        if (SetOf(b.index) != set || k < next) break;
        const float top = std::max(h + Past(h), h + (1.0f - b.frac) * b.thick);
        for (; next < k; ++next) { s.top[next] = below; s.split[next] = 0.0f; s.foot[next] = s.upper[next] = RockType::Soft; }
        const auto rock = [&](float f) { return Strata_RockAt(c, below + f * (top - below), seed); };
        s.top[k] = top;
        s.split[k] = 0.0f;
        s.foot[k] = rock(0.02f);
        s.upper[k] = rock(0.7f);
        if (s.foot[k] != s.upper[k]) { // a band at the foot (marble): find where it ends
            float lo = 0.02f, hi = 0.7f;
            for (int i = 0; i < 12; ++i) { const float m = 0.5f * (lo + hi); (rock(m) == s.foot[k] ? lo : hi) = m; }
            s.split[k] = hi;
        }
        if (b.hard) s.hard |= 1 << k;
        below = top;
        h = top + Past(top);
        next = k + 1;
    }
    for (; next < kSet; ++next) { s.top[next] = below; s.split[next] = 0.0f; s.foot[next] = s.upper[next] = RockType::Soft; }
    return s;
}

// The set averaged over a range of hardShare.
struct SetMix {
    float top[kSet] = {}, soft[kSet] = {}, split[kSet] = {};
    RockType foot[kSet] = { RockType::Soft, RockType::Soft, RockType::Soft, RockType::Soft };
    RockType upper[kSet] = { RockType::Soft, RockType::Soft, RockType::Soft, RockType::Soft };
    void add(const SetBeds& s, float w) {
        for (int k = 0; k < kSet; ++k) {
            top[k] += w * s.top[k];
            if (s.upper[k] == RockType::Soft) { soft[k] += w; continue; }
            foot[k] = s.foot[k]; upper[k] = s.upper[k]; split[k] = s.split[k];
        }
    }
};

// Adds hardShare lo..hi (a, b: the set at both ends). Beds only turn resistant as the share grows, so equal flags at the
// ends mean one set all the way between.
void Mix(StrataColumn& c, int set, float base, unsigned int seed, int lo, int hi, const SetBeds& a, const SetBeds& b, float per, SetMix& out) {
    if (a.hard == b.hard) { out.add(a, per * (float)(hi - lo + 1)); return; }
    if (hi - lo == 1) { out.add(a, per); out.add(b, per); return; }
    const int m = (lo + hi) / 2;
    c.hardShare = (uint8_t)m;
    const SetBeds l = ReadSet(c, set, base, seed);
    c.hardShare = (uint8_t)(m + 1);
    const SetBeds r = ReadSet(c, set, base, seed);
    Mix(c, set, base, seed, lo, m, a, l, per, out);
    Mix(c, set, base, seed, m + 1, hi, r, b, per, out);
}
} // namespace

int Wall_Beds(const RockColumn& c, float floorY, float topY, float hScale, unsigned int seed, WallBed* out, int cap) {
    const float scale = hScale > 0.0f ? hScale : 1.0f;
    const float end = topY / scale;
    float h = floorY / scale;
    int n = 0;
    if (cap <= 0) return 0;
    if (c.seq) { // rock sequences: whole members, the rock at the member's middle (interbeds are not listed)
        while (n < cap) {
            const StrataBed b = Strata_BedAt(c, h, seed);
            const float top = std::max(h + 0.01f, h + (1.0f - b.frac) * b.thick);
            const float mid = top - 0.5f * std::max(b.thick, 0.01f);
            out[n++] = { Strata_RockAt(c, mid, seed), top * scale, Strata_HardnessAt(c, mid, seed) };
            if (top >= end) return n;
            h = top + Past(top);
        }
    } else {
        // Down to the base of the floor's set, then up set by set.
        StrataBed b = Strata_BedAt(c, h, seed);
        const int first = SetOf(b.index);
        float base = h - b.frac * b.thick;
        for (int i = 1; i < kSet; ++i) {
            const float under = base - Past(base);
            b = Strata_BedAt(c, under, seed);
            if (SetOf(b.index) != first) break;
            base = under - b.frac * b.thick;
        }
        const int lo = std::max(0, c.hardShare - kShareWindow), hi = std::min(255, c.hardShare + kShareWindow);
        StrataColumn v = c;
        float below = floorY;
        for (int set = first; n < cap; ++set) {
            v.hardShare = (uint8_t)lo;
            const SetBeds a = ReadSet(v, set, base, seed);
            v.hardShare = (uint8_t)hi;
            const SetBeds z = ReadSet(v, set, base, seed);
            SetMix m;
            Mix(v, set, base, seed, lo, hi, a, z, 1.0f / (float)(hi - lo + 1), m);
            float bedBase = base;
            for (int k = 0; k < kSet && n < cap; ++k) {
                const float top = m.top[k];
                const bool never = m.upper[k] == RockType::Soft; // soft at every share: nothing to blend
                const float soft = never ? 0.0f : m.soft[k];
                const float split = (bedBase + m.split[k] * (top - bedBase)) * scale;
                bedBase = top;
                if (top * scale <= below + 0.01f) continue; // under the floor, or pinched out
                if (m.split[k] > 0.0f && split > below + 0.01f && n + 1 < cap) {
                    out[n++] = { m.foot[k], split, Strata_Hardness(m.foot[k]), soft, true };
                }
                out[n++] = { m.upper[k], top * scale, Strata_Hardness(m.upper[k]), soft };
                below = top * scale;
                if (top >= end) return n;
            }
            if (bedBase <= base) break; // (a set thinner than the probe: not with the strata's 40 m layers)
            base = bedBase;
        }
    }
    if (n == 0) out[n++] = { Strata_RockAt(c, h, seed), topY, Strata_HardnessAt(c, h, seed) };
    out[n - 1].top = std::max(out[n - 1].top, topY); // a full list still reaches topY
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
        const WallFace f = FaceOf(beds, count, i);
        slope = f.slope;
        const float rise = (beds[i].top - floorY) - y;
        if (rise <= 0.0f) continue; // under the apron or the floor
        push(x + rise / slope, beds[i].top - floorY);
        if (f.ledge > 0.0f) push(x + f.ledge * std::min(2.0f, 0.25f * rise), y);
    }
    p.topSlope = slope;
    p.top = count > 0 ? std::max(0.0f, beds[count - 1].top - floorY) : 0.0f;
    return p;
}

void Wall_Faces(const WallBed* beds, int count, WallFace* out) {
    for (int i = 0; i < count; ++i) out[i] = FaceOf(beds, count, i);
}

float Wall_RiseAt(const WallBed* beds, const WallFace* faces, int count, float floorY, float height, float talus, float q, float over) {
    if (q <= 0.0f) return std::min(0.0f, over);
    static const float apronSlope = det::Tanf(kWallTalusDeg * kDeg), apronRun = Cot(kWallTalusDeg);
    float x = 0.0f, y = std::clamp(talus, 0.0f, 1.0f) * std::clamp(0.2f * height, 0.0f, 10.0f), slope = apronSlope;
    if (y > 0.0f) {
        x = y * apronRun;
        if (q <= x) return std::min(y * q / x, over);
    }
    for (int i = 0; i < count && y < over; ++i) {
        slope = faces[i].slope;
        const float rise = (beds[i].top - floorY) - y;
        if (rise <= 0.0f) continue;
        const float next = x + rise / slope;
        if (q <= next) return std::min(y + rise * (q - x) / (next - x), over);
        x = next;
        y = beds[i].top - floorY;
        if (faces[i].ledge > 0.0f) {
            x += faces[i].ledge * std::min(2.0f, 0.25f * rise);
            if (q <= x) return std::min(y, over);
        }
    }
    return std::min(y + (q - x) * slope, over);
}

float Wall_HeightAt(const WallProfile& p, float x) {
    if (p.n == 0 || x <= 0.0f) return 0.0f;
    if (x >= p.x[p.n - 1]) return p.y[p.n - 1] + (x - p.x[p.n - 1]) * p.topSlope;
    const int i = (int)(std::upper_bound(p.x, p.x + p.n, x) - p.x); // the first point past x: 1..n-1
    const float w = p.x[i] - p.x[i - 1];
    return p.y[i - 1] + (p.y[i] - p.y[i - 1]) * (w > 0.0f ? (x - p.x[i - 1]) / w : 1.0f);
}

float Wall_Cut(const WallProfile& p, float h, float floorY, float x) {
    assert(h <= floorY + p.top + 0.05f && "the beds must reach the ground: Wall_Beds' topY");
    return std::max(0.0f, h - (floorY + Wall_HeightAt(p, x)));
}

float Wall_JointAmp(float height) { return std::clamp(0.2f * height, 3.0f, 8.0f) * Ramp(4.0f, 10.0f, height); }

float Wall_JointOffset(Vector3 s, float height, unsigned int seed) {
    const float amp = Wall_JointAmp(height);
    return amp > 0.0f ? amp * Wall_JointBlock(s, seed) : 0.0f;
}

float Wall_JointBlock(Vector3 s, unsigned int seed) {
    const float len = Vector3Length(s);
    if (len < 1.0f) return 0.0f;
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
    return best;
}

WallValley Wall_Valley(float floorY, float rim, float depth, float floorShare, float half, float bankReach) {
    const float bank = 1.05f * half + 3.0f; // the water and its low bank (valleyDetail's floor)
    WallValley v;
    v.floorY = floorY;
    v.floorEdge = std::max(floorShare * rim, half + bankReach);
    v.depth = std::clamp(0.5f * (kWallReach - v.floorEdge), 0.0f, std::max(0.0f, depth));
    v.reach = std::min(kWallReach, std::max(rim, v.floorEdge + 2.0f * v.depth));
    v.talus = std::clamp((floorShare * rim - bank) / 10.0f, 0.0f, 1.0f); // none where the river runs against the wall
    return v;
}

WallValley Wall_Pool(float floorY, float poolR, float depth, float bankReach) {
    WallValley v;
    v.floorY = floorY;
    v.floorEdge = poolR + bankReach;
    v.depth = std::clamp(0.5f * (kWallReach - v.floorEdge), 0.0f, std::max(0.0f, depth));
    v.reach = v.floorEdge + 2.0f * v.depth;
    v.talus = 0.0f;
    return v;
}

int Wall_Taps(Vector3 s, WallTap (&out)[8]) {
    const float at[3] = { s.x, s.y, s.z };
    int cell[3], other[3];
    float w[3]; // the neighbour's weight on each axis
    for (int a = 0; a < 3; ++a) {
        cell[a] = (int)floorf(at[a] / kWallCell);
        const float u = at[a] - (float)cell[a] * kWallCell;
        const bool low = u < 0.5f * kWallCell;
        other[a] = cell[a] + (low ? -1 : 1);
        w[a] = 0.5f * std::clamp(1.0f - (low ? u : kWallCell - u) / kWallBlend, 0.0f, 1.0f);
    }
    int n = 0;
    for (int k = 0; k < 8; ++k) {
        WallTap t{ cell[0], cell[1], cell[2], 1.0f };
        t.w *= (k & 1) ? w[0] : 1.0f - w[0];
        t.w *= (k & 2) ? w[1] : 1.0f - w[1];
        t.w *= (k & 4) ? w[2] : 1.0f - w[2];
        if (t.w <= 0.0f) continue;
        if (k & 1) t.x = other[0];
        if (k & 2) t.y = other[1];
        if (k & 4) t.z = other[2];
        out[n++] = t;
    }
    return n;
}

float Wall_CapAt(const WallValley& v, float dist) {
    if (dist >= v.reach || v.depth <= 0.0f) return 0.0f;
    const float t = std::clamp((dist - v.floorEdge) / std::max(v.reach - v.floorEdge, 1.0f), 0.0f, 1.0f);
    return v.depth * (1.0f - t * t * (3.0f - 2.0f * t));
}

float Wall_ValleyCut(const WallValley& v, const WallBed* beds, const WallFace* faces, int count, float h, float dist, float joint) {
    const float over = h - v.floorY, cap = std::min(over, Wall_CapAt(v, dist));
    if (cap <= 0.0f) return 0.0f;
    const float height = std::min(over, v.depth);
    const float x = dist - v.floorEdge - Wall_JointAmp(height) * joint;
    if (x <= 0.0f) return cap;
    return std::clamp(over - Wall_RiseAt(beds, faces, count, v.floorY, height, v.talus, x, over), 0.0f, cap);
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
            for (const float h : { 90.0f, 100.0f, 117.0f, 150.0f, 156.0f }) {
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

// Columns without caprock keep their bed tops whatever turns hard, so the list can be held against the column itself.
TEST(WallProfile, BedsFromTodaysColumnHoldEveryRockBand) {
    std::vector<WallBed> beds(128);
    int marble = 0;
    for (int province = 0; province < 4; ++province) {
        RockColumn c;
        c.province = (uint8_t)province;
        for (int k = 0; k < 800; ++k) { // floors over 7.4 km of height, four seeds
            const float floorY = -50.0f + 37.0f * (float)(k % 200), hScale = 1.3f;
            const unsigned int seed = 42u + (unsigned int)(k / 200);
            const int n = Wall_Beds(c, floorY, floorY + 170.0f, hScale, seed, beds.data(), (int)beds.size());
            ASSERT_GT(n, 0);
            ASSERT_LT(n, (int)beds.size());
            ASSERT_GE(beds[n - 1].top, floorY + 170.0f - 0.01f);
            float last = floorY;
            for (int i = 0; i < n; ++i) {
                ASSERT_GT(beds[i].top, last) << province << " " << floorY;
                ASSERT_EQ(beds[i].hardness, Strata_Hardness(beds[i].rock));
                for (float y = last + 0.1f; y < beds[i].top - 0.1f; y += 0.5f) {
                    const RockType r = Strata_RockAt(c, y / hScale, seed);
                    marble += r == RockType::Marble;
                    if (r != RockType::Soft) {
                        ASSERT_EQ((int)beds[i].rock, (int)r) << province << " " << y;
                        ASSERT_LT(beds[i].soft, 0.5f);
                    } else {
                        ASSERT_TRUE(beds[i].rock == RockType::Soft || beds[i].soft > 0.5f) << province << " " << y;
                    }
                }
                last = beds[i].top;
            }
        }
    }
    EXPECT_GT(marble, 0) << "the columns tried have marble bands";
}

// m out from the floor edge where the wall reaches y.
static float XAt(const WallProfile& p, float y) {
    float lo = 0.0f, hi = 1000.0f;
    for (int i = 0; i < 40; ++i) { const float m = 0.5f * (lo + hi); (Wall_HeightAt(p, m) < y ? lo : hi) = m; }
    return hi;
}

// Neighbouring columns differ by one step of hardShare, which turns beds from soft to resistant: the wall moves a little.
TEST(WallProfile, BedsTurningHardMoveTheWallALittle) {
    std::vector<WallBed> beds(128);
    for (const float caprock : { 0.0f, 0.6f }) {
        float widest = 0.0f;
        for (const int province : { 0, 2 }) {
            for (int k = 0; k < 6; ++k) {
                RockColumn c;
                c.province = (uint8_t)province;
                c.caprock = caprock;
                const float floorY = 100.0f + 170.0f * (float)k;
                std::vector<float> lo(9, 1e9f), hi(9, -1e9f), last(9, 0.0f);
                for (int share = 80; share <= 220; ++share) {
                    c.hardShare = (uint8_t)share;
                    const int n = Wall_Beds(c, floorY, floorY + 45.0f, 1.0f, 42u, beds.data(), (int)beds.size());
                    const WallProfile p = Wall_Build(beds.data(), n, floorY, 45.0f, 0.0f);
                    for (int i = 0; i < 9; ++i) {
                        const float x = XAt(p, 4.3f + 5.0f * (float)i);
                        if (share > 80) ASSERT_LT(std::fabs(x - last[i]), 4.0f) << province << " " << floorY << " share " << share << " y " << 4.3f + 5.0f * i;
                        last[i] = x;
                        lo[i] = std::min(lo[i], x); hi[i] = std::max(hi[i], x);
                    }
                }
                for (int i = 0; i < 9; ++i) widest = std::max(widest, hi[i] - lo[i]);
            }
        }
        EXPECT_GT(widest, 8.0f) << "the columns tried do change their walls";
    }
}

// The walk up the beds gives the polyline's own heights.
TEST(WallProfile, RiseAtIsTheProfilesHeight) {
    WallFace faces[kMadeN];
    Wall_Faces(kMade, kMadeN, faces);
    for (const float floorY : { 90.0f, 100.0f, 117.3f, 150.0f }) {
        for (const float talus : { 0.0f, 0.6f, 1.0f }) {
            for (const float height : { 3.0f, 25.0f, 70.0f }) {
                const WallProfile p = Wall_Build(kMade, kMadeN, floorY, height, talus);
                for (float x = 0.0f; x < 80.0f; x += 0.173f)
                    for (const float over : { 2.0f, 18.0f, 400.0f })
                        ASSERT_NEAR(Wall_RiseAt(kMade, faces, kMadeN, floorY, height, talus, x, over), std::min(Wall_HeightAt(p, x), over), 0.01f)
                            << floorY << " " << talus << " " << height << " x " << x << " over " << over;
            }
        }
    }
}

// The cap ends the profile without a step: on ground far above the valley the cut falls to nothing at 0.75 m per m or less,
// and it never passes today's depth cap, the reach or the floor.
TEST(WallProfile, TheCapEndsTheWallWithoutAStep) {
    WallFace faces[kMadeN];
    Wall_Faces(kMade, kMadeN, faces);
    for (const float rim : { 30.0f, 80.0f, 170.0f }) {
        for (const float depth : { 0.0f, 27.0f, 60.0f, 130.0f }) {
            for (const float wet : { 1.0f, 20.0f, 60.0f, 180.0f }) {
                const WallValley v = Wall_Valley(100.0f, rim, depth, 0.26f, wet, 15.0f);
                ASSERT_LE(v.depth, depth);
                ASSERT_LE(v.reach, kWallReach);
                ASSERT_EQ(Wall_CapAt(v, v.reach), 0.0f);
                for (const float h : { 101.0f, 140.0f, 250.0f }) { // (uncut ground level: the cut alone makes the slope)
                    float lastCap = Wall_CapAt(v, 0.0f);
                    for (float d = 0.1f; d < 180.0f; d += 0.1f) {
                        const float cap = Wall_CapAt(v, d);
                        ASSERT_LE(cap, lastCap + 1e-4f);
                        ASSERT_LE(lastCap - cap, 0.076f) << "rim " << rim << " depth " << depth << " wet " << wet << " at " << d;
                        lastCap = cap;
                        const float cut = Wall_ValleyCut(v, kMade, faces, kMadeN, h, d, 0.5f);
                        ASSERT_GE(cut, 0.0f);
                        ASSERT_LE(cut, cap);
                        ASSERT_GE(h - cut, v.floorY - 1e-4f);
                    }
                }
                // Across the cap's edge itself.
                EXPECT_LT(Wall_ValleyCut(v, kMade, faces, kMadeN, 250.0f, v.reach - 0.1f, 0.5f), 0.01f);
                EXPECT_EQ(Wall_ValleyCut(v, kMade, faces, kMadeN, 250.0f, v.reach + 0.1f, 0.5f), 0.0f);
            }
        }
    }
}

// Ground just over the floor near the water is cut flat to it; the wall beyond stands on the floor edge.
TEST(WallProfile, ValleyFloorIsFlatAndTheWallStandsBeyondIt) {
    WallFace face;
    Wall_Faces(kMade + 1, 1, &face);
    const WallValley v = Wall_Valley(112.0f, 80.0f, 40.0f, 0.26f, 5.0f, 15.0f);
    for (float d = 0.0f; d <= v.floorEdge; d += 0.5f) EXPECT_EQ(Wall_ValleyCut(v, kMade + 1, &face, 1, 130.0f, d, 0.0f), 18.0f) << d;
    EXPECT_EQ(Wall_ValleyCut(v, kMade + 1, &face, 1, 112.0f, 0.0f, 0.0f), 0.0f) << "nothing below the floor";
    EXPECT_EQ(Wall_ValleyCut(v, kMade + 1, &face, 1, 130.0f, v.floorEdge + 40.0f, 0.0f), 0.0f) << "a hard wall is up by then";
    EXPECT_GT(Wall_ValleyCut(v, kMade + 1, &face, 1, 130.0f, v.floorEdge + 2.0f, 0.0f), 0.0f);
}

// The floor runs past the channel's carve, and the plunge pool's round floor meets the valley without a step: walked at
// 0.1 m across the pool's edge and its carve's edge, the cut changes no faster than a face of these beds stands.
TEST(WallProfile, PoolEdgeAndCarveEdgeHaveNoStep) {
    WallFace faces[kMadeN];
    Wall_Faces(kMade, kMadeN, faces);
    const float half = 13.8f, poolR = 25.0f, reach = 15.0f;
    const WallValley v = Wall_Valley(100.0f, 116.0f, 48.0f, 0.15f, half, reach), pool = Wall_Pool(100.0f, poolR, 48.0f, reach);
    ASSERT_GE(v.floorEdge, half + reach);
    float steepest = 0.0f;
    for (int i = 0; i < kMadeN; ++i) steepest = std::max(steepest, faces[i].slope);
    const float h = 143.0f;
    EXPECT_EQ(Wall_ValleyCut(pool, kMade, faces, kMadeN, h, poolR + reach, 0.0f), h - 100.0f) << "cut to the floor out to the carve's edge";
    float last = -1.0f;
    for (float d = 0.0f; d < 160.0f; d += 0.1f) { // out from the pool's centre, the river's line 6 m to the side
        const float cut = std::max(Wall_ValleyCut(v, kMade, faces, kMadeN, h, d + 6.0f, 0.0f), Wall_ValleyCut(pool, kMade, faces, kMadeN, h, d, 0.0f));
        if (last >= 0.0f) { ASSERT_LE(std::fabs(cut - last), steepest * 0.1f + 0.08f) << "at " << d; }
        last = cut;
    }
}

TEST(WallProfile, TapsBlendAcrossCellFaces) {
    WallTap t[8];
    const auto value = [&](float x) { // a value that differs from cell to cell, blended
        const int n = Wall_Taps({ x, 8.0f, 8.0f }, t);
        float sum = 0.0f, weight = 0.0f;
        for (int i = 0; i < n; ++i) { sum += t[i].w * (float)((t[i].x * 7919) % 13); weight += t[i].w; }
        EXPECT_NEAR(weight, 1.0f, 1e-5f);
        return sum;
    };
    EXPECT_EQ(Wall_Taps({ 8.0f, 8.0f, 8.0f }, t), 1);
    EXPECT_EQ(Wall_Taps({ 0.0f, 0.0f, 0.0f }, t), 8);
    float last = value(-64.0f);
    for (float x = -63.99f; x < 64.0f; x += 0.01f) {
        const float now = value(x);
        ASSERT_LE(std::fabs(now - last), 13.0f * 0.01f / (2.0f * kWallBlend) + 1e-4f) << "at " << x;
        last = now;
    }
}

// Where the list ends must not matter for ground under its top.
TEST(WallProfile, CutDoesNotDependOnWhereTheBedListEnds) {
    std::vector<WallBed> all(128), some(128);
    for (int province = 0; province < 4; ++province) {
        RockColumn c;
        c.province = (uint8_t)province;
        c.caprock = 0.5f;
        const float floorY = 63.0f;
        const int na = Wall_Beds(c, floorY, floorY + 250.0f, 1.3f, 42u, all.data(), (int)all.size());
        const WallProfile full = Wall_Build(all.data(), na, floorY, 45.0f, 0.5f);
        for (float t = 3.0f; t < 150.0f; t += 2.3f) {
            const int n = Wall_Beds(c, floorY, floorY + t, 1.3f, 42u, some.data(), (int)some.size());
            const WallProfile p = Wall_Build(some.data(), n, floorY, 45.0f, 0.5f);
            ASSERT_GE(p.top, t - 0.01f);
            for (float x = 0.0f; x < 90.0f; x += 0.61f)
                for (const float h : { floorY + 0.5f * t, floorY + t })
                    ASSERT_NEAR(Wall_Cut(p, h, floorY, x), Wall_Cut(full, h, floorY, x), 0.01f) << province << " t " << t << " x " << x;
        }
    }
    RockColumn c;
    const int n = Wall_Beds(c, 0.0f, 5000.0f, 1.0f, 42u, some.data(), 3);
    EXPECT_EQ(n, 3);
    EXPECT_GE(some[2].top, 5000.0f) << "a full list still reaches topY";
}
#endif
