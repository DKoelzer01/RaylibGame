// (#6033) The splat falls' motion rule, CPU and pure. See splatfall.h.
#include "splatfall.h"

#include <algorithm>
#include <cmath>

namespace splatfall {

static_assert(sizeof(Point) == 64, "std430 layout of splatfall.comp / splatfall.vs");

float Field::Sample(float x, float y, float z, float nrm[3]) const {
    nrm[0] = nrm[1] = nrm[2] = 0;
    const float gx = (x - x0) / cellM, gy = (y - y0) / cellM, gz = (z - z0) / cellM;
    if (!(gx >= 0 && gy >= 0 && gz >= 0 && gx < nx - 1 && gy < ny - 1 && gz < nz - 1)) return kFarM;
    const int i = (int)gx, j = (int)gy, k = (int)gz;
    const float fx = gx - i, fy = gy - j, fz = gz - k;
    const auto at = [&](int a, int b, int c) { return sd[(size_t)((k + c) * ny + j + b) * nx + i + a]; };
    const float c000 = at(0, 0, 0), c100 = at(1, 0, 0), c010 = at(0, 1, 0), c110 = at(1, 1, 0);
    const float c001 = at(0, 0, 1), c101 = at(1, 0, 1), c011 = at(0, 1, 1), c111 = at(1, 1, 1);
    const auto mix = [](float a, float b, float t) { return a + (b - a) * t; };
    const float d = mix(mix(mix(c000, c100, fx), mix(c010, c110, fx), fy), mix(mix(c001, c101, fx), mix(c011, c111, fx), fy), fz);
    const float dx = mix(mix(c100 - c000, c110 - c010, fy), mix(c101 - c001, c111 - c011, fy), fz);
    const float dy = mix(mix(c010 - c000, c110 - c100, fx), mix(c011 - c001, c111 - c101, fx), fz);
    const float dz = mix(mix(c001 - c000, c101 - c100, fx), mix(c011 - c010, c111 - c110, fx), fy);
    const float len = std::sqrt(dx * dx + dy * dy + dz * dz);
    if (len > 1e-6f) { nrm[0] = dx / len; nrm[1] = dy / len; nrm[2] = dz / len; }
    return d;
}

Field BuildField(float x0, float y0, float z0, int nx, int ny, int nz, float cellM,
                 const std::function<float(float, float, float)>& excess) {
    Field f;
    f.nx = nx; f.ny = ny; f.nz = nz; f.x0 = x0; f.y0 = y0; f.z0 = z0; f.cellM = cellM;
    std::vector<float> e((size_t)nx * ny * nz);
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) e[(size_t)(k * ny + j) * nx + i] = excess(x0 + i * cellM, y0 + j * cellM, z0 + k * cellM);
    f.sd.resize(e.size());
    const int size[3] = { nx, ny, nz };
    const size_t stride[3] = { 1, (size_t)nx, (size_t)nx * ny };
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const size_t q = (size_t)(k * ny + j) * nx + i;
                const int at[3] = { i, j, k };
                float g2 = 0;
                for (int a = 0; a < 3; ++a) {
                    const size_t lo = at[a] > 0 ? q - stride[a] : q, hi = at[a] + 1 < size[a] ? q + stride[a] : q;
                    const float g = hi > lo ? (e[hi] - e[lo]) / ((hi - lo) / stride[a] * cellM) : 0.0f;
                    g2 += g * g;
                }
                const float grad = std::sqrt(g2);
                const float d = grad > 1e-4f ? -e[q] / grad : (e[q] > 0 ? -kFarM : kFarM);
                f.sd[q] = std::clamp(d, -kFarM, kFarM);
            }
    return f;
}

void Step(Point& p, const Field& f, float dt) {
    if (p.age < 0) return;
    float n[3];
    float d = f.Sample(p.px, p.py, p.pz, n);
    // Standing on something (a ledge's top just below): that holds the water, not the face behind it, so a corner lets go.
    if (float below[3]; f.Sample(p.px, p.py, p.pz - kWetM, below) < kSkinM && below[2] > 0.7f) std::copy(below, below + 3, n);
    const float h = std::max(p.filmM, kMinFilmM);
    const bool spray = p.filmM < 0; // thrown up at the foot: no longer holds to anything
    const float w = spray ? 0.0f : std::clamp(1.0f - (d - kSkinM) / (kWetM - kSkinM), 0.0f, 1.0f);
    // Only where gravity would pull the water off: on rock facing up it lies anyway, and a pull there would pin it in a corner.
    const float steep = 1.0f - std::max(n[2], 0.0f);
    const float adhere = kAdhere / h * w * steep * steep;
    p.vx -= n[0] * adhere * dt;
    p.vy -= n[1] * adhere * dt;
    p.vz -= (kGravity + n[2] * adhere) * dt;
    // Friction on the rock pulls toward the river's push where it lies flat, toward rest where it stands.
    const float rate = w * std::min(kFriction / h, kMaxFrictionRate);
    if (rate > 0) {
        const float carry = p.lipSpeed * std::max(n[2], 0.0f);
        float t[3] = { p.outX * carry, p.outY * carry, 0 };
        const float tn = t[0] * n[0] + t[1] * n[1], vn = p.vx * n[0] + p.vy * n[1] + p.vz * n[2];
        const float keep = std::exp(-rate * dt);
        t[0] -= n[0] * tn; t[1] -= n[1] * tn; t[2] -= n[2] * tn;
        p.vx = n[0] * vn + t[0] + (p.vx - n[0] * vn - t[0]) * keep;
        p.vy = n[1] * vn + t[1] + (p.vy - n[1] * vn - t[1]) * keep;
        p.vz = n[2] * vn + t[2] + (p.vz - n[2] * vn - t[2]) * keep;
    }
    const float along = p.px * p.outX + p.py * p.outY - p.lipAlong;
    if (along < 0 && p.pz > p.lipZ - 0.5f) { // the river behind the lip pushes it on (at the lip's height: not under a ledge)
        const float v = p.vx * p.outX + p.vy * p.outY;
        p.vx += p.outX * (p.lipSpeed - v);
        p.vy += p.outY * (p.lipSpeed - v);
    }
    // Break-up: sideways, growing with metres fallen times speed.
    const float fallen = std::max(0.0f, p.lipZ - p.pz), speed = std::sqrt(p.vx * p.vx + p.vy * p.vy + p.vz * p.vz);
    const float side = kBreak * fallen * speed * std::sin(6.2831853f * (p.seed * 7.0f + p.age * (1.0f + 3.0f * p.seed))) * dt;
    p.vx += -p.outY * side;
    p.vy += p.outX * side;
    p.px += p.vx * dt;
    p.py += p.vy * dt;
    p.pz += p.vz * dt;
    d = f.Sample(p.px, p.py, p.pz, n);
    if (d < kSkinM) {
        const float push = kSkinM - d;
        p.px += n[0] * push; p.py += n[1] * push; p.pz += n[2] * push;
        const float vn = p.vx * n[0] + p.vy * n[1] + p.vz * n[2];
        if (vn < 0) { p.vx -= n[0] * vn; p.vy -= n[1] * vn; p.vz -= n[2] * vn; }
    }
    // Lying on a ledge: its edge is the next lip, and the reach counts from here.
    if (d < kSkinM && n[2] > 0.7f) p.lipAlong = std::max(p.lipAlong, p.px * p.outX + p.py * p.outY);
    const float over = p.px * p.outX + p.py * p.outY - p.lipAlong - kReachM;
    if (over > 0) {
        p.px -= p.outX * over;
        p.py -= p.outY * over;
        const float v = p.vx * p.outX + p.vy * p.outY;
        if (v > 0) { p.vx -= p.outX * v; p.vy -= p.outY * v; }
    }
    p.age += dt;
    if (p.pz < p.landZ && !spray && p.seed < kSprayShare && p.vz < -kSprayFromMs) { // some of a hard landing flies up
        const float hit = -p.vz, a = 6.2831853f * std::fmod(p.seed * 91.7f, 1.0f), out = 0.25f * hit * std::fmod(p.seed * 53.3f, 1.0f);
        p.filmM = -1;
        p.pz = p.landZ;
        p.vx = 0.3f * p.vx + std::cos(a) * out;
        p.vy = 0.3f * p.vy + std::sin(a) * out;
        p.vz = hit * (0.12f + 0.25f * std::fmod(p.seed * 37.1f, 1.0f));
    } else if (p.pz < p.landZ) p.age = -1;
    if (p.age > kMaxAgeS) p.age = -1;
}

float LipSpeed(float q) { return std::cbrt(kGravity * std::max(q, 0.0f)); }
float FilmM(float q) { return q > 0 ? q / LipSpeed(q) : 0.0f; }

float PointVolume(float totalM3s, int cap, float minM3) {
    constexpr float kLifeS = 1.5f; // GUESS: a point's mean life
    return std::max(minM3, totalM3s * kLifeS / std::max(cap, 1));
}

float PointRadius(float volumeM3) { return std::clamp(1.3f * std::cbrt(volumeM3), 0.02f, 0.18f); }

void LipShares(const float* lipHeight, int n, float filmM, float* cum) {
    float lowest = lipHeight[0];
    for (int k = 1; k < n; ++k) lowest = std::min(lowest, lipHeight[k]);
    const float level = lowest + std::max(filmM, 0.01f);
    float sum = 0;
    for (int k = 0; k < n; ++k) {
        const float over = std::max(0.0f, level - lipHeight[k]);
        sum += over * std::sqrt(over);
        cum[k] = sum;
    }
    for (int k = 0; k < n; ++k) cum[k] = sum > 0 ? cum[k] / sum : (float)(k + 1) / n;
}

float AlongFace(const float* cum, int n, float u) {
    int k = 0;
    while (k + 1 < n && u >= cum[k]) ++k;
    const float lo = k ? cum[k - 1] : 0.0f, span = cum[k] - lo;
    return (k + (span > 0 ? std::clamp((u - lo) / span, 0.0f, 1.0f) : 0.5f)) / n;
}

} // namespace splatfall

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

#include <fstream>
#include <iterator>
#include <string>

namespace {
using namespace splatfall;

// A cliff facing +x: rock below z = 6 with x < face(z), the river's bed on top, the lip at x = 0.
Field Cliff(float (*face)(float z)) {
    return BuildField(-1.0f, -1.0f, -0.5f, 17, 9, 33, 0.25f, [face](float x, float, float z) {
        return std::min(6.0f - z, face(z) - x); // positive inside both
    });
}
float Straight(float) { return 0.0f; }
float Ledge(float z) { return z < 3.0f && z > 2.5f ? 0.6f : 0.0f; }

Point Start(float q) {
    Point p;
    p.age = 0;
    p.px = -kBehindM; p.pz = 6.0f + kSkinM;
    p.outX = 1; p.lipZ = 6.0f; p.landZ = 0.0f;
    p.filmM = FilmM(q);
    p.lipSpeed = LipSpeed(q);
    p.vx = p.lipSpeed;
    return p;
}

struct Flight { float nearest = 1e9f, farthestX = -1e9f, deepest = 1e9f, atHalfX = -1e9f, seconds = 0; };
Flight Fly(Point p, const Field& f) {
    Flight r;
    float n[3];
    while (p.age >= 0 && r.seconds < 14.0f) {
        if (p.px > 0.1f && p.pz < 5.0f && p.pz > 1.0f) r.nearest = std::min(r.nearest, f.Sample(p.px, p.py, p.pz, n));
        r.deepest = std::min(r.deepest, f.Sample(p.px, p.py, p.pz, n));
        r.farthestX = std::max(r.farthestX, p.px);
        if (p.pz <= 3.0f && r.atHalfX < -1e8f) r.atHalfX = p.px;
        Step(p, f, kStepS);
        r.seconds += kStepS;
    }
    return r;
}
}

TEST(Splatfall, FieldIsTheSignedDistanceToTheRock) {
    const Field f = Cliff(Straight);
    float n[3];
    EXPECT_NEAR(f.Sample(0.2f, 0.0f, 3.0f, n), 0.2f, 0.02f);
    EXPECT_NEAR(n[0], 1.0f, 0.01f);
    EXPECT_NEAR(f.Sample(-0.2f, 0.0f, 3.0f, n), -0.2f, 0.02f);
    EXPECT_EQ(f.Sample(100.0f, 0.0f, 3.0f, n), kFarM);
}

TEST(Splatfall, ATrickleHoldsTheRockAndARiverLeavesIt) {
    const Field f = Cliff(Straight);
    const Flight trickle = Fly(Start(0.002f), f), river = Fly(Start(1.5f), f);
    EXPECT_LT(trickle.farthestX, 0.2f) << "a film turns over the lip and runs down the face";
    EXPECT_GT(river.atHalfX, 1.0f) << "fast thick water flies";
    EXPECT_GT(river.seconds, 0.5f);
}

TEST(Splatfall, ReachGrowsSmoothlyWithFlow) {
    const Field f = Cliff(Straight);
    float last = -1.0f;
    for (float q : { 0.002f, 0.01f, 0.05f, 0.2f, 0.6f, 1.5f }) {
        const float at = Fly(Start(q), f).atHalfX;
        EXPECT_GE(at, last - 0.02f) << q;
        last = at;
    }
}

TEST(Splatfall, NothingFliesPastTheLimitOrIntoTheRock) {
    for (auto face : { Straight, Ledge }) {
        const Field f = Cliff(face);
        for (float q : { 0.002f, 0.05f, 0.6f, 5.0f }) {
            const Flight r = Fly(Start(q), f);
            EXPECT_LE(r.farthestX, kReachM + (face == Ledge ? 0.7f : 0.0f) + 1e-3f) << q;
            EXPECT_GT(r.deepest, -0.06f) << q;
        }
    }
}

TEST(Splatfall, ATrickleRunsOverALedgeAndGetsDown) {
    const Flight r = Fly(Start(0.002f), Cliff(Ledge));
    EXPECT_GT(r.farthestX, 0.5f) << "out over the ledge";
    EXPECT_LT(r.seconds, kMaxAgeS) << "and not stuck on it";
}

TEST(Splatfall, LowFlowLeavesByTheNotchHighFlowByTheWholeLip) {
    const float lip[4] = { 0.10f, 0.0f, 0.12f, 0.15f };
    float cum[4];
    LipShares(lip, 4, 0.007f, cum);
    for (float u : { 0.01f, 0.5f, 0.99f }) {
        const float s = AlongFace(cum, 4, u);
        EXPECT_GE(s, 0.25f);
        EXPECT_LE(s, 0.5f);
    }
    LipShares(lip, 4, 0.6f, cum);
    EXPECT_GT(cum[0], 0.15f);
    EXPECT_GT(1.0f - cum[2], 0.15f);
    EXPECT_FLOAT_EQ(cum[3], 1.0f);
}

TEST(Splatfall, PointsGrowWithTheFlowWithoutASwitch) {
    EXPECT_FLOAT_EQ(PointVolume(0.01f, 32000, 5e-5f), 5e-5f);
    EXPECT_GT(PointVolume(19.5f, 32000, 5e-5f), 5e-4f);
    EXPECT_LE(PointRadius(PointVolume(19.5f, 6000, 2e-4f)), 0.18f);
}

TEST(Splatfall, TheShadersMirrorTheRule) {
    for (const char* path : { "resources/compute/splatfall.comp", "resources/splatfall.vs" }) {
        std::ifstream file(path);
        const std::string src(std::istreambuf_iterator<char>(file), {});
        EXPECT_NE(src.find("vec4 posAge; vec4 velFilm; vec4 face; vec4 lip;"), std::string::npos) << path << ": Point's layout";
        EXPECT_NE(src.find("binding = 26"), std::string::npos) << path;
    }
}
#endif // RAYLIBGAME_UNIT_TESTS
