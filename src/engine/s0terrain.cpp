#include "s0terrain.h"
#include "envflag.h"
#include "jobsystem.h"
#include "rivers.h"
#include "terraindeltas.h"
#include "voxel.h"
#include "world.h"

#include <raymath.h>
#include <algorithm>
#include <atomic>
#include <cmath>

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#endif

namespace s0terrain {
namespace {

// The box centre: census link 331417 (19.502417, 91.405640), 69 m west and 1 m north, so the fall's lip stands 16 m
// east of the middle with 48 m of river above it and 80 m of basin and outflow below.
constexpr float kCandLat = 19.502417f, kCandLon = 91.405640f, kShiftE = -69.0f, kShiftN = 1.0f;
constexpr float kLipX = 16.0f;                  // box m: the lip
constexpr float kBasinX = kLipX - kBasinR;      // the basin's middle: its waterline reaches the lip's foot
constexpr float kBankSlope = 0.5f;              // m up per m out of the shore: walkable
constexpr float kSourceX = 62.5f;               // box m: the source columns (one in from the east edge)
constexpr double kChannelShare = 0.25;          // m^3/s per m of river width, as a released reach is fed (fluid.cpp, #432)

struct Axes { Vector3 c, e, n; };
Axes CandAxes() {
    const float la = kCandLat * DEG2RAD, lo = kCandLon * DEG2RAD;
    const Vector3 c = { cosf(la) * cosf(lo), sinf(la), cosf(la) * sinf(lo) };
    const Vector3 e = Vector3Normalize(Vector3CrossProduct(c, { 0, 1, 0 }));
    return { c, e, Vector3CrossProduct(e, c) };
}
Axes BoxAxes(float radius) {
    const Axes a = CandAxes();
    const Vector3 c = Vector3Normalize(Vector3Add(a.c, Vector3Add(Vector3Scale(a.e, kShiftE / radius), Vector3Scale(a.n, kShiftN / radius))));
    const Vector3 e = Vector3Normalize(Vector3CrossProduct(c, { 0, 1, 0 }));
    return { c, e, Vector3CrossProduct(e, c) };
}

// The cap the basin puts on the ground at box coordinates (x, y).
float Cap(float x, float y) {
    const float r = std::hypot(x - kBasinX, y);
    if (r >= kBasinR) return kLakeLevelM + kBankSlope * (r - kBasinR);
    return kLakeLevelM - kLakeDepthM * (1.0f - (r / kBasinR) * (r / kBasinR));
}

} // namespace

bool Enabled() {
    static const bool on = EnvFlag("RAYLIBGAME_WATER_S0");
    return on;
}

Vector3 DirAt(float x, float y, float radius) {
    const Axes a = BoxAxes(radius);
    return Vector3Normalize(Vector3Add(a.c, Vector3Add(Vector3Scale(a.e, x / radius), Vector3Scale(a.n, y / radius))));
}

namespace {
// The box's floor, m above sea level.
float FloorM() { return std::floor(kLakeLevelM - kLakeDepthM - 2.0f); }
} // namespace

float Prepared(Vector3 dir, float radius) {
    const Axes a = BoxAxes(radius);
    const float up = Vector3DotProduct(dir, a.c);
    if (up < 0.9f) return 0.0f;
    const float x = Vector3DotProduct(dir, a.e) / up * radius, y = Vector3DotProduct(dir, a.n) / up * radius;
    const float out = std::max(std::fabs(x), std::fabs(y)) - kHalfM;
    return std::clamp(1.0f - out / kPrepFadeM, 0.0f, 1.0f);
}

float Ground(Vector3 dir, float radius, float h) {
    const Axes c = CandAxes();
    if (Vector3DotProduct(dir, c.c) < 1.0f - 0.5f * (200.0f / radius) * (200.0f / radius)) return h; // over 200 m off
    const Axes a = BoxAxes(radius);
    const Vector3 p = Vector3Subtract(Vector3Scale(dir, 1.0f / Vector3DotProduct(dir, a.c)), a.c);
    const float x = Vector3DotProduct(p, a.e) * radius, y = Vector3DotProduct(p, a.n) * radius;
    // Only below the lip: the fall's face and the river above it stay as generated. 0 at 1 m above the lip, 1 from it on.
    const float w = std::clamp(kLipX + 1.0f - x, 0.0f, 1.0f);
    if (w <= 0.0f) return h;
    const float cap = Cap(x, y);
    return cap < h ? h + (cap - h) * w : h;
}

Vector3 Spot::columnDir(int i, int j, float radius) const {
    return DirAt((float)i + 0.5f - 0.5f * (float)nx, (float)j + 0.5f - 0.5f * (float)ny, radius);
}

bool Build(const PlanetField& field, const TerrainDeltas* deltas, Spot& out, std::string* why, JobSystem* js, int threads) {
    auto no = [why](const char* s) { if (why) *why = s; return false; };
    if (field.terrainSeed() != kFieldSeed || field.moon || field.sandbox) return no("not the spot's planet");
    const RiverNetwork* net = field.rivers();
    if (!net) return no("no river network");
    const float R = field.radius;
    const Axes a = BoxAxes(R);
    out = Spot{};
    out.east = a.e; out.north = a.n; out.up = a.c;
    // The fall, where the box expects it.
    const Vector3 lipDir = DirAt(kLipX, 0.0f, R);
    RiverNetwork::Fall fall;
    bool found = false;
    net->forEachFallNear(lipDir, 8.0f, [&](const RiverNetwork::Fall& f) { if (!found || f.drop > fall.drop) { fall = f; found = true; } });
    if (!found) return no("no river fall at the spot");
    out.fallDropM = fall.drop;

    const int nx = out.nx, ny = out.ny;
    out.floorM = FloorM();
    out.nz = kNz;
    out.origin = Vector3Subtract(Vector3Scale(a.c, R + out.floorM),
                                 Vector3Add(Vector3Scale(a.e, 0.5f * (float)nx), Vector3Scale(a.n, 0.5f * (float)ny)));
    out.rock = swe::Terrain3(nx, ny, out.nz);
    out.bedUm.assign((size_t)nx * ny, 0);
    out.lakeUm.assign((size_t)nx * ny, 0);
    out.sourceMm3s.assign((size_t)nx * ny, 0);
    // Are there edits in or right beside the box? Then the rock can stand at any height.
    bool edited = false;
    if (deltas && !deltas->empty()) {
        Vector3 lo{ 1e9f, 1e9f, 1e9f }, hi{ -1e9f, -1e9f, -1e9f };
        for (int k = 0; k < 8; ++k) {
            const Vector3 d = DirAt((k & 1) ? kHalfM : -kHalfM, (k & 2) ? kHalfM : -kHalfM, R);
            const Vector3 p = Vector3Scale(d, R + out.floorM + ((k & 4) ? (float)out.nz : 0.0f));
            lo = Vector3Min(lo, p); hi = Vector3Max(hi, p);
        }
        std::vector<std::pair<TerrainDeltas::Key, const DeltaChunk*>> near;
        deltas->chunksIn(Vector3SubtractValue(lo, 2.0f), Vector3AddValue(hi, 2.0f), near);
        edited = !near.empty();
    }
    const int64_t topUm = (int64_t)out.nz * 1000000;
    // One column. It writes only its own bed and rock bytes, so rows can run in any order on any thread.
    auto column = [&](int i, int j) {
        const Vector3 d = out.columnDir(i, j, R);
        const float elev = field.elevation(d, 0.0f);
        // Unedited, everything over this is air (0.1 m over the bound for float rounding at the planet's radius).
        const float ceiling = edited ? INFINITY : elev + field.airFrom(d) + 0.1f;
        auto solidAt = [&](float alt) {
            const Vector3 p = Vector3Scale(d, R + alt);
            const float base = field.densityInColumn(p, R + alt, elev, 0.0f, nullptr);
            return (edited ? base + deltas->sample(p) : base) >= ISO_LEVEL;
        };
        // The bed is where the density (the ground the mesh is made of: noise, rock features and edits on top of
        // elevation()) first opens going up, from under the generated surface.
        float lo = std::max(out.floorM, elev - 8.0f);
        while (lo > out.floorM && !solidAt(lo)) lo = std::max(out.floorM, lo - 2.0f);
        float hi = lo;
        while (hi < out.floorM + (float)out.nz && solidAt(hi)) { lo = hi; hi += 0.25f; }
        for (int k = 0; k < 10; ++k) { const float m = 0.5f * (lo + hi); (solidAt(m) ? lo : hi) = m; }
        const float bed = lo;
        const int64_t um = std::clamp<int64_t>(std::llround((double)(bed - out.floorM) * 1e6), 0, topUm);
        const size_t q = (size_t)j * nx + i;
        out.bedUm[q] = swe::SnapBedUm(um, 1000000);
        const int ground = (int)(out.bedUm[q] / 1000000);
        for (int k = 0; k < out.nz; ++k) {
            const float alt = out.floorM + (float)k + 0.5f;
            out.rock.set(i, j, k, k < ground || (k > ground && alt <= ceiling && solidAt(alt)));
        }
    };
    JobSystem& pool = js ? *js : WorldJobs();
    std::atomic<int> nextRow{ 0 };
    const int parts = std::min(threads > 0 ? threads : (int)pool.threadCount() + 1, ny);
    ParallelParts(pool, parts, [&](int) {
        for (int j; (j = nextRow.fetch_add(1)) < ny;)
            for (int i = 0; i < nx; ++i) column(i, j);
    }, 1.0f, JobTag::Other);

    // The lake: every column under the level that joins the basin's middle, inside its waterline circle.
    const int64_t levelUm = (int64_t)std::llround((double)(kLakeLevelM - out.floorM) * 1e6);
    std::vector<int> open;
    auto wet = [&](int i, int j) {
        if (i < 0 || j < 0 || i >= nx || j >= ny) return;
        const size_t q = (size_t)j * nx + i;
        const float x = (float)i + 0.5f - 0.5f * (float)nx, y = (float)j + 0.5f - 0.5f * (float)ny;
        if (out.lakeUm[q] || out.bedUm[q] >= levelUm || std::hypot(x - kBasinX, y) > kBasinR + 1.0f) return;
        out.lakeUm[q] = (int32_t)(levelUm - out.bedUm[q]);
        open.push_back((int)q);
    };
    wet((int)std::floor(kBasinX) + nx / 2, ny / 2);
    while (!open.empty()) {
        const int q = open.back(); open.pop_back();
        wet(q % nx + 1, q / nx); wet(q % nx - 1, q / nx); wet(q % nx, q / nx + 1); wet(q % nx, q / nx - 1);
    }

    // The river in, spread over the channel's columns near the east edge; out through the west edge.
    const int si = (int)std::floor(kSourceX) + nx / 2;
    int64_t low = topUm;
    for (int j = ny / 2 - 10; j < ny / 2 + 10; ++j) low = std::min(low, out.bedUm[(size_t)j * nx + si]);
    std::vector<size_t> channel;
    for (int j = ny / 2 - 10; j < ny / 2 + 10; ++j)
        if (out.bedUm[(size_t)j * nx + si] <= low + 500000) channel.push_back((size_t)j * nx + si);
    const double q = kChannelShare * 2.0 * fall.halfWidth; // m^3/s
    const int64_t each = (int64_t)std::llround(q * 1e9) / (int64_t)channel.size();
    for (size_t c : channel) { out.sourceMm3s[c] = each; out.dischargeMm3s += each; }
    out.edge[swe::West] = swe::Edge::ManningOutflow;
    out.edgeSlopeE6[swe::West] = 20000;

    auto at = [&](float x, float y, float alt) { return Vector3Scale(DirAt(x, y, R), R + alt); };
    out.lip = at(kLipX, 0.0f, fall.top);
    out.lakeCentre = at(kBasinX, 0.0f, kLakeLevelM);
    out.bank = out.lakeCentre;
    for (int j = ny / 2; j < ny; ++j) { // the first dry ground north of the lake's middle
        const int i = (int)std::floor(kBasinX) + nx / 2;
        const float alt = out.floorM + (float)((double)out.bedUm[(size_t)j * nx + i] * 1e-6);
        if (alt < kLakeLevelM + 0.4f) continue;
        out.bank = at(kBasinX, (float)j + 0.5f - 0.5f * (float)ny, alt);
        break;
    }
    return true;
}

} // namespace s0terrain

#ifdef RAYLIBGAME_UNIT_TESTS
TEST(S0Terrain, GroundOnlyLowersAndOnlyAtTheSpot) {
    const float R = 60000.0f, H = 640.0f;
    using s0terrain::DirAt;
    for (float x = -64.0f; x <= 64.0f; x += 4.0f)
        for (float y = -64.0f; y <= 64.0f; y += 4.0f) {
            const float g = s0terrain::Ground(DirAt(x, y, R), R, H);
            EXPECT_LE(g, H);
            EXPECT_GE(g, s0terrain::kLakeLevelM - s0terrain::kLakeDepthM - 0.01f);
            if (x >= 18.0f) EXPECT_EQ(g, H) << x << " " << y; // above the fall
            EXPECT_EQ(s0terrain::Ground(DirAt(x, y, R), R, 600.0f), 600.0f); // lower ground is never raised
        }
    EXPECT_NEAR(s0terrain::Ground(DirAt(-2.0f, 0.0f, R), R, H), s0terrain::kLakeLevelM - s0terrain::kLakeDepthM, 0.05f);
    EXPECT_EQ(s0terrain::Ground(DirAt(300.0f, 0.0f, R), R, H), H);
    EXPECT_EQ(s0terrain::Ground(Vector3{ 0.0f, -1.0f, 0.0f }, R, H), H);
}


// Build skips the samples over airFrom: none of them may be rock, around the spot and over the planet.
TEST(S0Terrain, NothingAboveAirFrom) {
    const PlanetField f(s0terrain::kFieldSeed, 60000.0f, false);
    const bool was = gTerrain3D;
    for (bool band : { false, true }) {
        gTerrain3D = band;
        int columns = 0;
        for (int n = 0; n < 2000; ++n) {
            const Vector3 d = n < 1000 ? s0terrain::DirAt((float)(n % 40) * 3.2f - 62.4f, (float)(n / 40) * 5.0f - 60.0f, f.radius)
                                       : Vector3Normalize({ sinf((float)n * 1.7f), sinf((float)n * 2.9f), cosf((float)n * 4.3f) });
            const float elev = f.elevation(d, 0.0f), from = f.airFrom(d);
            if (std::isinf(from)) continue;
            ++columns;
            for (float h = from + 0.1f; h < from + 12.0f; h += 0.5f) {
                const float alt = f.radius + elev + h;
                ASSERT_LT(f.densityInColumn(Vector3Scale(d, alt), alt, elev, 0.0f, nullptr), ISO_LEVEL) << n << " " << h;
            }
        }
        EXPECT_GT(columns, 1500);
    }
    gTerrain3D = was;
}

TEST(S0Terrain, PreparedOverTheBoxAndNowhereFarFromIt) {
    const float R = 60000.0f;
    using s0terrain::DirAt;
    using s0terrain::Prepared;
    EXPECT_EQ(Prepared(DirAt(0.0f, 0.0f, R), R), 1.0f);
    EXPECT_EQ(Prepared(DirAt(63.0f, -63.0f, R), R), 1.0f);
    EXPECT_NEAR(Prepared(DirAt(70.0f, 0.0f, R), R), 0.5f, 0.05f);
    EXPECT_EQ(Prepared(DirAt(90.0f, 0.0f, R), R), 0.0f);
    EXPECT_EQ(Prepared(Vector3{ 0.0f, -1.0f, 0.0f }, R), 0.0f);
}
#endif
