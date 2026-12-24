// world/s0-spot (#5655 step 2): the S0 water test spot's terrain side, on the seed 42 home planet with
// RAYLIBGAME_WATER_S0_SPOT=1: the fall is there, no cave within 5 m of the box, no shaft or roof in it, the lake at its foot is about 10 m
// deep and closed but for its outlet, a walkable shore leads round it, and swe::Hybrid takes the table and keeps its mass.
// Field queries and the sim only: no chunks needed.
// Two long parts run only when asked for: S0_SOAK_MIN=<sim minutes> ticks the lake with its fall that long (mass exact,
// no velocity spike); S0_LOOK=1 takes pictures of the spot (needs a GPU and built chunks).
#include "scenario.h"
#include "jobsystem.h"
#include "s0terrain.h"
#include "swe_tier.h"
#include "voxel.h"
#include "worldtypes.h"
#include "world.h"
#include "bodies.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <chrono>
#include <memory>
#include <string>
#include <vector>

namespace {
constexpr int64_t kShortTicks = 800;          // 20 s of sim
constexpr float kCaveClearM = 5.0f;           // rock between a cave passage and the simulated volume
constexpr float kSpikeMs = 20.0f;             // m/s; free fall over the spot's 12 m is 15
constexpr int32_t kWetUm = 10000;             // 2D columns thinner than this have no speed of their own

struct Run {
    s0terrain::Spot sp;
    std::unique_ptr<JobSystem> js;
    std::unique_ptr<swe::Hybrid> h;
    int64_t lakeUm = 0, ticks = 0, want = kShortTicks, worstMassUm = 0;
    double fast2 = 0.0, fast3 = 0.0;          // m/s
};
std::unique_ptr<Run> gRun;

// The fastest water now: 2D columns and the 3D boxes' cells.
void Speeds(Run& r) {
    swe::Hybrid& h = *r.h;
    for (int j = 0; j < r.sp.ny; ++j)
        for (int i = 0; i < r.sp.nx; ++i)
            if (h.g.depthUm(i, j) >= kWetUm) r.fast2 = std::max(r.fast2, (double)h.g.speedMmS(i, j) * 1e-3);
    for (int b = 0; b < h.boxCount(); ++b) {
        const swe::Cells& c = *h.cells(b);
        for (int k = 0; k < c.nz(); ++k)
            for (int j = 0; j < c.ny(); ++j)
                for (int i = 0; i < c.nx(); ++i) {
                    if (c.fillUm(i, j, k) < kWetUm) continue;
                    double v2 = 0.0;
                    for (int a = 0; a < 3; ++a) { const double v = (double)c.velE9(i, j, k, a) * 1e-9; v2 += v * v; }
                    r.fast3 = std::max(r.fast3, std::sqrt(v2));
                }
    }
}

float LakeShare(const Run& r) {
    int64_t after = 0;
    for (int j = 0; j < r.sp.ny; ++j)
        for (int i = 0; i < r.sp.nx; ++i) after += r.sp.lakeUm[(size_t)j * r.sp.nx + i] ? r.h->columnWaterUm(i, j) : 0;
    return (float)((double)after / (double)r.lakeUm);
}

// FNV-1a over everything Build fills.
uint64_t SpotHash(const s0terrain::Spot& sp) {
    uint64_t h = 1469598103934665603ull;
    auto add = [&h](const void* p, size_t n) {
        for (size_t i = 0; i < n; ++i) { h ^= ((const unsigned char*)p)[i]; h *= 1099511628211ull; }
    };
    for (const Vector3* v : { &sp.origin, &sp.east, &sp.north, &sp.up, &sp.lip, &sp.lakeCentre, &sp.bank }) add(v, sizeof *v);
    add(&sp.nx, sizeof sp.nx); add(&sp.ny, sizeof sp.ny); add(&sp.nz, sizeof sp.nz);
    add(&sp.floorM, sizeof sp.floorM); add(&sp.fallDropM, sizeof sp.fallDropM);
    add(sp.rock.rock.data(), sp.rock.rock.size());
    add(sp.bedUm.data(), sp.bedUm.size() * sizeof sp.bedUm[0]);
    add(sp.lakeUm.data(), sp.lakeUm.size() * sizeof sp.lakeUm[0]);
    add(sp.sourceMm3s.data(), sp.sourceMm3s.size() * sizeof sp.sourceMm3s[0]);
    add(&sp.dischargeMm3s, sizeof sp.dischargeMm3s);
    add(sp.edge, sizeof sp.edge); add(sp.edgeSlopeE6, sizeof sp.edgeSlopeE6);
    return h;
}

// STUDY (not for merge): what the 3D water does before it speeds up.
double envD(const char* n, double d) { const char* e = getenv(n); return e ? atof(e) : d; }
double CellSpeed(const swe::Cells& c, int i, int j, int k) {
    double v2 = 0.0;
    for (int a = 0; a < 3; ++a) { const double v = (double)c.velE9(i, j, k, a) * 1e-9; v2 += v * v; }
    return std::sqrt(v2);
}
void DumpColumn(ScenarioCtx& c, const swe::Hybrid& h, int b, int i, int j, const char* tag) {
    const swe::Cells& q = *h.cells(b);
    char l[300];
    for (int k = q.nz() - 1; k >= 0; --k) {
        if (q.solid(i, j, k) || (!q.fillUm(i, j, k) && k > 1 && !q.fillUm(i, j, k - 1))) continue;
        snprintf(l, sizeof l, "PCOL %s x%+d y%+d k%d fill %d share %d sup %d head %.3f v %.3f %.3f %.3f tx %d ty %d tz %d", tag, h.boxX(b) + i - 64, h.boxY(b) + j - 64, k, q.fillUm(i, j, k),
                 q.shareUm(i, j, k), (int)q.supported(i, j, k), (double)q.headUm(i, j, k) * 1e-6, q.velE9(i, j, k, 0) * 1e-9, q.velE9(i, j, k, 1) * 1e-9, q.velE9(i, j, k, 2) * 1e-9,
                 q.transferXUm(i, j, k), q.transferYUm(i, j, k), q.transferZUm(i, j, k));
        c.note(l);
    }
}
void Probe(ScenarioCtx& c, Run& r) {
    static int lastRe = -1; static double worst = 0.0; static int crossed = 0; static int64_t sub0 = 0;
    const swe::Hybrid& h = *r.h;
    char l[400];
    if (h.rebuilds() != lastRe) {
        lastRe = h.rebuilds();
        for (int b = 0; b < h.boxCount(); ++b) {
            snprintf(l, sizeof l, "PBOX t %.3f rebuild %d box %d x%+d y%+d size %d %d %d", r.ticks / 40.0, lastRe, b, h.boxX(b) - 64, h.boxY(b) - 64, h.cells(b)->nx(), h.cells(b)->ny(), h.cells(b)->nz());
            c.note(l);
        }
    }
    double fa = 0.0, fs = 0.0; int A[4] = {}, S[4] = {};
    double ke = 0.0, kz = 0.0; int full = 0; int64_t over = 0, under = 0;
    for (int b = 0; b < h.boxCount(); ++b) {
        const swe::Cells& q = *h.cells(b);
        for (int k = 0; k < q.nz(); ++k) for (int j = 0; j < q.ny(); ++j) for (int i = 0; i < q.nx(); ++i) {
            if (q.fillUm(i, j, k) < kWetUm) continue;
            const double v = CellSpeed(q, i, j, k);
            if (v > fa) { fa = v; A[0] = b; A[1] = i; A[2] = j; A[3] = k; }
            if (!q.supported(i, j, k)) continue;
            const double w = q.velE9(i, j, k, 2) * 1e-9, m = q.fillUm(i, j, k) * 1e-6;
            ke += 0.5 * m * v * v; kz += 0.5 * m * w * w;
            if (v > fs) { fs = v; S[0] = b; S[1] = i; S[2] = j; S[3] = k; }
            const int64_t d = q.fillUm(i, j, k) - q.openUm(i, j, k);
            if (k + 1 < q.nz() && q.fillUm(i, j, k + 1) > 0) { ++full; over = std::max(over, d); under = std::min(under, d); }
        }
    }
    const bool cross = fa > worst + 1.0 && fa > 5.0 && crossed < 8;
    if (r.ticks % 400 == 0 || cross) {
        const int64_t sub = h.boxCount() ? h.cells(0)->substeps() : 0;
        snprintf(l, sizeof l, "PROBE t %.3f fast %.2f at x%+d y%+d k%d fill %d sup %d | sup %.2f at x%+d y%+d k%d fill %d | KE %.2f KEz %.2f full %d over %lld under %lld | cfl us %lld subs %lld share %.4f g2 %.2f", r.ticks / 40.0, fa,
                 h.boxX(A[0]) + A[1] - 64, h.boxY(A[0]) + A[2] - 64, A[3], h.cells(A[0])->fillUm(A[1], A[2], A[3]), (int)h.cells(A[0])->supported(A[1], A[2], A[3]),
                 fs, h.boxX(S[0]) + S[1] - 64, h.boxY(S[0]) + S[2] - 64, S[3], h.cells(S[0])->fillUm(S[1], S[2], S[3]), ke, kz, full, (long long)over, (long long)under,
                 (long long)h.cells(0)->cflLimitUs(), (long long)(sub - sub0), LakeShare(r), r.fast2);
        c.note(l); sub0 = sub;
    }
    if (cross) {
        ++crossed; worst = fa;
        const swe::Cells& q = *h.cells(A[0]);
        DumpColumn(c, h, A[0], A[1], A[2], "fast");
        for (int d = 0; d < 4; ++d) {
            const int a = A[1] + (d == 0) - (d == 1), b = A[2] + (d == 2) - (d == 3);
            if (a >= 0 && b >= 0 && a < q.nx() && b < q.ny()) DumpColumn(c, h, A[0], a, b, "near");
        }
    }
    if (r.ticks % 1200 == 0 && h.boxCount()) {
        const int i = 64 - 4 - h.boxX(0), j = 64 - h.boxY(0);
        if (i >= 0 && j >= 0 && i < h.cells(0)->nx() && j < h.cells(0)->ny()) DumpColumn(c, h, 0, i, j, "deep");
    }
}
} // namespace

SCENARIO("world/s0-spot") {
    s.tags = { "world", "water", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0_SPOT", "1" } };
    const char* soakEnv = getenv("S0_SOAK_MIN");
    const double soakMin = soakEnv ? atof(soakEnv) : 0.0;
    const bool look = getenv("S0_LOOK") != nullptr;
    s.timeout = 600.0 + soakMin * 600.0;
    if (look) s.needsRender = true;
    s.record = false;
    s.step("the spot", 200.0, [soakMin](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        gRun = std::make_unique<Run>();
        Run& run = *gRun;
        run.want = std::max(kShortTicks, (int64_t)(soakMin * 60.0 * 40.0));
        s0terrain::Spot& sp = run.sp;
        std::string why;
        f.rivers(); // not part of the build's time
        const auto t0 = std::chrono::steady_clock::now(); // wall-clock: build time metric
        const bool built = s0terrain::Build(f, c.body->edits.get(), sp, &why);
        const double buildMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); // wall-clock: build time metric
        if (!c.check("the spot builds", built, why)) return true;
        {
            char t[128];
            snprintf(t, sizeof t, "build %.0f ms, spot hash %016llx", buildMs, (unsigned long long)SpotHash(sp));
            c.note(t);
        }
        // The same Spot on 1, 2 and 7 threads.
        for (int threads : { 1, 2, 7 }) {
            JobSystem pool((unsigned)std::max(1, threads - 1));
            s0terrain::Spot other;
            const auto start = std::chrono::steady_clock::now(); // wall-clock: build time metric
            const bool ok = s0terrain::Build(f, c.body->edits.get(), other, &why, &pool, threads);
            const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count(); // wall-clock: build time metric
            char t[128];
            snprintf(t, sizeof t, "%d threads: build %.0f ms, spot hash %016llx", threads, ms, (unsigned long long)SpotHash(other));
            c.note(t);
            c.check("the same spot on " + std::to_string(threads) + " threads", ok && SpotHash(other) == SpotHash(sp), t);
        }
        const int nx = sp.nx, ny = sp.ny;
        const float R = f.radius;
        auto bedM = [&](int i, int j) { return sp.floorM + (float)((double)sp.bedUm[(size_t)j * nx + i] * 1e-6); };
        char line[1024];
        // Heights (m, bed) every 8 m, north row first: west on the left, as the river flows.
        for (int j = ny - 4; j >= 0; j -= 8) {
            int n = snprintf(line, sizeof line, "bed y=%+4d:", j - ny / 2);
            for (int i = 0; i < nx; i += 6) n += snprintf(line + n, sizeof line - n, " %5.1f", bedM(i, j));
            c.note(line);
        }
        for (int i = 0; i < nx; i += 1) {
            if (i % 4 && !(i >= 76 && i <= 84)) continue;
            snprintf(line, sizeof line, "centre x=%+4d: bed %6.2f", i - nx / 2, bedM(i, ny / 2));
            c.note(line);
        }

        // Caves: no passage inside the simulated volume (the box from its floor up) or within kCaveClearM of it, measured
        // to the box's own shape; no shaft or entrance (nothing open to it). Roofs: no rock above a column's ground.
        Vector3 lo{ 1e9f, 1e9f, 1e9f }, hi{ -1e9f, -1e9f, -1e9f };
        for (int k = 0; k < 8; ++k) {
            const Vector3 d = s0terrain::DirAt((k & 1) ? 80.0f : -80.0f, (k & 2) ? 80.0f : -80.0f, R);
            const Vector3 p = Vector3Scale(d, R + sp.floorM + ((k & 4) ? (float)sp.nz + 16.0f : -16.0f));
            lo = Vector3Min(lo, p); hi = Vector3Max(hi, p);
        }
        std::vector<PlanetField::CaveSpan> spans;
        std::vector<PlanetField::CaveEntrance> ents;
        std::vector<PlanetField::CaveShaft> shafts;
        f.caveSpansNear(lo, hi, spans);
        f.caveEntrancesNear(lo, hi, ents);
        f.shaftsNear(lo, hi, shafts);
        c.check("no cave entrance near", ents.empty(), std::to_string(ents.size()));
        c.check("no shaft near", shafts.empty(), std::to_string(shafts.size()));
        // The rock left between each passage's wall and the box: in box coordinates (x east, y north, m above sea level).
        const float half = 0.5f * (float)nx;
        float nearest = 1e9f;
        int close = 0;
        for (const PlanetField::CaveSpan& sn : spans) {
            float gap = 1e9f;
            Vector3 at{};
            const int steps = 1 + (int)(2.0f * Vector3Distance(sn.a, sn.b));
            for (int k = 0; k <= steps; ++k) {
                const float t = (float)k / (float)steps;
                const Vector3 p = Vector3Lerp(sn.a, sn.b, t);
                const float r = sn.ra + (sn.rb - sn.ra) * t, alt = Vector3Length(p) - R;
                const Vector3 d = Vector3Normalize(p), q = Vector3Subtract(Vector3Scale(d, 1.0f / Vector3DotProduct(d, sp.up)), sp.up);
                const float x = Vector3DotProduct(q, sp.east) * R, y = Vector3DotProduct(q, sp.north) * R;
                const Vector3 out = { std::max(0.0f, fabsf(x) - half), std::max(0.0f, fabsf(y) - half),
                                      std::max({ 0.0f, sp.floorM - alt, alt - sp.floorM - (float)sp.nz }) };
                const float g = Vector3Length(out) - r;
                if (g < gap) { gap = g; at = { x, y, alt }; }
            }
            nearest = std::min(nearest, gap);
            close += gap < kCaveClearM;
            if (gap < 3.0f * kCaveClearM) {
                snprintf(line, sizeof line, "cave kind %d: %.1f m of rock to the box, nearest at x %+6.1f y %+6.1f alt %6.1f", sn.kind, gap, at.x, at.y, at.z);
                c.note(line);
            }
        }
        c.metric("cave passages in the query's wider box", (float)spans.size());
        c.metric("least rock between a passage and the box (m)", spans.empty() ? 0.0f : nearest, "m", false);
        c.check("no cave passage in or within 5 m of the box", close == 0, std::to_string(close));
        int shown = 0;
        for (int j = 0; j < ny && shown < 40; ++j)
            for (int i = 0; i < nx && shown < 40; ++i) {
                const int k = sp.rock.lidK(i, j);
                if (k >= sp.nz) continue;
                const Vector3 d = sp.columnDir(i, j, R);
                const float elev = f.elevation(d, 0.0f), alt = sp.floorM + (float)k + 0.5f;
                snprintf(line, sizeof line, "roof x %+4d y %+4d: bed %6.2f ground %6.2f solid again at %6.1f density %.3f", i - nx / 2, j - ny / 2, bedM(i, j), elev, alt,
                         f.densityInColumn(Vector3Scale(d, R + alt), R + alt, elev, 0.0f, nullptr));
                c.note(line);
                ++shown;
            }
        int roofs = 0, tall = 0;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) { roofs += sp.rock.lidK(i, j) < sp.nz; tall += sp.rock.groundK(i, j) >= sp.nz; }
        c.check("no roofed column", roofs == 0, std::to_string(roofs));
        // How far the beds stand from elevation() (the density's noise and rock features).
        int off = 0;
        float most = 0.0f;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const float d = bedM(i, j) - std::min(f.elevation(sp.columnDir(i, j, R), 0.0f), sp.floorM + (float)sp.nz);
                off += fabsf(d) > 0.5f;
                most = std::max(most, fabsf(d));
            }
        c.metric("beds over 0.5 m off elevation()", (float)off);
        c.metric("bed furthest from elevation() (m)", most, "m");
        c.metric("columns above the box's top (solid)", (float)tall);

        // The fall: the ground steps down at the lip.
        const int lipI = nx / 2 + 16;
        const float above = bedM(lipI + 4, ny / 2), below = bedM(lipI - 4, ny / 2);
        c.metric("generated fall drop (m)", sp.fallDropM, "m");
        c.metric("ground drop across the lip, 8 m (m)", above - below, "m");
        c.check("the fall is there", sp.fallDropM > 5.0f && above - below > 5.0f);

        // The lake.
        int wet = 0, edgeWet = 0;
        int32_t deepest = 0;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const int32_t d = sp.lakeUm[(size_t)j * nx + i];
                if (!d) continue;
                ++wet; deepest = std::max(deepest, d);
                // A wet column beside a dry one lower than the level is a way out: only the outlet (west) may be.
                for (int k = 0; k < 4; ++k) {
                    const int a = i + (k == 0) - (k == 1), b = j + (k == 2) - (k == 3);
                    if (!sp.lakeUm[(size_t)b * nx + a] && bedM(a, b) < s0terrain::kLakeLevelM - 0.05f && a > nx / 2 - 14) ++edgeWet;
                }
            }
        c.metric("lake columns", (float)wet);
        c.metric("lake deepest (m)", (float)deepest * 1e-6f, "m");
        c.check("a lake about 10 m deep", deepest > 9000000 && deepest < 11000000 && wet > 500);
        c.check("the lake leaves only by the outlet", edgeWet == 0, std::to_string(edgeWet));

        // Shore: along the ring 1.5 m outside the waterline, from the outlet round to the fall's foot on both sides.
        float worst = 0.0f, prev = 0.0f, lowest = 1e9f;
        bool have = false;
        for (float t = 40.0f; t <= 320.0f; t += 3.0f) { // degrees from east: the lip's side is left out
            const float x = 16.0f - s0terrain::kBasinR + (s0terrain::kBasinR + 1.5f) * cosf(t * DEG2RAD), y = (s0terrain::kBasinR + 1.5f) * sinf(t * DEG2RAD);
            const float g = bedM((int)floorf(x) + nx / 2, (int)floorf(y) + ny / 2);
            if (have) worst = std::max(worst, fabsf(g - prev));
            snprintf(line, sizeof line, "ring %3.0f deg x %+6.1f y %+6.1f: bed %6.2f ground %6.2f", t, x, y, g, f.elevation(sp.columnDir((int)floorf(x) + nx / 2, (int)floorf(y) + ny / 2, R), 0.0f));
            c.note(line);
            lowest = std::min(lowest, g);
            prev = g; have = true;
        }
        c.metric("shore ring: largest step per metre (m)", worst, "m");
        c.metric("shore ring: lowest ground over the lake (m)", lowest - s0terrain::kLakeLevelM, "m");
        c.check("the shore is walkable", worst <= 1.0f);

        double q = (double)sp.dischargeMm3s * 1e-9;
        c.metric("discharge (m^3/s)", (float)q);

        // The table into swe::Hybrid.
        swe::Config c2;
        c2.nx = nx; c2.ny = ny;
        for (int k = 0; k < 4; ++k) { c2.edge[k] = sp.edge[k]; c2.edgeSlopeE6[k] = sp.edgeSlopeE6[k]; }
        run.h = std::make_unique<swe::Hybrid>(c2, [] {
            swe::Config3 q;
            q.cflPressurePermille = (int)envD("P_CFLP", q.cflPressurePermille);
            q.maxSubstepUs = (int)envD("P_DT", q.maxSubstepUs);
            q.tensionPermille = (int)envD("P_TEN", q.tensionPermille);
            q.fallFix = envD("P_FIX", 0) != 0;
            q.seamMomentum = envD("P_SEAMMOM", 1) != 0;
            return q;
        }(), sp.rock, swe::TierConfig{});
        swe::Hybrid& h = *run.h;
        run.js = std::make_unique<JobSystem>();
        h.setJobs(run.js.get());
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const size_t n = (size_t)j * nx + i;
                if (sp.lakeUm[n]) h.setDepthUm(i, j, sp.lakeUm[n]);
                if (sp.sourceMm3s[n]) h.setSourceMm3s(i, j, sp.sourceMm3s[n]);
                run.lakeUm += sp.lakeUm[n];
            }
        h.evaluate();
        return true;
    });
    // 20 s of sim (or S0_SOAK_MIN minutes): exact mass at every look, no velocity spike.
    s.step("the water", 1e9, [](ScenarioCtx& c) {
        if (!gRun || !gRun->h) return true;
        Run& r = *gRun;
        c.waitingForWall("the water sim");
        for (int t = 0; t < 40 && r.ticks < r.want; ++t) {
            r.h->tick();
            ++r.ticks;
            if (r.ticks % 4 == 0) Probe(c, r);
            if (r.ticks % 8 == 0 || r.ticks == r.want) { Speeds(r); r.worstMassUm = std::max(r.worstMassUm, std::abs(r.h->massErrorUm())); }
        }
        if (r.ticks % 2400 == 0 || r.ticks == r.want) {
            char line[256];
            snprintf(line, sizeof line, "soak: %.1f sim min, wall %.0f s, fastest 2D %.2f / 3D %.2f m/s, mass error %lld um, lake share %.3f, boxes %d, hash %016llx",
                     (double)r.ticks / 2400.0, GetTime(), r.fast2, r.fast3, (long long)r.worstMassUm, LakeShare(r), r.h->boxCount(), (unsigned long long)r.h->stateHash()); // wall-clock: a metric (how long the soak takes)
            c.note(line);
        }
        if (r.ticks < r.want) return false;
        c.metric("sim minutes run", (float)((double)r.ticks / 2400.0), "min");
        c.metric("hybrid: 3D boxes at the end", (float)r.h->boxCount());
        c.metric("hybrid: lake water kept (share)", LakeShare(r));
        c.metric("fastest water, 2D (m/s)", (float)r.fast2, "m/s");
        c.metric("fastest water, 3D (m/s)", (float)r.fast3, "m/s");
        c.check("exact mass", r.worstMassUm == 0, std::to_string(r.worstMassUm));
        c.check("no velocity spike", std::max(r.fast2, r.fast3) < kSpikeMs, std::to_string(std::max(r.fast2, r.fast3)));
        r.h.reset();
        return true;
    });
    if (look) {
        struct View { const char* name; float ex, ey, ealt, tx, ty, talt; bool north; };
        // Box coordinates (m east, m north, m above sea level).
        static const View views[] = {
            { "s0_oblique", -55.0f, -65.0f, 670.0f, -4.0f, 0.0f, 622.0f, false },
            { "s0_top", 0.0f, 0.0f, 745.0f, 0.0f, 0.0f, 620.0f, true },
            { "s0_fall_from_lake", -26.0f, -4.0f, 627.0f, 16.0f, 0.0f, 628.0f, false },
            { "s0_from_bank", -4.0f, 24.0f, 629.0f, 12.0f, 0.0f, 626.0f, false },
            { "s0_outlet", 2.0f, 6.0f, 632.0f, -40.0f, 0.0f, 620.0f, false },
        };
        for (const View& v : views)
            s.step(v.name, 400.0, [&v](ScenarioCtx& c) {
                const float R = c.field->radius;
                auto at = [R](float x, float y, float alt) { return Vector3Scale(s0terrain::DirAt(x, y, R), R + alt); };
                const Vector3 up = v.north ? Vector3Subtract(at(0.0f, 10.0f, 0.0f), at(0.0f, 0.0f, 0.0f)) : s0terrain::DirAt(v.ex, v.ey, R);
                if (c.t < 1.0) c.camera(at(v.ex, v.ey, v.ealt), at(v.tx, v.ty, v.talt), Vector3Normalize(up));
                c.waitingFor("the terrain there built");
                if (c.t < 3.0 || (!WorldIdle() && c.t < 120.0)) return false;
                c.note(std::string(v.name) + (WorldIdle() ? ": world idle" : ": world NOT idle"));
                c.shot(v.name, 100.0);
                return true;
            });
    }
}
