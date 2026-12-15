// water/swe-bench-d (#4176 scenes A-D): the S0 shallow-water kernel (swe.h) on seed 42's river. Finds a river near the
// start as --test-dam does (a small river, half-width 3-12 m, 1.5 m+ deep; one in a valley preferred: run with
// RAYLIBGAME_EROSION=1, which the scenario sets), samples 320 x 320 columns of 1 m along it from the planet field (bed:
// the field's elevation; level: the nearest river centreline's level, inside its channel only) and builds
//   A the reach (swe_reach.h MakeSceneA: the discharge in at the upstream edge by Manning over the channel),
//   B the 50 m reservoir at 2 m^3/s, C the reach with a dam 0.8 m over the level 80 m downstream of the middle,
// then D: steps all three together for 10 s on 1, 2, 4, 6 and 8 threads in all (the caller and threads - 1 pool workers;
// before pass e the "4" and "8" were pools of 4 and 8 workers, 5 and 9 threads; fresh each time) and reports ms per 25 ms tick
// with the timing breakdown (swe_reach.h RunBenchD / BenchDReport)
// (S0 gate: under 8 ms at -O3; this build's optimisation is whatever rb.sh / CI built), identical hashes, exact mass,
// and A's pop over its first 2 s (gate under 1 cm, the 25 edge columns at each end left out: the river starts at rest, the inflow and the outflow edge send their own waves in). Headless: no frames.
#include "scenario.h"
#include "jobsystem.h"
#include "rivers.h"
#include "swe_reach.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <memory>

namespace {
constexpr int kN = 320;
constexpr int kThreads[5] = { 1, 2, 4, 6, 8 };
struct Bench {
    swe::ReachField f;
    double datumM = 0, distM = 0;
    int phase = 0, tick = 0;
    std::unique_ptr<swe::Grid> a, b, c;
    std::vector<int64_t> eta0;
    int64_t pop = -1;
    double ms[10] = {};          // [0, 5): grids in turn on kThreads; [5, 10): grids at once (StepGrids, pass e)
    uint64_t hash[10] = {};
    int64_t mass = 0;
} B;

void Fresh() {
    B.a = swe::MakeSceneA(B.f);
    B.b = swe::MakeSceneB(2.0);
    B.c = swe::MakeSceneA(B.f);
    swe::RaiseDam(*B.c, kN / 2 + 80, (int32_t)std::min<int64_t>(INT32_MAX, B.c->surfaceUm(kN / 2 + 80, kN / 2) + 800000));
}
} // namespace

SCENARIO("water/swe-bench-d") {
    s.tags = { "water", "perf" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.record = false;
    s.timeout = 900.0;
    s.env = { { "RAYLIBGAME_EROSION", "1" } };
    s.step("an idle world", 300.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("find a river and sample the reach", 30.0, [](ScenarioCtx& c) {
        B = Bench{};
        const PlanetField* pf = c.field;
        const RiverNetwork* net = pf ? pf->rivers() : nullptr;
        if (!net) { c.fail("no river network"); return true; }
        const float R = pf->radius;
        auto off = [R](Vector3 d, Vector3 t, float m) { return Vector3Normalize(Vector3Add(d, Vector3Scale(t, m / R))); };
        const Vector3 home = c.spawnDirLocal();
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), t2 = Vector3CrossProduct(t1, home);
        float best = 1e30f, bestPerched = 1e30f;
        Vector3 dir{}, dirP{};
        RiverNetwork::Hit hit{}, hitP{};
        for (float e = -8000.0f; e <= 8000.0f; e += 32.0f)
            for (float n = -8000.0f; n <= 8000.0f; n += 32.0f) {
                const float dist = sqrtf(e * e + n * n);
                if (dist >= best) continue;
                const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Add(Vector3Scale(t1, e / R), Vector3Scale(t2, n / R))));
                const PlanetField::WaterSource ws = pf->waterSourceAt(d);
                if (ws.kind != 1 || ws.level < 2.0f) continue;
                const RiverNetwork::Hit h = net->nearest(d, 1e4f);
                if (!h.found || h.dist > 1.0f + h.halfWidth * 0.3f || h.halfWidth < 3.0f || h.halfWidth > 12.0f || h.depth < 1.5f) continue;
                const Vector3 dn = Vector3Normalize(Vector3Subtract(h.down, Vector3Scale(d, Vector3DotProduct(h.down, d))));
                const Vector3 sd = Vector3Normalize(Vector3CrossProduct(d, dn));
                const float bank = std::min(pf->elevation(off(d, sd, h.halfWidth + 15.0f)), pf->elevation(off(d, sd, -h.halfWidth - 15.0f)));
                // a gentle reach, as --test-dam (#729): the generated level 12 m up and down the river within 0.6 m
                const PlanetField::WaterSource wsU = pf->waterSourceAt(off(d, dn, -12.0f)), wsD = pf->waterSourceAt(off(d, dn, 12.0f));
                if (wsU.kind != 1 || wsD.kind != 1 || wsU.level - wsD.level > 0.6f) continue;
                if (bank < ws.level + 1.2f) { if (dist < bestPerched) { bestPerched = dist; dirP = d; hitP = h; } continue; }
                best = dist; dir = d; hit = h;
            }
        const bool valley = best < 1e29f;
        if (!valley && bestPerched > 1e29f) { c.fail("no small river within 8 km"); return true; }
        if (!valley) { dir = dirP; hit = hitP; best = bestPerched; }
        B.distM = best;
        const Vector3 dn = Vector3Normalize(Vector3Subtract(hit.down, Vector3Scale(dir, Vector3DotProduct(hit.down, dir))));
        const Vector3 sd = Vector3Normalize(Vector3CrossProduct(dir, dn)); // x downstream, y across
        std::vector<double> bed((size_t)kN * kN), lvl((size_t)kN * kN);
        double lo = 1e30;
        int wet = 0;
        for (int j = 0; j < kN; ++j)
            for (int i = 0; i < kN; ++i) {
                const Vector3 d = off(off(dir, dn, i + 0.5f - kN * 0.5f), sd, j + 0.5f - kN * 0.5f);
                const size_t k = (size_t)j * kN + i;
                bed[k] = pf->elevation(d);
                // Pass d: the level of the river centreline nearest, inside its channel only (dist < halfWidth).
                // waterSourceAt's levels off the channel (its bank fade, other sources) are no free surface: A popped
                // 2.11 m in its first 2 s from them (pass c).
                const RiverNetwork::Hit h = net->nearest(d, 64.0f);
                lvl[k] = h.found && h.dist < h.halfWidth && h.level > bed[k] ? h.level : -1e30;
                if (lvl[k] > -1e29) ++wet;
                lo = std::min(lo, bed[k]);
            }
        B.datumM = std::floor(lo) - 1.0;
        B.f.nx = B.f.ny = kN;
        B.f.bedUm.resize(bed.size()); B.f.levelUm.resize(bed.size());
        for (size_t k = 0; k < bed.size(); ++k) {
            B.f.bedUm[k] = (int32_t)std::clamp(std::llround((bed[k] - B.datumM) * 1e6), 0LL, (long long)INT32_MAX - 1);
            B.f.levelUm[k] = lvl[k] > -1e29 ? (int32_t)std::clamp(std::llround((lvl[k] - B.datumM) * 1e6), 0LL, (long long)INT32_MAX - 1)
                                             : swe::ReachField::kDryLevel;
        }
        B.f.slope = std::clamp(hit.slope, 1e-4f, 0.01f); // the link's mean fall (its 200 m), held to a river's range
        // the discharge: Manning over a parabolic channel (mean depth 2/3 of the centre's), n 0.03
        B.f.qM3s = 2.0 * hit.halfWidth * std::pow(hit.depth * 2.0 / 3.0, 5.0 / 3.0) * std::sqrt(B.f.slope) / 0.03;
        c.note(TextFormat("reach: river %.0f m from the start (%s), level %.2f m, half-width %.1f m, depth %.1f m, slope %.5f, "
                          "q %.2f m^3/s; %d of %d columns wet at the start; datum %.1f m", B.distM, valley ? "in a valley" : "perched: no valley river within 8 km",
                          hit.level, hit.halfWidth, hit.depth, hit.slope, B.f.qM3s, wet, kN * kN, B.datumM));
        return true;
    });
    s.step("A: the pop over 2 s", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of sim");
        if (!B.a) { Fresh(); B.eta0 = swe::Surfaces(*B.a); B.tick = 0; }
        for (int q = 0; q < 10 && B.tick < 80; ++q, ++B.tick) B.a->step(25000);
        if (B.tick < 80) return false;
        std::vector<int64_t> inner = B.eta0;
        for (int j = 0; j < kN; ++j) for (int i = 0; i < kN; ++i) if (i < 25 || i >= kN - 25) inner[(size_t)j * kN + i] = INT64_MIN;
        B.pop = swe::MaxSurfaceChangeUm(*B.a, inner);
        int wi = -1, wj = -1, n1 = 0, wetNow = 0; // where, and how many inner columns moved over 1 cm
        for (int j = 0; j < kN; ++j)
            for (int i = 25; i < kN - 25; ++i) {
                const int64_t e0 = inner[(size_t)j * kN + i];
                if (B.a->depthUm(i, j) > 0) ++wetNow;
                if (e0 == INT64_MIN || B.a->depthUm(i, j) <= 0) continue;
                const int64_t d = std::llabs(B.a->surfaceUm(i, j) - e0);
                if (d > 10000) ++n1;
                if (d == B.pop) { wi = i; wj = j; }
            }
        if (wi >= 0)
            c.note(TextFormat("A pop: worst at column (%d, %d): %.3f -> %.3f m (bed %.3f); %d inner columns moved over 1 cm, %d wet",
                              wi, wj, B.eta0[(size_t)wj * kN + wi] * 1e-6, B.a->surfaceUm(wi, wj) * 1e-6, B.a->bedUm(wi, wj) * 1e-6, n1, wetNow));
        B.a.reset();
        return true;
    });
    s.step("D: A, B and C on 1, 2, 4, 6 and 8 threads, in turn and at once", 600.0, [](ScenarioCtx& c) {
        c.waitingFor("400 ticks a thread count");
        if (B.phase >= 10) return true;
        const int threads = kThreads[B.phase % 5];
        const bool together = B.phase >= 5;
        const swe::BenchD r = swe::RunBenchD(B.f, kN / 2 + 80, threads, 400, together); // one run a frame (a few s each)
        B.ms[B.phase] = r.msPerTick;
        B.hash[B.phase] = r.hash;
        B.mass = std::max<int64_t>(B.mass, r.massErr);
        c.note(TextFormat("D on %d thread(s), grids %s: %.2f ms per 25 ms tick (A %d, C %d awake tiles), hash %016llx", threads,
                          together ? "at once" : "in turn", r.msPerTick,
                          r.awakeA, r.awakeC, (unsigned long long)r.hash));
        const std::string rep = swe::BenchDReport(r, threads, 400);
        std::printf("%s", rep.c_str());
        size_t a = 0;
        for (size_t e; (e = rep.find('\n', a)) != std::string::npos; a = e + 1) c.note(rep.substr(a, e - a).c_str());
        return ++B.phase >= 10;
    });
    s.step("report", 10.0, [](ScenarioCtx& c) {
        c.lt("A: pop in the first 2 s, edges excluded (mm; gate 10)", B.pop * 1e-3, 10.0);
        c.eq("D: mass error, worst of A, B, C after 10 s (um)", (double)B.mass, 0.0);
        for (int k = 1; k < 10; ++k)
            c.eq(TextFormat("D: hash on %d threads (grids %s) equals 1 thread", kThreads[k % 5], k >= 5 ? "at once" : "in turn"),
                 (double)(B.hash[k] == B.hash[0]), 1.0);
        // the 8 ms gate is for -O3 (a PC job); reported here, guarded loosely
        for (int m = 0; m < 2; ++m) {
            const double* x = B.ms + 5 * m;
            c.note(TextFormat("D (grids %s): ms per tick 1 / 2 / 4 / 6 / 8 threads: %.2f / %.2f / %.2f / %.2f / %.2f (speed-up at 4: %.2fx, at 8: %.2fx; S0 gate: under 8 ms at -O3)",
                              m ? "at once" : "in turn", x[0], x[1], x[2], x[3], x[4], x[0] / x[2], x[0] / x[4]));
        }
        c.lt("D: ms per 25 ms tick, best thread count (gate 8 at -O3; guard 100 here)", *std::min_element(B.ms, B.ms + 10), 100.0);
        B = Bench{};
        return true;
    });
}
