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
// and A's pop: over 2 s after a spin-up with its inflow (gate under 1 cm, the 25 edge columns at each end left out;
// pass e: from the field's level it is a note only, the network's own level steps about 2 m inside the window). Pass m: A
// for the pop has a 10-column sponge at its inflow and outflow edges (swe.h Config::spongeCols, mass in the ledger), and
// the spin-up runs until the outflow is within 2% of the inflow (swe_reach.h SpinUp; 60 s to 30 min of sim). Headless.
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
#include <cstdlib>
#include <memory>

namespace {
constexpr int kN = 320;
constexpr int kSponge = 10; // (pass m) A's sponge columns at the inflow and outflow edges (the pop rig only; D has none)
constexpr int kEdge = 25;   // the edge columns left out of the pop (the sponge and 15 more)
constexpr int kThreads[5] = { 1, 2, 4, 6, 8 };
struct Bench {
    swe::ReachField f;
    double datumM = 0, distM = 0;
    int phase = 0, tick = 0;
    std::unique_ptr<swe::Grid> a, b, c;
    std::vector<int64_t> eta0;
    int64_t pop = -1, popInit = -1;
    swe::SpinUp spin;
    std::unique_ptr<JobSystem> js;
    double ms[15] = {};          // [5 m, 5 m + 5): RunBenchD mode m (0 pass d, 1 chunked parts, 2 grids at once) on kThreads
    uint64_t hash[15] = {};
    int64_t mass = 0;
} B;

// The largest surface change of the inner columns (kEdge at each end left out) against eta0, um; notes where and how
// many moved over 1 cm.
int64_t PopNote(ScenarioCtx& c, const char* what, const swe::Grid& g, const std::vector<int64_t>& eta0) {
    std::vector<int64_t> inner = eta0;
    for (int j = 0; j < kN; ++j) for (int i = 0; i < kN; ++i) if (i < kEdge || i >= kN - kEdge) inner[(size_t)j * kN + i] = INT64_MIN;
    const int64_t pop = swe::MaxSurfaceChangeUm(g, inner);
    int wi = -1, wj = -1, n1 = 0, wetNow = 0;
    for (int j = 0; j < kN; ++j)
        for (int i = kEdge; i < kN - kEdge; ++i) {
            const int64_t e0 = inner[(size_t)j * kN + i];
            if (g.depthUm(i, j) > 0) ++wetNow;
            if (e0 == INT64_MIN || g.depthUm(i, j) <= 0) continue;
            const int64_t d = std::llabs(g.surfaceUm(i, j) - e0);
            if (d > 10000) ++n1;
            if (d == pop) { wi = i; wj = j; }
        }
    if (wi >= 0)
        c.note(TextFormat("%s: %.1f mm, worst at column (%d, %d): %.3f -> %.3f m (bed %.3f); %d inner columns moved over 1 cm, %d wet",
                          what, pop * 1e-3, wi, wj, eta0[(size_t)wj * kN + wi] * 1e-6, g.surfaceUm(wi, wj) * 1e-6, g.bedUm(wi, wj) * 1e-6,
                          n1, wetNow));
    return pop;
}

void Fresh() {
    B.a = swe::MakeSceneA(B.f, kSponge);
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
    s.timeout = 2400.0; // pass m: the spin-up runs to 30 min of sim at most (was 900)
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
        // (pass m) RAYLIBGAME_SWE_REACH_DUMP=<file>: the sampled field to a file, for SweReach.A_FieldFilePopStudy
        if (const char* dump = std::getenv("RAYLIBGAME_SWE_REACH_DUMP"))
            c.note(TextFormat("reach field %s %s", swe::SaveReachField(B.f, dump) ? "written to" : "NOT written to", dump));
        c.note(TextFormat("reach: river %.0f m from the start (%s), level %.2f m, half-width %.1f m, depth %.1f m, slope %.5f, "
                          "q %.2f m^3/s; %d of %d columns wet at the start; datum %.1f m", B.distM, valley ? "in a valley" : "perched: no valley river within 8 km",
                          hit.level, hit.halfWidth, hit.depth, hit.slope, B.f.qM3s, wet, kN * kN, B.datumM));
        return true;
    });
    // (pass e) A's pop, twice. From the field's level (as pass d): a note only, since the network's own level steps
    // about 2 m inside the window (pass d: column (233, 116), 29.04 -> 26.90 m), and water there has to fall whatever
    // the kernel does. Then the gate: A spun up with its inflow (pass m: until the outflow is within 2% of the inflow;
    // pass e: a fixed 300 s, 19.14 mm in PC job 400), and the largest surface change of the inner columns over the
    // next 2 s.
    s.step("A: the pop over 2 s from the field's level (note)", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of sim");
        if (!B.a) { Fresh(); B.eta0 = swe::Surfaces(*B.a); B.tick = 0; }
        for (int q = 0; q < 10 && B.tick < 80; ++q, ++B.tick) B.a->step(25000);
        if (B.tick < 80) return false;
        B.popInit = PopNote(c, "A pop from the field's level", *B.a, B.eta0);
        B.a.reset();
        return true;
    });
    s.step("A: spun up with its inflow, then the pop over 2 s", 900.0, [](ScenarioCtx& c) {
        c.waitingFor("the spin-up (outflow within 2% of the inflow)");
        if (!B.js) B.js = std::make_unique<JobSystem>(3);
        if (!B.a) { Fresh(); B.a->setJobs(B.js.get()); B.tick = 0; B.spin = swe::SpinUp{}; }
        if (B.tick == 0) {
            if (!B.spin.run(*B.a, 400)) return false;
            B.eta0 = swe::Surfaces(*B.a);
            c.note(TextFormat("A spin-up: %s after %.0f s (last 10 s: in %.3f, out %.3f m^3/s, sponge net %+.4f m^3/s; q %.3f)",
                              B.spin.settled ? "outflow within 2% of the inflow" : "NOT settled (30 min cap)", B.spin.ticks * 0.025,
                              B.spin.inM3s, B.spin.outM3s, B.spin.spongeNetM3s, B.f.qM3s));
        }
        for (int q = 0; q < 400 && B.tick < 80; ++q, ++B.tick) B.a->step(25000);
        if (B.tick < 80) return false;
        const double spunS = B.spin.ticks * 0.025;
        B.pop = PopNote(c, TextFormat("A pop after %.0f s of spin-up", spunS), *B.a, B.eta0);
        c.note(TextFormat("A after %.0f s: %d tiles awake, mass error %lld um, out of the east edge %.3f m^3 in all, sponge in %.3f / out %.3f m^3",
                          spunS + 2, B.a->awakeTiles(), (long long)B.a->massErrorUm(), B.a->ledger().leftEdges * 1e-6,
                          B.a->ledger().spongeIn * 1e-6, B.a->ledger().spongeOut * 1e-6));
        c.eq("A: mass error after the spin-up and pop, sponge in the ledger (um)", (double)B.a->massErrorUm(), 0.0);
        B.a.reset();
        B.js.reset();
        return true;
    });
    s.step("D: A, B and C on 1, 2, 4, 6 and 8 threads, in turn and at once", 600.0, [](ScenarioCtx& c) {
        c.waitingFor("400 ticks a thread count");
        if (B.phase >= 15) return true;
        if (std::getenv("RAYLIBGAME_SWE_BENCH_SKIP_D")) { B.phase = -1; return true; } // (pass m) the pop rig alone; the verdict is then FAIL (report)
        const int threads = kThreads[B.phase % 5], mode = B.phase / 5;
        const swe::BenchD r = swe::RunBenchD(B.f, kN / 2 + 80, threads, 400, mode); // one run a frame (a few s each)
        B.ms[B.phase] = r.msPerTick;
        B.hash[B.phase] = r.hash;
        B.mass = std::max<int64_t>(B.mass, r.massErr);
        c.note(TextFormat("D on %d thread(s), %s: %.2f ms per 25 ms tick (A %d, C %d awake tiles), hash %016llx", threads,
                          swe::BenchDModeName(mode), r.msPerTick,
                          r.awakeA, r.awakeC, (unsigned long long)r.hash));
        const std::string rep = swe::BenchDReport(r, threads, 400);
        std::printf("%s", rep.c_str());
        size_t a = 0;
        for (size_t e; (e = rep.find('\n', a)) != std::string::npos; a = e + 1) c.note(rep.substr(a, e - a).c_str());
        return ++B.phase >= 15;
    });
    s.step("report", 10.0, [](ScenarioCtx& c) {
        c.note(TextFormat("A: pop in the first 2 s from the field's level, edges excluded: %.1f mm (the network's own level steps)", B.popInit * 1e-3));
        c.eq("A: the spin-up settled (outflow within 2% of the inflow)", B.spin.settled ? 1.0 : 0.0, 1.0);
        c.lt(TextFormat("A: pop over 2 s after the spin-up, %d sponge columns, %d edge columns excluded (mm; gate 10)", kSponge, kEdge),
             B.pop * 1e-3, 10.0);
        if (B.phase < 0) { // (pass n) a skipped D is never a pass: its gates did not run
            c.check("D: SKIPPED (RAYLIBGAME_SWE_BENCH_SKIP_D set): its mass, hash and timing gates did not run", false, "SKIPPED");
            B = Bench{};
            return true;
        }
        c.eq("D: mass error, worst of A, B, C after 10 s (um)", (double)B.mass, 0.0);
        for (int k = 1; k < 15; ++k)
            c.eq(TextFormat("D: hash on %d threads (%s) equals 1 thread", kThreads[k % 5], swe::BenchDModeName(k / 5)),
                 (double)(B.hash[k] == B.hash[0]), 1.0);
        // the 8 ms gate is for -O3 (a PC job); reported here, guarded loosely
        for (int m = 0; m < 3; ++m) {
            const double* x = B.ms + 5 * m;
            c.note(TextFormat("D (%s): ms per tick 1 / 2 / 4 / 6 / 8 threads: %.2f / %.2f / %.2f / %.2f / %.2f (speed-up at 4: %.2fx, at 8: %.2fx; S0 gate: under 8 ms at -O3)",
                              swe::BenchDModeName(m), x[0], x[1], x[2], x[3], x[4], x[0] / x[2], x[0] / x[4]));
        }
        c.lt("D: ms per 25 ms tick, best thread count (gate 8 at -O3; guard 100 here)", *std::min_element(B.ms, B.ms + 15), 100.0);
        B = Bench{};
        return true;
    });
}
