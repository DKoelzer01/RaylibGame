// water/swe-bench-ipbf (#4210, S0 #4176 pass f): IPBF cost per SIM SECOND on 4 threads, for the PC's -O3 run. No world
// needed (the solver runs headless on its own boxes). (1) Scene E's box (ipbf_solver.h SceneE): 20 s spin-up, then 60
// profiled steps. (2) A resting block 4x4x3 m (3072 particles): 30 steps, then 60 profiled. Printed per run: ms per sim
// second, us per particle-step, neighbours per particle, and the per-step ms of each phase (guess, grid build, density,
// Gauss-Newton, velocity, XSPH, compaction; build and compaction are the serial ones).
// (pass k) per neighbour-search variant (the pass i cache, the Verlet skin 0.10 / 0.15 kept across steps, the sorted cell
// runs = the default): scene E from one 20 s state and the 32k blob (MakeBlob32k) 1 s after its drop, 60 profiled steps
// each, with the allocated working set (MB) and the skin list's builds per step.
// (cost pass, #4210 board 2929) also search 3 (slots + the spiky coefficient), XSPH folded into the last Gauss-Newton walk
// (xsphMode 2) and the AVX2 8-lane density sums (laneSum 1); ipbf_solver_test.cpp IpbfBench.Cost32k is the unit-test twin.
#include "scenario.h"
#include "ipbf_solver.h"
#include "jobsystem.h"
#include <raylib.h>
#include <cstdio>
#include <algorithm>
#include <cstdlib>
#include <vector>

namespace {
// (cost pass, #4210) xsph: SolverConfig::xsphMode; lanes: SolverConfig::laneSum
struct Variant { const char* what; int search; float skin; bool reuse; int xsph = 0, lanes = 0; };
const Variant kVariants[] = { { "cache", 0, 0.f, false }, { "skin 0.10 reuse", 0, 0.10f, true },
                              { "skin 0.15 reuse", 0, 0.15f, true }, { "sorted runs", 1, 0.f, false },
                              { "runs + slot list", 2, 0.f, false }, { "slots + coef (default)", 3, 0.f, false },
                              { "s3 + xsph fused", 3, 0.f, false, 2, 0 }, { "s3 + fused + AVX2", 3, 0.f, false, 2, 1 } };
void ReportVariant(const char* scene, const Variant& v, const Ipbf::StepProf& p, const Ipbf::Solver& s, int64_t builds) {
    const double k = 1.0 / p.steps;
    std::printf("[ipbfBench] %s %-16s: %d live, %d solved, 4 threads: %.3f ms/step, %.3f us per particle-step, %.1f MB "
                "(%.0f B/particle), skin builds/step %.2f; per step ms: build %.3f density %.3f newton %.3f xsph %.3f\n",
                scene, v.what, s.count(), s.count() - s.sleeping(), p.msTotal * k, p.msTotal * 1000 / (double)p.particleSteps,
                s.workingSetBytes() / 1048576.0, (double)s.workingSetBytes() / s.count(), (double)builds * k, p.msBuild * k,
                p.msDensity * k, p.msNewton * k, p.msXsph * k);
}

double Report(const char* what, const Ipbf::StepProf& p, int count) {
    const double ps = (double)p.particleSteps, msSimS = p.msTotal / p.steps * 60;
    std::printf("[ipbfBench] %s: %d particles, 4 threads: %.1f ms per sim second (%.3f ms/step), %.3f us per particle-step, "
                "%.1f neighbours/particle; per step ms: guess %.3f build %.3f density %.3f newton %.3f velocity %.3f xsph %.3f "
                "compact %.3f\n", what, count, msSimS, p.msTotal / p.steps, p.msTotal * 1000 / ps, p.neighbours / ps,
                p.msGuess / p.steps, p.msBuild / p.steps, p.msDensity / p.steps, p.msNewton / p.steps, p.msVelocity / p.steps,
                p.msXsph / p.steps, p.msCompact / p.steps);
    return msSimS;
}
}

SCENARIO("water/swe-bench-ipbf") {
    s.tags = { "water", "bench", "perf" }; // (pass n) perf: a timing bench, local-only (static check 5)
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 600.0;
    s.step("IPBF scene E and a resting block on 4 threads", 560.0, [](ScenarioCtx& c) {
        JobSystem js(4);
        using namespace Ipbf;
        double msE = 0, msB = 0;
        int nE = 0;
        {
            SceneE warm;
            warm.s.setJobs(&js);
            for (int t = 0; t < 20 * 60; ++t) warm.step();
            warm.s.setJobs(nullptr);
            for (const Variant& v : kVariants) {
                SceneE e = warm;
                e.s.setSearch(v.search, v.skin, v.reuse);
                e.s.setCostKnobs(v.xsph, v.lanes);
                e.s.setJobs(&js);
                StepProf p;
                e.s.setProf(&p);
                const int64_t b0 = e.s.skinBuilds();
                for (int t = 0; t < 60; ++t) e.step();
                e.s.setProf(nullptr);
                e.s.setJobs(nullptr);
                ReportVariant("scene E", v, p, e.s, e.s.skinBuilds() - b0);
                if (v.search == 3 && v.xsph == 0 && v.lanes == 0) { nE = e.s.count(); msE = Report("scene E", p, nE); }
            }
        }
        {
            Solver warm = MakeBlob32k();
            warm.setJobs(&js);
            for (int t = 0; t < 60; ++t) warm.step();
            warm.setJobs(nullptr);
            for (const Variant& v : kVariants) {
                Solver s = warm;
                s.setSearch(v.search, v.skin, v.reuse);
                s.setCostKnobs(v.xsph, v.lanes);
                s.setJobs(&js);
                StepProf p;
                s.setProf(&p);
                const int64_t b0 = s.skinBuilds();
                for (int t = 0; t < 60; ++t) s.step();
                s.setProf(nullptr);
                s.setJobs(nullptr);
                ReportVariant("blob 32k", v, p, s, s.skinBuilds() - b0);
            }
        }
        {
            Domain d; d.nx = 4; d.ny = 4; d.nz = 4;
            Solver s(d);
            for (float z = kSpacing / 2; z < 3.f; z += kSpacing)
                for (float y = kSpacing / 2; y < 4.f; y += kSpacing)
                    for (float x = kSpacing / 2; x < 4.f; x += kSpacing) s.add({ x, y, z }, { 0, 0, 0 });
            s.setJobs(&js);
            for (int t = 0; t < 30; ++t) s.step();
            StepProf p;
            s.setProf(&p);
            for (int t = 0; t < 60; ++t) s.step();
            s.setJobs(nullptr);
            msB = Report("resting block", p, s.count());
        }
        c.note(TextFormat("IPBF ms per sim second, 4 threads: scene E %.1f (%d particles), resting block %.1f", msE, nE, msB));
        c.gt("scene E particles", (double)nE, 3000.0);
        return true;
    });
}

SCENARIO("water/swe-bench-threads") { // (#4210) thread sweep
    s.tags = { "water", "bench", "perf" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 900.0;
    s.step("IPBF thread sweep: drops and scene E", 560.0, [](ScenarioCtx& c) {
        std::vector<int> threads = { 1, 2, 4, 8, 12, 16 }; // JobSystem(T) per count
        std::vector<int> blob = { 40, 40, 20, 40, 40, 10 }; // cx,cy,cz triples: 32,000 / 16,000 particles
        int steps = 60, warm = 20; // profiled steps per config; scene E warm sim seconds
        if (getenv("RAYLIBGAME_IPBF_SWEEP_SMALL")) { threads = { 1 }; blob = { 16, 16, 4 }; steps = 5, warm = 1; } // reduced test config
        using namespace Ipbf;
        for (int T : threads) {
            JobSystem js((unsigned)T);
            for (size_t i = 0; i < blob.size() / 3; ++i) {
                const int cx = blob[i * 3], cy = blob[i * 3 + 1], cz = blob[i * 3 + 2];
                Domain d; d.nx = 20; d.ny = 20; d.nz = 10; // 20x20x10 m tank, as MakeBlob32k
                Solver s(d);
                for (int k = 0; k < cz; ++k)
                    for (int j = 0; j < cy; ++j)
                        for (int u = 0; u < cx; ++u)
                            s.add({ 5.f + (u + 0.5f) * kSpacing, 5.f + (j + 0.5f) * kSpacing, 1.f + (k + 0.5f) * kSpacing }, { 0, 0, 0 });
                s.setJobs(&js);
                for (int t = 0; t < 60; ++t) s.step(); // 1 s after the drop
                StepProf p;
                s.setProf(&p);
                for (int t = 0; t < steps; ++t) s.step();
                s.setProf(nullptr);
                s.setJobs(nullptr);
                const int ps = std::max(1, p.steps), n = s.count();
                std::printf("[ipbfBench] sweep: %d threads, drop %d: %.3f ms/step; density %.3f newton %.3f xsph %.3f; %.3f ms/tick (1.5 steps/tick)\n",
                            T, n, p.msTotal / ps, p.msDensity / ps, p.msNewton / ps, p.msXsph / ps, 1.5 * p.msTotal / ps);
                c.gt("sweep particles", (double)n, 0.0);
            }
            SceneE e; // the bench above's scene: pool to the sill, 3.2 particles/step inflow
            e.s.setJobs(&js);
            for (int t = 0; t < warm * 60; ++t) e.step(); // warm sim seconds of spin-up
            StepProf p;
            e.s.setProf(&p);
            for (int t = 0; t < steps; ++t) e.step();
            e.s.setProf(nullptr);
            e.s.setJobs(nullptr);
            const int ps = std::max(1, p.steps), n = e.s.count();
            const double ms = p.msTotal / ps;
            std::printf("[ipbfBench] sweep: %d threads, scene E %d particles: %.3f ms/step; density %.3f newton %.3f xsph %.3f; %.3f ms/tick (1.5 steps/tick)\n",
                        T, n, ms, p.msDensity / ps, p.msNewton / ps, p.msXsph / ps, 1.5 * ms);
            c.gt("sweep scene E particles", (double)n, 0.0);
        }
        return true;
    });
}
