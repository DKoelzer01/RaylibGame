// water/swe-bench-ipbf (#4210, S0 #4176 pass f): IPBF cost per SIM SECOND on 4 threads, for the PC's -O3 run. No world
// needed (the solver runs headless on its own boxes). (1) Scene E's box (ipbf_solver.h SceneE): 20 s spin-up, then 60
// profiled steps. (2) A resting block 4x4x3 m (3072 particles): 30 steps, then 60 profiled. Printed per run: ms per sim
// second, us per particle-step, neighbours per particle, and the per-step ms of each phase (guess, grid build, density,
// Gauss-Newton, velocity, XSPH, compaction; build and compaction are the serial ones).
#include "scenario.h"
#include "ipbf_solver.h"
#include "jobsystem.h"
#include <raylib.h>
#include <cstdio>

namespace {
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
    s.tags = { "water", "bench" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 600.0;
    s.step("IPBF scene E and a resting block on 4 threads", 560.0, [](ScenarioCtx& c) {
        JobSystem js(4);
        using namespace Ipbf;
        double msE = 0, msB = 0;
        int nE = 0;
        {
            SceneE e;
            e.s.setJobs(&js);
            for (int t = 0; t < 20 * 60; ++t) e.step();
            StepProf p;
            e.s.setProf(&p);
            for (int t = 0; t < 60; ++t) e.step();
            e.s.setProf(nullptr);
            e.s.setJobs(nullptr);
            nE = e.s.count();
            msE = Report("scene E", p, nE);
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
