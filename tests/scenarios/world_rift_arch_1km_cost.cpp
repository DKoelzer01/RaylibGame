// world/rift-arch-1km-cost: measurement only. From 1 km the rift arch is not built; from 200 m it builds.
// Run with --scenario-no-record and RAYLIBGAME_RIFT_ARCH=rift_b (set below).
#include "scenario.h"
#include "player.h"
#include "plots.h"
#include "profiler.h"
#include "structures.h"
#include "world.h"
#include <algorithm>
#include <chrono>
#include <raymath.h>

namespace {
struct State { bool any = false; Vector3 at{}, start{}, at1{}; double separation = 0.0; } S;

// Ground point `dist` m from end 0 on the tangent side, `height` m above the surface.
Vector3 Ground(const ScenarioCtx& c, float dist, float height) {
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Normalize(S.at), { 0, 1, 0 }));
    const Vector3 d = Vector3Normalize(Vector3Add(S.at, Vector3Scale(side, dist)));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + height);
}
// Parts (PartType != Count) on plots within 8 m of end 0, and how many such plots there are.
int PartsNear(const ScenarioCtx& c, int& plots) {
    int n = 0;
    plots = 0;
    if (!c.body->plots) return 0;
    for (const auto& p : c.body->plots->plots) {
        if (Vector3Distance(p->origin.toFloat(), S.at) > 8.0f) continue;
        ++plots;
        for (const Part& part : p->parts) n += part.type != PartType::Count;
    }
    return n;
}
}

SCENARIO("world/rift-arch-1km-cost") {
    s.tags = { "world", "structures", "perf" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_RIFT_ARCH", "rift_b" } };
    s.timeout = 600.0;

    s.step("1 km from end 0: not built", 300.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        static bool placed = false;
        if (!placed) {
            placed = true;
            S.any = Structures_TestRiftEnd(*c.body, 0, S.at, S.start);
            Vector3 at1{}, start1{};
            const bool has1 = Structures_TestRiftEnd(*c.body, 1, at1, start1);
            if (!c.check("Terra has rift end 0", S.any) || !c.check("Terra has rift end 1", has1)) {
                c.fail("missing rift end"); return true;
            }
            S.at1 = at1;
            S.separation = Vector3Distance(S.at, S.at1);
            player.flyMode = false;
            player.placeAt(c.world, *c.body, c.body->toWorld(Ground(c, 1000.0f, 1.0f)));
        }
        // Covers the 1 s Structures_Update throttle.
        if (!(c.t > 3.0 && WorldIdle())) return false;
        const Vector3 ground = Ground(c, 1000.0f, 1.0f);
        const double actual = Vector3Distance(ground, S.at);
        c.metric("1km: distance to end 0", actual, "m");
        c.metric("1km: end separation", S.separation, "m");
        c.check("end 0 not built at 1 km", !Structures_RiftEndBuilt(c.body->name, 0));
        RiftArch arch;
        Structures_RiftArch(*c.body, S.start, 0, arch);
        c.check("no arch plot at 1 km", arch.plot == 0);
        int plots = 0;
        c.check("no plot within 8 m of end 0 has parts", PartsNear(c, plots) == 0);
        return true;
    });
    s.step("inside 250 m: build timed", 180.0, [](ScenarioCtx& c) {
        if (!S.any) return true;
        c.waitingForWall("build timing: wall-clock measurement of the 200 m build");
        using Clock = std::chrono::steady_clock;
        static bool started = false;
        static Clock::time_point t0, prev;
        static double rss0 = 0.0, worstMs = 0.0;
        static int sites0 = 0;
        if (!started) {
            started = true;
            t0 = Clock::now();
            prev = t0;
            rss0 = Profiler_RssMB();
            sites0 = Structures_SitesBuilt();
            player.flyMode = false;
            player.placeAt(c.world, *c.body, c.body->toWorld(Ground(c, 200.0f, 1.0f)));
            return false;
        }
        const Clock::time_point now = Clock::now();
        worstMs = std::max(worstMs, std::chrono::duration<double, std::milli>(now - prev).count());
        prev = now;
        if (!(Structures_RiftEndBuilt(c.body->name, 0) && Structures_JobsPending() == 0 && WorldIdle())) return false;
        const double elapsedMs = std::chrono::duration<double, std::milli>(now - t0).count();
        int plots = 0;
        const int parts = PartsNear(c, plots);
        c.metric("build: elapsed wall", elapsedMs, "ms");
        c.metric("build: worst frame", worstMs, "ms");
        c.metric("build: parts on plot within 8 m of end 0", (double)parts, "");
        c.metric("build: plots near end 0", (double)plots, "");
        c.metric("build: sitesBuilt delta", (double)(Structures_SitesBuilt() - sites0), "");
        c.metric("build: RSS delta", Profiler_RssMB() - rss0, "MB");
        c.metric("build: Structures_LastUpdateMs", Structures_LastUpdateMs(), "ms");
        c.note("BuildAround consider() returns at Vector3Distance(ground, me) > kBuildRange (250 m), src/space/structures.cpp; Structures_Update calls BuildAround only on foot, at most once/s");
        c.note("timing: wall-clock, -O1 if sandbox/agent build");
        return true;
    });
}
