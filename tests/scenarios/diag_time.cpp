// diag (#6398), not for merge: the river network build, open-water pass off and on, in alternating pairs.
#include "scenario.h"
#include "voxel.h"
#include "rivers.h"
#include "world.h"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <thread>
#include <atomic>

SCENARIO("diag/netime") {
    s.tags = { "diag" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 800.0;
    s.step("time the build", 780.0, [](ScenarioCtx& c) {
        static std::thread th;
        static std::atomic<bool> done{ false };
        c.waitingForWall("the builds");
        if (!th.joinable()) {
            if (c.T < 1.0 || !WorldIdle()) return false;
            if (!c.field) { c.fail("no planet field"); return true; }
            const PlanetField* f = c.field;
            th = std::thread([f] {
                for (int k = 0; k < 5; ++k)
                    for (int on = 0; on < 2; ++on) {
                        const int which = k % 2 ? 1 - on : on; // off/on, on/off, ...
                        if (which) unsetenv("RAYLIBGAME_OPEN_WATER"); else setenv("RAYLIBGAME_OPEN_WATER", "0", 1);
                        const auto t0 = std::chrono::steady_clock::now();
                        const auto net = f->buildRivers();
                        const float s = std::chrono::duration<float>(std::chrono::steady_clock::now() - t0).count();
                        double load = 0.0; getloadavg(&load, 1);
                        printf("NETIME pair %d %s %.2f s load %.0f content %016llx\n", k, which ? "on" : "off", s, load, (unsigned long long)net->contentHash());
                        fflush(stdout);
                    }
                done = true;
            });
        }
        if (!done) return false;
        th.join();
        return true;
    });
}
