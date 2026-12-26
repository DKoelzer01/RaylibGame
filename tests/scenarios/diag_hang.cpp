// diag (#6436/#6398), not for merge: lakes and ponds whose water stands over the ground round them, and every level for an A/B.
#include "scenario.h"
#include "voxel.h"
#include "rivers.h"
#include "world.h"
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <thread>
#include <atomic>

SCENARIO("diag/hang") {
    s.tags = { "diag" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 800.0;
    s.step("count hanging water", 780.0, [](ScenarioCtx& c) {
        static std::thread th;
        static std::atomic<bool> done{ false };
        c.waitingForWall("the count");
        if (!th.joinable()) {
            if (c.T < 1.0 || !WorldIdle()) return false;
            if (!c.field || !c.field->rivers()) { c.fail("no planet field"); return true; }
            const PlanetField* f = c.field;
            th = std::thread([f] { f->diagHang(); done = true; });
        }
        if (!done) return false;
        th.join();
        return true;
    });
}
