 // ui/ingame-load-time (#5668): how long the F9 loading screen stays up, measured by hand on a mid PC with an -O3
 // build. Planet world, seed 42 (the spawn is on land): settle, save once, then 5 F9 quickloads in a row. Per load:
 // loading-screen frames and wall-clock ms from the press to the first non-loading frame, then idle before the next.
 // Prints per-load frames/ms and the median and worst over the 5. The only checks: each load showed at least one
 // loading frame and reached idle. Tagged local: a measurement run by hand, not a CI tier.
#include "scenario.h"
#include "playerinput.h"
#include "world.h"
#include <algorithm>
#include <chrono>
#include <string>
#include <vector>
namespace {
struct State {
    bool armed = false;
    int loadingFrames = 0, phase = 0, load = 0; // phase 0: press, 1: first non-loading frame, 2: wait for idle
    std::chrono::steady_clock::time_point start{};
    std::vector<int> frames;
    std::vector<double> ms;
} S;
constexpr uint64_t Bit(Act a) { return 1ull << (int)a; }
}
SCENARIO("ui/ingame-load-time") {
    s.tags = { "ui", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.timeout = 600.0;
    s.loading = [] { if (S.armed) ++S.loadingFrames; };
    s.step("settle on an idle world", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.body && WorldIdle();
    });
    s.step("save once", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world before the save");
        if (!WorldIdle()) return false;
        c.check("the world saves", SaveWorld(c.world));
        gScenarioInput = true;
        return true;
    });
    // One step drives all 5 loads: steps do not run while a loading screen is up, so phase 1 first runs on the
    // first non-loading frame after the press; phase 2 then waits for idle before the next press.
    s.step("5 F9 loads, timed", 300.0, [](ScenarioCtx& c) {
        c.waitingForWall("an F9 load's loading screen and idle world"); // wall-clock: a timing measurement
        if (S.phase == 0) {
            if (!WorldIdle()) return false;
            S.start = std::chrono::steady_clock::now(); // wall-clock: a timing measurement
            S.armed = true;
            S.loadingFrames = 0;
            gFakeHeld |= Bit(Act::Load); // BeginFrame turns this hold's first frame into a pressed edge for TerrainTool_Update
            S.phase = 1;
            return false;
        }
        if (S.phase == 1) { // first non-loading frame after the press
            S.ms.push_back(std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - S.start).count()); // wall-clock: a timing measurement
            S.frames.push_back(S.loadingFrames);
            gFakeHeld = 0;
            S.phase = 2;
            return false;
        }
        if (!WorldIdle()) return false;
        ++S.load;
        if (S.load >= 5) return true;
        S.phase = 0;
        return false;
    });
    s.step("report the 5 loads", 10.0, [](ScenarioCtx& c) {
        if (!c.body || !WorldIdle()) return false;
        S.armed = false;
        gFakeHeld = 0;
        gScenarioInput = false;
        c.eq("loads recorded", (double)S.frames.size(), 5.0);
        for (int i = 0; i < 5; ++i) {
            c.metric("load " + std::to_string(i + 1) + " loading frames", (double)S.frames[i], "");
            c.metric("load " + std::to_string(i + 1) + " ms to first non-loading frame", S.ms[i], "ms");
            c.note("load " + std::to_string(i + 1) + ": " + std::to_string(S.frames[i]) + " loading frames, " + std::to_string((long long)S.ms[i]) + " ms to first non-loading frame");
            c.gt("load " + std::to_string(i + 1) + " showed a loading frame", (double)S.frames[i], 0.0);
        }
        std::vector<double> sorted = S.ms;
        std::sort(sorted.begin(), sorted.end());
        c.metric("loading-screen time median", sorted[2], "ms");
        c.metric("loading-screen time worst", sorted.back(), "ms");
        c.note("F9 loading screen: median " + std::to_string((long long)sorted[2]) + " ms, worst " + std::to_string((long long)sorted.back()) + " ms over 5 loads");
        c.check("the world is loaded and idle", c.body && WorldIdle());
        return true;
    });
}
