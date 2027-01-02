// perf/load-near-frames: frame times in the first 30 s after the loading screen closes, for the world entry and then
// one F9 load, run twice from outside with RAYLIBGAME_LOAD_NEAR unset and =1 (this scenario never reads or sets it:
// src/space/main.cpp reads it). Counting starts from the loading-screen close, not the key press: steps do not run
// while a loading screen is up, so a step's first invocation is the first non-loading frame after it.
#include "scenario.h"
#include "playerinput.h"
#include "world.h"
#include "menus.h"
#include "glcaps.h"
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdlib>
#include <string>
#include <vector>

namespace {
struct State { bool armed = false; int loadingFrames = 0; std::chrono::steady_clock::time_point pressedAt{}; double durationS = -1.0; } S;
bool NearOn() { const char* e = getenv("RAYLIBGAME_LOAD_NEAR"); return e && std::string(e) == "1"; }
void ReportLoad(ScenarioCtx& c, const char* label) {
    const LoadReport& r = gLastLoadReport;
    c.note(TextFormat("%s: screen %.2f s (press to first non-loading frame), closed by %s, ground-2000 m ready %.2f s, trees-300 m ready %.2f s, last held: %s", label, S.durationS, r.closedByNear ? "near rule" : "WorldIdle", r.groundReady, r.treesReady, r.lastHold.empty() ? "-" : r.lastHold.c_str()));
    c.metric(std::string(label) + ": screen duration", S.durationS, "s");
    c.metric(std::string(label) + ": ground-2000 m ready", r.groundReady, "s");
    c.metric(std::string(label) + ": trees-300 m ready", r.treesReady, "s");
    c.gt(std::string(label) + ": loading screen at least 10 s", r.duration, 10.0); // the report's own duration, not press-to-first-frame (includes the blocking load)
    if (NearOn()) c.check(std::string(label) + ": near rule ended the screen early", r.closedByNear == 1 && !r.worldIdleToo);
}
bool NoHardwareRenderer() {
    std::string r = GL_Caps().renderer;
    for (char& ch : r) ch = (char)std::tolower((unsigned char)ch);
    return r.empty() || r.find("llvmpipe") != std::string::npos || r.find("softpipe") != std::string::npos ||
           r.find("swiftshader") != std::string::npos || r.find("software rasterizer") != std::string::npos ||
           r.find("null gl") != std::string::npos; // headless null GL backend: no GPU behind it
}
constexpr uint64_t Bit(Act a) { return 1ull << (int)a; }

// One 30 s window of frame times, counted from the first invocation (the first non-loading frame).
struct Measure {
    std::vector<double> ms;
    std::chrono::steady_clock::time_point last, start;
    bool started = false;
    void reset() { ms.clear(); started = false; }
    // Returns true once the window has elapsed, after reporting.
    bool frame(ScenarioCtx& c, const char* label) {
        const auto now = std::chrono::steady_clock::now(); // wall-clock: a frame-time metric
        if (started) ms.push_back(std::chrono::duration<double, std::milli>(now - last).count());
        else start = now;
        last = now; started = true;
        if (now - start < std::chrono::seconds(30)) return false;
        const size_t over33 = (size_t)std::count_if(ms.begin(), ms.end(), [](double v) { return v > 33.0; });
        const size_t over100 = (size_t)std::count_if(ms.begin(), ms.end(), [](double v) { return v > 100.0; });
        const double worst = ms.empty() ? 0.0 : *std::max_element(ms.begin(), ms.end());
        c.note(TextFormat("%s: total frames=%zu over 33 ms=%zu over 100 ms=%zu worst=%.2f ms", label, ms.size(), over33, over100, worst));
        c.metric(std::string(label) + ": total frames", (double)ms.size(), "");
        c.metric(std::string(label) + ": over 33 ms", (double)over33, "");
        c.metric(std::string(label) + ": over 100 ms", (double)over100, "");
        c.metric(std::string(label) + ": worst", worst, "ms");
        c.gt(std::string(label) + ": frames timed", (double)ms.size(), 0.0);
        return true;
    }
};
Measure entry, f9;
}

SCENARIO("perf/load-near-frames") {
    s.tags = { "perf", "ui", "gpu-only" }; // software-renderer SKIP
    s.world = ScenarioWorld::Planet; // sandbox ready in under 1 s; planet streams tens of seconds
    s.seed = 42;
    s.timeout = 600.0;
    s.record = false;
    s.needsRender = true;
    s.realTime = true;
    s.loading = [] { if (S.armed) ++S.loadingFrames; };
    s.step("hardware renderer, then save and request the menu load", 60.0, [](ScenarioCtx& c) {
        if (NoHardwareRenderer() || GetScreenWidth() <= 0 || GetScreenHeight() <= 0) {
            c.skip("no hardware renderer: frame times need a real GPU");
            return false;
        }
        c.waitingFor("an idle world");
        if (!c.body || !WorldIdle()) return false;
        c.check("the world saves", SaveWorld(c.world));
        S.loadingFrames = 0;
        S.durationS = -1.0;
        S.pressedAt = std::chrono::steady_clock::now(); // wall-clock: screen duration
        S.armed = true;
        gMenuRequest = MenuResult{};
        gMenuRequest.action = MenuAction::LoadGame;
        gMenuRequest.path = WorldSavePath();
        return true;
    });
    s.step("measure the entry load", 60.0, [](ScenarioCtx& c) {
        if (S.loadingFrames == 0) {
            c.waitingFor("the entry loading screen");
            return false;
        }
        if (S.durationS < 0.0) S.durationS = std::chrono::duration<double>(std::chrono::steady_clock::now() - S.pressedAt).count(); // wall-clock: first non-loading frame
        if (!entry.frame(c, "entry load")) return false;
        c.gt("entry load: loading-screen frames seen", (double)S.loadingFrames, 0.0);
        ReportLoad(c, "entry load");
        S.armed = false;
        return true;
    });
    s.step("settle after the entry measurement", 60.0, [](ScenarioCtx& c) {
        return c.body && WorldIdle();
    });
    s.step("save, then quickload with F9", 60.0, [](ScenarioCtx& c) {
        if (!WorldIdle()) return false;
        c.check("the world saves", SaveWorld(c.world));
        f9.reset();
        S.loadingFrames = 0;
        S.durationS = -1.0;
        S.pressedAt = std::chrono::steady_clock::now(); // wall-clock: screen duration
        S.armed = true;
        gScenarioInput = true;
        gFakeHeld |= Bit(Act::Load);
        return true;
    });
    s.step("measure the F9 load", 60.0, [](ScenarioCtx& c) {
        if (S.loadingFrames == 0) {
            c.waitingFor("the F9 loading screen");
            return false; // a missing loading screen fails the deadline instead of timing the wrong window
        }
        if (S.durationS < 0.0) S.durationS = std::chrono::duration<double>(std::chrono::steady_clock::now() - S.pressedAt).count(); // wall-clock: first non-loading frame
        if (!f9.frame(c, "F9 load")) return false;
        c.gt("F9 load: loading-screen frames seen", (double)S.loadingFrames, 0.0);
        ReportLoad(c, "F9 load");
        S.armed = false;
        gFakeHeld = 0;
        gScenarioInput = false;
        return true;
    });
}
