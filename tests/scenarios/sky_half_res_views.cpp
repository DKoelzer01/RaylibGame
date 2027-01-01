// sky/half-res-views (#4884): captures and times the half-resolution sky for on/off pixel comparison. The run sets the sky
// switch; the scenario only holds fixed views at fixed sun elevations and reports frame and sky-pass times (metrics only).
#include "scenario.h"
#include "profiler.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <string>
#include <vector>
#include <memory>
#include <functional>

namespace {
struct Timing {
    std::vector<double> ms;
    std::chrono::steady_clock::time_point last{};
    bool started = false;
    void frame() {
        const auto now = std::chrono::steady_clock::now(); // wall-clock: a timing metric
        if (started) ms.push_back(std::chrono::duration<double, std::milli>(now - last).count());
        last = now; started = true;
    }
};

Vector3 up{}, ax{};
float groundR = 0;

// One view held for 60 frames after the sun reaches the requested elevation (when useElev), then reported and shot.
void AddView(ScenarioDef& s, const std::string& tag, float elev, bool rising, bool useElev, std::function<void(ScenarioCtx&)> cam) {
    struct ViewState { bool applied = false; long startFrame = -1; Timing timing; };
    auto state = std::make_shared<ViewState>();
    s.step(tag, 900.0, [state, tag, elev, rising, useElev, cam](ScenarioCtx& c) {
        cam(c); // camera first: the elevation lookup below reads the camera's spot
        bool& applied = state->applied;
        long& startFrame = state->startFrame;
        Timing& timing = state->timing;
        if (!applied) {
            applied = true;
            if (useElev) {
                const double t = SecondsToSunElevationAtCamera(c.world, elev, rising);
                if (t > 0.0) gTimeSkipSeconds += t; else c.note(tag + ": no sun-elevation skip");
            }
        }
        if (useElev && std::fabs(SunElevationAtCamera(c.world) - elev) > 5.0f) {
            // waitingForWall, not waitingFor: the skip above lands as one sim-time jump (up to a day) in a single frame,
            // which would otherwise blow the step's sim-time deadline before the elevation is ever checked.
            c.waitingForWall("the sun to reach " + tag);
            return false;
        }
        if (startFrame < 0) { startFrame = c.frame; Profiler_Reset(); }
        timing.frame();
        if (c.frame - startFrame < 60) return false;
        std::vector<double> sorted = timing.ms;
        std::sort(sorted.begin(), sorted.end());
        double sum = 0.0; for (double v : sorted) sum += v;
        c.metric(tag + ": frame mean", sorted.empty() ? 0.0 : sum / (double)sorted.size(), "ms");
        c.metric(tag + ": gpu:sky", std::max(0.0, Profiler_ZoneMeanMs("gpu:sky")), "ms");
        c.metric(tag + ": Main pass", std::max(0.0, Profiler_ZoneMeanMs("Main pass")), "ms");
        c.shot(tag, 100.0); // tolerance 100: saves the shot, always passes
        return true;
    });
}
}

SCENARIO("sky/half-res-views") {
    s.tags = { "sky", "perf" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day", "--no-hud" };
    s.timeout = 3600.0;
    s.record = false;
    s.needsRender = true;

    s.step("settle", 900.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (!(c.T >= 2.0 && WorldIdle())) return false;
        up = c.spawnDirLocal();
        ax = Vector3Normalize(Vector3CrossProduct(up, { 0, 1, 0 }));
        groundR = c.field->radius + std::max(0.0f, c.field->elevation(up));
        return true;
    });

    AddView(s, "sky noon", 45.0f, true, true, [](ScenarioCtx& c) {
        const Vector3 eye = Vector3Scale(up, groundR + 2.0f);
        c.camera(eye, Vector3Add(eye, Vector3Scale(ax, 200.0f)), up); // horizon and clouds
    });
    AddView(s, "sky dawn", 2.0f, true, true, [](ScenarioCtx& c) {
        const Vector3 eye = Vector3Scale(up, groundR + 2.0f);
        c.camera(eye, Vector3Add(eye, Vector3Scale(c.body->dirToLocal(Vector3Normalize(c.world.sunDirection)), 1000.0f)), up); // the sun
    });
    AddView(s, "sky night", -30.0f, false, true, [](ScenarioCtx& c) {
        const Vector3 eye = Vector3Scale(up, groundR + 2.0f);
        c.camera(eye, Vector3Add(eye, Vector3Scale(ax, 200.0f)), up); // stars
    });
    AddView(s, "sky orbit", 0.0f, true, false, [](ScenarioCtx& c) {
        c.camera(Vector3Scale(up, groundR + 50000.0f), { 0, 0, 0 }, up);
    });
}
