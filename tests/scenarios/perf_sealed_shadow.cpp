 // perf/sealed-shadow (#4848): the sealed-shadow skip's A/B. Two held views, 10 s each, reporting frame
 // mean/p95 and the profiler zones gpu:terrain, gpu:parts, Main pass. Run once with the default
 // RAYLIBGAME_SEALED_SHADOW_SKIP=1 and once with =0 (staging's lookups always) and compare the metrics.
 // The cave view is sealed (fragSky == 0); the ground view at night is also a skipped case (NdotL <= 0).
#include "profiler.h"
#include "scenario.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <string>
#include <vector>

namespace {
struct State { bool found = false; Vector3 at{}, up{}, e1{}, e2{}; } S;
struct Timed {
    std::vector<double> ms; std::chrono::steady_clock::time_point last{}; bool started = false;
    void frame() {
        const auto now = std::chrono::steady_clock::now(); // wall-clock: metric: real frame intervals for the frame mean/p95 report, not a wait
        if (started) ms.push_back(std::chrono::duration<double, std::milli>(now - last).count());
        last = now; started = true;
    }
    void reset() { ms.clear(); started = false; }
};
void Report(ScenarioCtx& c, const std::string& tag, Timed& t) {
    std::vector<double> s = t.ms; std::sort(s.begin(), s.end());
    double sum = 0.0; for (double v : s) sum += v;
    c.metric(tag + ": frame mean", s.empty() ? 0.0 : sum / s.size(), "ms");
    c.metric(tag + ": frame p95", s.empty() ? 0.0 : s[std::min(s.size() - 1, (size_t)(0.95 * s.size()))], "ms");
    for (const char* z : { "gpu:terrain", "gpu:parts", "Main pass" }) c.metric(tag + ": " + z, std::max(0.0, Profiler_ZoneMeanMs(z)), "ms");
    c.check(tag + ": at least 30 frames timed", s.size() >= 30, std::to_string(s.size()));
}
}

SCENARIO("perf/sealed-shadow") {
    s.tags = { "perf", "render", "planet" };
    s.world = ScenarioWorld::Planet;
    s.needsRender = true;
    s.record = false;
    s.timeout = 300.0;
    s.args = { "--sun-elev", "-30" }; // night: the ground view is also a skipped case (upward-facing ground has NdotL <= 0)
    s.env = { { "RAYLIBGAME_CAMERA_LIGHT", "1" }, { "RAYLIBGAME_WEATHER_FORCE", "0" }, { "RAYLIBGAME_ANIMALS", "0" } };

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("the nearest cavern", 30.0, [](ScenarioCtx& c) {
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        std::vector<Vector3> at; std::vector<float> radii;
        c.field->caveMouthsList(home, 3000.0f, 4, at, &radii); // kind 4: a cavern's centre
        float best = 1e30f;
        for (size_t i = 0; i < at.size(); ++i) {
            const float d = Vector3Distance(Vector3Scale(Vector3Normalize(at[i]), c.field->radius), Vector3Scale(home, c.field->radius));
            if (d < best) { best = d; S.at = at[i]; S.found = true; }
        }
        if (!c.check("a cavern within 3 km of the start", S.found)) { c.fail("no cavern"); return true; }
        S.up = Vector3Normalize(S.at);
        S.e1 = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        S.e2 = Vector3CrossProduct(S.up, S.e1);
        c.metric("cavern depth under the surface (m)", c.field->radius + c.field->elevation(S.up) - Vector3Length(S.at), "m");
        return true;
    });
    s.step("cave view built", 90.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        const Vector3 eye = Vector3Add(S.at, Vector3Scale(S.up, 3.0f));
        c.camera(eye, Vector3Add(eye, Vector3Scale(S.e1, 20.0f)), S.up);
        c.waitingFor("the cavern's terrain built (an idle world)");
        return c.t > 2.0 && WorldIdle();
    });
    s.step("measure cave", 20.0, [](ScenarioCtx& c) {
        static Timed t;
        if (c.t < 0.02) { t.reset(); Profiler_Reset(); }
        const Vector3 eye = Vector3Add(S.at, Vector3Scale(S.up, 3.0f));
        c.camera(eye, Vector3Add(eye, Vector3Scale(S.e1, 20.0f)), S.up);
        t.frame();
        if (c.t <= 10.0) return false;
        Report(c, "cave", t);
        return true;
    });
    s.step("ground view built", 90.0, [](ScenarioCtx& c) {
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 }));
        const float r0 = c.field->radius + c.field->elevation(home);
        c.camera(Vector3Scale(home, r0 + 8.0f), Vector3Scale(Vector3Normalize(Vector3Add(Vector3Scale(home, r0), Vector3Scale(ax, 30.0f))), r0), home);
        c.waitingFor("the ground view's terrain built (an idle world)");
        return c.t > 2.0 && WorldIdle();
    });
    s.step("measure ground", 20.0, [](ScenarioCtx& c) {
        static Timed t;
        if (c.t < 0.02) { t.reset(); Profiler_Reset(); }
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 }));
        const float r0 = c.field->radius + c.field->elevation(home);
        c.camera(Vector3Scale(home, r0 + 8.0f), Vector3Scale(Vector3Normalize(Vector3Add(Vector3Scale(home, r0), Vector3Scale(ax, 30.0f))), r0), home);
        t.frame();
        if (c.t <= 10.0) return false;
        Report(c, "ground", t);
        return true;
    });
}
