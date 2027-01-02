// sky/half-res-views (#4884): captures and times the half-resolution sky for on/off pixel comparison. The run sets the sky
// switch; the scenario only holds fixed views at fixed sun elevations and reports frame and sky-pass times (metrics only).
#include "scenario.h"
#include "menus.h"
#include "profiler.h"
#include "trees.h"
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
Vector3 leafBase{}, leafUp{};
float leafHeight = 0;
bool haveLeaf = false;

// One view held for 60 frames at the requested sun elevation, then reported and shot. The sun is set directly
// every step (as visual_ring_band_day does): --day pins world.sunDirection via sunOverride, so a
// SecondsToSunElevationAtCamera skip cannot reach dawn or night.
void AddView(ScenarioDef& s, const std::string& tag, float elev, std::function<void(ScenarioCtx&)> cam) {
    struct ViewState { long startFrame = -1; Timing timing; };
    auto state = std::make_shared<ViewState>();
    s.step(tag, 900.0, [state, tag, elev, cam](ScenarioCtx& c) {
        const float a = elev * DEG2RAD;
        c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(up, sinf(a)), Vector3Scale(ax, cosf(a)))));
        cam(c); // camera after the sun: the dawn view aims at sunDirection
        long& startFrame = state->startFrame;
        Timing& timing = state->timing;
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
    s.args = { "--no-hud" }; // no --day: it pins the sun via sunOverride, fighting the direct sun set in AddView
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

    AddView(s, "sky noon", 45.0f, [](ScenarioCtx& c) {
        const Vector3 eye = Vector3Scale(up, groundR + 2.0f);
        c.camera(eye, Vector3Add(eye, Vector3Scale(ax, 200.0f)), up); // horizon and clouds
    });
    AddView(s, "sky dawn", 2.0f, [](ScenarioCtx& c) {
        const Vector3 eye = Vector3Scale(up, groundR + 2.0f);
        c.camera(eye, Vector3Add(eye, Vector3Scale(c.body->dirToLocal(Vector3Normalize(c.world.sunDirection)), 1000.0f)), up); // the sun
    });
    AddView(s, "sky night", -30.0f, [](ScenarioCtx& c) {
        const Vector3 eye = Vector3Scale(up, groundR + 2.0f);
        c.camera(eye, Vector3Add(eye, Vector3Scale(ax, 200.0f)), up); // stars
    });
    AddView(s, "sky orbit", 45.0f, [](ScenarioCtx& c) {
        c.camera(Vector3Scale(up, groundR + 50000.0f), { 0, 0, 0 }, up);
    });
    AddView(s, "sky sun disc", 45.0f, [](ScenarioCtx& c) {
        const Vector3 eye = Vector3Scale(up, groundR + 40.0f);
        c.camera(eye, Vector3Add(eye, Vector3Scale(c.body->dirToLocal(Vector3Normalize(c.world.sunDirection)), 1000.0f)), up); // straight at the disc, well above any hill
    });
    s.step("pick a tree for the leaves view", 120.0, [](ScenarioCtx& c) {
        const Vector3 home = Vector3Scale(up, groundR);
        c.camera(Vector3Add(home, Vector3Scale(up, 40.0f)), Vector3Add(home, Vector3Scale(ax, 30.0f)), up);
        c.waitingFor("tree tiles near the start, an idle world");
        if (!c.body->trees) return c.t >= 60.0;
        if (c.t < 60.0 && (!WorldIdle() || c.body->trees->readyTilesNear(home, 300.0f) < 40)) return false;
        std::vector<Plant> plants;
        c.body->trees->plantsNear(home, 400.0f, plants);
        float bestHeight = 3.0f; // tallest tree: a bigger crown fills the frame than the nearest sapling-sized one
        for (const Plant& p : plants) if (p.tree() && p.height > bestHeight) { leafBase = p.base; leafUp = p.up; leafHeight = p.height; haveLeaf = true; bestHeight = p.height; }
        return true;
    });
    AddView(s, "sky leaves ridge", 20.0f, [](ScenarioCtx& c) {
        if (haveLeaf) {
            // Low eye, a few crown widths (-ax) from the trunk, looking up through the crown to its
            // full height: sky behind the leaf edges whatever the terrain does behind the tree.
            static bool logged = false;
            const float crown = std::max(leafHeight, 1.0f) * 1.3f;
            const float dist = std::clamp(0.45f * leafHeight, 6.0f, 12.0f);
            Vector3 eye = Vector3Add(leafBase, Vector3Add(Vector3Scale(ax, -dist), Vector3Scale(leafUp, 1.7f)));
            const Vector3 ed = Vector3Normalize(eye);
            const float groundRAtEye = c.field->radius + c.field->elevation(ed);
            if (Vector3Length(eye) < groundRAtEye + 1.7f) eye = Vector3Scale(ed, groundRAtEye + 1.7f);
            const Vector3 target = Vector3Add(leafBase, Vector3Scale(leafUp, crown));
            if (!logged) {
                logged = true;
                const Vector3 view = Vector3Normalize(Vector3Subtract(target, eye));
                c.metric("sky leaves ridge: tree height", leafHeight, "m");
                c.metric("sky leaves ridge: eye height over ground", Vector3Length(eye) - groundRAtEye, "m");
                c.metric("sky leaves ridge: view elevation", asinf(std::clamp(Vector3DotProduct(view, leafUp), -1.0f, 1.0f)) * RAD2DEG, "deg");
            }
            c.camera(eye, target, leafUp);
        } else {
            const Vector3 eye = Vector3Scale(up, groundR + 1.7f);
            c.camera(eye, Vector3Add(eye, Vector3Add(Vector3Scale(up, 12.0f), Vector3Scale(ax, 30.0f))), up);
        }
    });
    // (#4884) TAA turn: the same fixed eye as "sky noon", but the target rotates about up at a steady
    // 0.02 rad/frame after 12 settle frames, and one grab mid-turn. Angle comes from c.frame, never c.t,
    // so the grab frame has the same angle in the off and on runs.
    {
        auto startFrame = std::make_shared<long>(-1);
        s.step("sky turn", 900.0, [startFrame](ScenarioCtx& c) {
            const GameSettings saved = settings;
            settings.antiAliasing = 4; // TAA
            Settings_ApplyGraphics();
            const float a = 45.0f * DEG2RAD;
            c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(up, sinf(a)), Vector3Scale(ax, cosf(a)))));
            if (*startFrame < 0) *startFrame = c.frame;
            const long elapsed = c.frame - *startFrame;
            const float angle = elapsed < 12 ? 0.0f : (float)(elapsed - 12) * 0.02f;
            const Vector3 eye = Vector3Scale(up, groundR + 2.0f);
            c.camera(eye, Vector3Add(eye, Vector3Scale(Vector3RotateByAxisAngle(ax, up, angle), 200.0f)), up);
            if (elapsed < 36) return false;
            c.grab("sky turn");
            c.keepCapture("TAA mid-turn against sky and ridges, for an off/on pair");
            settings = saved;
            Settings_ApplyGraphics();
            return true;
        });
    }
}
