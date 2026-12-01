// caves/fissure-view (#1076): a look inside a fault fissure - the one nearest the start among the fissures along the
// planet's fault lines (fault points over the planet, nearest first; each one's fissures from the cave graph's markers).
// The eye on its axis at the middle, lit by a light at the eye (RAYLIBGAME_CAMERA_LIGHT), turned along the slot both
// ways, up to its roof and down to its bottom once the terrain there is built. Checks, by rays from the middle: it is
// open, narrow (1-8 m wall to wall), three times as tall as wide or more, it runs 30 m or more, and it is closed at the
// top (rock between its roof and the ground). The pictures are kept for a person to judge.
#include "cavekinds.h"
#include "scenario.h"
#include "strata.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

namespace {
struct State { bool found = false; Vector3 at{}, up{}, ax{}, across{}; float halfHeight = 0.0f; } S; // ax: along the slot; across: wall to wall
}

SCENARIO("caves/fissure-view") {
    s.tags = { "caves" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_CAMERA_LIGHT", "1" } };
    s.timeout = 400.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("the nearest fissure", 150.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const Vector3 home = f.findSpawnDir(c.body->seed);
        // Points near a fault line over the planet: 200000 evenly spread directions (~0.5 km apart on a 60 km planet).
        constexpr int kDirs = 200000;
        std::vector<std::pair<float, Vector3>> onLine; // distance from the start along the ground, the direction
        int inRegion = 0;
        for (int i = 0; i < kDirs; ++i) {
            const float y = 1.0f - 2.0f * (i + 0.5f) / kDirs, r = sqrtf(1.0f - y * y), a = 2.39996323f * i;
            const Vector3 d = { r * cosf(a), y, r * sinf(a) };
            float region = 0.0f;
            const float v = Strata_FaultValue(Vector3Scale(d, f.radius), f.terrainSeed(), &region);
            inRegion += region > 0.0f;
            if (region >= 0.3f && fabsf(v) < 0.012f) onLine.push_back({ f.radius * Vector3Distance(d, home), d }); // within ~300 m of the line
        }
        std::sort(onLine.begin(), onLine.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        c.metric("fault regions (share of the planet)", (float)inRegion / kDirs, "");
        c.metric("points near a fault line", (float)onLine.size(), "");
        // How far a ray from p runs before rock (0.25 m steps, at most `far`).
        auto run = [&](Vector3 p, Vector3 dir, float far) {
            float t = 0.25f;
            for (; t < far; t += 0.25f) if (f.baseDensity(Vector3Add(p, Vector3Scale(dir, t))) >= ISO_LEVEL) break;
            return t;
        };
        std::vector<Vector3> mids;
        std::vector<float> radii;
        std::vector<PlanetField::CaveSpan> spans;
        int listed = 0, openAtMiddle = 0;
        float width = 0.0f, height = 0.0f, length = 0.0f, roof = 0.0f, cover = 0.0f, dist = 0.0f, halfLen = 0.0f;
        for (size_t k = 0; k < onLine.size() && k < 80 && !S.found; ++k) {
            f.caveMouthsList(onLine[k].second, 200.0f, 6, mids, &radii);
            for (size_t m = 0; m < mids.size() && !S.found; ++m) {
                ++listed;
                const Vector3 at = mids[m];
                if (f.baseDensity(at) >= ISO_LEVEL) continue;
                ++openAtMiddle;
                // The fissure's segment at its middle: the run and the across direction.
                f.caveSpansNear(Vector3SubtractValue(at, 2.0f), Vector3AddValue(at, 2.0f), spans);
                const PlanetField::CaveSpan* best = nullptr;
                for (const auto& sp : spans)
                    if (sp.kind == (int)CaveKind::Fissure && (Vector3Distance(sp.a, at) < 0.5f || Vector3Distance(sp.b, at) < 0.5f)) best = &sp;
                if (!best) continue;
                const Vector3 up = Vector3Normalize(at), ax = Vector3Normalize(Vector3Subtract(best->b, best->a)), across = Vector3Normalize(best->up);
                const Vector3 rise = Vector3CrossProduct(across, ax); // up the slot (it may lean)
                const Vector3 riseUp = Vector3DotProduct(rise, up) < 0.0f ? Vector3Negate(rise) : rise;
                const float w = run(at, across, 20.0f) + run(at, Vector3Negate(across), 20.0f);
                const float hUp = run(at, riseUp, 80.0f), hDown = run(at, Vector3Negate(riseUp), 80.0f);
                const float len = run(at, ax, 150.0f) + run(at, Vector3Negate(ax), 150.0f);
                // The one to look at: roomy enough for the eye, and a real slot.
                if (w < 1.0f || w > 8.0f || hUp + hDown < 3.0f * w || len < 30.0f) continue;
                S.found = true; S.at = at; S.up = up; S.ax = ax; S.across = across; S.halfHeight = std::max(best->ra, best->rb);
                width = w; height = hUp + hDown; length = len; roof = hUp; halfLen = radii[m]; dist = onLine[k].first;
                const Vector3 top = Vector3Add(at, Vector3Scale(riseUp, hUp)), topDir = Vector3Normalize(top);
                cover = f.radius + f.elevation(topDir) - Vector3Length(top);
            }
        }
        c.metric("fissures listed", (float)listed, "");
        c.metric("fissures open at the middle", (float)openAtMiddle, "");
        if (!c.check("a fault fissure to look at", S.found)) { c.fail("no fissure"); return true; }
        c.metric("fissure distance from the start (m)", dist, "m");
        c.metric("fissure half-length (m)", halfLen, "m");
        c.metric("width at the middle (m)", width, "m");
        c.metric("height at the middle (m)", height, "m");
        c.metric("open run along the slot from the middle (m)", length, "m");
        c.metric("rock over its roof (m)", cover, "m");
        c.check("narrow: 1-8 m wall to wall", width >= 1.0f && width <= 8.0f, std::to_string(width));
        c.check("three times as tall as wide, or more", height >= 3.0f * width, std::to_string(height) + " m tall, " + std::to_string(width) + " m wide");
        c.check("it runs 30 m or more", length >= 30.0f, std::to_string(length));
        c.check("closed at the top: 3 m of rock or more over the roof", roof < 79.0f && cover >= 3.0f, std::to_string(cover));
        return true;
    });
    s.step("built", 240.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        c.camera(S.at, Vector3Add(S.at, Vector3Scale(S.ax, 20.0f)), S.up);
        c.waitingFor("the fissure's terrain built (an idle world)");
        return c.t > 3.0 && WorldIdle();
    });
    for (int k = 0; k < 5; ++k) {
        s.step("look " + std::to_string(k), 4.0, [k](ScenarioCtx& c) {
            if (!S.found) return true;
            if (k == 0 && c.t < 0.05) c.cue();
            // Along the slot, back along it, up to the roof, down to the bottom, and along it from lower down.
            const Vector3 eye = k == 4 ? Vector3Subtract(S.at, Vector3Scale(S.up, 0.45f * S.halfHeight)) : S.at;
            const Vector3 dir = k == 0 || k == 4 ? S.ax : k == 1 ? Vector3Negate(S.ax) : k == 2 ? Vector3Add(S.up, Vector3Scale(S.ax, 0.35f)) : Vector3Subtract(Vector3Scale(S.ax, 0.35f), S.up);
            c.camera(eye, Vector3Add(eye, Vector3Scale(dir, 20.0f)), S.up);
            if (c.t > 1.5) c.grab("look" + std::to_string(k));
            return c.t > 2.0;
        });
    }
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("inside a fault fissure (#1076): for a person to judge"); return true; });
}
