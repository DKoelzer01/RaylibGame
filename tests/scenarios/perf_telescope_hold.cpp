// perf/telescope-hold (#2368, playtest 2026-11-29: "Telescope drops fps down to 10-20. LOD nodes increases forever at
// ~200-500 per second."): the player stands at the start on foot and looks at the highest ground 2-8 km away through the
// telescope at 64x for 15 s, holding still (the planet turns under them, the view carried with the body as in play), then
// lowers it for 5 s. The telescope runs the game's own way (Telescope_Update every frame, on foot). Reported: the LOD node
// count each second, the builds asked for, the cache, and the frame times. Checked: the node count levels off while the
// view holds still (its growth over the last 5 s zoomed, once the zoomed view is built: ~8 s on the sandbox).
#include "scenario.h"
#include "inventory.h"
#include "player.h"
#include "telescope.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace {
constexpr double kZoomSeconds = 15.0, kAfterSeconds = 5.0;
constexpr float kZoom = 64.0f;
struct State {
    bool placed = false, settled = false, opened = false;
    double t0 = 0.0, nextSample = 0.0;
    Vector3 peakL{};                 // body-local: the ground point looked at
    std::vector<int> nodes;          // once a second
    std::vector<float> frameMs;
    WorldStats atOpen{}, atClose{};
} S;

// Look at the peak: player.forward from the eye to it, set every frame (the body-local aim held, as a still player's is).
void Aim(ScenarioCtx& c) {
    const Vector3 eyeL = c.body->toLocal(c.world.camera.position);
    player.forward = c.body->dirToWorld(Vector3Normalize(Vector3Subtract(S.peakL, eyeL)));
}

float Pct(std::vector<float> v, double q) {
    if (v.empty()) return 0.0f;
    std::sort(v.begin(), v.end());
    return v[std::min(v.size() - 1, (size_t)(q * (double)v.size()))];
}
}

SCENARIO("perf/telescope-hold") {
    s.tags = { "perf", "terrain", "telescope" };
    s.world = ScenarioWorld::Planet;
    s.record = false; // a recording fixes the frame time
    s.timeout = 240.0;

    s.step("an idle world", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && WorldIdle();
    });
    s.step("stand at the start looking at the far high ground", 90.0, [](ScenarioCtx& c) {
        Planetoid& b = *c.body;
        if (!S.placed) {
            S = State{};
            player.spawnOn(c.world, b, c.spawnDirWorld());
            // The highest ground 2-8 km out (seed 42: a 1650 m peak, perf/flyby-gaps), so the zoomed cone is full of far terrain.
            const Vector3 home = c.spawnDirLocal();
            const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(home, fabsf(home.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
            const Vector3 t2 = Vector3CrossProduct(home, t1);
            const float R = c.field->radius;
            float bestE = -1e30f; Vector3 peak = home;
            for (float a = -8000.0f; a <= 8000.0f; a += 200.0f)
                for (float bb = -8000.0f; bb <= 8000.0f; bb += 200.0f) {
                    if (a * a + bb * bb < 2000.0f * 2000.0f) continue;
                    const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Add(Vector3Scale(t1, a / R), Vector3Scale(t2, bb / R))));
                    const float e = c.field->elevation(d);
                    if (e > bestE) { bestE = e; peak = d; }
                }
            S.peakL = Vector3Scale(peak, R + bestE);
            c.metric("height of the ground looked at (m)", bestE, "m");
            c.metric("distance to it (km)", Vector3Distance(Vector3Scale(home, R), S.peakL) / 1000.0f, "km");
            if (inventory.count("telescope") == 0) inventory.add("telescope", 1);
            S.placed = true; S.t0 = c.T;
            return false;
        }
        Aim(c);
        c.waitingFor("grounded, 2 s settled and an idle world");
        if (!player.grounded) { S.t0 = c.T; return false; }
        return c.T - S.t0 > 2.0 && WorldIdle();
    });
    s.step("64x zoom held still for 15 s", 60.0, [](ScenarioCtx& c) {
        Aim(c);
        if (!S.opened) {
            Telescope_SetActive(c.world, true);
            telescope.zoom = kZoom;
            S.opened = true; S.t0 = c.T; S.nextSample = 0.0;
            S.atOpen = GetWorldStats();
            return false;
        }
        const double t = c.T - S.t0;
        S.frameMs.push_back(GetFrameTime() * 1000.0f); // wall-clock: the frame time is what this perf scenario reports
        if (t >= S.nextSample) {
            const WorldStats w = GetWorldStats();
            S.nodes.push_back(w.nodes);
            c.note(TextFormat("t %.0f s: %d nodes (%d cached, %d preload), %lld builds asked for, %lld built, %d drawn, %d uncovered",
                              t, w.nodes, w.cachedNodes, w.preloadNodes, w.requests - S.atOpen.requests, w.built - S.atOpen.built, w.chunks, w.lodUncovered));
            S.nextSample += 1.0;
        }
        if (t < kZoomSeconds) return false;
        if (!telescope.active) { c.fail("the telescope closed by itself"); return true; }
        S.atClose = GetWorldStats();
        const int n10 = S.nodes.size() > 10 ? S.nodes[10] : S.nodes.front(), n15 = S.atClose.nodes;
        const double growth = (n15 - n10) / (t - 10.0);
        c.metric("LOD nodes when raised", S.atOpen.nodes, "nodes");
        c.metric("LOD nodes after 10 s zoomed", n10, "nodes");
        c.metric("LOD nodes after 15 s zoomed", n15, "nodes");
        c.metric("builds asked for in 15 s zoomed", (double)(S.atClose.requests - S.atOpen.requests), "builds");
        c.metric("frame time zoomed p50 (ms)", Pct(S.frameMs, 0.5), "ms");
        c.metric("frame time zoomed p95 (ms)", Pct(S.frameMs, 0.95), "ms");
        c.metric("frame time zoomed worst (ms)", Pct(S.frameMs, 1.0), "ms");
        // Held still, the zoomed selection converges: after the first 10 s nothing new should be wanted (the playtest saw
        // 200-500 nodes a second, forever; before the #1602 cap reached staging this scenario saw ~2 750 a second).
        c.lt("LOD node growth over the last 5 s zoomed, held still (nodes/s; 200-500 in the #2368 playtest)", growth, 20.0);
        S.frameMs.clear();
        Telescope_SetActive(c.world, false);
        S.t0 = c.T;
        return true;
    });
    s.step("lowered for 5 s", 30.0, [](ScenarioCtx& c) {
        Aim(c);
        S.frameMs.push_back(GetFrameTime() * 1000.0f); // wall-clock: the frame time is what this perf scenario reports
        if (c.T - S.t0 < kAfterSeconds) return false;
        const WorldStats w = GetWorldStats();
        c.metric("LOD nodes 5 s after lowering", w.nodes, "nodes");
        c.metric("frame time after lowering worst (ms)", Pct(S.frameMs, 1.0), "ms");
        return true;
    });
}
