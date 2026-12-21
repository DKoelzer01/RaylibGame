// visual/mana-field (#2581 PR 4): translucent ground. Three mana fields (placed ground painted VoxelMaterial::ManaField) on
// the sandbox: one floating, one half sunk in the ground, a big one further out. The opaque terrain leaves them out (the
// ground under the sunk one is drawn), near nodes carry their shells and the translucent queue draws them. The camera
// looks at all three, then along the ground through the sunk one, then from inside the big one.
// RAYLIBGAME_TRANSLUCENT=0 draws them as opaque ground (A/B).
#include "scenario.h"
#include "player.h"
#include "translucent.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <vector>

namespace {
Vector3 feet{}, up{}, fwd{}, right{}; // body-local
Vector3 floating{}, sunk{}, big{};
int ShellNodes(const Planetoid& p) {
    int n = 0;
    for (const auto& kv : p.nodes) n += kv.second->transMesh.vaoId > 0;
    return n;
}
void Field(ScenarioCtx& c, Vector3 centre, float radius) {
    TerrainEdit e{};
    e.fill = true; e.center = centre; e.radius = radius; e.paint = (int)VoxelMaterial::ManaField;
    ApplyTerrainEdit(*c.body, e, EditCause::Test);
}
}

SCENARIO("visual/mana-field") {
    s.tags = { "world", "terrain", "visual", "magic", "gpu-only" }; // (#4964) translucent shells: fill-heavy, meaningless on llvmpipe
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.step("three mana fields beside the player", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        feet = c.body->toLocalD(player.position).toFloat();
        up = c.body->dirToLocal(Vector3Normalize(player.up));
        const Vector3 f = c.body->dirToLocal(player.forward);
        fwd = Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up)));
        fwd = Vector3Length(fwd) < 1e-3f ? Vector3Normalize(Vector3CrossProduct(up, { 0, 0, 1 })) : Vector3Normalize(fwd);
        right = Vector3Normalize(Vector3CrossProduct(fwd, up));
        auto at = [](float f, float r, float u) { return Vector3Add(feet, Vector3Add(Vector3Scale(fwd, f), Vector3Add(Vector3Scale(right, r), Vector3Scale(up, u)))); };
        floating = at(6.0f, -2.0f, 2.2f);
        sunk = at(6.0f, 3.0f, 0.0f);
        big = at(16.0f, 0.0f, 2.0f);
        Field(c, floating, 1.2f);
        Field(c, sunk, 1.6f);
        Field(c, big, 3.0f);
        return true;
    });
    s.step("the fields from behind the player", 10.0, [](ScenarioCtx& c) {
        const Vector3 eye = Vector3Add(Vector3Subtract(feet, Vector3Scale(fwd, 2.0f)), Vector3Scale(up, 2.5f));
        c.camera(eye, Vector3Add(Vector3Add(feet, Vector3Scale(fwd, 9.0f)), Vector3Scale(up, 1.0f)), up);
        c.waitingFor("the edited nodes rebuilt with their shells");
        if (c.t < 1.0 || !WorldIdle()) return false;
        const int shells = ShellNodes(*c.body);
        c.metric("nodes with a field shell", (float)shells);
        if (Translucent_Enabled()) {
            c.check("near nodes carry field shells", shells > 0);
            c.check("the shells are queued for the translucent pass", Translucent_LastCount() > 0);
        } else {
            c.eq("A/B off: no shells (the fields are opaque ground)", shells, 0);
        }
        return c.t > 3.0; // (hold the view for the capture)
    });
    s.step("along the ground through the sunk field", 5.0, [](ScenarioCtx& c) {
        const Vector3 eye = Vector3Add(Vector3Add(sunk, Vector3Scale(right, -5.0f)), Vector3Scale(up, 0.6f));
        c.camera(eye, Vector3Add(sunk, Vector3Scale(up, 0.3f)), up);
        return c.t > 2.5;
    });
    s.step("from inside the big field", 5.0, [](ScenarioCtx& c) {
        c.camera(Vector3Add(big, Vector3Scale(fwd, -1.0f)), Vector3Add(big, Vector3Scale(fwd, -10.0f)), up);
        return c.t > 2.5;
    });
    // The fields expire (TerrainEdit::unfill) while the camera looks along the ground through the sunk one: they go, the
    // ground stays as it was (user 2026-11-30: no blend with the ground, before, during or after).
    s.step("the fields expire", 10.0, [](ScenarioCtx& c) {
        const Vector3 eye = Vector3Add(Vector3Add(sunk, Vector3Scale(right, -5.0f)), Vector3Scale(up, 1.2f));
        c.camera(eye, Vector3Add(sunk, Vector3Scale(fwd, 4.0f)), up);
        static bool gone = false;
        if (c.t < 1.0) return false;
        if (!gone) {
            gone = true;
            const std::pair<Vector3, float> fields[] = { { floating, 1.2f }, { sunk, 1.6f }, { big, 3.0f } };
            for (const auto& f : fields) {
                TerrainEdit e{}; e.unfill = true; e.center = f.first; e.radius = f.second;
                ApplyTerrainEdit(*c.body, e, EditCause::Test);
            }
        }
        static int peakFading = 0;
        int fading = 0;
        for (const auto& kv : c.body->nodes) fading += kv.second->transFading.vaoId > 0;
        peakFading = std::max(peakFading, fading);
        c.waitingFor("the nodes rebuilt without the fields");
        if (c.t < 2.0 || !WorldIdle()) return false;
        c.eq("no field shells left", ShellNodes(*c.body), 0);
        if (c.t > 3.4) { // (#2775) the expired shells dissolved (0.5 s) and were freed
            c.check("the expired shells dissolved rather than vanishing", peakFading > 0);
            c.eq("dissolved shells freed", fading, 0);
        }
        c.check("no field material left in the ground", c.body->materialAt(sunk) != VoxelMaterial::ManaField && c.body->materialAt(big) != VoxelMaterial::ManaField);
        c.check("the field's space is air again", c.body->densityAt(floating) < ISO_LEVEL && c.body->densityAt(big) < ISO_LEVEL);
        return c.t > 3.5;
    });
}

// perf/mana-field (#2581 PR 4): what translucent ground costs. Twelve fields (r 1.5-3 m) in a ring 8-20 m around the
// player, the camera over them for 5 s, frame times timed by the scenario (wall clock). A/B: RAYLIBGAME_TRANSLUCENT=0
// meshes the same fields as opaque ground. Reports the shells' nodes and triangles and the translucent queue's items.
namespace {
std::vector<double> perfMs;
std::chrono::steady_clock::time_point perfLast{};
}

SCENARIO("perf/mana-field") {
    s.tags = { "world", "terrain", "perf", "magic" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.step("twelve mana fields around the player", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        feet = c.body->toLocalD(player.position).toFloat();
        up = c.body->dirToLocal(Vector3Normalize(player.up));
        fwd = Vector3Normalize(Vector3CrossProduct(up, { 0, 0, 1 }));
        right = Vector3Normalize(Vector3CrossProduct(fwd, up));
        for (int i = 0; i < 12; ++i) {
            const float a = i * (2.0f * PI / 12.0f), r = 8.0f + 12.0f * (i % 3) / 2.0f;
            const Vector3 p = Vector3Add(feet, Vector3Add(Vector3Scale(fwd, r * cosf(a)), Vector3Add(Vector3Scale(right, r * sinf(a)), Vector3Scale(up, (i % 2) ? 1.5f : 0.0f))));
            Field(c, p, 1.5f + 0.75f * (i % 3));
        }
        return true;
    });
    s.step("settle", 20.0, [](ScenarioCtx& c) {
        c.camera(Vector3Add(feet, Vector3Add(Vector3Scale(up, 12.0f), Vector3Scale(fwd, -22.0f))), feet, up);
        c.waitingFor("the edited nodes rebuilt");
        return c.t > 1.0 && WorldIdle();
    });
    s.step("hold the view 5 s, timing frames", 15.0, [](ScenarioCtx& c) {
        c.camera(Vector3Add(feet, Vector3Add(Vector3Scale(up, 12.0f), Vector3Scale(fwd, -22.0f))), feet, up);
        const auto now = std::chrono::steady_clock::now(); // wall-clock: a timing metric
        static bool started = false;
        if (started) perfMs.push_back(std::chrono::duration<double, std::milli>(now - perfLast).count());
        perfLast = now; started = true;
        if (c.t < 5.0) return false;
        std::vector<double> f = perfMs;
        std::sort(f.begin(), f.end());
        double sum = 0.0; for (double v : f) sum += v;
        auto pct = [&](double q) { return f[std::min(f.size() - 1, (size_t)(q * f.size()))]; };
        c.gt("frames timed", (double)f.size(), 60.0);
        if (f.empty()) return true;
        c.metric("frame mean", sum / f.size(), "ms");
        c.metric("frame p50", pct(0.5), "ms");
        c.metric("frame p95", pct(0.95), "ms");
        c.metric("frame p99", pct(0.99), "ms");
        c.metric("frame max", f.back(), "ms");
        int nodes = 0, tris = 0;
        for (const auto& kv : c.body->nodes) if (kv.second->transMesh.vaoId > 0) { ++nodes; tris += kv.second->transMesh.triangleCount; }
        c.metric("nodes with a field shell", nodes, "");
        c.metric("field shell triangles", tris, "");
        c.metric("translucent queue items", Translucent_LastCount(), "");
        if (Translucent_Enabled()) c.check("field shells built", nodes > 0);
        return true;
    });
}
