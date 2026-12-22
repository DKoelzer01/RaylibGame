// visual/srgb-terrain-views (#4841): the terrain colour array's look as still views for a before/after picture sheet:
// near ground (mud), the same spot from ~500 m and a basalt volcano flank from ~1.5 km, each at noon and at dusk.
// Judges only that the sites were found. Run it with --record-on-cue: the recording starts at the first settled view.
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>

namespace {
constexpr int kHoldFrames = 90; // still frames after a view settles (3 samples at --record-every 30)

struct Site { Vector3 dir{}; bool found = false; };
struct State { Site ground, hill; bool cued = false; long hold = -1; double idleAt = -1.0; };
State st;

Vector3 Tangent(Vector3 up) { return Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 })); }

Vector3 Offset(ScenarioCtx& c, Vector3 dir, float x, float y) { // the direction x, y metres along the ground from dir
    const Vector3 a = Tangent(dir), b = Vector3CrossProduct(dir, a);
    return Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Add(Vector3Scale(a, x), Vector3Scale(b, y))));
}

bool Is(ScenarioCtx& c, Vector3 dir, VoxelMaterial m) {
    const float e = c.field->elevation(dir);
    if (e < 0.5f || c.field->waterSourceAt(dir).kind != 0) return false;
    return c.field->materialLod(Vector3Scale(dir, c.field->radius + e - 0.3f), 1.0f, 0.0f, dir) == m;
}

// The nearest spot (square rings out to `reach`) where m covers the centre and 4 points `patch` metres around it.
Site Find(ScenarioCtx& c, VoxelMaterial m, float step, float reach, float patch, bool volcano) {
    const Vector3 home = c.spawnDirLocal();
    for (int r = 0; r * step <= reach; ++r)
        for (int i = -r; i <= r; ++i)
            for (int j = -r; j <= r; ++j) {
                if (std::max(std::abs(i), std::abs(j)) != r) continue;
                const Vector3 d = Offset(c, home, i * step, j * step);
                if (volcano) {
                    const float w = c.field->volcanoWeight(Vector3Scale(d, c.field->radius));
                    if (w < 0.4f || w > 0.75f) continue;
                }
                if (Is(c, d, m) && Is(c, Offset(c, d, patch, 0), m) && Is(c, Offset(c, d, -patch, 0), m) &&
                    Is(c, Offset(c, d, 0, patch), m) && Is(c, Offset(c, d, 0, -patch), m))
                    return { d, true };
            }
    return {};
}

// An eye `dist` metres from the site and `height` over its own ground, in the direction with the most open sight line.
void Place(ScenarioCtx& c, Vector3 dir, float dist, float height, Vector3& eye, Vector3& target, Vector3& back) {
    const float R = c.field->radius;
    target = Vector3Scale(dir, R + c.field->elevation(dir));
    float best = -1e30f;
    for (int k = 0; k < 16; ++k) {
        const float a = 6.2831853f * k / 16.0f;
        const Vector3 d = Offset(c, dir, dist * cosf(a), dist * sinf(a));
        const Vector3 e = Vector3Scale(d, R + std::max(0.0f, c.field->elevation(d)) + height);
        float clear = 1e30f;
        for (int i = 1; i < 20; ++i) {
            const Vector3 p = Vector3Lerp(e, target, i / 22.0f);
            clear = std::min(clear, Vector3Length(p) - R - c.field->elevation(Vector3Normalize(p)));
        }
        if (clear > best) { best = clear; eye = e; }
    }
    const Vector3 flat = Vector3Subtract(eye, target);
    back = Vector3Normalize(Vector3Subtract(flat, Vector3Scale(dir, Vector3DotProduct(flat, dir))));
}

void View(ScenarioDef& s, const std::string& name, bool hill, float dist, float height, float sunElevDeg) {
    s.step(name, 120.0, [name, hill, dist, height, sunElevDeg](ScenarioCtx& c) {
        const Site& site = hill ? st.hill : st.ground;
        Vector3 eye{}, target{}, back{};
        Place(c, site.dir, dist, height, eye, target, back);
        gScenarioCamera = true;
        c.camera(eye, target, Vector3Normalize(eye));
        // the sun from behind the camera and to one side, at the view's elevation over the site
        const Vector3 flat = Vector3Normalize(Vector3Add(back, Vector3CrossProduct(site.dir, back)));
        const float a = sunElevDeg * DEG2RAD;
        c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(site.dir, sinf(a)), Vector3Scale(flat, cosf(a)))));
        c.waitingFor("the view's terrain built (an idle world), then 2 s and the still frames");
        if (st.idleAt < 0 && c.t > 1.0 && WorldIdle()) st.idleAt = c.t;
        if (st.idleAt < 0 || c.t < st.idleAt + 2.0) return false;
        if (st.hold < 0) {
            st.hold = c.frame;
            if (!st.cued) { c.cue(); st.cued = true; }
            c.note(TextFormat("view '%s' settled at frame %ld", name.c_str(), c.frame));
        }
        if (c.frame - st.hold < kHoldFrames) return false;
        st.hold = -1;
        st.idleAt = -1.0;
        return true;
    });
}
}

SCENARIO("visual/srgb-terrain-views") {
    s.tags = { "visual", "planet" };
    s.world = ScenarioWorld::Planet;
    s.needsRender = true;
    s.record = false;
    s.timeout = 900.0;
    s.env = { { "RAYLIBGAME_WEATHER_FORCE", "0" }, { "RAYLIBGAME_ANIMALS", "0" } };

    s.step("find the sites", 30.0, [](ScenarioCtx& c) {
        st = State{};
        st.ground = Find(c, VoxelMaterial::Mud, 10.0f, 6000.0f, 2.0f, false);
        c.check("a mud patch near the start", st.ground.found);
        if (!st.ground.found) st.ground = Find(c, VoxelMaterial::Gravel, 10.0f, 6000.0f, 2.0f, false);
        st.hill = Find(c, VoxelMaterial::Basalt, 500.0f, 60000.0f, 30.0f, true);
        c.check("a basalt volcano flank", st.hill.found);
        if (!st.ground.found) st.ground = { c.spawnDirLocal(), true };
        if (!st.hill.found) st.hill = st.ground;
        return true;
    });

    View(s, "near noon", false, 4.0f, 1.7f, 60.0f);
    View(s, "near dusk", false, 4.0f, 1.7f, 6.0f);
    View(s, "500 m noon", false, 500.0f, 80.0f, 60.0f);
    View(s, "500 m dusk", false, 500.0f, 80.0f, 6.0f);
    View(s, "far hillside noon", true, 1500.0f, 120.0f, 60.0f);
    View(s, "far hillside dusk", true, 1500.0f, 120.0f, 6.0f);
    s.step("done", 1.0, [](ScenarioCtx&) { gScenarioCamera = false; return true; });
}
