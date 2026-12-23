// visual/srgb-terrain-near (#4841): one still view of near ground at noon for the before/after picture: a camera 2 m over
// open ground with grass, mud or sand, and rock or gravel in front of it. Fails if the camera is inside solid ground.
// Run it with --record-on-cue: the recording starts when the view has settled.
#include "cliptelemetry.h"
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
constexpr int kHoldFrames = 90; // still frames after the view settles (3 samples at --record-every 30)
constexpr float kEyeHeight = 2.0f;

struct State { Vector3 dir{}, ahead{}; float score = 0.0f, share[3] = {}, retone = 0.0f; bool mud = false, placed = false; long hold = -1; double idleAt = -1.0; };
State st;

Vector3 Tangent(Vector3 up) { return Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 })); }

Vector3 Offset(ScenarioCtx& c, Vector3 dir, float x, float y) { // the direction x, y metres along the ground from dir
    const Vector3 a = Tangent(dir), b = Vector3CrossProduct(dir, a);
    return Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Add(Vector3Scale(a, x), Vector3Scale(b, y))));
}

// 0 grass, 1 mud / sand, 2 rock / gravel, -1 other or water
int Family(ScenarioCtx& c, Vector3 dir, bool* mud) {
    const float e = c.field->elevation(dir);
    if (e < 0.5f || c.field->waterSourceAt(dir).kind != 0) return -1;
    switch (c.field->materialLod(Vector3Scale(dir, c.field->radius + e - 0.3f), 1.0f, 0.0f, dir)) {
        case VoxelMaterial::Grass: return 0;
        case VoxelMaterial::Mud: if (mud) *mud = true; return 1;
        case VoxelMaterial::Sand: case VoxelMaterial::Clay: case VoxelMaterial::Silt: return 1;
        case VoxelMaterial::Rock: case VoxelMaterial::Gravel: case VoxelMaterial::Pebbles: case VoxelMaterial::Granite:
        case VoxelMaterial::Basalt: case VoxelMaterial::Sandstone: case VoxelMaterial::Limestone: return 2;
        default: return -1;
    }
}

bool Retoned(ScenarioCtx& c, Vector3 dir) {
    const VoxelMaterial m = c.field->materialLod(Vector3Scale(dir, c.field->radius + c.field->elevation(dir) - 0.3f), 1.0f, 0.0f, dir);
    return m == VoxelMaterial::Mud || m == VoxelMaterial::Gravel || m == VoxelMaterial::Basalt;
}

// The top solid height over the body's radius along dir (the meshed surface, not the generator's elevation).
float Surface(ScenarioCtx& c, Vector3 dir) {
    const float e = c.field->elevation(dir);
    for (float h = e + 30.0f; h > e - 10.0f; h -= 0.1f)
        if (c.field->density(Vector3Scale(dir, c.field->radius + h), c.body->edits.get()) >= ISO_LEVEL) return h;
    return e - 10.0f;
}

// Open ground: within 14 m the real surface is the generator's (no overhang) and stays within 1.5 m of the eye's ground.
bool Open(ScenarioCtx& c, Vector3 dir) {
    const float here = Surface(c, dir);
    for (float r : { 0.5f, 3.0f, 7.0f, 14.0f })
        for (int k = 0; k < 8; ++k) {
            const float a = 0.7853982f * k;
            const Vector3 d = Offset(c, dir, r * cosf(a), r * sinf(a));
            const float h = Surface(c, d);
            if (fabsf(h - here) > 1.5f || fabsf(h - c.field->elevation(d)) > 0.6f) return false;
        }
    return true;
}

// The nearest open spot and heading whose 3..12 m fan holds all three families (else the best seen).
void FindView(ScenarioCtx& c) {
    const Vector3 home = c.spawnDirLocal();
    constexpr float kStep = 12.0f, kReach = 3000.0f;
    for (int r = 0; r * kStep <= kReach; ++r)
        for (int i = -r; i <= r; ++i)
            for (int j = -r; j <= r; ++j) {
                if (std::max(std::abs(i), std::abs(j)) != r) continue;
                const Vector3 d = Offset(c, home, i * kStep, j * kStep);
                int seen = 0; // a coarse ring first: two families at least
                for (int k = 0; k < 6; ++k) {
                    const int f = Family(c, Offset(c, d, 7.0f * cosf(1.0471976f * k), 7.0f * sinf(1.0471976f * k)), nullptr);
                    if (f >= 0) seen |= 1 << f;
                }
                if ((seen & 6) == 0) continue;
                bool checked = false;
                for (int h = 0; h < 12; ++h) {
                    const float head = 0.5235988f * h;
                    int n[3] = {}, total = 0, retone = 0; // retone: mud, basalt, gravel (what "matched" changes)
                    bool mud = false;
                    for (float dist : { 3.0f, 4.0f, 5.0f, 6.0f, 8.0f, 10.0f, 12.0f })
                        for (int b = -3; b <= 3; ++b) {
                            const float a = head + 0.1745329f * b;
                            const Vector3 cell = Offset(c, d, dist * cosf(a), dist * sinf(a));
                            const int f = Family(c, cell, &mud);
                            ++total;
                            if (f >= 0) ++n[f];
                            if (f >= 1 && Retoned(c, cell)) ++retone;
                        }
                    const float least = (float)std::min({ n[0], n[1], n[2] }) / total;
                    const float changed = (float)retone / total;
                    if (changed < 0.15f) continue;
                    const float score = std::min(changed, 0.4f) + std::min((float)n[0] / total, 0.3f) + least;
                    if (score <= st.score) continue;
                    if (!checked) {
                        if (!Open(c, d)) break;
                        checked = true;
                    }
                    st.score = score;
                    st.dir = d;
                    st.ahead = Offset(c, d, 6.0f * cosf(head), 6.0f * sinf(head));
                    st.mud = mud;
                    st.retone = changed;
                    for (int f = 0; f < 3; ++f) st.share[f] = (float)n[f] / total;
                    if (changed >= 0.25f && n[0] >= total / 5 && least >= 0.1f) return;
                }
            }
}
}

SCENARIO("visual/srgb-terrain-near") {
    s.tags = { "visual", "planet" };
    s.world = ScenarioWorld::Planet;
    s.needsRender = true;
    s.record = false;
    s.expectNoClip = true;
    s.timeout = 900.0;
    s.env = { { "RAYLIBGAME_WEATHER_FORCE", "0" }, { "RAYLIBGAME_ANIMALS", "0" } };

    s.step("find the site", 60.0, [](ScenarioCtx& c) {
        st = State{};
        FindView(c);
        c.check("open ground with mud, basalt or gravel in view", st.retone >= 0.15f,
                TextFormat("mud/basalt/gravel %.2f; grass %.2f, mud/sand %.2f (mud %d), rock %.2f", st.retone, st.share[0], st.share[1], st.mud ? 1 : 0, st.share[2]));
        c.note(TextFormat("site dir %.7f %.7f %.7f, shares grass %.2f mud/sand %.2f (mud %d) rock %.2f", st.dir.x, st.dir.y,
                          st.dir.z, st.share[0], st.share[1], st.mud ? 1 : 0, st.share[2]));
        if (st.score <= 0.0f) c.fail("no such site");
        return true;
    });

    s.step("near noon", 180.0, [](ScenarioCtx& c) {
        static Vector3 eye{}, target{};
        if (!st.placed) { // (not c.t: a loading screen can run the step clock before the first call)
            st.placed = true;
            eye =Vector3Scale(st.dir, c.field->radius + Surface(c, st.dir) + kEyeHeight);
            target = Vector3Scale(st.ahead, c.field->radius + Surface(c, st.ahead));
        }
        gScenarioCamera = true;
        c.camera(eye, target, Vector3Normalize(eye));
        // noon light: 60 degrees up, from behind the camera and to one side
        const Vector3 flat = Vector3Subtract(eye, target);
        const Vector3 back = Vector3Normalize(Vector3Subtract(flat, Vector3Scale(st.dir, Vector3DotProduct(flat, st.dir))));
        const Vector3 side = Vector3Normalize(Vector3Add(back, Vector3CrossProduct(st.dir, back)));
        const float a = 60.0f * DEG2RAD;
        c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(st.dir, sinf(a)), Vector3Scale(side, cosf(a)))));
        c.waitingFor("the view's terrain built (an idle world), then 2 s and the still frames");
        if (st.idleAt < 0 && c.t > 1.0 && WorldIdle()) st.idleAt = c.t;
        if (st.idleAt < 0 || c.t < st.idleAt + 2.0) return false;
        if (st.hold < 0) {
            st.hold = c.frame;
            c.check("the camera is above ground", !ClipTelemetry_CameraInside());
            c.cue();
            c.grab("near-noon"); // (the headless check before a GPU job: RAYLIBGAME_SLIDE_SHOTS)
            c.note(TextFormat("view settled at frame %ld", c.frame));
        }
        return c.frame - st.hold >= kHoldFrames;
    });
    s.step("done", 1.0, [](ScenarioCtx&) { gScenarioCamera = false; return true; });
}
