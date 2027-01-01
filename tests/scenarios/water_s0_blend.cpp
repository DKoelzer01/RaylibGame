// water/s0-blend (#6033): a wavy lake with a 2.5 m step at x=10, seen from six sides, with the trial on and off
// (RAYLIBGAME_FALL_TRIAL set by the run, not here): the pictures are for a person to compare. A made-up source:
// the bed is wavy, the depth is constant, so the surface is wavy ±0.25 m. So that two runs compare pixel by pixel:
// the game clock stands, and S0 is held at its first view from tick 40 on.
#include "scenario.h"
#include "s0surface.h"
#include "s0world.h"
#include "voxel.h"
#include "weather.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <memory>
#include <string>

namespace {

constexpr int kRegion = 1024, kMid = kRegion / 2;

struct Lake : s0sites::ColumnSource {
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int x = cx * s0sites::kChunk + i - kMid, y = cy * s0sites::kChunk + j - kMid;
                const bool lake = std::abs(x) <= 40 && std::abs(y) <= 24;
                const float wave = 250000.0f * std::sin(x * 0.35f) * std::cos(y * 0.28f); // ±250000 um = ±0.25 m
                s0sites::Column c;
                if (!lake) {
                    c.bedUm = 13000000;
                    c.depthUm = 0;
                } else if (x < 10) { // upper lake
                    c.bedUm = 8500000 + (int)wave;
                    c.depthUm = 1500000;
                } else { // lower lake: 2.5 m step at x=10
                    c.bedUm = 7000000 + (int)wave;
                    c.depthUm = 500000;
                }
                out[j * s0sites::kChunk + i] = c;
            }
    }
};

struct State {
    s0world::Anchor anchor;
    bool haveAnchor = false;
} S;

void SetSource() {
    s0world::SetMaker([](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
        const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
        const float floor = a.radius + pf->elevation(a.up) - 5.0f;
        if (!S.haveAnchor) S.anchor = a;
        S.haveAnchor = true;
        return [floor](s0world::Region& r, std::string&) {
            r.source = std::make_shared<Lake>();
            r.cfg.regionNx = r.cfg.regionNy = kRegion;
            r.cfg.layers = 16;
            r.floorRadius = floor;
            return true;
        };
    });
}

// body-local, x m east and y m north of the first anchor, z m over the real ground there
Vector3 OnGround(ScenarioCtx& c, float x, float y, float z) {
    const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(S.anchor.up, S.anchor.radius),
                                                  Vector3Add(Vector3Scale(S.anchor.east, x), Vector3Scale(S.anchor.north, y))));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + z);
}

// called every step: the same drawn clock every frame, and the water of the same tick for both runs
void Freeze() {
    gGameClock = 1000.0;
    const s0world::World* w = s0world::Active();
    if (w && w->view().now && w->view().now->tick >= 40) s0world::HoldForSave();
}

void AtStart(ScenarioCtx& c) {
    if (S.haveAnchor) {
        const Vector3 eye = OnGround(c, -14.0f, -10.0f, 14.0f), target = OnGround(c, 4.0f, 0.0f, 0.0f);
        c.camera(eye, target, S.anchor.up);
        return;
    }
    const Vector3 d = c.spawnDirLocal();
    const Vector3 up = Vector3Normalize(Vector3CrossProduct(d, { 0.0f, 0.0f, 1.0f }));
    const float ground = c.field->radius + c.field->elevation(d);
    c.camera(Vector3Scale(d, ground + 20.0f), Vector3Scale(d, ground), up);
}

// (#6033) The pictures by day, wherever on the planet the camera is (--day is the sun over the start): 45 degrees or
// more up, from the camera's side.
void DaySun(ScenarioCtx& c, Vector3 eye, Vector3 target) {
    const Vector3 up = Vector3Normalize(target);
    Vector3 back = Vector3Subtract(eye, target);
    back = Vector3Normalize(Vector3Subtract(back, Vector3Scale(up, Vector3DotProduct(back, up))));
    Weather_Force((int)WeatherKind::Clear);
    c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(up, 0.8f), Vector3Scale(back, 0.6f))));
}

bool Drawing() {
    const s0world::World* w = s0world::Active();
    return w && w->view().now && w->view().now->tick >= 40 && s0surface::Window().frames > 20;
}

// eye x/y/z m from the start, looking at tx/ty/tz m from the start
void LookFrom(ScenarioCtx& c, float eyeX, float eyeY, float eyeZ, float tx = 0.0f, float ty = 0.0f, float tz = 0.2f) {
    const Vector3 eye = OnGround(c, eyeX, eyeY, eyeZ), target = OnGround(c, tx, ty, tz);
    c.camera(eye, target, S.anchor.up);
    DaySun(c, eye, target);
}

bool View(ScenarioCtx& c, const char* name, float eyeX, float eyeY, float eyeZ, float tx, float ty, float tz) {
    Freeze();
    LookFrom(c, eyeX, eyeY, eyeZ, tx, ty, tz);
    if (c.t < 1.0 || !WorldIdle()) return false;
    c.check("the window has tiles", s0surface::Window().tiles > 0, std::to_string(s0surface::Window().tiles));
    c.note(std::string(name) + ": s0 tick " + std::to_string(s0world::Active()->view().now->tick));
    c.shot(name, 100.0);
    return true;
}

// x m east, y m north, h m over the start's ground: the water's own datum (its floor is 5 m under it)
Vector3 OverStart(ScenarioCtx& c, float x, float y, float h) {
    const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(S.anchor.up, S.anchor.radius),
                                                  Vector3Add(Vector3Scale(S.anchor.east, x), Vector3Scale(S.anchor.north, y))));
    return Vector3Scale(d, c.field->radius + c.field->elevation(S.anchor.up) + h);
}

// under the upper lake's surface (5 m over the start's ground, its bed 3.5 m)
bool Under(ScenarioCtx& c, const char* name, float tx, float th) {
    Freeze();
    const Vector3 eye = OverStart(c, -10.0f, 0.0f, 4.2f), target = OverStart(c, tx, 0.0f, th);
    c.camera(eye, target, S.anchor.up);
    DaySun(c, eye, target);
    if (c.t < 2.0) return false; // under water the world does not go idle
    c.note(std::string(name) + ": s0 tick " + std::to_string(s0world::Active()->view().now->tick) + ", ground under the eye " +
           std::to_string(c.field->elevation(Vector3Normalize(eye)) - c.field->elevation(S.anchor.up)) + " m over the start's");
    c.shot(name, 100.0);
    return true;
}

} // namespace

SCENARIO("water/s0-blend") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_ANIMALS", "0" } };
    s.timeout = 1500.0;
    s.needsRender = true;
    s.step("a source", 60.0, [](ScenarioCtx& c) {
        S = State{};
        s0surface::gNoWindowTilesForTest = false;
        AtStart(c); // the window is made round the player
        SetSource();
        c.keepCapture("trial on/off pixel comparison");
        return true;
    });
    s.step("the window is drawn", 300.0, [](ScenarioCtx& c) {
        AtStart(c);
        Freeze();
        return Drawing() && WorldIdle();
    });
    s.step("above", 30.0, [](ScenarioCtx& c) { return View(c, "above", 0.0f, -3.0f, 32.0f, 0.0f, 0.0f, 3.0f); });
    s.step("under", 30.0, [](ScenarioCtx& c) { return Under(c, "under", 12.0f, 3.5f); });
    s.step("under, looking up", 30.0, [](ScenarioCtx& c) { return Under(c, "under_up", -2.0f, 7.0f); });
    s.step("east", 30.0, [](ScenarioCtx& c) { return View(c, "east", 30.0f, 0.0f, 10.0f, 0.0f, 0.0f, 3.0f); });
    s.step("west", 30.0, [](ScenarioCtx& c) { return View(c, "west", -30.0f, 0.0f, 10.0f, 0.0f, 0.0f, 3.0f); });
    s.step("north", 30.0, [](ScenarioCtx& c) { return View(c, "north", 0.0f, 30.0f, 10.0f, 0.0f, 0.0f, 3.0f); });
    s.step("south", 30.0, [](ScenarioCtx& c) { return View(c, "south", 0.0f, -30.0f, 10.0f, 0.0f, 0.0f, 3.0f); });
    s.step("restore", 10.0, [](ScenarioCtx&) {
        s0world::EndSaveHold();
        s0world::SetMaker(nullptr);
        return true;
    });
}
