// world/s0-first-window-ease (#5854, board 10542): a teleport to a river under "S0 only". The window's first mesh on screen is at
// the generated water's level and reaches S0's over s0surface::kEaseS of sim time. The recording (--scenario-keep) is the proof.
#include "scenario.h"
#include "rivers.h"
#include "s0surface.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {

struct State {
    Vector3 up{}, eye{}, wet{};
    float first = -1.0f, last = 0.0f, most = 0.0f;
    double shownAt = 0.0;
    long uploads = 0, steps = 0;
    bool found = false;
} E;

bool Find(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    const RiverNetwork* net = f.rivers();
    const Vector3 home = c.spawnDirLocal();
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
    const auto surface = [&](Vector3 d) {
        const float w = f.inlandWaterNear(d, 0.0f) ? f.waterElevation(d) : PlanetField::kNoWater;
        return w != PlanetField::kNoWater && f.seaLevelRadius() + w > f.radius + f.elevation(d) ? f.seaLevelRadius() + w : 0.0f;
    };
    for (float r = 800.0f; r < 6000.0f; r += 10.0f)
        for (int k = 0; k < 64; ++k) {
            const float a = 2.0f * PI * k / 64.0f;
            const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Scale(Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a))), r / f.radius)));
            const float s = surface(d);
            if (s <= 0.0f || s - f.radius - f.elevation(d) < 1.0f) continue;
            if (!(net && f.waterSourceAt(d).kind == 1 && net->nearest(d, 60.0f).depth >= 1.0f)) continue;
            E.up = d;
            E.wet = Vector3Scale(d, s - 0.3f);
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(d, net->nearest(d, 60.0f).down));
            Vector3 bank = d;
            for (float out = 2.0f; out < 200.0f && surface(bank) > 0.0f; out += 2.0f) bank = Vector3Normalize(Vector3Add(d, Vector3Scale(side, out / f.radius)));
            E.eye = Vector3Scale(bank, f.radius + f.elevation(bank) + 1.7f);
            return true;
        }
    return false;
}

} // namespace

SCENARIO("world/s0-first-window-ease") {
    s.tags = { "world", "water", "local" }; // local: the window settles for a while
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" }, { "RAYLIBGAME_WEATHER_FORCE", "0" } };
    s.args = { "--day", "--no-hud", "--record-on-cue", "--record-every", "1" };
    s.needsRender = true;
    s.timeout = 800.0;
    s.step("an idle world", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); E = State{}; return c.T > 1.0 && WorldIdle(); });
    s.step("teleport", 30.0, [](ScenarioCtx& c) {
        if (!c.check("a river", E.found = Find(c))) return true;
        c.camera(E.eye, E.wet, E.up);
        E.uploads = s0surface::Window().uploads;
        c.cue();
        return true;
    });
    s.step("the window eases in", 600.0, [](ScenarioCtx& c) {
        if (!E.found) return true;
        c.camera(E.eye, E.wet, E.up);
        c.waitingForWall("the S0 window round the player");
        const s0surface::WindowStats& w = s0surface::Window();
        if (w.uploads == E.uploads) return false;
        E.uploads = w.uploads;
        if (E.first < 0.0f) {
            E.first = w.ease;
            E.shownAt = c.T;
        } else if (w.ease > E.last) {
            E.most = std::max(E.most, w.ease - E.last);
            ++E.steps;
        }
        E.last = w.ease;
        if (w.ease < 1.0f) return false;
        c.check("the first mesh is at the generated level", E.first == 0.0f, std::to_string(E.first));
        c.gt("sim seconds to S0's level", c.T - E.shownAt, 2.3);
        c.metric("meshes on the way", (float)E.steps, "meshes", false);
        c.metric("largest step of one mesh, share of the difference", E.most, "");
        c.lt("largest step of one mesh, share of the difference", E.most, 0.1);
        return true;
    });
    s.step("after", 30.0, [](ScenarioCtx& c) {
        c.camera(E.eye, E.wet, E.up);
        if (c.t < 2.0) return false;
        c.keepCapture("the first window easing in");
        return true;
    });
}
