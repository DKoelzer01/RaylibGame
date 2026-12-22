// world/devriver-views: the fixed cameras of a dev river patch ('view' records, devriver.h), one picture each into
// RAYLIBGAME_SLIDE_SHOTS. RAYLIBGAME_DEVPATCH_VIEWS names the file with the cameras, so today's ground is photographed
// from the same places with RAYLIBGAME_RIVER_DEVPATCH unset.
#include "scenario.h"
#include "devriver.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>

namespace {
std::unique_ptr<DevRiver> gViews;
size_t gAt = 0;
double gStart = -1.0, gIdleSince = -1.0;

Vector3 Dir(float latDeg, float lonDeg) {
    const float la = latDeg * DEG2RAD, lo = lonDeg * DEG2RAD;
    return { cosf(la) * cosf(lo), sinf(la), cosf(la) * sinf(lo) };
}
}

SCENARIO("world/devriver-views") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WEATHER_FORCE", "0" }, { "RAYLIBGAME_LOAD_TIMEOUT_S", "20" } };
    s.args = { "--window", "1280", "720", "--native-window", "--no-hud", "--day" };
    s.timeout = 800.0;
    s.record = false;
    s.needsRender = true;
    s.step("cameras", 400.0, [](ScenarioCtx& c) {
        const char* path = std::getenv("RAYLIBGAME_DEVPATCH_VIEWS");
        if (!path || !path[0]) path = std::getenv("RAYLIBGAME_RIVER_DEVPATCH");
        if (!c.check("a views file is named", path && path[0])) return true;
        c.field->rivers();
        gViews = DevRiver::Load(path, c.field->radius);
        gAt = 0;
        gStart = -1.0;
        c.check("it has cameras", gViews && !gViews->views.empty());
        return true;
    });
    s.step("shoot", 800.0, [](ScenarioCtx& c) {
        if (!gViews || gAt >= gViews->views.size()) return true;
        const DevRiver::View& v = gViews->views[gAt];
        c.waitingForWall(TextFormat("view %s", v.name.c_str()));
        const float R = c.field->radius;
        const Vector3 eye = Dir(v.eyeLat, v.eyeLon) * (R + v.eyeAlt), at = Dir(v.atLat, v.atLon) * (R + v.atAlt);
        Vector3 up = Vector3Normalize(eye);
        const Vector3 look = Vector3Normalize(at - eye);
        if (std::fabs(Vector3DotProduct(look, up)) > 0.98f) up = Vector3Normalize(Vector3CrossProduct(Vector3CrossProduct(Vector3{ 0, 1, 0 }, up), up) * -1.0f); // plan view: north up
        c.camera(eye, at, up);
        // A fixed sun 50 degrees up, the same in every variant (the planet turns under a fixed world direction).
        const Vector3 n = Dir(v.atLat, v.atLon), east = Vector3Normalize(Vector3CrossProduct(Vector3{ 0, 1, 0 }, n));
        c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(n * 0.77f + east * 0.45f + Vector3CrossProduct(n, east) * 0.45f));
        if (gStart < 0.0) { gStart = c.wall; gIdleSince = -1.0; }
        const double t = c.wall - gStart;
        if (!WorldIdle()) gIdleSince = -1.0;
        else if (gIdleSince < 0.0) gIdleSince = c.wall;
        const bool settled = t > 8.0 && gIdleSince >= 0.0 && c.wall - gIdleSince > 2.0;
        if (!settled && t < 60.0) return false;
        c.grab(v.name);
        printf("devriver: shot %s after %.0f s%s\n", v.name.c_str(), t, settled ? "" : " (world not idle)");
        fflush(stdout);
        ++gAt;
        gStart = -1.0;
        return gAt >= gViews->views.size();
    });
}
