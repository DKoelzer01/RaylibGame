// water/pool-look (#6036 pictures, scratch, not for merge): film-alpha's 40 cm pool, from beside it and from 10 m, at noon
// and in the shade of a wall. $WL_OUT/pool_<light>_<view>_$WL_SIDE.png
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "scene.h"
#include "voxel.h"
#include "weather.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <memory>
#include <string>

namespace {
struct P { Vector3 bowl{}, up{}, e{}, n{}; bool poured = false; int shot = 0, frames = 0; };
}
SCENARIO("water/pool-look") {
    s.tags = { "scratch", "local" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--no-hud", "--window", "1280", "720", "--native-window" };
    s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" } };
    s.needsRender = true;
    s.record = false;
    s.timeout = 500.0;
    auto m = std::make_shared<P>();
    auto at = [m](float dx, float dy, float dz) {
        return Vector3Add(m->bowl, Vector3Add(Vector3Scale(m->e, dx), Vector3Add(Vector3Scale(m->up, dy), Vector3Scale(m->n, dz))));
    };
    s.step("carve the bowl, raise a wall", 60.0, [m, at](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        m->up = Vector3Normalize(feet);
        m->e = Vector3Normalize(Vector3CrossProduct(m->up, fabsf(m->up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        m->n = Vector3CrossProduct(m->up, m->e);
        m->bowl = Vector3Add(feet, Vector3Add(Vector3Scale(m->e, -3.0f), Vector3Scale(m->n, 8.0f)));
        TerrainEdit cut{ at(0.0f, 2.4f, 0.0f), 3.0f, -1.0f, true };
        ApplyTerrainEdits(*c.body, &cut, 1, EditCause::Test);
        for (float z = -4.0f; z <= 4.0f; z += 2.0f)
            for (float h = 0.5f; h <= 3.6f; h += 1.5f) {
                TerrainEdit wall{ at(5.0f, h, z), 1.6f, 1.0f, false, false, true };
                ApplyTerrainEdits(*c.body, &wall, 1, EditCause::Test);
            }
        return true;
    });
    s.step("pour and settle", 90.0, [m, at](ScenarioCtx& c) {
        c.camera(at(0.0f, 7.0f, 0.0f), m->bowl, m->n);
        if (c.t < 2.0 || (!m->poured && !WorldIdle())) return false;
        if (!m->poured) { m->poured = true; Fluid::Pour(*c.body, at(0.0f, -0.3f, 0.0f), 1.5f); }
        return c.t > 30.0;
    });
    s.step("pictures", 300.0, [m, at](ScenarioCtx& c) {
        if (gWaterLookTime < 0.0f) gWaterLookTime = 100.0f;
        const bool shade = m->shot >= 2, far = m->shot % 2 == 1;
        gScenarioCamera = true;
        c.camera(at(0.0f, 1.7f, far ? -10.0f : -3.0f), at(0.0f, -0.3f, far ? 0.0f : 0.2f), m->up);
        const float el = (shade ? 28.0f : 60.0f) * DEG2RAD;
        const Vector3 az = shade ? m->e : Vector3Negate(m->n);
        c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(m->up, sinf(el)), Vector3Scale(az, cosf(el)))));
        Weather_Force((int)WeatherKind::Clear);
        if (++m->frames < 200) return false;
        const char* dir = getenv("WL_OUT");
        const char* side = getenv("WL_SIDE");
        const std::string out = std::string(dir ? dir : "bench/pool") + "/";
        std::filesystem::create_directories(out);
        Image im = LoadImageFromScreen();
        c.check("the picture was read", im.width > 0);
        ExportImage(im, (out + "pool_" + (shade ? "shade_" : "noon_") + (far ? "10m_" : "near_") + (side ? side : "x") + ".png").c_str());
        UnloadImage(im);
        m->frames = 0;
        if (++m->shot < 4) return false;
        gWaterLookTime = -1.0f;
        return true;
    });
}
