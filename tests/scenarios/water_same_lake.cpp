// water/same-lake-old and -s0 (#6036 pictures, scratch, not for merge): one lake of seed 42, a shallow shore and a deep
// spot, from eye height and from above, frozen water, noon. $WL_OUT/<water>_<spot>_<view>_$WL_SIDE.png
#include "scenario.h"
#include "presetknobs.h"
#include "rivers.h"
#include "scene.h"
#include "s0surface.h"
#include "s0world.h"
#include "weather.h"
#include "world.h"
#include "voxel.h"
#include <raymath.h>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

namespace {
struct Shot { std::string name; Vector3 eye, look, up; };
struct St { std::vector<Shot> shots; size_t at = 0; int frames = 0; long tiles0 = 0; };

void SameLake(ScenarioDef& s, bool s0) {
    s.tags = { "scratch", "local" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day", "--no-hud", "--window", "1280", "720", "--native-window", "--crack-check" };
    s.env = { { "RAYLIBGAME_WATER_S0", s0 ? "1" : "0" } };
    s.timeout = 800.0;
    s.record = false;
    s.needsRender = true;
    auto m = std::make_shared<St>();
    s.step("find the lake", 60.0, [m](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        const PlanetField& f = *c.field;
        const RiverNetwork* net = f.rivers();
        if (!net) { c.fail("no rivers"); return true; }
        const float R = f.radius;
        const Vector3 home = f.findSpawnDir(c.body->seed);
        auto at = [&](Vector3 dir, float alt) { return Vector3Scale(dir, R + alt); };
        auto move = [&](Vector3 dir, Vector3 t, float metres) { return Vector3Normalize(Vector3Add(Vector3Scale(dir, R), Vector3Scale(t, metres))); };
        Vector3 mid{};
        float level = 0.0f, best = 1e30f;
        for (int i = 0; i < 128; ++i)
            for (int j = 0; j < 64; ++j) {
                const float lat = (j + 0.5f) / 64.0f * PI - PI / 2.0f, lon = (i + 0.5f) / 128.0f * 2.0f * PI - PI;
                float lv, lo; int id = -1;
                if (!net->lakeAt({ cosf(lat) * cosf(lon), sinf(lat), cosf(lat) * sinf(lon) }, lv, lo, id) || id < 0) continue;
                const RiverNetwork::LakeInfo li = net->lakeInfo(id);
                const float dist = Vector3Distance(li.dir, home);
                if (dist >= best || li.r < 40.0f || f.waterElevation(li.dir, 0.0f) - f.elevation(li.dir, 0.0f) < 1.0f) continue;
                best = dist; mid = li.dir; level = f.waterElevation(li.dir, 0.0f);
            }
        if (best > 1e29f) { c.fail("no lake"); return true; }
        const Vector3 t0 = Vector3Normalize(Vector3CrossProduct(mid, Vector3{ 0, 1, 0 }));
        auto depthAt = [&](Vector3 d) {
            const float w = f.waterElevation(d, 0.0f);
            return w == PlanetField::kNoWater || std::fabs(w - level) > 0.2f ? 0.0f : w - f.elevation(d, 0.0f);
        };
        // no rock above the water within r metres (the drawn ground, not only the field's height)
        auto openAt = [&](Vector3 d, float r) {
            const Vector3 a = Vector3Normalize(Vector3CrossProduct(d, Vector3{ 0, 1, 0 })), b = Vector3CrossProduct(d, a);
            for (float x = -r; x <= r; x += 2.0f)
                for (float y = -r; y <= r; y += 2.0f)
                    for (float h : { 0.6f, 2.0f, 5.0f, 10.0f }) {
                        const Vector3 q = move(move(d, a, x), b, y);
                        if (c.body->densityAt(at(q, level + h)) >= ISO_LEVEL) return false;
                    }
            return true;
        };
        // the gentlest open shore round the lake: the least depth 5 m in
        Vector3 shore{}, side{};
        float gentle = 1e9f;
        for (int k = 0; k < 72; ++k) {
            const Vector3 t = Vector3RotateByAxisAngle(t0, mid, k * 5.0f * DEG2RAD);
            float d = 2.0f;
            for (; d < 1500.0f; d += 1.0f)
                if (f.elevation(move(mid, t, d), 0.0f) > level - 0.05f) break;
            const Vector3 q = move(mid, t, d), out = Vector3Normalize(Vector3Subtract(move(mid, t, d + 1.0f), q));
            const float at2 = depthAt(move(q, out, -2.0f)), at5 = depthAt(move(q, out, -5.0f));
            if (at2 < 0.05f || at5 < 0.1f || at5 >= gentle || !openAt(move(q, out, -5.0f), 6.0f)) continue;
            gentle = at5; shore = q; side = out;
        }
        if (gentle > 1e8f) { c.fail("no open shore"); return true; }
        const Vector3 up = shore, along = Vector3Normalize(Vector3CrossProduct(shore, side));
        // the deepest open point of this lake within 90 m of the shore spot (inside one S0 window with it)
        Vector3 deep = shore;
        float deepest = 0.0f, dx = 0.0f, dy = 0.0f;
        for (float x = -90.0f; x <= 90.0f; x += 3.0f)
            for (float y = -90.0f; y <= 90.0f; y += 3.0f) {
                if (x * x + y * y > 90.0f * 90.0f) continue;
                const Vector3 q = move(move(shore, side, x), along, y);
                const float d = depthAt(q);
                if (d > deepest && openAt(q, 10.0f)) { deepest = d; deep = q; dx = x; dy = y; }
            }
        const Vector3 e = move(shore, side, 1.5f);
        const float ef = std::max(f.elevation(e, 0.0f), level);
        m->shots.push_back({ "shallow_eye", at(e, ef + 1.7f), at(move(shore, side, -5.0f), level), up });
        c.note(TextFormat("lake level %.2f; shallow look points: depth %.2f m at 2 m in, %.2f at 5 m, %.2f at 10 m; deep spot %.2f m (%.0f, %.0f from shore)",
                          level, depthAt(move(shore, side, -2.0f)), depthAt(move(shore, side, -5.0f)), depthAt(move(shore, side, -10.0f)), deepest, dx, dy));
        return true;
    });
    // S0 makes its window round the player: hold the shore camera until it is drawn (old water: the same wait)
    s.step("water ready", 300.0, [m, s0](ScenarioCtx& c) {
        const Shot& a = m->shots[0];
        gScenarioCamera = true;
        c.camera(a.eye, a.look, a.up);
        if (c.t < 40.0 || !WorldIdle()) return false;
        if (!s0) return true;
        const s0world::World* w = s0world::Active();
        c.waitingFor("S0's window drawn");
        return w && w->view().now && w->view().now->tick >= 400 && s0surface::Window().frames > 20;
    });
    s.step("pictures", 500.0, [m, s0](ScenarioCtx& c) {
        // normal, flat red water, no MergeFlat, wireframe, no S0 tiles; then a moving camera
        static const char* names[] = { "a_normal", "b_red", "c_nomerge", "d_wire", "e_notiles" };
        static const int diag[] = { 0, 1, 2, 3, 0 };
        const Shot& shot = m->shots[0];
        const int v = (int)m->at;
        gScenarioCamera = true;
        Vector3 eye = shot.eye, look = shot.look;
        const bool moving = v >= 5;
        if (moving) { // 2.5 cm a frame sideways
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Subtract(look, eye), shot.up));
            const Vector3 off = Vector3Scale(side, 0.025f * (v - 5));
            eye = Vector3Add(eye, off);
            look = Vector3Add(look, off);
        }
        c.camera(eye, look, shot.up);
        Vector3 back = Vector3Subtract(shot.eye, shot.look);
        back = Vector3Normalize(Vector3Subtract(back, Vector3Scale(shot.up, Vector3DotProduct(back, shot.up))));
        const float el = 60.0f * DEG2RAD;
        c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(shot.up, sinf(el)), Vector3Scale(back, cosf(el)))));
        Weather_Force((int)WeatherKind::Clear);
        if (moving) { s0surface::gDiag6491 = 0; s0surface::gNoWindowTilesForTest = false; }
        if (!moving) {
            s0surface::gDiag6491 = diag[v];
            s0surface::gNoWindowTilesForTest = v == 4;
            // S0 ticks for the first half (a mesh is rebuilt only on a new tick), then holds still
            gWaterLookTime = m->frames < 150 ? -1.0f : 100.0f;
        }
        if (++m->frames < (moving ? 2 : 220)) return false;
        const char* dir = getenv("WL_OUT");
        const std::string out = std::string(dir ? dir : "bench/lake") + "/";
        std::filesystem::create_directories(out);
        Image im = LoadImageFromScreen();
        c.check("the picture was read", im.width > 0, shot.name);
        ExportImage(im, (out + (moving ? TextFormat("m_%02d.png", v - 5) : TextFormat("%s.png", names[v]))).c_str());
        UnloadImage(im);
        c.note(TextFormat("shot %d: merged %ld changed %ld", v, s0surface::Window().merged, s0surface::Window().changed));
        m->frames = 0;
        if (++m->at < 5 + 40) return false;
        gWaterLookTime = -1.0f;
        return true;
    });
}
}
SCENARIO("water/same-lake-old") { SameLake(s, false); }
SCENARIO("water/same-lake-s0") { SameLake(s, true); }
