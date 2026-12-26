// water/shore-6387 (#6387, scratch, not for merge): a shallow S0 lake shore with dry ground above the water, low and from
// above, each suspect for the straight outline turned off in turn (s0surface::gShoreDbg). $SH_OUT/<spot>_<view>_<variant>.png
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
struct St { std::vector<Shot> shots; size_t at = 0; int frames = 0, var = 0; };

void SameLake(ScenarioDef& s) {
    s.tags = { "scratch", "local" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day", "--no-hud", "--window", "1280", "720", "--native-window" };
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    s.timeout = 2400.0;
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
        // a second spot within 50 m: the open shore whose waterline wanders most over 8 m
        auto waterline = [&](Vector3 from) { // from a point near the shore, along `side`, to where the ground reaches the level
            float x = -10.0f;
            for (; x < 10.0f; x += 0.1f)
                if (f.elevation(move(from, side, x), 0.0f) > level) break;
            return x;
        };
        Vector3 rough = shore;
        float most = -1.0f;
        for (float y = -50.0f; y <= 50.0f; y += 2.0f) {
            if (std::fabs(y) < 8.0f) continue;
            const Vector3 p = move(shore, along, y);
            const float x0 = waterline(p);
            if (std::fabs(x0) > 8.0f) continue;
            const Vector3 q = move(p, side, x0);
            float prev = 0.0f, sum = 0.0f;
            bool ok = depthAt(move(q, side, -2.0f)) > 0.03f && openAt(move(q, side, -4.0f), 4.0f);
            for (float t = -4.0f; ok && t <= 4.0f; t += 1.0f) {
                const float x = waterline(move(q, along, t));
                ok = std::fabs(x) < 6.0f;
                if (t > -4.0f) sum += std::fabs(x - prev);
                prev = x;
            }
            if (ok && sum > most) { most = sum; rough = q; }
        }
        const Vector3 spots[2] = { move(shore, side, waterline(shore)), rough };
        const char* names[2] = { "gentle", "uneven" };
        for (int k = 0; k < (most < 0.0f ? 1 : 2); ++k) {
            const Vector3 p = spots[k], u = Vector3Normalize(p);
            const Vector3 lowEye = move(move(p, side, 1.3f), along, -2.5f);
            const float gl = std::max(f.elevation(lowEye, 0.0f), level);
            m->shots.push_back({ std::string(names[k]) + "_low", at(lowEye, gl + 0.9f), at(move(move(p, side, -0.4f), along, 1.5f), level), u });
            m->shots.push_back({ std::string(names[k]) + "_top", at(p, level + 7.0f), at(p, level), along });
            c.note(TextFormat("spot %s: depth %.2f m at 1 m in, %.2f at 3 m; dry ground 1 m out %.2f m over the water, 3 m %.2f", names[k],
                              depthAt(move(p, side, -1.0f)), depthAt(move(p, side, -3.0f)), f.elevation(move(p, side, 1.0f), 0.0f) - level,
                              f.elevation(move(p, side, 3.0f), 0.0f) - level));
        }
        c.note(TextFormat("lake level %.2f, wander %.2f m", level, most));
        return true;
    });
    // S0 makes its window round the player: hold the shore camera until it is drawn (old water: the same wait)
    s.step("pictures", 1500.0, [m](ScenarioCtx& c) {
        static const struct { int bits; const char* name; } kVariants[] = {
            { 0, "base" }, { 16, "magenta" }, { 48, "magenta_nodepth" }, { 64, "wire" }, { 1, "nofade" }, { 2, "nothin" },
            { 4, "nosink" }, { 20, "nosink_magenta" }, { 8, "nobank" }, { 24, "nobank_magenta" }, { 128, "facet" },
            { 144, "facet_magenta" }, { 256, "nowater" }, { 0, "base_again" } };
        const Shot& shot = m->shots[m->at];
        gScenarioCamera = true;
        c.camera(shot.eye, shot.look, shot.up);
        Vector3 back = Vector3Subtract(shot.eye, shot.look);
        back = Vector3Subtract(back, Vector3Scale(shot.up, Vector3DotProduct(back, shot.up)));
        if (Vector3Length(back) < 0.1f) back = Vector3CrossProduct(shot.up, Vector3{ 0, 1, 0 });
        back = Vector3Normalize(back);
        const float el = 55.0f * DEG2RAD;
        c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(shot.up, sinf(el)), Vector3Scale(back, cosf(el)))));
        Weather_Force((int)WeatherKind::Clear);
        const s0world::World* w = s0world::Active();
        c.waitingFor("S0's window drawn");
        if (m->var == 0 && gWaterLookTime < 0.0f) { // each view: let S0 run round the camera, then freeze it
            ++m->frames;
            if (m->frames < 400 || !WorldIdle() || !w || !w->view().now || w->view().now->tick < 400 || s0surface::Window().frames <= 20) return false;
            gWaterLookTime = 100.0f;
            m->frames = 0;
        }
        s0surface::gShoreDbg = kVariants[m->var].bits;
        if (++m->frames < 150) return false;
        const char* dir = getenv("SH_OUT");
        const std::string out = std::string(dir ? dir : "bench/shore") + "/";
        std::filesystem::create_directories(out);
        Image im = LoadImageFromScreen();
        c.check("the picture was read", im.width > 0, shot.name);
        ExportImage(im, (out + shot.name + "_" + kVariants[m->var].name + ".png").c_str());
        UnloadImage(im);
        if (m->var == 0) c.note(TextFormat("%s: preset low=%d, gWaterLook %d", shot.name.c_str(), (int)PresetKnobs_Low(), gWaterLook));
        m->frames = 0;
        if (++m->var < (int)(sizeof(kVariants) / sizeof(kVariants[0]))) return false;
        m->var = 0;
        gWaterLookTime = -1.0f;
        s0surface::gShoreDbg = 0;
        return ++m->at >= m->shots.size();
    });
}
}
SCENARIO("water/shore-6387") { SameLake(s); }
