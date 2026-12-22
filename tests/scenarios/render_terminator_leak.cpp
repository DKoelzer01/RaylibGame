// (#4848, capture only, never merged) Still views of steep slopes seen from the side turned away from a low sun,
// without grass or trees, so two builds differ only where the terrain shader does.
#include "scenario.h"
#include "foliage.h"
#include "player.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <string>
#include <vector>

namespace {
constexpr int kViews = 3; // each view settles for minutes on a UHD 630
struct Spot { Vector3 dir; float score; };
std::vector<Spot> spots;
Image grabbed{};
bool wasGrabbed = false;
long holdStart = -1;
double idleAt = -1.0;

void Hold() { gGameClock = 1000.0; foliageEnabled = false; grassEnabled = false; }
void GrabScene() { grabbed = LoadImageFromScreen(); wasGrabbed = true; gScenarioGrabScene = nullptr; }
Vector3 SunT(ScenarioCtx& c, Vector3 up) { // the sun's direction along the ground at `up`
    const Vector3 s = c.body->dirToLocal(c.world.sunDirection);
    return Vector3Normalize(Vector3Subtract(s, Vector3Scale(up, Vector3DotProduct(s, up))));
}
Vector3 Off(ScenarioCtx& c, Vector3 up, Vector3 t, float m) { return Vector3Normalize(Vector3Add(Vector3Scale(up, c.field->radius), Vector3Scale(t, m))); }

void Locate(ScenarioCtx& c) {
    const Vector3 home = c.field->findSpawnDir(c.body->seed);
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
    std::vector<Spot> all;
    for (float x = -1500.0f; x <= 1500.0f; x += 12.0f)
        for (float y = -1500.0f; y <= 1500.0f; y += 12.0f) {
            const Vector3 d = Off(c, home, Vector3Add(Vector3Scale(ax, x), Vector3Scale(ay, y)), 1.0f);
            if (c.field->elevation(d) < 2.0f) continue;
            const Vector3 t = SunT(c, d);
            // rising toward the sun: that slope faces away from it
            all.push_back({ d, c.field->elevation(Off(c, d, t, 6.0f)) - c.field->elevation(Off(c, d, t, -6.0f)) });
        }
    std::sort(all.begin(), all.end(), [](const Spot& a, const Spot& b) { return a.score > b.score; });
    spots.clear();
    for (const Spot& s : all) {
        if ((int)spots.size() >= kViews) break;
        bool near = false;
        for (const Spot& o : spots) near = near || Vector3Distance(s.dir, o.dir) * c.field->radius < 150.0f;
        if (!near) spots.push_back(s);
    }
}

void Cam(ScenarioCtx& c, int i) {
    const float R = c.field->radius;
    const Vector3 up = spots[i].dir;
    const Vector3 eyeDir = Off(c, up, SunT(c, up), -35.0f);
    const float eSpot = c.field->elevation(up), eEye = c.field->elevation(eyeDir);
    c.camera(Vector3Scale(eyeDir, R + std::max(eSpot, eEye) + 8.0f), Vector3Scale(up, R + eSpot), eyeDir);
    player.velocity = Vector3Subtract(player.velocity, player.groundVelocity(c.world));
}
}

SCENARIO("render/terminator-leak") {
    s.tags = { "render", "world", "planet", "bakes" };
    s.world = ScenarioWorld::Planet;
    s.needsRender = true;
    s.record = false;
    s.timeout = 600.0;
    s.args = { "--sun-elev", "2" };
    s.env = { { "RAYLIBGAME_WEATHER_FORCE", "0" }, { "RAYLIBGAME_WIND", "0" }, { "RAYLIBGAME_ANIMALS", "0" } };

    s.step("settle", 60.0, [](ScenarioCtx& c) {
        Hold();
        return c.T >= 2.0 && WorldIdle();
    });
    s.step("locate", 30.0, [](ScenarioCtx& c) {
        Hold();
        Locate(c);
        c.check("slopes facing away from the sun were found", (int)spots.size() == kViews);
        return true;
    });
    for (int i = 0; i < kViews; ++i) {
        const std::string name = "leak-" + std::to_string(i);
        s.step(name + ": settle", 180.0, [i](ScenarioCtx& c) {
            Hold();
            Cam(c, i);
            if (c.t <= 0.5) { idleAt = -1.0; holdStart = -1; wasGrabbed = false; }
            if (idleAt < 0 && c.t > 1.0 && WorldIdle()) idleAt = c.t;
            return idleAt >= 0 && c.t > idleAt + 2.0;
        });
        s.step(name + ": picture", 60.0, [i, name](ScenarioCtx& c) {
            Hold();
            Cam(c, i);
            if (holdStart < 0) holdStart = c.frame;
            if (c.frame - holdStart < 60) return false;
            if (!wasGrabbed) { gScenarioGrabScene = GrabScene; return false; }
            const std::string dir = Scenario_RunDir() + "/shots";
            std::error_code ec;
            std::filesystem::create_directories(dir, ec);
            c.check("the picture was written", grabbed.data && ExportImage(grabbed, (dir + "/" + name + ".png").c_str()));
            char note[96];
            snprintf(note, sizeof note, " slope rise %.1f m per 12 m, sun elevation %.1f deg", spots[i].score,
                     asinf(Vector3DotProduct(c.body->dirToLocal(c.world.sunDirection), spots[i].dir)) * RAD2DEG);
            c.note(name + note);
            UnloadImage(grabbed);
            grabbed = Image{};
            return true;
        });
    }
}
