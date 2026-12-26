// (#6036 foam experiment, not for merge) The same frozen water from each camera with each foam rule (water.fs foamRule,
// look C under all): a picture, a mask of the foam amount on the water surface, and the water pass's GPU time.
// Output $WL_OUT/<scene>_<camera>_v<1|2|3>[_mask].png.
#pragma once
#include "scenario.h"
#include "profiler.h"
#include "scene.h"
#include "scenetarget.h"
#include "weather.h"
#include "world.h"
#include "voxel.h"
#include <raymath.h>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <vector>
#include "s0surface.h"

// (#6036 look C, scratch) the same frozen water from each camera, noon and low sun, before (staging, lookOff 1) and after.
// A picture and the water pass's GPU time per leg: $WL_OUT/<scene>_<camera>_<noon|low>_<before|after>.png.
namespace wl {
struct Cam { std::string name; Vector3 eye, look, up; }; // body-local
}
namespace foam {
struct Matrix {
    std::string scene;
    std::vector<wl::Cam> cams;
    bool s0 = true; // the pictures must show S0's surface: fails if none of it was drawn
    size_t at = 0;
    int frames = 0, lastCam = -1;
    long tiles0 = 0;
};

inline bool Step(ScenarioCtx& c, Matrix& m) {
    const size_t total = m.cams.size() * 4;
    if (gWaterLookTime < 0.0f) gWaterLookTime = (float)fmod(GameClock(), 3600.0);
    const int ci = (int)(m.at / 4), sun = (int)(m.at % 4) / 2, after = (int)(m.at % 2);
    const wl::Cam& cam = m.cams[ci];
    gWaterLook = after ? 0 : 1; // water.fs lookOff
    SceneTarget_ForceAntiAliasing(0, false, false);
    SceneTarget_SetTonemap(0);
    gScenarioCamera = true;
    c.camera(cam.eye, cam.look, cam.up);
    Vector3 back = Vector3Subtract(cam.eye, cam.look);
    back = Vector3Normalize(Vector3Subtract(back, Vector3Scale(cam.up, Vector3DotProduct(back, cam.up))));
    const float el = (sun == 0 ? 60.0f : 12.0f) * DEG2RAD;
    const Vector3 az = sun == 0 ? back : Vector3RotateByAxisAngle(Vector3Negate(back), cam.up, 25.0f * DEG2RAD);
    c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(cam.up, sinf(el)), Vector3Scale(az, cosf(el)))));
    Weather_Force((int)WeatherKind::Clear);
    if (ci != m.lastCam) {
        c.waitingFor("an idle world at the camera");
        if (++m.frames < 90 || (!WorldIdle() && m.frames < 900)) return false;
        m.lastCam = ci;
        m.frames = 0;
    }
    ++m.frames;
    if (m.frames == 20) { Profiler_Reset(); m.tiles0 = s0surface::DrawnTiles(); }
    if (m.frames < 200) return false;
    const std::string leg = m.scene + " " + cam.name + (sun == 0 ? " noon" : " low") + (after ? " after" : " before");
    if (m.s0) c.check("S0's surface was drawn", s0surface::DrawnTiles() > m.tiles0, leg);
    c.metric("gpu water pass, " + leg, Profiler_ZoneMeanMs("gpu:water"), "ms");
    const char* dir = getenv("WL_OUT");
    const std::string out = std::string(dir ? dir : "bench/foam") + "/";
    std::filesystem::create_directories(out);
    const std::string path = out + m.scene + "_" + cam.name + (sun == 0 ? "_noon_" : "_low_") + (after ? "after" : "before") + ".png";
    Image im = LoadImageFromScreen();
    c.check("the picture was read", im.width > 0, leg);
    ExportImage(im, path.c_str());
    UnloadImage(im);
    m.frames = 0;
    if (++m.at < total) return false;
    gWaterLook = 0;
    gWaterLookTime = -1.0f;
    return true;
}
}
namespace wl {
using Matrix = foam::Matrix;
inline bool Step(ScenarioCtx& c, Matrix& m) { return foam::Step(c, m); }
}
