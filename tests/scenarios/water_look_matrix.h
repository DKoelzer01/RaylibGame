// (#6036 experiment, not for merge) Comparison pictures of the water look: the water is frozen, then every camera, sun and
// variant is drawn from the same state into $WL_OUT/<scene>_<camera>_<sun>_<variant>[_post].png, and the water pass's GPU
// time is read per variant.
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

namespace wl {
struct Cam { std::string name; Vector3 eye, look, up; }; // body-local
struct Job { int cam, sun, look; bool post, timing; };
struct Matrix {
    std::string scene;
    std::vector<Cam> cams;
    std::vector<Job> jobs;
    size_t at = 0;
    int frames = 0, lastCam = -1;
};

inline bool Step(ScenarioCtx& c, Matrix& m) {
    if (m.jobs.empty()) {
        for (int cam = 0; cam < (int)m.cams.size(); ++cam)
            for (int sun = 0; sun < 2; ++sun) {
                for (int look = 0; look < 3; ++look) m.jobs.push_back({ cam, sun, look, false, false });
                if (sun == 0 && cam < 2) for (int look : { 0, 2 }) m.jobs.push_back({ cam, sun, look, true, false });
            }
        for (int look = 0; look < 3; ++look) m.jobs.push_back({ 0, 0, look, false, true });
        if (gWaterLookTime < 0.0f) gWaterLookTime = (float)fmod(GameClock(), 3600.0);
    }
    const Job& j = m.jobs[m.at];
    const Cam& cam = m.cams[j.cam];
    gWaterLook = j.look;
    SceneTarget_ForceAntiAliasing(0, false, j.post);
    SceneTarget_SetTonemap(j.post ? 1 : 0);
    gScenarioCamera = true;
    c.camera(cam.eye, cam.look, cam.up);
    Vector3 back = Vector3Subtract(cam.eye, cam.look);
    back = Vector3Normalize(Vector3Subtract(back, Vector3Scale(cam.up, Vector3DotProduct(back, cam.up))));
    // noon: high behind the camera; low: 12 degrees up, ahead and to the side (the glints and the flat-angle reflection)
    const float el = (j.sun == 0 ? 65.0f : 12.0f) * DEG2RAD;
    const Vector3 az = j.sun == 0 ? back : Vector3RotateByAxisAngle(Vector3Negate(back), cam.up, 25.0f * DEG2RAD);
    c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(cam.up, sinf(el)), Vector3Scale(az, cosf(el)))));
    Weather_Force((int)WeatherKind::Clear);
    if (j.cam != m.lastCam) { // a new place: let it stream
        c.waitingFor("an idle world at the camera");
        if (++m.frames < 90 || !WorldIdle()) return false;
        m.lastCam = j.cam;
        m.frames = 0;
    }
    ++m.frames;
    if (j.timing) {
        if (m.frames == 20) Profiler_Reset();
        if (m.frames < 140) return false;
        c.metric("gpu water pass, look " + std::to_string(j.look), Profiler_ZoneMeanMs("gpu:water"), "ms");
    } else {
        if (m.frames < 24) return false;
        const char* dir = getenv("WL_OUT");
        const std::string out = std::string(dir ? dir : "/cache/water-look-6036") + "/";
        std::filesystem::create_directories(out);
        const std::string path = out + m.scene + "_" + cam.name + (j.sun == 0 ? "_noon_" : "_low_") + "ABC"[j.look] + (j.post ? "_taa" : "") + ".png";
        Image im = LoadImageFromScreen();
        ExportImage(im, path.c_str());
        UnloadImage(im);
    }
    m.frames = 0;
    if (++m.at < m.jobs.size()) return false;
    gWaterLook = 0;
    gWaterLookTime = -1.0f;
    SceneTarget_ForceAntiAliasing(0, false, false);
    SceneTarget_SetTonemap(0);
    return true;
}
}
