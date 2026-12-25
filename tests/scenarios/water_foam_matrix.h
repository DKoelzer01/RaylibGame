// (#6036 foam experiment, not for merge) The same frozen water from each camera with each foam rule (water.fs foamRule,
// look C under all): a picture, a mask of the foam amount on the water surface, and the water pass's GPU time.
// Output $WL_OUT/<scene>_<camera>_v<1|2|3>[_mask].png.
#pragma once
#include "water_look_matrix.h"
#include "s0surface.h"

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
    const size_t nc = m.cams.size(), pictures = nc * 6, total = pictures + 3;
    if (m.at == 0 && m.frames == 0 && m.lastCam < 0) {
        if (gWaterLookTime < 0.0f) gWaterLookTime = (float)fmod(GameClock(), 3600.0);
    }
    const bool timing = m.at >= pictures;
    const int ci = timing ? 0 : (int)(m.at / 6), rule = timing ? (int)(m.at - pictures) : (int)(m.at % 6) / 2;
    const bool mask = !timing && m.at % 2 == 1;
    const wl::Cam& cam = m.cams[ci];
    gWaterLook = 2;
    gWaterFoam = rule;
    gWaterFoamMask = mask;
    SceneTarget_ForceAntiAliasing(0, false, false);
    SceneTarget_SetTonemap(0);
    gScenarioCamera = true;
    c.camera(cam.eye, cam.look, cam.up);
    Vector3 back = Vector3Subtract(cam.eye, cam.look);
    back = Vector3Normalize(Vector3Subtract(back, Vector3Scale(cam.up, Vector3DotProduct(back, cam.up))));
    c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(cam.up, sinf(50.0f * DEG2RAD)), Vector3Scale(back, cosf(50.0f * DEG2RAD)))));
    Weather_Force((int)WeatherKind::Clear);
    if (ci != m.lastCam) {
        c.waitingFor("an idle world at the camera");
        if (++m.frames < 90 || (!WorldIdle() && m.frames < 900)) return false;
        m.lastCam = ci;
        m.frames = 0;
        m.tiles0 = s0surface::DrawnTiles();
    }
    ++m.frames;
    if (timing) {
        if (m.frames == 20) Profiler_Reset();
        if (m.frames < 140) return false;
        c.metric("gpu water pass, foam variant " + std::to_string(rule + 1), Profiler_ZoneMeanMs("gpu:water"), "ms");
    } else {
        if (m.frames < 16) return false;
        if (m.s0 && !c.check("S0's surface was drawn", s0surface::DrawnTiles() > m.tiles0, std::to_string(s0surface::DrawnTiles() - m.tiles0))) {
            c.fail("the S0 path drew nothing");
            return true;
        }
        const char* dir = getenv("WL_OUT");
        const std::string out = std::string(dir ? dir : "/cache/foam-6036") + "/";
        std::filesystem::create_directories(out);
        const std::string path = out + m.scene + "_" + cam.name + "_v" + std::to_string(rule + 1) + (mask ? "_mask" : "") + ".png";
        Image im = LoadImageFromScreen();
        ExportImage(im, path.c_str());
        UnloadImage(im);
    }
    m.frames = 0;
    if (++m.at < total) return false;
    gWaterLook = 0;
    gWaterFoam = gWaterFoamMask = 0;
    gWaterLookTime = -1.0f;
    return true;
}
}
