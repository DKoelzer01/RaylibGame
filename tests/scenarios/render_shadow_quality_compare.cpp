// render/shadow-quality-compare (#4881): one fixed camera and sun, the Shadow quality setting at High and then at Low in the
// same run, a grab of each (run with RAYLIBGAME_SLIDE_SHOTS=DIR, --no-hud --native-window: DIR gets
// render_shadow-quality-compare-high.png and -low.png) so the capture job can lay them side by side. Low drops the wide
// terrain cascade: far shadows go, the near ones stay. The recording is kept for a person to judge.
#include "scenario.h"
#include "scene.h"
#include "world.h"
#include <raymath.h>
#include <memory>

namespace {
struct ShadowCmpState { Vector3 home{}, eye{}, target{}; } S;

void ShadowCmpCamera(ScenarioCtx& c) { c.camera(S.eye, S.target, S.home); }
}

SCENARIO("render/shadow-quality-compare") {
    s.tags = { "world" };
    s.world = ScenarioWorld::Planet;
    s.needsRender = true;
    s.args = { "--sun-elev", "25" }; // a low sun: long shadows, so the wide cascade has something to show
    s.timeout = 240.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("locate", 1.0, [](ScenarioCtx& c) {
        S.home = c.field->findSpawnDir(c.body->seed);
        const Vector3 ax = Vector3Normalize(Vector3CrossProduct(S.home, { 0, 1, 0 }));
        const Vector3 ay = Vector3CrossProduct(ax, S.home);
        const float r0 = c.field->radius + c.field->elevation(S.home);
        auto Pt = [&](float x, float y, float h) {
            return Vector3Scale(Vector3Normalize(Vector3Add(Vector3Add(Vector3Scale(S.home, r0), Vector3Scale(ax, x)), Vector3Scale(ay, y))), r0 + h);
        };
        S.eye = Pt(0, 0, 25.0f); // 25 m up looking out: near and far ground both in frame
        S.target = Pt(250, 0, 0.0f);
        return true;
    });

    // One view per quality: the camera is set every frame of both steps, the sun is the scenario's fixed --sun-elev.
    auto AddView = [&s](const char* label, int quality) {
        const std::string name = label;
        auto idleAt = std::make_shared<double>(-1.0);
        s.step(name + ": settle", 60.0, [quality, idleAt](ScenarioCtx& c) {
            Scene_SetShadowQuality(quality);
            ShadowCmpCamera(c);
            c.waitingFor("the view's terrain built (an idle world), then 2 s");
            if (*idleAt < 0 && c.t > 1.0 && WorldIdle()) *idleAt = c.t;
            return *idleAt >= 0 && c.t > *idleAt + 2.0;
        });
        s.step(name + ": grab", 30.0, [quality, name](ScenarioCtx& c) {
            Scene_SetShadowQuality(quality);
            ShadowCmpCamera(c);
            c.check("shadow quality is " + name, Scene_ShadowQuality() == quality);
            c.grab(name);
            c.keepCapture("shadow quality High vs Low, a look for a person to judge");
            return true;
        });
    };
    AddView("high", 2);
    AddView("low", 0);

    s.step("restore", 1.0, [](ScenarioCtx&) { Scene_SetShadowQuality(2); return true; });
}
