// visual/far-seams (#2370, playtest 2026-11-29 screenshot003: "Seams at far LODs"): the user's view, flying 300 m over sea
// level at terra 27.552 S 142.575 W (seed 2554, terrain detail High = LOD 3.0, day), looking about WNW at a mountain a few
// km away: a thin crack of sky along a ridge of the far terrain. The camera pans slowly across bearings 265-305 deg, a few
// degrees down, so the recording shows the far mountain from the screenshot's angle and around it. Reported only.
#include "scenario.h"
#include "locate.h"
#include "world.h"
#include <raymath.h>
#include <cmath>

namespace {
constexpr float kLat = -27.552f, kLon = -142.575f, kHeight = 300.0f; // over sea level (the HUD's height)
constexpr float kBearing = 44.0f, kPitch = -4.0f; // deg (in this convention the screenshot's view is at ~44)
constexpr float kSpeed = 93.0f / 60.0f, kFrom = -900.0f, kTo = 300.0f; // m a frame (the HUD's 93 m/s), m along the heading
constexpr long kFlyFrames = (long)((kTo - kFrom) / kSpeed);
long frames = 0;

void View(ScenarioCtx& c, float bearingDeg, float along) {
    const Vector3 up = Locate_DirFromLatLon(kLat, kLon);
    const float la = kLat * DEG2RAD, lo = kLon * DEG2RAD;
    const Vector3 north = Vector3Normalize({ -sinf(la) * cosf(lo), cosf(la), -sinf(la) * sinf(lo) });
    const Vector3 east = Vector3Normalize({ -sinf(lo), 0.0f, cosf(lo) });
    const float b = bearingDeg * DEG2RAD, p = kPitch * DEG2RAD;
    const Vector3 flat = Vector3Add(Vector3Scale(north, cosf(b)), Vector3Scale(east, sinf(b)));
    const Vector3 dir = Vector3Add(Vector3Scale(flat, cosf(p)), Vector3Scale(up, sinf(p)));
    const Vector3 eye = Vector3Add(Vector3Scale(up, c.field->radius + kHeight), Vector3Scale(flat, along)); // (a straight line: ~10 m higher at the ends)
    gScenarioCamera = true; // the view is this, not the player's look direction
    c.world.camera.fovy = 69.8f; // the user's FOV setting (settings.txt)
    c.camera(eye, Vector3Add(eye, Vector3Scale(dir, 1000.0f)), up);
}
}

SCENARIO("visual/far-seams") {
    s.tags = { "visual", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.seed = 2554;
    s.args = { "--lod", "3", "--day", "--record-on-cue", "--window", "2560", "1440" };
    s.timeout = 300.0;
    s.step("an idle world", 180.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && WorldIdle();
    });
    s.step("the screenshot's view loaded", 120.0, [](ScenarioCtx& c) {
        View(c, kBearing, kFrom);
        c.waitingFor("the view built (an idle world)");
        return c.t > 2.0 && WorldIdle();
    });
    s.step("fly through the screenshot's spot at 93 m/s", 60.0, [](ScenarioCtx& c) {
        if (frames == 0) { c.cue(); c.metric("ground height under the camera (m)", c.field->elevation(Locate_DirFromLatLon(kLat, kLon)), "m"); }
        View(c, kBearing, kFrom + kSpeed * (float)frames);
        if (++frames < kFlyFrames) return false;
        c.keepCapture("the far-LOD view for #2370");
        gScenarioCamera = false;
        c.check("the flight ran (the recording is the evidence)", true);
        return true;
    });
}
