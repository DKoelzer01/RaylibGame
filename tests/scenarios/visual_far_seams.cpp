// visual/far-seams (#2370, playtest 2026-11-29 screenshot003: "Seams at far LODs"): the user's view, flying 300 m over sea
// level at terra 27.552 S 142.575 W (seed 2554, terrain detail High = LOD 3.0, day), looking about WNW at a mountain a few
// km away: a thin crack of sky along a ridge of the far terrain. The camera pans slowly across bearings 265-305 deg, a few
// degrees down, so the recording shows the far mountain from the screenshot's angle and around it.
// Check: every 4th frame, the sky-coloured pixels under the terrain's silhouette in the mountain's part of the view, only thin
// runs (terrain within 3 rows above and below: a crack, not a lake). Before the LOD skirts 312 of 317 frames had such cracks
// (~90 pixels a frame at 2560x1440, up to 171); with them 16 frames, at most 20 pixels (haze at the silhouette, a cross-fade).
// A frame with 30 or more counts as cracked; under 5 % of the sampled frames may be.
#include "scenario.h"
#include "locate.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
constexpr float kLat = -27.552f, kLon = -142.575f, kHeight = 300.0f; // over sea level (the HUD's height)
constexpr float kBearing = 44.0f, kPitch = -4.0f; // deg (in this convention the screenshot's view is at ~44)
constexpr float kSpeed = 93.0f / 60.0f, kFrom = -900.0f, kTo = 300.0f; // m a frame (the HUD's 93 m/s), m along the heading
constexpr long kFlyFrames = (long)((kTo - kFrom) / kSpeed);
long frames = 0, sampled = 0, cracked = 0, worst = 0;

bool Sky(Color c) { return c.b > 150 && c.b > c.r + 45 && c.b > c.g + 15; }

// Thin sky pixels below each column's silhouette (4 rows margin) inside the mountain's region (fractions of the
// view: x 0.39-0.82, y 0.26-0.44, from the 2560x1440 screenshot).
long SkyCracks() {
    Image shot = LoadImageFromScreen();
    Color* px = LoadImageColors(shot);
    const int w = shot.width, h = shot.height;
    const int x0 = (int)(0.39f * w), x1 = (int)(0.82f * w), y0 = (int)(0.26f * h), y1 = (int)(0.44f * h);
    long n = 0;
    for (int x = x0; x <= x1; ++x) {
        int top = -1;
        for (int y = 0; y < h; ++y) if (!Sky(px[y * w + x])) { top = y; break; }
        if (top < 0) continue;
        for (int y = std::max(top + 4, std::max(y0, 3)); y <= std::min(y1, h - 4); ++y)
            if (Sky(px[y * w + x]) && !Sky(px[(y - 3) * w + x]) && !Sky(px[(y + 3) * w + x])) ++n;
    }
    UnloadImageColors(px);
    UnloadImage(shot);
    return n;
}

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
    s.needsRender = true; // reads the screen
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
        if (frames > 0 && frames % 4 == 0) { // the last frame drawn (this frame's view is set below)
            const long n = SkyCracks();
            ++sampled; cracked += n >= 30 ? 1 : 0; worst = std::max(worst, n);
        }
        View(c, kBearing, kFrom + kSpeed * (float)frames);
        if (++frames < kFlyFrames) return false;
        c.keepCapture("the far-LOD view for #2370");
        gScenarioCamera = false;
        c.metric("frames sampled", (double)sampled, "");
        c.metric("most crack pixels in a frame", (double)worst, "px");
        c.lt("cracked frames (30+ thin sky pixels under the far ridge), % of sampled", sampled ? 100.0 * cracked / sampled : 100.0, 5.0);
        return true;
    });
}
