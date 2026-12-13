// render/taa-resolve (#3430, #1924 B2): the temporal resolve inside the real frame. The Anti-aliasing mode is switched to TAA live
// (SceneTarget_SetAntiAliasing: the target is re-created with one sample and its history), then on the start's grass, with the
// camera still:
//   - the mode took hold: one sample, the jitter on, the resolve ran, a history valid on nearly every frame;
//   - the still picture converges: consecutive frames over a whole jitter cycle differ by almost nothing (B1's jittered frames
//     shook by up to a pixel at every edge; the resolve averages that away);
//   - pictureCheck (HDR scene before the tonemap, and the window): no non-finite pixels, flicker share within a bound;
// then a reset and a 300 m cut: the resolve's output stays finite, the history is rejected for a frame and recovers; then render
// scale 67 % (history at the render size, 18 phases); then the mode off again: nothing resolves, nothing jitters.
// Headless there is no scene target: it notes that and passes (the PC and the runner's GPU tier check it).
// With the mode off render/taa-off (render_taa_jitter.cpp) still holds: none of this runs.
#include "scenario.h"
#include "scenetarget.h"
#include "taa.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {
struct Shot { std::vector<unsigned char> px; int w = 0, h = 0; };
bool Grab(Shot& s) {
    Image im = LoadImageFromScreen();
    if (!im.data || im.width <= 0 || im.height <= 0) { UnloadImage(im); return false; }
    if (im.format != PIXELFORMAT_UNCOMPRESSED_R8G8B8A8) ImageFormat(&im, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    s.w = im.width; s.h = im.height;
    s.px.assign((const unsigned char*)im.data, (const unsigned char*)im.data + (size_t)im.width * im.height * 4);
    UnloadImage(im);
    return true;
}
// Mean absolute difference over the RGB channels, in 0..255 units, and the share of channel values that differ by more than 8.
void Diff(const Shot& a, const Shot& b, double& mean, double& share) {
    mean = share = 0.0;
    if (a.px.size() != b.px.size() || a.px.empty()) { mean = share = 1e9; return; }
    double sum = 0.0; long over = 0, n = 0;
    for (size_t i = 0; i < a.px.size(); i += 4)
        for (int k = 0; k < 3; ++k) { const int d = std::abs((int)a.px[i + k] - (int)b.px[i + k]); sum += d; over += d > 8; ++n; }
    mean = sum / (double)n; share = (double)over / (double)n;
}

bool headless = false;
int samplesBefore = 0;
bool fxaaBefore = false;
long phaseStart = 0;
std::vector<Shot> shots;
double worstMean = 0.0, worstShare = 0.0;
int validFrames = 0, seenFrames = 0;
long nonFiniteSeen = 0;
long lastFrame = -1;

void Look(ScenarioCtx& c, float lift = 1.7f, float slide = 0.0f) {
    if (slide != 0.0f) lift = 80.0f; // 300 m aside the terrain may be higher: stay above it
    const Vector3 up = c.spawnDirLocal();
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const float ground = c.field->radius + c.field->elevation(up);
    const Vector3 eye = Vector3Add(Vector3Scale(up, ground + lift), Vector3Scale(t1, slide));
    const Vector3 at = Vector3Add(Vector3Scale(up, ground), Vector3Scale(t1, 3.0f + slide));
    c.camera(eye, at, up);
}

long NonFinite(const std::vector<float>& v) { long n = 0; for (float f : v) n += std::isfinite(f) ? 0 : 1; return n; }
}

SCENARIO("render/taa-resolve") {
    s.tags = { "render", "world", "planet" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 150.0;
    s.needsRender = true;
    s.step("look down at the grass at the start", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        Look(c);
        if (!(c.T > 2.0 && WorldIdle())) return false;
        int rw = 0, rh = 0;
        SceneTarget_RenderSize(rw, rh);
        headless = rw == 0 && rh == 0;
        if (headless) { c.note("no scene target (headless, nothing drawn): checks skipped"); return true; }
        samplesBefore = SceneTarget_Samples(); fxaaBefore = SceneTarget_Fxaa();
        c.check("the mode is off to begin with (the default is untouched)", !SceneTarget_TaaMode() && !SceneTarget_TaaResolved());
        SceneTarget_SetAntiAliasing(0, false, true); // Settings value 4 / --aa taa
        phaseStart = 0;
        return true;
    });
    s.step("TAA on: one sample, jitter, the resolve runs", 30.0, [](ScenarioCtx& c) {
        Look(c);
        if (headless) return true;
        if (phaseStart == 0) phaseStart = c.frame;
        if (c.frame - phaseStart < 6) return false; // the re-create and the Hi-Z build settle
        c.check("TAA mode is set", SceneTarget_TaaMode());
        c.eq("MSAA samples forced off", SceneTarget_Samples(), 0);
        c.check("the jitter is on with the mode", SceneTarget_TaaJitterOn());
        c.check("the resolve ran (shader, depth and history targets exist)", SceneTarget_TaaResolved());
        phaseStart = 0; shots.clear(); worstMean = worstShare = 0.0; validFrames = seenFrames = 0; lastFrame = -1;
        return true;
    });
    s.step("a still camera: the history holds and the picture converges", 40.0, [](ScenarioCtx& c) {
        Look(c);
        if (headless) return true;
        if (phaseStart == 0) phaseStart = c.frame;
        const long n = c.frame - phaseStart;
        if (c.frame != lastFrame) { // once a frame, whatever the step's pacing
            lastFrame = c.frame;
            if (n >= 3) { ++seenFrames; validFrames += SceneTarget_TaaHistoryValid() ? 1 : 0; }
            if (n >= 48 && n < 48 + 17) { // 17 frames: 16 pairs, two jitter cycles
                Shot sh;
                if (Grab(sh)) {
                    if (!shots.empty()) { double m, sr; Diff(shots.back(), sh, m, sr); worstMean = std::max(worstMean, m); worstShare = std::max(worstShare, sr); }
                    shots.push_back(std::move(sh));
                }
            }
        }
        if (n < 48 + 17) return false;
        c.gt("history valid on a still camera (frames of " + std::to_string(seenFrames) + ")", validFrames, seenFrames * 0.95);
        c.metric("converged: worst frame-to-frame mean difference", worstMean, "/255");
        c.metric("converged: worst share of channel values differing by more than 8", worstShare, "");
        c.lt("converged: frame-to-frame mean difference under the bound (/255)", worstMean, 0.5);
        c.lt("converged: share of values changing by more than 8/255 under the bound", worstShare, 0.002);
        std::vector<float> out; int ow = 0, oh = 0, rw = 0, rh = 0;
        const bool got = SceneTarget_ReadTaaOutput(out, ow, oh);
        SceneTarget_RenderSize(rw, rh);
        c.check("the resolve's output can be read back at the render size", got && ow == rw && oh == rh);
        c.eq("the resolve's output: non-finite values", (double)NonFinite(out), 0.0);
        shots.clear(); phaseStart = 0;
        return true;
    });
    s.step("pictureCheck on the TAA frame", 20.0, [](ScenarioCtx& c) {
        Look(c);
        if (headless) return true;
        PictureLimits lim; lim.flicker = 0.002;
        return c.pictureCheck("taa-still", lim);
    });
    s.step("a reset and a 300 m cut: no NaNs, no history for a frame, then it recovers", 30.0, [](ScenarioCtx& c) {
        if (headless) return true;
        if (phaseStart == 0) { phaseStart = c.frame; SceneTarget_ResetHistory(); validFrames = seenFrames = 0; nonFiniteSeen = 0; lastFrame = -1; }
        const long n = c.frame - phaseStart;
        Look(c, 1.7f, n < 10 ? 0.0f : 300.0f); // 10 frames in place after the reset, then 300 m to the side
        if (c.frame != lastFrame) {
            lastFrame = c.frame;
            std::vector<float> out; int ow = 0, oh = 0;
            if (SceneTarget_ReadTaaOutput(out, ow, oh)) nonFiniteSeen += NonFinite(out);
            if (n >= 1 && n <= 4) ++seenFrames, validFrames += SceneTarget_TaaHistoryValid() ? 1 : 0; // frames just after the reset
        }
        if (n < 24) return false;
        c.gt("frames without history right after the reset (of 4)", 4 - validFrames, 0);
        c.eq("non-finite values in the resolve's output across the reset and the cut", (double)nonFiniteSeen, 0.0);
        c.check("the history is valid again after the cut", SceneTarget_TaaHistoryValid());
        phaseStart = 0;
        return true;
    });
    s.step("render scale 67 pct with TAA: history at the render size, 18 phases", 40.0, [](ScenarioCtx& c) {
        Look(c, 1.7f, 300.0f);
        if (headless) return true;
        if (phaseStart == 0) { phaseStart = c.frame; SceneTarget_SetRenderScale(0.67f); }
        if (c.frame - phaseStart < 30) return false;
        int rw = 0, rh = 0, ow = 0, oh = 0;
        SceneTarget_RenderSize(rw, rh); SceneTarget_OutputSize(ow, oh);
        c.check("the scene is smaller than the window", rw < ow && rh < oh);
        c.eq("phases (8 x 1.5^2 = 18)", Taa::PhaseCount(rw, rh, ow, oh), 18);
        c.check("the resolve ran at 67 pct", SceneTarget_TaaResolved());
        std::vector<float> out; int hw = 0, hh = 0;
        const bool got = SceneTarget_ReadTaaOutput(out, hw, hh);
        c.check("the history is at the render size", got && hw == rw && hh == rh);
        c.eq("non-finite values at 67 pct", (double)NonFinite(out), 0.0);
        c.check("the history is valid on a still camera at 67 pct", SceneTarget_TaaHistoryValid());
        SceneTarget_SetRenderScale(1.0f);
        phaseStart = 0;
        return true;
    });
    s.step("TAA off again: nothing resolves, nothing jitters", 30.0, [](ScenarioCtx& c) {
        Look(c, 1.7f, 300.0f);
        if (headless) return true;
        if (phaseStart == 0) { phaseStart = c.frame; SceneTarget_SetAntiAliasing(samplesBefore, fxaaBefore, false); }
        if (c.frame - phaseStart < 10) return false;
        c.check("the mode is off", !SceneTarget_TaaMode());
        c.check("no resolve", !SceneTarget_TaaResolved());
        c.check("no jitter", !SceneTarget_TaaJitterOn());
        c.eq("MSAA samples are back as they were", SceneTarget_Samples(), samplesBefore);
        phaseStart = 0;
        return true;
    });
}
