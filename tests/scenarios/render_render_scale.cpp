// render/render-scale (#3383, #1924): the 3D scene drawn at 50-100 % of the window and upscaled in the last pass; the HUD stays
// native. At the seed-42 start (grassland) the camera looks down at the grass; for each scale (and with FXAA, and with no AA)
// the scenario sets it live (the target is re-created at the next frame) and checks:
//   - the scene target's size is round(window x scale), the Hi-Z pyramid has the same size, the output size is the window's;
//   - the grabbed frame is the window's size;
//   - a pixel checkerboard drawn as 2D UI (gScenarioDraw2D) is identical in every pixel: the UI did not go through the upscale;
//   - the upscaled picture still shows the same view as at 100 % (a block-average comparison: a scene drawn into a corner of
//     the window, or an upside-down or shifted one, differs by far more than the grass's sway).
// Each phase also reports its mean frame time (a sandbox number: the machine decides, nothing gates on it).
#include "scenario.h"
#include "player.h"
#include "scenetarget.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

namespace {
constexpr int kCheck = 32;       // the checkerboard's side (px)
constexpr int kSettle = 5;       // frames after a change: the target is re-created at the next Begin, the Hi-Z pyramid built after it
constexpr int kTimed = 60;       // frames whose time is averaged

struct Phase { const char* name; float scale; int samples; bool fxaa; };
const Phase kPhases[] = {
    { "100 pct, MSAA 2x (the old path)", 1.00f, 2, false },
    { "50 pct, MSAA 2x", 0.50f, 2, false },
    { "67 pct, MSAA 2x", 0.67f, 2, false },
    { "75 pct, MSAA 2x", 0.75f, 2, false },
    { "67 pct, FXAA", 0.67f, 0, true },
    { "50 pct, no AA", 0.50f, 0, false },
    { "100 pct again (back to the old path)", 1.00f, 2, false },
};
constexpr int kPhaseCount = (int)(sizeof(kPhases) / sizeof(kPhases[0]));

struct St { int phase = 0; long start = 0; double ms = 0.0; Image ref{}; int timed = 0; } st;

// The checkerboard's place: left edge, mid height, clear of the compass, minimap, hotbar and bars.
int CheckX() { return 6; }
int CheckY() { return GetScreenHeight() / 2 - kCheck / 2; }
void DrawChecker() {
    DrawRectangle(CheckX(), CheckY(), kCheck, kCheck, BLACK);
    for (int j = 0; j < kCheck; ++j)
        for (int i = 0; i < kCheck; ++i)
            if (((i + j) & 1) == 0) DrawRectangle(CheckX() + i, CheckY() + j, 1, 1, WHITE);
}

// The view: from 1.7 m over the start, looking 3 m ahead and down at the grass.
void Look(ScenarioCtx& c) {
    const Vector3 up = c.spawnDirLocal();
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const float ground = c.field->radius + c.field->elevation(up);
    const Vector3 eye = Vector3Scale(up, ground + 1.7f);
    const Vector3 at = Vector3Add(Vector3Scale(up, ground), Vector3Scale(t1, 3.0f));
    c.camera(eye, at, up);
}

// Mean absolute difference (0..255) of the two images' 16 x 9 block averages, the checkerboard's blocks left out.
double BlockDiff(const Image& a, const Image& b) {
    if (a.width != b.width || a.height != b.height || !a.data || !b.data) return 255.0;
    constexpr int kBx = 16, kBy = 9;
    const Color* pa = (const Color*)a.data; const Color* pb = (const Color*)b.data;
    double sum = 0.0; int blocks = 0;
    for (int by = 0; by < kBy; ++by)
        for (int bx = 0; bx < kBx; ++bx) {
            const int x0 = bx * a.width / kBx, x1 = (bx + 1) * a.width / kBx, y0 = by * a.height / kBy, y1 = (by + 1) * a.height / kBy;
            if (y0 < CheckY() + kCheck && y1 > CheckY() && x1 > CheckX() && x0 < CheckX() + kCheck) continue; // the checkerboard's blocks
            double sa[3] = {}, sb[3] = {}; int n = 0;
            for (int y = y0; y < y1; y += 2)
                for (int x = x0; x < x1; x += 2) {
                    const Color ca = pa[(size_t)y * a.width + x], cb = pb[(size_t)y * a.width + x];
                    sa[0] += ca.r; sa[1] += ca.g; sa[2] += ca.b; sb[0] += cb.r; sb[1] += cb.g; sb[2] += cb.b; ++n;
                }
            if (!n) continue;
            for (int k = 0; k < 3; ++k) sum += fabs(sa[k] - sb[k]) / n;
            blocks += 3;
        }
    return blocks ? sum / blocks : 255.0;
}

// How many of the checkerboard's pixels are not what was drawn (0: the UI is native).
int CheckerErrors(const Image& im) {
    if (!im.data || im.width < CheckX() + kCheck || im.height < CheckY() + kCheck) return kCheck * kCheck;
    const Color* p = (const Color*)im.data;
    int bad = 0;
    for (int j = 0; j < kCheck; ++j)
        for (int i = 0; i < kCheck; ++i) {
            const Color px = p[(size_t)(CheckY() + j) * im.width + CheckX() + i];
            const unsigned char want = ((i + j) & 1) == 0 ? 255 : 0;
            if (px.r != want || px.g != want || px.b != want) ++bad;
        }
    return bad;
}

void Evaluate(ScenarioCtx& c, const Phase& ph) {
    const std::string n = ph.name;
    const int ow = GetRenderWidth(), oh = GetRenderHeight();
    const int wantW = ph.scale >= 1.0f ? ow : std::max(1, (int)lroundf(ow * ph.scale)), wantH = ph.scale >= 1.0f ? oh : std::max(1, (int)lroundf(oh * ph.scale));
    int rw = 0, rh = 0, xw = 0, xh = 0;
    SceneTarget_RenderSize(rw, rh);
    SceneTarget_OutputSize(xw, xh);
    if (rw == 0 && rh == 0) { // a headless run draws nothing: no scene target, no shaders (the PC and the runner's GPU tier check it)
        c.note(n + ": no scene target (headless, nothing drawn): checks skipped");
        return;
    }
    c.eq(n + ": scene width", rw, wantW);
    c.eq(n + ": scene height", rh, wantH);
    c.eq(n + ": output width", xw, ow);
    c.eq(n + ": output height", xh, oh);
    c.near(n + ": render scale in effect", SceneTarget_RenderScale(), ph.scale, 0.001);
    c.eq(n + ": MSAA samples", SceneTarget_Samples(), ph.samples);
    unsigned tex = 0; int hw = 0, hh = 0, levels = 0; Matrix vp{};
    const bool hiz = SceneTarget_HiZ(tex, hw, hh, levels, vp);
    if (hiz) { c.eq(n + ": Hi-Z width", hw, rw); c.eq(n + ": Hi-Z height", hh, rh); }
    else c.note(n + ": no Hi-Z pyramid (RAYLIBGAME_HIZ=0 or not built yet): size not checked");

    Image now = LoadImageFromScreen();
    c.eq(n + ": the grabbed frame's width", now.width, GetScreenWidth());
    c.eq(n + ": the grabbed frame's height", now.height, GetScreenHeight());
    c.eq(n + ": checkerboard pixels that are not exact (UI is native)", CheckerErrors(now), 0);
    if (st.phase == 0) { st.ref = now; return; } // the 100 % picture the others are compared with
    const double d = BlockDiff(st.ref, now);
    c.metric(n + ": 16x9 block difference from 100 %", d, "levels");
    c.lt(n + ": the same view as at 100 % (block difference, levels of 255)", d, 30.0);
    UnloadImage(now);
}
}

SCENARIO("render/render-scale") {
    s.tags = { "render", "visual", "planet" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 120.0;
    s.needsRender = true;
    s.step("look down at the grass at the start", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        Look(c);
        gScenarioDraw2D = DrawChecker;
        return c.T > 2.0 && WorldIdle();
    });
    s.step("each scale: size, Hi-Z, native UI, the same view", 90.0, [](ScenarioCtx& c) {
        Look(c);
        const Phase& ph = kPhases[st.phase];
        if (st.start == 0) { // entering the phase
            st.start = c.frame; st.ms = 0.0; st.timed = 0;
            SceneTarget_SetAntiAliasing(ph.samples, ph.fxaa);
            SceneTarget_SetRenderScale(ph.scale);
            return false;
        }
        const long f = c.frame - st.start;
        if (f < kSettle) return false;
        if (f == kSettle) { Evaluate(c, ph); return false; }
        st.ms += GetFrameTime() * 1000.0; ++st.timed; // wall-clock: the metric is the frame's wall time at each scale (reported only)
        if (st.timed < kTimed) return false;
        c.metric(std::string(ph.name) + ": mean frame time (sandbox)", st.ms / st.timed, "ms");
        st.start = 0;
        if (++st.phase < kPhaseCount) return false;
        if (st.ref.data) { UnloadImage(st.ref); st.ref = Image{}; }
        gScenarioDraw2D = nullptr;
        SceneTarget_SetAntiAliasing(2, false);
        SceneTarget_SetRenderScale(1.0f);
        return true;
    });
}
