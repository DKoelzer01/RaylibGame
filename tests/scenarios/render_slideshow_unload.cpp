// render/slideshow-unload (#3383): the loading screen unloads its slideshow on its last frame, after the slide's quad was queued
// in rlgl's batch and before the batch is drawn. A deleted texture name is not bound by the draw, so unit 0 kept the font atlas
// and that frame showed the atlas where the slide was (seen in the render-scale captures; also at 100 %). Here the same
// order is run inside a scenario frame: black, Slideshow_Draw, Slideshow_Unload, and the frame that was presented must still
// show the slide (a 16x9 block comparison with the frame before, where the slide had been drawn without the unload).
#include "scenario.h"
#include "slideshow.h"
#include "world.h"
#include <raylib.h>
#include <cmath>
#include <vector>

namespace {
enum class Mode { Idle, Show, Unload, Done };
struct St { Mode mode = Mode::Idle; double shownAt = -1.0; std::vector<float> ref; bool haveRef = false; } st;

void DrawBackdrop() {
    DrawRectangle(0, 0, GetScreenWidth(), GetScreenHeight(), BLACK); // as the loading screen: black, then the slide over it
    if (st.mode == Mode::Show || st.mode == Mode::Unload) {
        if (Slideshow_Draw(0.0f) && st.shownAt < 0.0) st.shownAt = GetTime(); // wall-clock: the slideshow fades in real time
        if (st.mode == Mode::Unload) { Slideshow_Unload(); st.mode = Mode::Done; } // the loading screen's order
    }
}

// The mean of 16 x 9 blocks of an image's red, green and blue (the compared picture, coarse: the slide pans slowly).
std::vector<float> Blocks(const Image& im) {
    constexpr int kBx = 16, kBy = 9;
    std::vector<float> out(kBx * kBy * 3, 0.0f);
    if (!im.data) return out;
    const Color* p = (const Color*)im.data;
    for (int by = 0; by < kBy; ++by)
        for (int bx = 0; bx < kBx; ++bx) {
            const int x0 = bx * im.width / kBx, x1 = (bx + 1) * im.width / kBx, y0 = by * im.height / kBy, y1 = (by + 1) * im.height / kBy;
            double s[3] = {}; int n = 0;
            for (int y = y0; y < y1; y += 2)
                for (int x = x0; x < x1; x += 2) { const Color c = p[(size_t)y * im.width + x]; s[0] += c.r; s[1] += c.g; s[2] += c.b; ++n; }
            for (int k = 0; k < 3; ++k) out[(by * kBx + bx) * 3 + k] = n ? (float)(s[k] / n) : 0.0f;
        }
    return out;
}
double MeanAbsDiff(const std::vector<float>& a, const std::vector<float>& b) {
    if (a.size() != b.size() || a.empty()) return 255.0;
    double sum = 0.0;
    for (size_t i = 0; i < a.size(); ++i) sum += fabs(a[i] - b[i]);
    return sum / a.size();
}
}

SCENARIO("render/slideshow-unload") {
    s.tags = { "render", "visual", "planet" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("show the slide until it has faded in", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("the slideshow's first slide, faded in");
        gScenarioDraw2D = DrawBackdrop;
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (st.mode == Mode::Idle) st.mode = Mode::Show;
        if (st.shownAt < 0.0) return false; // the first decode is still running
        if (GetTime() - st.shownAt < 2.0) return false; // wall-clock: the slideshow's fade (1.5 s) runs in real time
        Image im = LoadImageFromScreen(); // the frame before: the slide, drawn and not unloaded
        st.ref = Blocks(im);
        UnloadImage(im);
        st.haveRef = true;
        st.mode = Mode::Unload; // the next frame draws it and unloads it in the same frame
        return true;
    });
    s.step("the frame that unloaded the slideshow still shows the slide", 10.0, [](ScenarioCtx& c) {
        if (st.mode != Mode::Done) return false;
        Image im = LoadImageFromScreen();
        const double d = MeanAbsDiff(st.ref, Blocks(im));
        UnloadImage(im);
        gScenarioDraw2D = nullptr;
        if (!st.haveRef) { c.note("no scene target (headless): nothing drawn, check skipped"); return true; }
        c.metric("block difference between the slide and the frame that unloaded it", d, "levels");
        c.lt("the unloading frame shows the slide (not the font atlas or black)", d, 12.0);
        return true;
    });
}
