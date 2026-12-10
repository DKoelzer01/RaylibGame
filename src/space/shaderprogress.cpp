#include "shaderprogress.h"
#include "gpucompute.h"

#include <raylib.h>
#include <algorithm>

ShaderProgressView ShaderProgress::update(int total, int pending, double now) {
    ShaderProgressView v;
    v.total = total;
    v.done = std::clamp(total - pending, 0, total);
    if (total <= 0) return v;
    if (pending > 0) { doneAt = -1.0; v.visible = true; v.alpha = 1.0f; return v; }
    if (doneAt < 0.0) doneAt = now;
    const double since = now - doneAt;
    if (since >= kShaderProgressHold + kShaderProgressFade) return v;
    v.visible = true;
    v.alpha = since <= kShaderProgressHold ? 1.0f : (float)(1.0 - (since - kShaderProgressHold) / kShaderProgressFade);
    return v;
}

namespace {
ShaderProgress gProgress;
ShaderProgressView gLast;
float gPeak = 0.0f;
}

void ShaderProgress_Draw() {
    const int total = Compute_PrewarmStarted();
    gLast = gProgress.update(total, total > 0 ? Compute_PrewarmPending() : 0, GetTime());
    if (!gLast.visible) return;
    gPeak = std::max(gPeak, gLast.alpha);
    // Bottom right, above the build line the main menu shows there (menus.cpp, #501).
    const float s = std::max(1.0f, GetScreenHeight() / 1080.0f);
    const int fs = (int)(18 * s), pad = (int)(14 * s);
    const int bw = (int)(240 * s), bh = (int)(6 * s);
    const int bx = GetScreenWidth() - bw - pad, by = GetScreenHeight() - (int)(48 * s) - bh;
    const bool ready = gLast.done >= gLast.total;
    const char* text = ready ? "Shaders ready" : TextFormat("Compiling shaders %d/%d", gLast.done, gLast.total);
    const float a = gLast.alpha;
    const int tx = bx + bw - MeasureText(text, fs), ty = by - fs - (int)(6 * s);
    DrawText(text, tx + 1, ty + 1, fs, Fade(BLACK, 0.6f * a)); // a shadow: readable over bright slideshow shots
    DrawText(text, tx, ty, fs, Fade(RAYWHITE, 0.85f * a));
    DrawRectangle(bx, by, bw, bh, Fade(BLACK, 0.45f * a));
    // A sliver from the start: the first compile can take seconds, and an empty bar reads as stuck.
    const float frac = std::max(0.04f, (float)gLast.done / (float)gLast.total);
    DrawRectangle(bx, by, (int)(bw * frac), bh, Fade(ready ? Color{ 120, 210, 140, 255 } : SKYBLUE, 0.9f * a));
}

ShaderProgressView ShaderProgress_Last() { return gLast; }
float ShaderProgress_PeakAlpha() { return gPeak; }
