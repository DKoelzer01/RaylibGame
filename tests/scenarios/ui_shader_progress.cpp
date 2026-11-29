// ui/shader-progress (#2240): "Compiling shaders" shows in the bottom-right corner while the compute shaders compile in the
// background, so a slow, cold driver cache doesn't look like a frozen game (#2238), and fades out when they are done.
// RAYLIBGAME_COLD_SHADERS=1 makes the driver's cache miss (and skips the binary cache), so the compiles really run. Checked:
// the bar's logic (done/total, the hold, the fade, nothing when none started), then the game's own bar: it was drawn at full
// strength and is gone once every compile finished.
#include "scenario.h"
#include "gpucompute.h"
#include "shaderprogress.h"
#include <string>

namespace {
double gAllDoneAt = -1.0;
}

SCENARIO("ui/shader-progress") {
    s.tags = { "world", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.env = { { "RAYLIBGAME_COLD_SHADERS", "1" } };
    s.needsRender = true; // it draws the bar (a frame that skips drawing would never show it)
    s.lod = 1.5;
    s.step("the bar's logic: counts, hold, fade", 5.0, [](ScenarioCtx& c) {
        ShaderProgress p;
        ShaderProgressView v = p.update(8, 8, 1.0);
        c.check("all 8 compiling: shown, 0/8", v.visible && v.done == 0 && v.total == 8 && v.alpha == 1.0f);
        v = p.update(8, 3, 2.0);
        c.check("3 left: 5/8", v.visible && v.done == 5 && v.alpha == 1.0f);
        v = p.update(8, 0, 10.0);
        c.check("all done: still shown at full strength (\"Shaders ready\")", v.visible && v.done == 8 && v.alpha == 1.0f);
        v = p.update(8, 0, 10.0 + kShaderProgressHold + kShaderProgressFade * 0.5);
        c.near("half way through the fade", v.alpha, 0.5, 0.01);
        v = p.update(8, 0, 10.0 + kShaderProgressHold + kShaderProgressFade + 0.01);
        c.check("then gone", !v.visible && v.alpha == 0.0f);
        ShaderProgress none;
        c.check("nothing started (a warm binary cache, no parallel compile): never shown", !none.update(0, 0, 1.0).visible);
        return true;
    });
    s.step("the game's bar showed while the compiles ran, and fades out after", 60.0, [](ScenarioCtx& c) {
        const int started = Compute_PrewarmStarted();
        if (started == 0) { // the driver has no parallel shader compile (or RAYLIBGAME_ASYNC_SHADERS=0): no bar to see
            c.check("SKIP: no background compiles on this driver", true);
            return true;
        }
        const int pending = Compute_PrewarmPending();
        const ShaderProgressView v = ShaderProgress_Last();
        c.waitingFor(TextFormat("the compiles (%d of %d left) and the fade (alpha %.2f)", pending, started, v.alpha));
        if (pending > 0 || v.visible) {
            if (pending == 0 && gAllDoneAt < 0.0) gAllDoneAt = c.wall; // wall-clock: the progress hold and fade are wall time
            return false;
        }
        c.note(TextFormat("%d compute shaders compiled in the background", started));
        c.eq("the bar was drawn at full strength", ShaderProgress_PeakAlpha(), 1.0, 0.001);
        c.eq("the last view counted them all", ShaderProgress_Last().done, started);
        if (gAllDoneAt >= 0.0) c.lt("gone within the hold and the fade after the last compile (s)", c.wall - gAllDoneAt, kShaderProgressHold + kShaderProgressFade + 1.0); // wall-clock: the progress hold and fade are wall time
        return true;
    });
}
