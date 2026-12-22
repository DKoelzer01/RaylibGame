// render/splat-prototype (#3834 steps 2-3): with RAYLIBGAME_SPLATS=1 the scene uploads a seeded test cloud (RAYLIBGAME_SPLAT_COUNT, default 3000) ahead of the
// camera to one SSBO and draws it as unsorted instanced quads after the translucent pass. Checks the flag is read, and that the
// frame drew all of them (SplatRender_LastCount) and sorted them unless RAYLIBGAME_SPLAT_SORT=0. A headless run draws nothing, so the draw checks are skipped there.
#include "scenario.h"
#include "gpucompute.h"
#include "headless.h"
#include "splatrender.h"
#include "world.h"
#include <raymath.h>
#include <cstdlib>

namespace {
void SetFlag(const char* v) {
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_SPLATS", v);
#else
    if (*v) setenv("RAYLIBGAME_SPLATS", v, 1); else unsetenv("RAYLIBGAME_SPLATS");
#endif
}
void Look(ScenarioCtx& c) {
    const Vector3 up = c.spawnDirLocal();
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const float ground = c.field->radius + c.field->elevation(up);
    c.camera(Vector3Scale(up, ground + 1.7f), Vector3Add(Vector3Scale(up, ground + 1.7f), t1), up);
}
}

SCENARIO("render/splat-prototype") {
    s.tags = { "render", "visual", "planet" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 120.0;
    s.needsRender = true;
    s.step("enable the splat flag and wait for the first drawn frames", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        SetFlag("1");
        Look(c);
        return c.T > 2.0 && WorldIdle();
    });
    s.step("the cloud was drawn", 30.0, [](ScenarioCtx& c) {
        Look(c);
        if (SplatRender_LastCount() == 0 && c.t < 5.0 && !gHeadless) { c.waitingFor("the first splat draw"); return false; }
        c.check("RAYLIBGAME_SPLATS is read as on", SplatRender_Enabled());
        if (gHeadless) c.note("headless: nothing is drawn, the splat count check is skipped");
        else {
            const int n = SplatRender_TestCount();
            c.eq("splats drawn last frame", SplatRender_LastCount(), n);
            // (#3834 step 3) the keys + 4 radix passes ran on the GPU for the same frame (no readback: sort correctness is unit-tested on the CPU reference only)
            if (Compute_Available()) c.eq("splats depth-sorted on the GPU last frame", SplatRender_SortedCount(), SplatRender_SortEnabled() ? n : 0);
        }
        SetFlag("");
        return true;
    });
}
