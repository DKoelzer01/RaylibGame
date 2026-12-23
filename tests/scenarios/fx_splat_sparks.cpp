// fx/splat-sparks (#5000): with RAYLIBGAME_SPLAT_FX=1 a spark burst goes to the GPU splats, not the CPU pool, is drawn, and
// stops costing a draw once the last spark is dead. Headless and null-GL runs have no compute, so the draw check is skipped there.
#include "scenario.h"
#include "gpucompute.h"
#include "headless.h"
#include "particles.h"
#include "splatfx.h"
#include "world.h"
#include <raymath.h>
#include <cstdlib>

namespace {
void SetFlag(const char* v) {
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_SPLAT_FX", v);
#else
    if (*v) setenv("RAYLIBGAME_SPLAT_FX", v, 1); else unsetenv("RAYLIBGAME_SPLAT_FX");
#endif
}
Vector3 Look(ScenarioCtx& c) { // the camera 1.7 m up, level; returns a point 3 m ahead of it
    const Vector3 up = c.spawnDirLocal();
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 eye = Vector3Scale(up, c.field->radius + c.field->elevation(up) + 1.7f);
    c.camera(eye, Vector3Add(eye, t1), up);
    return Vector3Add(eye, Vector3Scale(t1, 3.0f));
}
bool drawn = false;
}

SCENARIO("fx/splat-sparks") {
    s.tags = { "render", "planet" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 120.0;
    s.needsRender = true;
    s.step("settle", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        Look(c);
        return c.T > 2.0 && WorldIdle();
    });
    s.step("a spark burst goes to the splats", 5.0, [](ScenarioCtx& c) {
        SetFlag("1");
        drawn = false;
        ParticleBurst b;
        b.kind = ParticleKind::Spark; b.color = { 255, 200, 90, 255 }; b.count = 200; b.size = 0.05f; b.life = 1.0f; b.speed = 2.0f; b.spread = 1.0f;
        const int before = Particles_Count();
        Particles_Emit(*c.body, Look(c), b);
        c.eq("sparks added to the CPU pool", Particles_Count() - before, 0);
        c.eq("sparks queued for the GPU", SplatFx_Pending(), 200);
        return true;
    });
    s.step("drawn, then idle", 30.0, [](ScenarioCtx& c) {
        Look(c);
        drawn = drawn || SplatFx_LastDrawn() > 0;
        if (SplatFx_Active()) { c.waitingFor("the sparks to die"); return false; }
        if (gHeadless || !Compute_Available()) c.note("headless or null GL: the splats' GPU path is off, the draw check is skipped");
        else c.check("the splats were drawn", drawn);
        c.eq("sparks left queued", SplatFx_Pending(), 0);
        SetFlag("");
        return true;
    });
}
