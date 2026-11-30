// visual/translucent-glass (#2581 PR 1): glass parts draw in the translucent queue. A stone-brick wall with a glass wall
// right in front of it, a stained glass pane further out and a free-standing glass block against the sky; the camera
// looks through the glass at the stone, then past the block at the landscape. Checks: the glass meshes are split from
// the opaque ones and queued every frame, and the stone faces behind the glass stay in the opaque mesh (they were hidden
// as "against a full neighbour" while glass drew opaque). RAYLIBGAME_TRANSLUCENT=0 runs the old opaque path (A/B).
#include "scenario.h"
#include "particles.h"
#include "player.h"
#include "plots.h"
#include "translucent.h"
#include "world.h"
#include <algorithm>
#include <raymath.h>

namespace {
Plot* plot = nullptr;
Int3 base{};
int stoneTris = 0;
Vector3 At(float x, float y, float z) { return plot->toBody({ x * kCellSize, y * kCellSize, z * kCellSize }); }
Vector3 Up() { return Vector3Normalize(Vector3Subtract(At(0, 1, 0), At(0, 0, 0))); }
int Place(int x, int y, int z, const char* item) {
    Part p{ PartType::Cube, { base.x + x, base.y + y, base.z + z }, 0, (uint8_t)std::max(0, BuildMaterialForItem(item)) };
    return plot->place(p) >= 0;
}
}

SCENARIO("visual/translucent-glass") {
    s.tags = { "world", "build", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.step("a plot beside the player", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(feet, 0.0f, true);
        base = plot->cellAt(plot->toPlot(feet));
        base.x += 4; base.y += 1; // (beside the player, clear of the ground)
        return true;
    });
    s.step("a stone-brick wall", 5.0, [](ScenarioCtx& c) {
        static bool once = false;
        if (!once) {
            once = true;
            int n = 0;
            for (int x = 0; x < 6; ++x) for (int y = 0; y < 4; ++y) n += Place(x, y, 0, "stone_brick");
            c.eq("stone cells placed", n, 24);
        }
        c.camera(At(base.x + 3.0f, base.y + 2.5f, base.z + 9.0f), At(base.x + 3.0f, base.y + 2.0f, base.z), Up());
        if (c.t < 0.5) return false; // (a few frames: the section rebuilds when drawn)
        stoneTris = plot->meshTriangles();
        c.metric("stone wall triangles", (float)stoneTris);
        return true;
    });
    s.step("glass in front of it, stained glass and a free block", 5.0, [](ScenarioCtx& c) {
        static bool once = false;
        if (!once) {
            once = true;
            int n = 0;
            for (int x = 1; x < 5; ++x) for (int y = 0; y < 3; ++y) n += Place(x, y, 1, "glass");   // touching the stone
            for (int x = 1; x < 4; ++x) for (int y = 0; y < 2; ++y) n += Place(x, y, 4, "red_glass"); // a pane further out
            n += Place(8, 0, 2, "blue_glass") + Place(8, 1, 2, "glass");                               // against the sky
            c.eq("glass cells placed", n, 12 + 6 + 2);
        }
        c.camera(At(base.x + 6.5f, base.y + 2.5f, base.z + 9.0f), At(base.x + 3.0f, base.y + 1.2f, base.z + 1.0f), Up());
        if (c.t < 0.5) return false;
        const int all = plot->meshTriangles(), glass = plot->glassTriangles();
        c.metric("glass triangles", (float)glass);
        if (Translucent_Enabled()) {
            c.check("glass is in its own meshes", glass > 0);
            // The stone mesh is unchanged by the glass in front: its faces behind the glass are still drawn.
            c.eq("opaque triangles unchanged by the glass (the stone behind it kept)", all - glass, stoneTris);
            c.check("glass sections queued for the translucent pass", Translucent_LastCount() > 0);
        } else {
            c.eq("A/B off: no glass meshes", glass, 0);
        }
        return c.t > 2.0; // (hold the view for the capture)
    });
    s.step("through the free block at the sky", 5.0, [](ScenarioCtx& c) {
        c.camera(At(base.x + 8.5f, base.y + 1.0f, base.z + 7.0f), At(base.x + 8.5f, base.y + 1.2f, base.z + 2.5f), Up());
        return c.t > 2.0;
    });
    s.step("close, at a grazing angle along the glass wall", 5.0, [](ScenarioCtx& c) {
        c.camera(At(base.x - 1.5f, base.y + 1.5f, base.z + 3.0f), At(base.x + 5.0f, base.y + 1.5f, base.z + 2.0f), Up());
        return c.t > 2.0;
    });
    // (#2581) Fire and smoke between the camera and the glass wall: drawn after the glass (onDraw3DLate), so the glass
    // behind them no longer paints over them. RAYLIBGAME_PARTICLES_LATE=0 draws them before the glass, as before (A/B).
    s.step("fire and smoke in front of the glass", 5.0, [](ScenarioCtx& c) {
        c.camera(At(base.x + 3.0f, base.y + 1.8f, base.z + 8.0f), At(base.x + 3.0f, base.y + 1.2f, base.z + 1.0f), Up());
        static float next = 0.0f;
        if (c.t >= next) {
            next = (float)c.t + 0.25f;
            ParticleBurst fire; fire.kind = ParticleKind::Fire; fire.color = { 255, 170, 60, 255 }; fire.count = 10; fire.size = 0.3f; fire.life = 0.8f; fire.speed = 0.8f;
            ParticleBurst smoke; smoke.kind = ParticleKind::Smoke; smoke.color = { 70, 66, 62, 255 }; smoke.count = 4; smoke.size = 0.4f; smoke.life = 1.6f; smoke.speed = 0.5f;
            Particles_Emit(*c.body, At(base.x + 2.5f, base.y + 0.2f, base.z + 2.6f), fire);
            Particles_Emit(*c.body, At(base.x + 3.5f, base.y + 0.2f, base.z + 2.6f), smoke);
        }
        if (c.t < 2.5) return false;
        c.gt("particles drawn in front of the glass", Particles_DrawnCount(), 0.5);
        return true;
    });
}
