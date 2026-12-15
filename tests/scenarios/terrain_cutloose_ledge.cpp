// terrain/cutloose-ledge (#215): cutting a ledge loose pays for it. On the sandbox a thin gravel pedestal stands
// 2 m ahead of the player with a ledge (0.8 m sphere) on top; a stone shovel cuts the pedestal away at foot level,
// and the ledge, no longer held by the world, comes down (cut loose, RAYLIBGAME_CUTLOOSE=1). The ledge's spot must
// be air afterwards, and the gravel gained must be the ledge's volume at the 2 items a m^3 digging rate (~2.1 m^3).
#include "scenario.h"
#include "playerinput.h"
#include "playersession.h"
#include "terraintool.h"
#include "inventory.h"
#include "world.h"
#include "voxel.h"
#include <raymath.h>
#include <string>

namespace {
// The camera at the player's eyes looking at a point near the ledge; then the tool's aim from it. True: the aim hit
// something within `near` metres of the reference point (render space).
bool AimAt(ScenarioCtx& c, Vector3 targetRender, Vector3 referenceRender, float near) {
    Player& p = LocalSession().player;
    const Vector3 feet = (p.position - c.world.renderOrigin).toFloat();
    const Vector3 up = Vector3Normalize(p.up);
    c.world.camera.position = Vector3Add(feet, Vector3Scale(up, 1.6f));
    c.world.camera.target = targetRender;
    c.world.camera.up = up;
    TerrainTool_Update(c.world, PlayerInput::None(), true);
    Planetoid* body = nullptr; Vector3 local{}, n{};
    if (!TerrainTool_LastHit(body, local, n)) return false;
    return Vector3Distance(body->toWorld(local), referenceRender) < near;
}
}

SCENARIO("terrain/cutloose-ledge") {
    s.tags = { "world", "mining" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 120.0;
    s.env = { { "RAYLIBGAME_CUTLOOSE", "1" } };
    s.step("cut the ledge loose: it comes down and pays", 100.0, [](ScenarioCtx& c) {
        c.waitingFor("the player standing on the sandbox, the world built");
        if (c.T < 1.0 || !WorldIdle()) return false;
        terrainTool.creative = false;
        terrainTool.heldTool = "stone_shovel";
        Player& pl = LocalSession().player;
        const Vector3 feet = (pl.position - c.world.renderOrigin).toFloat();
        const Vector3 up = Vector3Normalize(pl.up);
        Vector3 fwd = Vector3Subtract(pl.forward, Vector3Scale(up, Vector3DotProduct(pl.forward, up)));
        fwd = Vector3Length(fwd) < 1e-3f ? Vector3Normalize(Vector3CrossProduct(up, { 0, 0, 1 })) : Vector3Normalize(fwd);
        const Vector3 right = Vector3Normalize(Vector3CrossProduct(fwd, up));
        const Vector3 base = Vector3Add(feet, Vector3Scale(fwd, 2.0f));       // the pedestal's axis, 2 m ahead
        const Vector3 blobC = Vector3Add(base, Vector3Scale(up, 1.8f));       // the ledge's centre, 1.8 m up
        // The ledge, then the pedestal below it (0.15 .. 0.75 m: below the feet up to the ledge bottom at 1.0 m).
        auto place = [&](Vector3 point, float R) {
            TerrainEdit f{};
            f.fill = true; f.center = c.body->toLocal(point); f.radius = R; f.paint = (int)VoxelMaterial::Gravel;
            ApplyTerrainEdit(*c.body, f, EditCause::Test);
        };
        place(blobC, 0.8f);
        place(Vector3Add(base, Vector3Scale(up, 0.15f)), 0.3f);
        place(Vector3Add(base, Vector3Scale(up, 0.45f)), 0.3f);
        place(Vector3Add(base, Vector3Scale(up, 0.75f)), 0.3f);
        c.check("the pedestal is aimable", AimAt(c, Vector3Add(base, Vector3Scale(up, 0.3f)), Vector3Add(base, Vector3Scale(up, 0.3f)), 0.6f));
        const double g0 = inventory.amount("gravel");
        // The sweep: up to 40 passes over a 0.3 m grid around the dig centre (base + up*0.3), stroking wherever the
        // aim hits. The strokes cut the pedestal at foot level; the ledge sits ~1.5 m above the dig centre, inside
        // the flood box. A pass with no hits ends the sweep.
        int passes = 0;
        for (; passes < 40; ++passes) {
            bool hit = false;
            for (int ix = -1; ix <= 1; ++ix)
                for (int iy = -1; iy <= 1; ++iy) {
                    const Vector3 target = Vector3Add(Vector3Add(Vector3Add(base, Vector3Scale(up, 0.3f)), Vector3Scale(right, 0.15f * ix)), Vector3Scale(up, 0.15f * iy));
                    if (!AimAt(c, target, Vector3Add(base, Vector3Scale(up, 0.3f)), 0.6f)) continue;
                    hit = true;
                    TerrainTool_Stroke(true);
                }
            if (!hit) break;
        }
        // The ledge came down: its centre and 0.4 m above it are air.
        c.lt("the ledge came down (its centre is air)", (double)c.body->densityAt(c.body->toLocal(blobC)), (double)ISO_LEVEL);
        c.lt("the ledge came down (0.4 m above is air)", (double)c.body->densityAt(c.body->toLocal(Vector3Add(blobC, Vector3Scale(up, 0.4f)))), (double)ISO_LEVEL);
        const double total = inventory.amount("gravel") - g0;
        c.gt("cut-loose paid 2 items a m^3 for the ledge", total, 2.5);
        c.lt("...and not absurdly more", total, 12.0);
        c.note(TextFormat("%d passes: %.2f gravel for a ~2.1 m^3 ledge", passes, total));
        return true;
    });
}
