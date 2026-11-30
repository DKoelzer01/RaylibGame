// visual/mana-field (#2581 PR 4): translucent ground. Three mana fields (placed ground painted VoxelMaterial::ManaField) on
// the sandbox: one floating, one half sunk in the ground, a big one further out. The opaque terrain leaves them out (the
// ground under the sunk one is drawn), near nodes carry their shells and the translucent queue draws them. The camera
// looks at all three, then along the ground through the sunk one, then from inside the big one.
// RAYLIBGAME_TRANSLUCENT=0 draws them as opaque ground (A/B).
#include "scenario.h"
#include "player.h"
#include "translucent.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>

namespace {
Vector3 feet{}, up{}, fwd{}, right{}; // body-local
Vector3 floating{}, sunk{}, big{};
int ShellNodes(const Planetoid& p) {
    int n = 0;
    for (const auto& kv : p.nodes) n += kv.second->transMesh.vaoId > 0;
    return n;
}
void Field(ScenarioCtx& c, Vector3 centre, float radius) {
    TerrainEdit e{};
    e.fill = true; e.center = centre; e.radius = radius; e.paint = (int)VoxelMaterial::ManaField;
    ApplyTerrainEdit(*c.body, e);
}
}

SCENARIO("visual/mana-field") {
    s.tags = { "world", "terrain", "visual", "magic" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.step("three mana fields beside the player", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        feet = c.body->toLocalD(player.position).toFloat();
        up = c.body->dirToLocal(Vector3Normalize(player.up));
        const Vector3 f = c.body->dirToLocal(player.forward);
        fwd = Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up)));
        fwd = Vector3Length(fwd) < 1e-3f ? Vector3Normalize(Vector3CrossProduct(up, { 0, 0, 1 })) : Vector3Normalize(fwd);
        right = Vector3Normalize(Vector3CrossProduct(fwd, up));
        auto at = [](float f, float r, float u) { return Vector3Add(feet, Vector3Add(Vector3Scale(fwd, f), Vector3Add(Vector3Scale(right, r), Vector3Scale(up, u)))); };
        floating = at(6.0f, -2.0f, 2.2f);
        sunk = at(6.0f, 3.0f, 0.0f);
        big = at(16.0f, 0.0f, 2.0f);
        Field(c, floating, 1.2f);
        Field(c, sunk, 1.6f);
        Field(c, big, 3.0f);
        return true;
    });
    s.step("the fields from behind the player", 10.0, [](ScenarioCtx& c) {
        const Vector3 eye = Vector3Add(Vector3Subtract(feet, Vector3Scale(fwd, 2.0f)), Vector3Scale(up, 2.5f));
        c.camera(eye, Vector3Add(Vector3Add(feet, Vector3Scale(fwd, 9.0f)), Vector3Scale(up, 1.0f)), up);
        c.waitingFor("the edited nodes rebuilt with their shells");
        if (c.t < 1.0 || !WorldIdle()) return false;
        const int shells = ShellNodes(*c.body);
        c.metric("nodes with a field shell", (float)shells);
        if (Translucent_Enabled()) {
            c.check("near nodes carry field shells", shells > 0);
            c.check("the shells are queued for the translucent pass", Translucent_LastCount() > 0);
        } else {
            c.eq("A/B off: no shells (the fields are opaque ground)", shells, 0);
        }
        return c.t > 3.0; // (hold the view for the capture)
    });
    s.step("along the ground through the sunk field", 5.0, [](ScenarioCtx& c) {
        const Vector3 eye = Vector3Add(Vector3Add(sunk, Vector3Scale(right, -5.0f)), Vector3Scale(up, 0.6f));
        c.camera(eye, Vector3Add(sunk, Vector3Scale(up, 0.3f)), up);
        return c.t > 2.5;
    });
    s.step("from inside the big field", 5.0, [](ScenarioCtx& c) {
        c.camera(Vector3Add(big, Vector3Scale(fwd, -1.0f)), Vector3Add(big, Vector3Scale(fwd, -10.0f)), up);
        return c.t > 2.5;
    });
}
