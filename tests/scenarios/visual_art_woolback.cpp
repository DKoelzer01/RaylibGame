// visual/art-woolback (#2452): the woolback drawn by its skinned .glb (models.txt "creature:woolback") in place of its
// code model, posed from its state (Animals_SubmitArt). In the sandbox by day: a woolback 8 m from the player, seen from
// the side as it stands (idle or grazing), then made to flee a point behind it (it runs; the camera keeps pace beside it).
// Checks: the model is loaded and drawn; it moved while running. Shots: art_woolback_still, art_woolback_run.
#include "scenario.h"
#include "animals.h"
#include "artdraw.h"
#include "artregistry.h"
#include "player.h"
#include "world.h"
#include <raymath.h>

namespace {
uint64_t net = 0;
Vector3 start{}, side{}, away{};

Vector3 FeetLocal(ScenarioCtx& c) { return c.body->toLocalD(player.position).toFloat(); }
Vector3 Ground(ScenarioCtx& c, Vector3 near, Vector3 dirFlat, float d) { // d metres from `near` along the ground
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(dirFlat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
// From 4.5 m to its side and 1.2 m up, a little behind, aimed at its middle.
bool Look(ScenarioCtx& c) {
    const int i = Animals_FindNet(net);
    if (i < 0) return false;
    const Vector3 at = Animals_Position(i), up = Vector3Normalize(at);
    const Vector3 mid = Vector3Add(at, Vector3Scale(up, 0.45f));
    c.camera(Vector3Add(Vector3Add(mid, Vector3Scale(side, 4.5f)), Vector3Add(Vector3Scale(up, 0.8f), Vector3Scale(away, -1.0f))), mid, up);
    return true;
}
}

SCENARIO("visual/art-woolback") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("a woolback 8 m off", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false);
        player.flyMode = false;
        const Vector3 feet = FeetLocal(c), up = Vector3Normalize(feet);
        away = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.z) < 0.9f ? Vector3{ 0, 0, 1 } : Vector3{ 1, 0, 0 }));
        side = Vector3CrossProduct(away, up);
        start = Ground(c, feet, away, 8.0f);
        Animals_Spawn(c.world, *c.body, "woolback", start, 1, false, 0.01f);
        const int i = Animals_Nearest(start, 3.0f);
        if (i < 0) { c.fail("no woolback spawned"); return true; }
        net = Animals_NetId(i);
        Animals_TestSetHeading(i, 0.0f);
        Look(c);
        return true;
    });
    s.step("its model loads and draws", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("creature:woolback loaded and drawn");
        if (!Look(c)) { c.fail("the woolback is gone"); return true; }
        if (!art::ArtModelFor("creature:woolback") || ArtDraw_LastCount() < 1 || c.t < 2.0) return false;
        c.gt("art instances drawn", ArtDraw_LastCount(), 0.5);
        c.shot("art_woolback_still", 100.0);
        const int i = Animals_FindNet(net);
        start = Animals_Position(i);
        Animals_TestFlee(i, Vector3Subtract(start, Vector3Scale(away, 6.0f)), 4.0f); // a threat behind it: it runs on, along `away`
        return true;
    });
    s.step("it runs", 10.0, [](ScenarioCtx& c) {
        if (!Look(c)) { c.fail("the woolback is gone"); return true; }
        if (c.t < 1.5) return false;
        const int i = Animals_FindNet(net);
        c.gt("metres run", Vector3Distance(Animals_Position(i), start), 2.0);
        c.gt("art instances drawn", ArtDraw_LastCount(), 0.5);
        c.shot("art_woolback_run", 100.0);
        return true;
    });
}
