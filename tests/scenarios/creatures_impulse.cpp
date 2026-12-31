// creatures/impulse (#2787, spell phase 6a): Animals_Impulse moves a creature by dv = impulse / mass. In the sandbox a
// woolback (60 kg) and a hornhide (250 kg) stand side by side and get the same impulse away from the player: the woolback
// slides about 3 m (8 m/s against 10 m/s^2 of friction), the heavy one far less. Then the woolback is thrown upward: it
// leaves the ground and comes down again.
#include "scenario.h"
#include "animals.h"
#include "creaturephys.h"
#include "player.h"
#include "world.h"
#include <raymath.h>

namespace {
uint64_t light = 0, heavy = 0;
Vector3 lightAt{}, heavyAt{}, away{};
float ground0 = 0.0f, peak = 0.0f;

Vector3 Ground(ScenarioCtx& c, Vector3 near, Vector3 dirFlat, float d) { // d metres from `near` along the ground
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(dirFlat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
uint64_t SpawnOne(ScenarioCtx& c, const char* species, Vector3 at) {
    Animals_Spawn(c.world, *c.body, species, at, 1, false, 0.01f);
    const int i = Animals_Nearest(at, 3.0f);
    return i < 0 ? 0 : Animals_NetId(i);
}
Vector3 At(uint64_t net) { return Animals_Position(Animals_FindNet(net)); }
}

SCENARIO("creatures/impulse") {
    s.tags = { "creatures" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.step("a woolback and a hornhide, pushed by the same impulse", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false);
        player.flyMode = false;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat(), up = Vector3Normalize(feet);
        away = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.z) < 0.9f ? Vector3{ 0, 0, 1 } : Vector3{ 1, 0, 0 }));
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, away));
        const Vector3 at = Ground(c, feet, away, 20.0f);
        light = SpawnOne(c, "woolback", at);
        heavy = SpawnOne(c, "hornhide", Ground(c, at, side, 8.0f));
        if (!light || !heavy || light == heavy) { c.fail("the two animals did not spawn"); return true; }
        c.near("woolback mass", Animals_MassOf(light), 60.0, 0.1);
        c.near("hornhide mass", Animals_MassOf(heavy), 250.0, 0.1);
        lightAt = At(light); heavyAt = At(heavy);
        const Vector3 impulse = Vector3Scale(away, 480.0f);
        Animals_Impulse(light, Knock_Dv(impulse, Animals_MassOf(light)));
        Animals_Impulse(heavy, Knock_Dv(impulse, Animals_MassOf(heavy)));
        return true;
    });
    s.step("the light one slides further", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of sliding");
        if (c.t < 1.0) return false;
        const float l = Vector3DotProduct(Vector3Subtract(At(light), lightAt), away);
        const float h = Vector3DotProduct(Vector3Subtract(At(heavy), heavyAt), away);
        c.note(TextFormat("pushed: woolback %.2f m, hornhide %.2f m", l, h));
        c.gt("woolback metres along the push", l, 2.0);
        c.gt("woolback metres beyond the hornhide", l - h, 1.0);
        ground0 = Vector3Length(At(light));
        peak = ground0;
        Animals_Impulse(light, Vector3Scale(Vector3Normalize(At(light)), 6.0f));
        return true;
    });
    s.step("thrown up, it flies and lands", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s for the throw");
        peak = std::max(peak, Vector3Length(At(light)));
        if (c.t < 2.0) return false;
        c.note(TextFormat("rose %.2f m", peak - ground0));
        c.gt("metres above the ground at the top", peak - ground0, 1.0);
        c.gt("metres come down from the top", peak - Vector3Length(At(light)), 0.8);
        return true;
    });
}
