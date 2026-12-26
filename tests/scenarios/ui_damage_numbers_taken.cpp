// ui/damage-numbers-taken (#3473): a recording of the player's taken number on a turning body. The number keeps its
// body-local point while the body turns under it. The camera frames the source so the recording shows the number.
#include "scenario.h"
#include "damage.h"
#include "damagenumbers.h"
#include "player.h"
#include "playersession.h"
#include "world.h"
#include <raymath.h>

SCENARIO("ui/damage-numbers-taken") {
    s.tags = { "ui", "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.needsRender = true;
    s.drawEveryN = 4; // (#4058) sim-state checks only; draws are throttled on software renderers
    s.args = { "--day" }; // daylight: the recording has to show the number over a lit body
    s.timeout = 60.0;

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("hits", 10.0, [](ScenarioCtx& c) {
        DVec3 local{};
        const Planetoid* pb = player.bodyLocal(local);
        if (!pb) {
            c.check("the player is on a body", false);
            return true;
        }
        const double len = local.length();
        const Vector3 up = len > 1e-9
            ? Vector3{ (float)(local.x / len), (float)(local.y / len), (float)(local.z / len) }
            : Vector3{ 0, 1, 0 };
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 1, 0 }));
        // The camera frames the number: 1.7 m above the player, 1.5 m back from it, looking at the spot 0.8 m ahead of the player and 1 m above its feet.
        const Vector3 feet = local.toFloat();
        const Vector3 eye = feet + up * 1.7f - side * 1.5f;
        const Vector3 aim = feet + up * 1.0f + side * 0.8f;
        c.camera(eye, aim, up);

        static int N = 0;
        if (c.t >= 0.3 * (N + 1) && N < 6) {
            ++N;
            DamageNumbers_Taken(pb->netId, local, true, DVec3(local.x + side.x * 5.0, local.y + side.y * 5.0, local.z + side.z * 5.0), 4.0f, DamageType::Pierce, 0.0f, DamageType::Heat);
        }
        for (int k = 0; k < kDamageNumberRing; ++k) {
            const DamageNumber* q = DamageNumbers_At(k);
            if (q && q->used && q->taken) {
                c.check("a taken number is body-local", q->body == pb->netId);
                c.check("it stays within 2 m of the player's body-local spot (the body turns under it)", (q->pos - local).length() < 2.0);
            }
        }
        return c.t >= 3.0;
    });
}
