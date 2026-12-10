// elites/tell (#3355, PR C): the eight elite tells side by side in daylight. A row of nine thornbacks: the first eight are
// elite id 1..8 and the ninth stays plain, for a same-species comparison. Held at rest and in profile so a person can judge
// the names, colours and auras on a capture.
#include "scenario.h"
#include "animals.h"
#include "artdraw.h"
#include "artregistry.h"
#include "player.h"
#include "world.h"
#include "elites.h"
#include <raymath.h>

namespace {
constexpr int kCount = 9;
uint64_t net[kCount] = {};
Vector3 spot[kCount] = {}, side{}, away{}, up{};

Vector3 Ground(ScenarioCtx& c, Vector3 near, Vector3 dirFlat, float d) { // d metres from `near` along the ground
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(dirFlat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
void Look(ScenarioCtx& c) { // 15 m back from the row's middle, 2.2 m up, aimed at its middle 0.8 m up
    const Vector3 mid = Vector3Add(spot[kCount / 2], Vector3Scale(up, 0.8f));
    c.camera(Vector3Add(Vector3Add(spot[kCount / 2], Vector3Scale(away, -15.0f)), Vector3Scale(up, 2.2f)), mid, up);
}
bool Pin(ScenarioCtx& c) { // each at its spot, in profile, at rest (Animals_TestPin)
    for (int k = 0; k < kCount; ++k) {
        const int i = Animals_FindNet(net[k]);
        if (i < 0) { c.fail(TextFormat("thornback %d is gone", k)); return false; }
        Animals_TestPin(i, spot[k], side);
    }
    return true;
}
}

SCENARIO("elites/tell") {
    s.tags = { "elites", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("nine thornbacks in a row", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false);
        Animals_SetThreats(false);
        player.flyMode = false;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        up = Vector3Normalize(feet);
        away = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.z) < 0.9f ? Vector3{ 0, 0, 1 } : Vector3{ 1, 0, 0 }));
        side = Vector3CrossProduct(away, up);
        const Vector3 centre = Ground(c, feet, away, 16.0f);
        for (int k = 0; k < kCount; ++k) {
            spot[k] = Ground(c, centre, side, 2.0f * (float)(k - 4));
            Animals_Spawn(c.world, *c.body, "thornback", spot[k], 1, false, 0.01f);
            const int i = Animals_Nearest(spot[k], 1.0f);
            if (i < 0) { c.fail(TextFormat("no thornback spawned at spot %d", k)); return true; }
            net[k] = Animals_NetId(i);
            Animals_TestMakeElite(i, k < 8 ? k + 1 : 0); // (the ninth is plain: a natural spawn may have rolled one)
        }
        Pin(c);
        Look(c);
        return true;
    });
    s.step("the tells draw", 12.0, [](ScenarioCtx& c) {
        if (c.t == 0.0) c.cue();
        Look(c);
        if (!Pin(c)) return true;
        c.waitingFor("3 s for the tells to draw");
        if (c.t <= 3.0) return false;
        for (int k = 0; k < kCount; ++k) {
            const int i = Animals_FindNet(net[k]);
            if (i < 0) { c.fail(TextFormat("thornback %d is gone", k)); return true; }
            c.eq(TextFormat("animal %d elite id", k), static_cast<double>(Animals_EliteOf(i)), k < 8 ? k + 1 : 0);
        }
        c.shot("elite_tell_day", 100.0);
        return true;
    });
    // Three close views, 3 s each, of animals 0-2, 3-5 and 6-8 (the plain one beside Tracker and Volatile): the names do not
    // overlap here as they do along the whole row.
    s.step("from close", 12.0, [](ScenarioCtx& c) {
        const int group = std::min(2, (int)(c.t / 3.0));
        const Vector3 mid = Vector3Add(spot[3 * group + 1], Vector3Scale(up, 0.8f));
        c.camera(Vector3Add(Vector3Add(mid, Vector3Scale(away, -6.0f)), Vector3Scale(up, 2.0f)), mid, up);
        if (!Pin(c)) return true;
        c.waitingFor("three close views");
        static bool shot[3] = {};
        const double inGroup = c.t - 3.0 * group;
        if (inGroup > 2.0 && !shot[group]) { shot[group] = true; c.shot(TextFormat("elite_tell_close%d", group), 100.0); }
        return c.t > 9.0;
    });
}
