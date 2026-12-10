// magic/mana-conjure (#2789): a conjured mana field stands for its time, then expires on its own (ConjuredField_Update
// on the sim clock): its shell goes, the ground under and around it is as it was, the space is air again.
#include "scenario.h"
#include "conjurefield.h"
#include "player.h"
#include "simclock.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>

namespace {
Vector3 at{}, up{};
uint32_t id = 0;
double castAt = 0.0;
float groundBefore = 0.0f;
// The field's life in sim seconds (GUESS, #3059): step 2 waits for WorldIdle(), which took 3.2 s of sim on the loaded
// runner, so a 3 s life had already expired before "it stands" was checked.
constexpr double kLife = 10.0;
int Shells(const Planetoid& p) {
    int n = 0;
    for (const auto& kv : p.nodes) n += kv.second->transMesh.vaoId > 0;
    return n;
}
}

SCENARIO("magic/mana-conjure") {
    s.tags = { "world", "terrain", "magic" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.step("conjure a 2 m field for kLife (10 s), half in the ground, beside the player", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        up = c.body->dirToLocal(Vector3Normalize(player.up));
        const Vector3 f = c.body->dirToLocal(player.forward);
        Vector3 fwd = Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up)));
        fwd = Vector3Length(fwd) < 1e-3f ? Vector3Normalize(Vector3CrossProduct(up, { 0, 0, 1 })) : Vector3Normalize(fwd);
        at = Vector3Add(feet, Vector3Scale(fwd, 6.0f));
        groundBefore = c.body->densityAt(Vector3Subtract(at, Vector3Scale(up, 0.5f)));
        castAt = SimTime();
        id = ConjuredField_Conjure(*c.body, at, 2.0f, kLife, castAt);
        c.check("the conjure was accepted", id != 0);
        c.eq("refused: too big", (int)ConjuredField_Conjure(*c.body, at, kConjuredFieldMaxRadius * 2.0f, kLife, castAt), 0);
        c.eq("one field standing", ConjuredField_Count(), 1);
        c.camera(Vector3Add(Vector3Add(feet, Vector3Scale(fwd, -2.0f)), Vector3Scale(up, 2.5f)), at, up);
        return true;
    });
    s.step("it stands", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("the field's nodes rebuilt");
        if (c.t < 0.5 || !WorldIdle()) return false;
        c.check("still standing before its time", SimTime() < castAt + kLife && ConjuredField_Count() == 1);
        c.check("its shell is built", Shells(*c.body) > 0);
        c.check("its space is the field", c.body->materialAt(Vector3Add(at, Vector3Scale(up, 1.0f))) == VoxelMaterial::ManaField);
        return true;
    });
    s.step("it expires on its own", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("its time (kLife) and the rebuild");
        if (SimTime() < castAt + kLife|| !WorldIdle() || c.t < 1.0) return false;
        c.eq("no field standing", ConjuredField_Count(), 0);
        c.eq("no shell left", Shells(*c.body), 0);
        c.check("its space is air again", c.body->densityAt(Vector3Add(at, Vector3Scale(up, 1.0f))) < ISO_LEVEL);
        c.near("the ground under it as before", c.body->densityAt(Vector3Subtract(at, Vector3Scale(up, 0.5f))), groundBefore, 1e-3f);
        return true;
    });
}
