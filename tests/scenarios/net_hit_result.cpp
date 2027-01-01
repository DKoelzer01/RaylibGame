// net/hit-result (#3391): a joined player hears what their own hits on a creature dealt. The game hosts (--host; needs a
// GameNetworkingSockets build, else one SKIP check passes) and bob joins in this process. The host pins a hornhide side-on
// 2 m from where it has him:
//   bob swings a heat-affix sword at it once: one MsgHitResult (melee, slash + heat), its two amounts summing to the health
//   the hornhide lost;
//   bob shoots it once with a full-draw flint arrow: a second one (shot, pierce), again equal to the health it lost;
//   a slash + heat bite on bob: his MsgDamage carries both types and what the server dealt;
//   (#3685) with a 150 ms test ping, a parryable hit on bob lands only after the hold, through Host_Update, and a press
//   after the strike but within the hold parries the next one.
#include "scenario.h"
#include "animals.h"
#include "combat.h"
#include "composed.h"
#include "creatures.h" // Throw_Aim
#include "damage.h"
#include "fluid.h"
#include "hostserver.h"
#include "itemdata.h"
#include "netclient.h"
#include "netproto.h"
#include "net.h"
#include "projectiles.h"
#include "simclock.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time.
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27977;
struct State {
    NetClient bob;
    double t0 = 0.0;
    bool skip = false;
    uint64_t net = 0;
    Vector3 at{}, face{};
    float hp0 = 0.0f, bitten = 0.0f;
    std::string sword; // its record: a bronze copy with an added-heat affix
    DamageEvent blow; // (#3685) the held parryable hit
    DVec3 from;       // its source, body-local (the planet turns between strikes)
    double struckAt = 0.0;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void Update() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
uint32_t Bob() { return S.bob.welcome.session; }
// (#3685) The same parryable blow on bob, from 2 m in front of him: held, so not known yet.
void Strike(ScenarioCtx& c) {
    S.struckAt = SimTime();
    S.blow.source = c.body->toWorldD(S.from);
    const RemoteHit rh = gAnimalDamageRemote(Bob(), S.blow);
    c.check("a parryable hit is held", !rh.known);
}
int Idx() { return S.net ? Animals_FindNet(S.net) : -1; }
void Pin() { if (Idx() >= 0) Animals_TestPin(Idx(), S.at, S.face); }

// bob's eye as the server has him (body-local).
bool BobEye(ScenarioCtx& c, DVec3& eye) {
    uint64_t body = 0; DVec3 feet;
    if (!Host_PlayerLocal(c.world, Bob(), body, feet) || body != c.body->netId) return false;
    eye = feet + Vector3Scale(Vector3Normalize(feet.toFloat()), 1.6f);
    return true;
}
}

SCENARIO("net/hit-result") {
    s.tags = { "multiplayer", "net", "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-hit-result.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 120.0;
    s.realTime = true; // joins over real sockets
    s.step("bob joins", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (the harness has no SKIP verdict: one passing check, said plainly)
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
            S.t0 = c.clock;
        }
        Update();
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (!Joined(S.bob)) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        return true;
    });
    s.step("bob holds a sword; a hornhide 2 m from him", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        DVec3 eye;
        if (!BobEye(c, eye)) { c.waitingFor("bob's player on the scenario body"); return false; }
        if (!S.net) {
            S.sword = ItemData::Set(ItemData::Set(Composed_MakeData("bronze"), "r", "2"), "a", "add_heat:2000");
            c.check("the host gives bob a heat sword", Host_TestGiveInstance(Bob(), "weapon_sword", S.sword));
            NetClient_SetLoadout(S.bob, "weapon_sword", false, 0);
            const Vector3 up = Vector3Normalize(eye.toFloat());
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 0, 1 }));
            const Vector3 dir = Vector3Normalize(Vector3Add(up, Vector3Scale(side, 2.0f / c.field->radius)));
            S.at = Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
            S.face = Vector3Normalize(Vector3CrossProduct(side, up)); // side-on to bob
            // hornhides of an earlier run come back from the host save and could take the arrow (#3535)
            for (int i = Animals_Count() - 1; i >= 0; --i)
                if (Animals_SpeciesOf(i).first == "hornhide") Animals_Despawn(Animals_NetId(i));
            const int before = Animals_Count();
            Animals_Spawn(c.world, *c.body, "hornhide", S.at, 1, false, 0.01f);
            if (!c.check("a hornhide for the dummy", Animals_Count() > before)) { c.fail("no dummy"); return true; }
            S.net = Animals_NetId(Animals_Count() - 1);
            S.t0 = c.clock;
        }
        Pin();
        c.waitingFor(TextFormat("the server to let bob hold the sword (holds '%s')", Host_HeldItem(Bob()).c_str()));
        if (Host_HeldItem(Bob()) != "weapon_sword" || c.clock - S.t0 < 1.0) return false;
        S.hp0 = Animals_HealthOf(Idx());
        NetClient_HitAnimal(S.bob, S.net, 0, "weapon_sword", S.sword);
        return true;
    });
    s.step("bob hears what his swing dealt", 8.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update(); Pin();
        c.waitingFor(TextFormat("hit results %d", S.bob.hitResults));
        if (S.bob.hitResults == 0) return false;
        const MsgHitResult& m = S.bob.lastHitResult;
        c.eq("one hit result", S.bob.hitResults, 1);
        c.check("for the hornhide", m.netId == S.net && m.body == c.body->netId);
        c.eq("a melee hit", (int)m.source, (int)kNetHitMelee);
        c.eq("slash", (int)m.type, (int)DamageType::Slash);
        c.gt("it dealt slash damage", m.dealt, 0.0);
        c.eq("heat", (int)m.extraType, (int)DamageType::Heat);
        c.gt("it dealt heat damage", m.extraDealt, 0.0);
        c.near("the health the hornhide lost", S.hp0 - Animals_HealthOf(Idx()), m.dealt + m.extraDealt, 0.01);
        c.check("the host gives bob a bow", Host_TestGive(Bob(), "weapon_bow", 1));
        c.check("and an arrow", Host_TestGive(Bob(), "arrow_flint", 1));
        NetClient_SetLoadout(S.bob, "weapon_bow", false, 0);
        S.t0 = c.clock;
        return true;
    });
    s.step("bob shoots it", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update(); Pin();
        DVec3 eye;
        c.waitingFor(TextFormat("the server to let bob hold the bow (holds '%s')", Host_HeldItem(Bob()).c_str()));
        if (Host_HeldItem(Bob()) != "weapon_bow" || c.clock - S.t0 < 1.0 || !BobEye(c, eye)) return false;
        ProjKind k{};
        Proj_KindNamed("arrow_flint", k);
        const Vector3 target = Vector3Add(S.at, Vector3Scale(Vector3Normalize(S.at), 0.6f)); // half a hornhide's 1.2 m up
        Vector3 vel;
        Throw_Aim(eye.toFloat(), target, Vector3Normalize(eye.toFloat()), 60.0f, 9.81f * Fluid::GravityScale(*c.body) * Proj_Kind(k).gravity, vel);
        MsgFire f;
        f.body = c.body->netId; f.dir = Vector3Normalize(vel); f.pos = eye + Vector3Scale(f.dir, 0.5f); f.draw = 1.0f;
        S.hp0 = Animals_HealthOf(Idx());
        NetClient_Fire(S.bob, f);
        return true;
    });
    s.step("bob hears what his arrow dealt", 8.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update(); Pin();
        c.waitingFor(TextFormat("hit results %d", S.bob.hitResults));
        if (S.bob.hitResults < 2) return false;
        const MsgHitResult& m = S.bob.lastHitResult;
        c.eq("two hit results", S.bob.hitResults, 2);
        c.eq("a shot", (int)m.source, (int)kNetHitShot);
        c.eq("pierce", (int)m.type, (int)DamageType::Pierce);
        c.near("the health the hornhide lost", S.hp0 - Animals_HealthOf(Idx()), m.dealt + m.extraDealt, 0.01);
        DamageEvent bite;
        bite.amount = 6.0f; bite.type = DamageType::Slash; bite.extraAmount = 3.0f; bite.extraType = DamageType::Heat;
        bite.parryable = false; // (#3685) a parryable hit is held by the ping
        const RemoteHit rh = gAnimalDamageRemote ? gAnimalDamageRemote(Bob(), bite) : RemoteHit{};
        c.check("the server lands a bite on bob", rh.known);
        S.bitten = rh.dealt;
        return true;
    });
    s.step("bob hears what the bite on him dealt", 8.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update(); Pin();
        c.waitingFor(TextFormat("hits taken %d", S.bob.damageTaken));
        if (S.bob.damageTaken == 0) return false;
        c.gt("the bite dealt damage", S.bitten, 0.0);
        c.near("the amount the server dealt", S.bob.lastDamageDealt, S.bitten, 0.01);
        c.eq("taken slash", (int)S.bob.lastDamageType, (int)DamageType::Slash);
        c.eq("taken heat", (int)S.bob.lastDamageExtraType, (int)DamageType::Heat);
        DVec3 eye;
        if (!c.check("bob's eye for the held hits", BobEye(c, eye))) return true;
        const Vector3 fwd = Vector3Normalize(Vector3CrossProduct(Vector3Normalize(eye.toFloat()), Vector3{ 0, 0, 1 }));
        c.check("bob faces the blow", Host_TestLook(Bob(), fwd));
        S.blow.amount = 6.0f; S.blow.hasSource = true;
        S.from = eye + Vector3Scale(fwd, 2.0f);
        Host_TestSetPing(150);
        Strike(c);
        return true;
    });
    s.step("the held hit lands after the hold", 8.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update(); Pin();
        c.waitingFor(TextFormat("hits taken %d", S.bob.damageTaken));
        if (S.bob.damageTaken < 2) return false;
        c.gt("not before the hold ran out", SimTime() - S.struckAt, 0.14);
        c.gt("unparried, it dealt damage", S.bob.lastDamageDealt, 0.0);
        Strike(c);
        S.t0 = SimTime();
        return true;
    });
    s.step("a press within the hold parries", 8.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update(); Pin();
        if (S.t0 > 0.0) { // the first frame after the strike: bob presses
            if (SimTime() <= S.struckAt) return false;
            c.check("still held when bob presses", S.bob.damageTaken == 2);
            c.check("bob presses parry", Host_TestParryPress(Bob()));
            S.t0 = 0.0;
        }
        c.waitingFor(TextFormat("hits taken %d", S.bob.damageTaken));
        if (S.bob.damageTaken < 3) return false;
        c.near("parried: nothing dealt", S.bob.lastDamageDealt, 0.0, 0.001);
        Host_TestSetPing(-1);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
