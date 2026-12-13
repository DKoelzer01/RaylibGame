// net/remote-shot (#1222, Combat 8): a joined player's bow shot is the server's. The game hosts (--host; needs a
// GameNetworkingSockets build, else one SKIP check passes) and bob joins in this process. The host gives bob's remote player a
// bow and 3 flint arrows (his loadout holds the bow), and pins a hornhide side-on 8 m from where the server has him. bob sends
// one Fire, a full draw aimed (for the arrow's drop) at the hornhide's middle from his eye as the server has it:
//   the server makes the shot: one arrow is paid from the inventory it keeps for bob (2 left);
//   the arrow hits the hornhide (its health drops, a hit through the server's kill credit: listener 3);
//   bob hears his own arrow in the creature fx (a player's shot kind);
//   a second Fire at once is refused (the cooldown), and so is one from 10 m away (reach); neither costs an arrow.
#include "scenario.h"
#include "animals.h"
#include "creatures.h" // Throw_Aim
#include "fluid.h"
#include "hostserver.h"
#include "netclient.h"
#include "netproto.h"
#include "net.h"
#include "projectiles.h"
#include "ranged.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time (as net/magic-state: a client polled thousands of times a second floods).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27958;
struct State {
    NetClient bob;
    double t0 = 0.0;
    bool skip = false;
    uint64_t net = 0;
    Vector3 at{}, face{};
    float hp0 = 0.0f;
    int made0 = 0, refused0 = 0, hits0 = 0;
    int arrows0 = 0; // before the give (a rerun finds bob's record from the last run in the save)
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void Update() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
uint32_t Bob() { return S.bob.welcome.session; }
int Idx() { return S.net ? Animals_FindNet(S.net) : -1; }
void Pin() { if (Idx() >= 0) Animals_TestPin(Idx(), S.at, S.face); }

// bob's eye as the server has him (body-local), and a full-draw flint arrow's aim from it at the hornhide's middle.
bool BobEye(ScenarioCtx& c, DVec3& eye) {
    uint64_t body = 0; DVec3 feet;
    if (!Host_PlayerLocal(c.world, Bob(), body, feet) || body != c.body->netId) return false;
    eye = feet + Vector3Scale(Vector3Normalize(feet.toFloat()), 1.6f);
    return true;
}
MsgFire AimedShot(ScenarioCtx& c, const DVec3& eye) {
    ProjKind k{};
    Proj_KindNamed("arrow_flint", k);
    const Vector3 target = Vector3Add(S.at, Vector3Scale(Vector3Normalize(S.at), 0.6f)); // half a hornhide's 1.2 m up
    Vector3 vel;
    Throw_Aim(eye.toFloat(), target, Vector3Normalize(eye.toFloat()), 60.0f, 9.81f * Fluid::GravityScale(*c.body) * Proj_Kind(k).gravity, vel);
    MsgFire f;
    f.body = c.body->netId; f.dir = Vector3Normalize(vel); f.pos = eye + Vector3Scale(f.dir, 0.5f); f.draw = 1.0f;
    return f;
}
}

SCENARIO("net/remote-shot") {
    s.tags = { "multiplayer", "net", "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-remote-shot.sav", "--port", std::to_string(kPort), "--day" };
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
    s.step("bob holds a bow, 3 arrows; a hornhide 8 m from him", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        DVec3 eye;
        if (!BobEye(c, eye)) { c.waitingFor("bob's player on the scenario body"); return false; }
        if (!S.net) {
            S.arrows0 = std::max(0, Host_ItemCount(Bob(), "arrow_flint"));
            c.check("the host gives bob a bow", Host_TestGive(Bob(), "weapon_bow", 1));
            c.check("and 3 flint arrows", Host_TestGive(Bob(), "arrow_flint", 3));
            NetClient_SetLoadout(S.bob, "weapon_bow", false, 0);
            const Vector3 up = Vector3Normalize(eye.toFloat());
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 0, 1 }));
            const Vector3 dir = Vector3Normalize(Vector3Add(up, Vector3Scale(side, 8.0f / c.field->radius)));
            S.at = Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
            S.face = Vector3Normalize(Vector3CrossProduct(side, up)); // side-on to bob
            // A hornhide from a previous run of this scenario is reloaded from the persistent host save
            // (saves/scenario-net-remote-shot.sav): it wanders near S.at and can intercept this run's
            // arrow (Animals_SegmentHit takes the nearest creature), leaving the dummy unhurt (#3535).
            for (int i = Animals_Count() - 1; i >= 0; --i)
                if (Animals_SpeciesOf(i).first == "hornhide") Animals_Despawn(Animals_NetId(i));
            const int before = Animals_Count();
            Animals_Spawn(c.world, *c.body, "hornhide", S.at, 1, false, 0.01f);
            if (!c.check("a hornhide for the dummy", Animals_Count() > before)) { c.fail("no dummy"); return true; }
            S.net = Animals_NetId(Animals_Count() - 1);
            S.t0 = c.clock;
        }
        Pin();
        c.waitingFor(TextFormat("the server to let bob hold the bow (holds '%s')", Host_HeldItem(Bob()).c_str()));
        if (Host_HeldItem(Bob()) != "weapon_bow" || c.clock - S.t0 < 1.0) return false;
        c.eq("bob's arrows, as the server keeps them (3 given)", Host_ItemCount(Bob(), "arrow_flint") - S.arrows0, 3);
        S.hp0 = Animals_HealthOf(Idx());
        S.made0 = Host_FiresMade(); S.refused0 = Host_FiresRefused(); S.hits0 = Ranged_RemoteHits();
        NetClient_Fire(S.bob, AimedShot(c, eye));
        S.t0 = c.clock;
        c.cue();
        return true;
    });
    s.step("the server makes the shot and pays an arrow", 5.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update(); Pin();
        c.waitingFor(TextFormat("fires made %d, refused %d", Host_FiresMade() - S.made0, Host_FiresRefused() - S.refused0));
        if (Host_FiresRefused() > S.refused0) { c.fail("the server refused bob's shot: " + Host_FireRefusal()); return true; }
        if (Host_FiresMade() == S.made0) return false;
        c.eq("one arrow paid (2 of 3 left)", Host_ItemCount(Bob(), "arrow_flint") - S.arrows0, 2);
        return true;
    });
    s.step("it hits the hornhide, and bob sees his arrow", 5.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update(); Pin();
        c.waitingFor(TextFormat("remote hits %d, player shots bob heard %d", Ranged_RemoteHits() - S.hits0, S.bob.playerShotsHeard));
        if (Ranged_RemoteHits() == S.hits0 || S.bob.playerShotsHeard == 0) return false;
        c.eq("a hit through the server's kill credit", Ranged_RemoteHits() - S.hits0, 1);
        c.check("the hornhide was hurt (or fell)", Idx() < 0 || Animals_HealthOf(Idx()) < S.hp0);
        c.gt("player shots bob heard in the creature fx", S.bob.playerShotsHeard, 0.5);
        // At once again: the cooldown refuses it. And one from 10 m off his eye: reach refuses it.
        DVec3 eye;
        if (!c.check("bob's player is still there", BobEye(c, eye))) return true;
        S.refused0 = Host_FiresRefused(); S.made0 = Host_FiresMade();
        NetClient_Fire(S.bob, AimedShot(c, eye));
        MsgFire far = AimedShot(c, eye);
        far.pos = far.pos + Vector3Scale(Vector3Normalize(eye.toFloat()), 10.0f);
        NetClient_Fire(S.bob, far);
        S.t0 = c.clock;
        return true;
    });
    s.step("a shot within the cooldown and one from afar are refused", 5.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update(); Pin();
        c.waitingFor(TextFormat("refused %d of 2", Host_FiresRefused() - S.refused0));
        if (Host_FiresRefused() - S.refused0 < 2) return false;
        c.eq("both refused", Host_FiresRefused() - S.refused0, 2);
        c.eq("no shot made", Host_FiresMade() - S.made0, 0);
        c.eq("no arrow paid for them", Host_ItemCount(Bob(), "arrow_flint") - S.arrows0, 2);
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
