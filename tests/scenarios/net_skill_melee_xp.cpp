// net/skill-melee-xp (#3433 PR 2): a joined player's melee hit raises that player's skill XP on their client. The game
// hosts (--host; needs a GameNetworkingSockets build, else one SKIP check passes) and bob joins in this process. The host
// gives bob's remote player a sword and pins a hornhide side-on 2 m from where the server has him: bob swings once at it and
// the host's Blades hit XP reaches him.
#include "scenario.h"
#include "animals.h"
#include "creatures.h"
#include "fluid.h"
#include "hostserver.h"
#include "netclient.h"
#include "netproto.h"
#include "net.h"
#include "skills.h"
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
constexpr uint16_t kPort = 27966;
struct State {
    NetClient bob;
    double t0 = 0.0;
    bool skip = false;
    uint64_t net = 0;
    Vector3 at{}, face{};
    double xp0 = 0.0;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void Update() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
uint32_t Bob() { return S.bob.welcome.session; }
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

SCENARIO("net/skill-melee-xp") {
    s.tags = { "multiplayer", "net", "skills", "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-skill-melee-xp.sav", "--port", std::to_string(kPort), "--day" };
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
            c.check("the host gives bob a sword", Host_TestGive(Bob(), "weapon_sword", 1));
            NetClient_SetLoadout(S.bob, "weapon_sword", false, 0);
            c.check("a rank-5 keen_edge for bob", Host_TestPerk(Bob(), "keen_edge", 5));
            const Vector3 up = Vector3Normalize(eye.toFloat());
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 0, 1 }));
            const Vector3 dir = Vector3Normalize(Vector3Add(up, Vector3Scale(side, 2.0f / c.field->radius)));
            S.at = Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
            S.face = Vector3Normalize(Vector3CrossProduct(side, up)); // side-on to bob
            const int before = Animals_Count();
            Animals_Spawn(c.world, *c.body, "hornhide", S.at, 1, false, 0.01f);
            if (!c.check("a hornhide for the dummy", Animals_Count() > before)) { c.fail("no dummy"); return true; }
            S.net = Animals_NetId(Animals_Count() - 1);
            S.t0 = c.clock;
        }
        Pin();
        c.waitingFor(TextFormat("the server to let bob hold the sword (holds '%s')", Host_HeldItem(Bob()).c_str()));
        if (Host_HeldItem(Bob()) != "weapon_sword" || c.clock - S.t0 < 1.0) return false;
        S.xp0 = S.bob.skills.xp.count("blades") ? S.bob.skills.xp["blades"] : 0.0;
        c.near("the host's blades damage stat for bob (5 ranks x 2%)", Host_TestSkillStat(Bob(), "blades_damage"), 1.10, 1e-6);
        NetClient_HitAnimal(S.bob, S.net, 0, "weapon_sword", std::string());
        S.t0 = c.clock;
        return true;
    });
    s.step("bob's blades XP rises on his client", 8.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update(); Pin();
        c.waitingFor("bob's blades XP");
        if (S.bob.skills.xp["blades"] <= S.xp0) return false;
        c.gt("bob's blades XP rose after one melee hit", S.bob.skills.xp["blades"] - S.xp0, 0.0);
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
