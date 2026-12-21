// net/flare-throw (#2079): a joined player throws a flare; the host adjudicates it: pays one from the inventory,
// spawns host-side, and broadcasts MsgFlareThrow to peers on that body. Both clients see the flare count rise.
#include "scenario.h"
#include "flares.h"
#include "hostserver.h"
#include "netclient.h"
#include "netproto.h"
#include "net.h"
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
constexpr uint16_t kPort = 27974;
struct State {
    NetClient bob, eve;
    double t0 = 0.0;
    bool skip = false;
    int made0 = 0, refused0 = 0, flares0 = 0, count0 = 0;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void Update() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); if (S.eve.state != NetClient::State::Idle) NetClient_Update(S.eve); }
uint32_t Bob() { return S.bob.welcome.session; }

// bob's eye as the server has him (body-local).
bool BobEye(ScenarioCtx& c, DVec3& eye) {
    uint64_t body = 0; DVec3 feet;
    if (!Host_PlayerLocal(c.world, Bob(), body, feet) || body != c.body->netId) return false;
    eye = feet + Vector3Scale(Vector3Normalize(feet.toFloat()), 1.6f);
    return true;
}
}
SCENARIO("net/flare-throw") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-flare-throw.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 120.0;
    s.realTime = true;
    s.step("bob and eve join", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) {
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
            S.t0 = c.clock;
        }
        if (S.eve.state == NetClient::State::Idle) {
            NetClient_Connect(S.eve, TextFormat("127.0.0.1:%d", kPort), "eve");
        }
        Update();
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (!Joined(S.bob)) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        if (!Joined(S.eve)) {
            if (c.clock - S.t0 > 30.0) c.fail("eve not joined after 30 s");
            return false;
        }
        return true;
    });
    s.step("bob throws", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        DVec3 eye;
        if (!BobEye(c, eye)) { c.waitingFor("bob's player on the scenario body"); return false; }
        if (S.made0 == 0) {
            S.flares0 = Flares_Count();
            Host_TestGive(Bob(), "flare", 3);
            NetClient_SetLoadout(S.bob, "flare", false, 0);
        }
        c.waitingFor(TextFormat("holds '%s'", Host_HeldItem(Bob()).c_str()));
        if (Host_HeldItem(Bob()) != "flare") return false;
        S.made0 = Host_FiresMade(); S.refused0 = Host_FiresRefused();
        S.count0 = Host_ItemCount(Bob(), "flare");
        const Vector3 up = Vector3Normalize(eye.toFloat());
        MsgFire f;
        f.body = c.body->netId;
        f.pos = eye + Vector3Scale(up, 0.4f);
        f.dir = up;
        f.item = "flare";
        NetClient_Fire(S.bob, f);
        return true;
    });
    s.step("the host throws it; the clients see it", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        c.waitingFor(TextFormat("fires made %d", Host_FiresMade() - S.made0));
        if (Host_FiresRefused() > S.refused0) { c.fail("refused: " + Host_FireRefusal()); return true; }
        if (Host_FiresMade() == S.made0) return false;
        c.eq("one flare paid", Host_ItemCount(Bob(), "flare"), S.count0 - 1);
        c.waitingFor(TextFormat("flares %d", Flares_Count()));
        if (Flares_Count() < S.flares0 + 2) return false;
        c.check("a flare is in flight", Flares_Count() > 0);
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        NetClient_Disconnect(S.eve);
        return true;
    });
}
