// net/blast-fx (#4235): a joined player is told of the explosions the host resolves near him. The game hosts (--host;
// needs a GameNetworkingSockets build, else one SKIP check passes); bob joins, and the host sets off three blasts in the
// air (no crater, nobody hurt): 30 m above him, 400 m above him, then 40 m above him. Checked: bob hears the first and
// the third (the messages are reliable and ordered, so the far one was never sent to him), and no send was refused.
#include "scenario.h"
#include "explosives.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time (as net/late-join-lag: a socket client paced like a game, not a flood).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27986;
struct State {
    NetClient bob;
    double t0 = 0.0;
    bool skip = false;
} S;
}

SCENARIO("net/blast-fx") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-blast-fx.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 150.0;
    s.realTime = true; // joins over real sockets
    s.step("bob joins", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (#3435: a skip without GNS, a failure with it)
            Scenario_NotListening(c);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
            S.t0 = c.clock;
        }
        RealTime(); NetClient_Update(S.bob);
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (S.bob.state != NetClient::State::Joined) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        return true;
    });
    s.step("the host sets off a near, a far and a near blast", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.bob);
        uint64_t bodyId = 0; DVec3 feet;
        if (!Host_PlayerLocal(c.world, S.bob.welcome.session, bodyId, feet) || bodyId != c.body->netId) {
            c.waitingFor("bob's player on the scenario body"); return false;
        }
        const Vector3 at = feet.toFloat(), up = Vector3Normalize(at);
        const auto blast = [&](float height, float radius) {
            const Vector3 local = Vector3Add(at, Vector3Scale(up, height));
            Explosives_Explode(c.world, *c.body, c.body->toWorldD(DVec3(local)), radius, 40.0f, 0);
        };
        blast(30.0f, 3.5f);
        blast(400.0f, 3.5f);
        blast(40.0f, 6.0f);
        S.t0 = c.clock;
        return true;
    });
    s.step("bob hears the two near blasts only", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.bob);
        c.waitingFor(TextFormat("2 blasts heard, got %d", S.bob.chargeFxMsgs));
        if (S.bob.chargeFxMsgs < 2) return false;
        c.eq("blasts heard", S.bob.chargeFxMsgs, 2);
        c.eq("the last is the 6 m one", (int)S.bob.lastChargeFx.radius, 6);
        c.eq("as an explosion", (int)S.bob.lastChargeFx.kind, (int)kChargeFxBlast);
        c.check("on the scenario body", S.bob.lastChargeFx.body == c.body->netId);
        c.eq("no send refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
