// net/hit-captions (#3907): a joined player learns which creature shot hit him and that a strike missed him. The game hosts
// (--host; needs a GameNetworkingSockets build, else one SKIP check passes); bob joins, and the server's two hooks
// (gAnimalDamageRemote with a dart's DamageEvent, gAnimalMissRemote) are called for him. Checked on his client: the hit
// names the dart, the miss is counted and is no hit, and no send was refused.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "animals.h"
#include "combat.h"
#include "world.h"
#include <chrono>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27990;
struct State {
    NetClient bob;
    double t0 = 0.0;
    bool skip = false, sent = false;
    int hits = 0;
} S;
}

SCENARIO("net/hit-captions") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-hit-captions.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 120.0;
    s.realTime = true;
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
        if (S.bob.state != NetClient::State::Joined || !S.bob.haveOwn) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        return true;
    });
    s.step("a dart hits bob and a strike misses him", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.bob);
        uint64_t bodyId = 0; DVec3 feet;
        c.waitingFor("bob's player on the host");
        if (!S.sent) {
            if (!gAnimalDamageRemote || !gAnimalMissRemote || !Host_PlayerLocal(c.world, S.bob.welcome.session, bodyId, feet)) return false;
            DamageEvent e;
            e.amount = 2.0f; e.kind = DamageKind::Projectile; e.type = DamageType::Pierce; e.shot = 3;
            c.check("the host knows bob", gAnimalDamageRemote(S.bob.welcome.session, e).known);
            gAnimalMissRemote(S.bob.welcome.session, 0, c.body->toWorldD(feet));
            S.sent = true;
        }
        c.waitingFor("both messages at bob");
        if (S.bob.missesHeard < 1 || S.bob.damageTaken < 1) return false;
        c.eq("the hit names the dart", (int)S.bob.lastDamageShot, 3);
        c.eq("one miss heard", S.bob.missesHeard, 1);
        c.eq("the miss is no hit", S.bob.damageTaken, 1);
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
