// magic/burden-shade-joined (#6995): the host's per-session shade. The game hosts (--host; needs a GameNetworkingSockets
// build, else one SKIP check passes) with RAYLIBGAME_MAGIC=1 and RAYLIBGAME_HOST_BURDEN=90, so bob joins already
// Overburdened. The host's StepRemotes spawns a shade for him; when he disconnects, Drop despawns it.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "magic.h"
#include "playerrecord.h"
#include "world.h"
#include "burdensymptoms.h"
#include "animals.h"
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
constexpr uint16_t kPort = 28111;
struct State {
    NetClient bob;
    uint32_t session = 0;
    double t0 = 0.0;
    bool skip = false;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void Update() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
}

SCENARIO("magic/burden-shade-joined") {
    s.tags = { "multiplayer", "net", "magic" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-magic-burden-shade-joined.sav", "--port", std::to_string(kPort) };
    s.env = { { "RAYLIBGAME_MAGIC", "1" }, { "RAYLIBGAME_HOST_BURDEN", "90" } };
    s.timeout = 120.0;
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
        Update();
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (!Joined(S.bob)) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        S.session = S.bob.welcome.session;
        c.check("bob has a session", S.session != 0);
        S.t0 = c.clock;
        return true;
    });
    s.step("the host spawns a shade for the Overburdened bob", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        const uint64_t id = BurdenSymptoms_HostShadeId(S.session);
        c.waitingFor(TextFormat("a shade for bob (id %llu)", (unsigned long long)id));
        if (id == 0) {
            if (c.clock - S.t0 > 30.0) c.fail("no shade for bob after 30 s");
            return false;
        }
        const int i = Animals_FindNet(id);
        c.check("the shade is an animal", i >= 0);
        if (i >= 0) c.check("it is a shade", Animals_SpeciesOf(i).first == "shade");
        const float dist = Host_TestRemoteShadeDistance(S.session);
        c.check("the shade is near bob", dist > kShadeDist - 6.0f && dist < kShadeDist + 6.0f);
        NetClient_Disconnect(S.bob);
        S.t0 = c.clock;
        return true;
    });
    s.step("the shade is gone when bob disconnects", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        c.waitingFor("no shade for the dropped session");
        if (BurdenSymptoms_HostShadeId(S.session) != 0) {
            if (c.clock - S.t0 > 10.0) c.fail("shade still present 10 s after disconnect");
            return false;
        }
        c.eq("no shade for the dropped session", BurdenSymptoms_HostShadeId(S.session), 0u);
        return true;
    });
}
