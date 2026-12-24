// net/armour-worn (#3345): the host replicates each player's worn armour set. The game hosts (--host; needs a
// GameNetworkingSockets build, else one SKIP check passes) and bob joins over real sockets. The host gives him a head piece,
// bob wears it (op 1), the head slot shows the piece and the host counted the op. Bob takes it off (op 2) and the slot is
// empty again. A piece for a slot he doesn't hold is refused by the host. He wears it
// again, the host bites him, and his copy of the piece shows the wear.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "armour.h"
#include "animals.h"
#include "combat.h"
#include "world.h"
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
constexpr uint16_t kPort = 27970; // (#3345) 27953-27969 are taken by the other net scenarios
struct State {
    NetClient bob;
    double t0 = 0.0;      // when the join began
    double sentAt = -1.0; // when this step's request went out (-1: not yet)
    uint32_t sid = 0;     // (#3345) bob's session id (set at join)
    bool skip = false;
    bool hit = false;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void UpdateAll() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
}
SCENARIO("net/armour-worn") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-armour-worn.sav", "--port", std::to_string(kPort) };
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
        UpdateAll();
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (!Joined(S.bob)) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        S.sid = S.bob.welcome.session;
        S.t0 = c.clock;
        return true;
    });
    s.step("wear the head piece", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (S.sentAt < 0.0) { // (once: the request goes out, then 1.5 s of frames for the answer)
            c.check("the host gave the piece", Host_TestGiveInstance(S.sid, "armour_head", Armour_DefaultData("bronze", 110)));
            NetClient_SendArmourOp(S.bob, 1, 0, "armour_head", Armour_DefaultData("bronze", 110));
            S.sentAt = c.clock;
            return false;
        }
        UpdateAll();
        c.waitingFor("1.5 s for the ArmourWorn reply");
        if (c.clock - S.sentAt < 1.5) return false;
        c.check("the head slot shows the piece", S.bob.worn.id[0] == "armour_head" && S.bob.worn.data[0] == Armour_DefaultData("bronze", 110));
        c.eq("the host counted it", Host_ArmourOps(), 1);
        S.sentAt = -1.0;
        return true;
    });
    s.step("take it off", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (S.sentAt < 0.0) { // (once: the request goes out, then 1.5 s of frames for the answer)
            NetClient_SendArmourOp(S.bob, 2, 0);
            S.sentAt = c.clock;
            return false;
        }
        UpdateAll();
        c.waitingFor("1.5 s for the ArmourWorn reply");
        if (c.clock - S.sentAt < 1.5) return false;
        c.check("the head slot is empty again", S.bob.worn.id[0].empty());
        c.eq("the host counted it", Host_ArmourOps(), 2);
        S.sentAt = -1.0;
        return true;
    });
    s.step("a piece it doesn't hold is refused", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (S.sentAt < 0.0) { // (once: the request goes out, then 1.5 s of frames for the answer)
            NetClient_SendArmourOp(S.bob, 1, 1, "armour_chest", Armour_DefaultData("bronze", 110));
            S.sentAt = c.clock;
            return false;
        }
        UpdateAll();
        c.waitingFor("1.5 s for the ArmourWorn reply");
        if (c.clock - S.sentAt < 1.5) return false;
        c.check("nothing worn in the chest", S.bob.worn.id[1].empty());
        c.eq("the host refused it", Host_ArmourOpsRefused(), 1);
        S.sentAt = -1.0;
        return true;
    });
    s.step("a hit's wear reaches him", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (S.sentAt < 0.0) { // (once: he wears the head piece again, 1.5 s, then the host's bite on him)
            NetClient_SendArmourOp(S.bob, 1, 0, "armour_head", Armour_DefaultData("bronze", 110));
            S.sentAt = c.clock;
            return false;
        }
        UpdateAll();
        if (!S.hit) {
            c.waitingFor("1.5 s for the ArmourWorn reply");
            if (c.clock - S.sentAt < 1.5) return false;
            c.eq("worn unused", ArmourStatsOf("armour_head", S.bob.worn.data[0]).wear, 0);
            DamageEvent e; e.amount = 5.0f; e.kind = DamageKind::Melee;
            if (!c.check("the host hit him", gAnimalDamageRemote && gAnimalDamageRemote(S.sid, e).dealt > 0.0f)) return true;
            S.hit = true; S.sentAt = c.clock;
            return false;
        }
        c.waitingFor("1.5 s for the worn set after the hit");
        if (c.clock - S.sentAt < 1.5) return false;
        c.check("bob sees the piece's wear", ArmourStatsOf("armour_head", S.bob.worn.data[0]).wear > 0);
        S.sentAt = -1.0;
        return true;
    });
    s.step("disconnect", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
