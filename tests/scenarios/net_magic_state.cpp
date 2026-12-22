// net/magic-state (#2400): the host keeps each player's magic state (sight, the Aether pool, studies, potions) and sends it
// to its owner, whole, when it changes and with the join; it is saved in the player's record and comes back at a rejoin.
// The game hosts (--host; needs a GameNetworkingSockets build, else one SKIP check passes) with RAYLIBGAME_MAGIC=1. bob joins;
// the host gives his remote player sight, a pool of 62.5 and three studies of a storm node: his client hears them within
// 3 s (the clients run in this process, so they don't apply them: the checks read what the client received). bob then drinks
// a potion and studies the rock at his feet over the wire (#5327): the server applies both, and finds magic for him when he
// holds a resonant crystal. An unchanged
// state (the pool refilling on its own included) is not sent again. bob leaves and joins again: the record brings the same state back with the join.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "magic.h"
#include "alchemy.h"
#include "potions.h"
#include "world.h"
#include <algorithm>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time (as net/team-store: a client polled thousands of times a second floods).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27957;
struct State {
    NetClient bob, bob2;
    double t0 = 0.0, gaveAt = -1.0;
    int sentAfterFirst = 0;
    bool skip = false, left = false;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void UpdateAll() { RealTime(); for (NetClient* n : { &S.bob, &S.bob2 }) if (n->state != NetClient::State::Idle) NetClient_Update(*n); }
int Studied(const NetClient& n) { const auto it = n.magic.studied.find("node:storm"); return it == n.magic.studied.end() ? 0 : it->second; }
}

SCENARIO("net/magic-state") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-magic-state.sav", "--port", std::to_string(kPort) };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 120.0;
    s.realTime = true; // joins over real sockets
    s.step("bob joins", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (#3435: a skip without GNS, a failure with it)
            Scenario_NotListening(c);
            S.skip = true; return true;
        }
        c.check("magic is on", Magic_Enabled());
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
        c.check("the server's host-side text for a fresh player is the default pool", Host_TestMagicText(S.bob.welcome.session).find("magic_pool") != std::string::npos);
        c.check("the host gave bob sight, a pool and studies", Host_TestMagic(S.bob.welcome.session, 62.5f, 3));
        S.gaveAt = c.clock;
        return true;
    });
    s.step("bob hears his magic state, once", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.waitingFor(TextFormat("bob's states %d, sight %d, pool %.1f", S.bob.magicStates, (int)S.bob.magic.sight, S.bob.magic.pool));
        if (!(S.bob.magic.sight && Studied(S.bob) == 3)) {
            if (c.clock - S.gaveAt > 10.0) c.fail("bob didn't hear his magic state within 10 s");
            return false;
        }
        c.lt("s from the host's change to bob's state (sent within a second)", c.clock, 3.0); // (#3539) the host's change was the last step's last frame: this step's clock is the wait (a stamp from that step is on another clock)
        c.near("bob's pool", S.bob.magic.pool, 62.5, 0.5);
        c.eq("three studies of the storm node", Studied(S.bob), 3);
        S.sentAfterFirst = Host_MagicStatesSent();
        S.t0 = c.clock;
        return true;
    });
    s.step("an unchanged state is not sent again", 6.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.waitingFor("3 s of quiet");
        if (c.clock - S.t0 < 3.0) return false;
        c.eq("no further MagicState sent", Host_MagicStatesSent(), S.sentAfterFirst);
        const uint32_t id = S.bob.welcome.session;
        c.check("bob has an own state", S.bob.haveOwn);
        c.check("the host gave bob a night-eye draught", Host_TestGive(id, "potion_night_vision", 1));
        NetClient_UseItem(S.bob, "potion_night_vision"); // (#5327)
        c.check("the host gave bob a resonant crystal (a first find, #5327)", Host_TestGive(id, "resonant_crystal", 1));
        const Vector3 feet = S.bob.own.local.toFloat();
        NetClient_Study(S.bob, MsgStudy{ 2, 0, { feet.x, feet.y, feet.z } });
        S.t0 = c.clock;
        return true;
    });
    s.step("bob's drink and study are the server's", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        int rocks = 0;
        for (const auto& [type, n] : S.bob.magic.studied) if (type.rfind("rock:", 0) == 0) rocks += n;
        const float night = Potion_Left(S.bob.potions, (int)PotionEffect::NightVision);
        c.waitingFor(TextFormat("rock studies %d, night vision %.1f s", rocks, night));
        if (!(rocks == 1 && night > 0.0f && S.bob.magic.found)) {
            if (c.clock - S.t0 > 10.0) c.fail("the drink or the study didn't come back within 10 s");
            return false;
        }
        const std::string text = Host_TestMagicText(S.bob.welcome.session);
        c.check("the server keeps the study", text.find("magic_studied rock:") != std::string::npos);
        c.check("the server's potion timer runs", text.find("magic_potion 1 ") != std::string::npos);
        NetClient_Disconnect(S.bob);
        S.left = true; S.t0 = c.clock;
        return true;
    });
    s.step("bob joins again: the record brings his state back with the join", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.waitingFor("the host to write bob's record, then bob2");
        if (c.clock - S.t0 < 2.0) return false;
        if (S.bob2.state == NetClient::State::Idle) NetClient_Connect(S.bob2, TextFormat("127.0.0.1:%d", kPort), "bob");
        if (!Joined(S.bob2) || S.bob2.magicStates == 0) {
            if (c.clock - S.t0 > 30.0) c.fail("bob2 not joined with a magic state after 30 s");
            return false;
        }
        c.check("sight came back", S.bob2.magic.sight);
        c.check("the found flag came back", S.bob2.magic.found);
        c.between("the pool came back, refilled a little by the server meanwhile", S.bob2.magic.pool, 62.5, 99.0);
        c.eq("the studies came back", Studied(S.bob2), 3);
        c.check("the potion timer came back", Potion_Left(S.bob2.potions, (int)PotionEffect::NightVision) > 0.0f);
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob2);
        return true;
    });
}
