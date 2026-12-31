// net/remote-survival-skills (#3907): the host applies a joined player's own perks to his survival. The game hosts
// (--host; needs a GameNetworkingSockets build, else one SKIP check passes) and bob joins over real sockets. Through the
// host's own survival step and touchdown for him: a 9 m/s landing hurts, and not with Light Landing 2 and Cat's Feet;
// Iron Stomach 3 and Hardy cut his hunger to 0.55; Thick Skin cuts what the cold adds to it.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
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
constexpr uint16_t kPort = 27983;
struct State {
    NetClient bob;
    double t0 = 0.0; // when the join began
    bool skip = false;
} S;
}

SCENARIO("net/remote-survival-skills") {
    s.tags = { "multiplayer", "net", "skills" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-remote-survival-skills.sav", "--port", std::to_string(kPort) };
    s.timeout = 90.0;
    s.realTime = true; // joins over real sockets
    s.record = false;  // (numbers only: nothing to watch)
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
        RealTime();
        NetClient_Update(S.bob);
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (S.bob.state != NetClient::State::Joined) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        return true;
    });
    s.step("the host's survival for bob, without and with his perks", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        const uint32_t sid = S.bob.welcome.session;
        const float fall0 = Host_TestLanding(sid, 9.0f);
        const float hunger0 = Host_TestFoodDrain(c.world, sid, 20.0f), cold0 = Host_TestFoodDrain(c.world, sid, -100.0f);
        c.gt("a 9 m/s landing hurts him without perks (health lost)", fall0, 15.0);
        c.gt("he gets hungry", hunger0, 0.0);
        c.gt("... more in the cold", cold0, hunger0 * 1.5f);
        c.check("Light Landing 2 and Cat's Feet", Host_TestPerk(sid, "light_landing", 2) && Host_TestPerk(sid, "cats_feet", 1));
        c.eq("a 9 m/s landing with them (health lost)", Host_TestLanding(sid, 9.0f), 0.0);
        c.check("Thick Skin", Host_TestPerk(sid, "thick_skin", 1));
        const float cold1 = Host_TestFoodDrain(c.world, sid, -100.0f);
        c.check(TextFormat("Thick Skin eases the cold (%.5f, %.5f without)", cold1, cold0), cold1 < cold0 * 0.95f);
        c.check("Iron Stomach 3 and Hardy", Host_TestPerk(sid, "thick_skin", 0) && Host_TestPerk(sid, "iron_stomach", 3) && Host_TestPerk(sid, "hardy", 1));
        const float hunger1 = Host_TestFoodDrain(c.world, sid, 20.0f);
        c.near("hunger x with them (0.55)", hunger0 > 0.0f ? hunger1 / hunger0 : 0.0f, 0.55, 0.02);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
