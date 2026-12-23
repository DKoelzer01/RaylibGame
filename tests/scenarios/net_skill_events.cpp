// net/skill-events (#3907): skill events of a joined player that only the local player used to get. The game hosts (--host;
// needs a GameNetworkingSockets build, else one SKIP check passes) and bob joins over real sockets. He dies and loses some
// XP toward the next level (never a level), and hears it. A hard landing pays no Athletics XP, a soft one does, and a
// second one within 10 s does not.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "skills.h"
#include "world.h"
#include <algorithm>
#include <cmath>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time (as net/skill-slot).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27984;
struct State {
    NetClient bob;
    double t0 = 0.0;     // when this step's wait began
    double wanted = 0.0; // the excavation XP the death must leave
    bool skip = false;
} S;
void UpdateAll() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
}

SCENARIO("net/skill-events") {
    s.tags = { "multiplayer", "net", "skills" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-skill-events.sav", "--port", std::to_string(kPort) };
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
        if (S.bob.state != NetClient::State::Joined) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        const uint32_t sid = S.bob.welcome.session;
        c.check("the host gives him excavation XP", Host_TestSkillXp(sid, "excavation", 500.0));
        S.t0 = c.clock;
        return true;
    });
    s.step("bob dies", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.waitingFor("bob's excavation XP");
        if (S.bob.skills.xp["excavation"] < 499.0) {
            if (c.clock - S.t0 > 10.0) c.fail("bob didn't hear his XP within 10 s");
            return false;
        }
        const uint32_t sid = S.bob.welcome.session;
        SkillState want; want.xp["excavation"] = Host_TestXpOf(sid, "excavation");
        Skills_OnDeath(want);
        S.wanted = want.xp["excavation"];
        c.check("a death takes XP from this total", S.wanted < 499.0);
        c.check("bob dies", Host_TestKill(sid));
        S.t0 = c.clock;
        return true;
    });
    s.step("the host takes XP for the death and bob hears it", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const uint32_t sid = S.bob.welcome.session;
        c.waitingFor(TextFormat("XP %.1f on the host, %.1f on bob, want %.1f", Host_TestXpOf(sid, "excavation"), S.bob.skills.xp["excavation"], S.wanted));
        if (c.clock - S.t0 < 8.0 && std::fabs(S.bob.skills.xp["excavation"] - S.wanted) > 0.5) return false;
        c.near("excavation XP on the host after the death", Host_TestXpOf(sid, "excavation"), S.wanted, 0.5);
        c.near("excavation XP on bob after the death", S.bob.skills.xp["excavation"], S.wanted, 0.5);
        return true;
    });
    s.step("a soft landing pays Athletics, a hard or a quick second one does not", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        const uint32_t sid = S.bob.welcome.session;
        const double xp0 = Host_TestXpOf(sid, "athletics");
        Host_TestLanding(sid, 20.0f);
        c.near("a hard landing pays nothing", Host_TestXpOf(sid, "athletics"), xp0, 1e-6);
        Host_TestLanding(sid, 6.5f);
        const double xp1 = Host_TestXpOf(sid, "athletics");
        c.check("a soft landing pays Athletics XP", xp1 > xp0);
        Host_TestLanding(sid, 6.5f);
        c.near("a second one within 10 s pays nothing", Host_TestXpOf(sid, "athletics"), xp1, 1e-6);
        c.check("the host gives him a rank of quick_pick", Host_TestPerk(sid, "quick_pick", 1));
        S.t0 = c.clock;
        return true;
    });
    s.step("PROBE respec", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        static bool respecced = false;
        UpdateAll();
        const uint32_t sid = S.bob.welcome.session;
        c.waitingFor("quick_pick");
        if (!respecced) {
            if (S.bob.skills.ranks["quick_pick"] != 1) return false;
            Skills_Respec(S.bob.skills, Skills_FindPerk("quick_pick")->skill); // what the Skills tab does when joined
            Host_TestSkillXp(sid, "excavation", 1.0);                          // any later change sends SkillState
            respecced = true; return false;
        }
        if (S.bob.skills.ranks["quick_pick"] == 0) return false;
        c.check("PROBE: the next SkillState restored the respecced perk", S.bob.skills.ranks["quick_pick"] == 1);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
