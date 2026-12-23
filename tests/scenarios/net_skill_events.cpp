// net/skill-events (#3907): skill events of a joined player that only the local player used to get. The game hosts (--host;
// needs a GameNetworkingSockets build, else one SKIP check passes) and bob joins over real sockets. He walks and the host
// pays Athletics XP for it (#5648). He dies and loses some
// XP toward the next level (never a level), and hears it. A hard landing pays no Athletics XP, a soft one does, and a
// second one within 10 s does not.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "player.h"
#include "skills.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <memory>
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
    std::unique_ptr<Player> self; // bob's predicted player, while he walks
    long long stepped = 0;
    DVec3 start{};       // body-local: the host's bob as the walk began
    double walkXp0 = 0.0;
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
    s.step("bob walks and the host pays Athletics XP for it", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const uint32_t sid = S.bob.welcome.session;
        uint64_t body = 0; DVec3 local{};
        if (!S.self) {
            c.waitingFor("bob's own state");
            Planetoid* b = S.bob.haveOwn ? Planetoid::findNet(S.bob.own.body) : nullptr;
            if (!b || !Host_PlayerLocal(c.world, sid, body, local)) return false;
            S.self = std::make_unique<Player>();
            S.self->spawnOn(c.world, *b, b->dirToWorld(Vector3Normalize(S.bob.own.local.toFloat())));
            S.self->applyNetState(c.world, NetClient_FromMsg(S.bob.own));
            S.start = local;
            S.walkXp0 = Host_TestXpOf(sid, "athletics");
            S.stepped = SimTick();
            S.t0 = c.clock;
        }
        for (; S.stepped < SimTick(); ++S.stepped) {
            PlayerInput in; in.hold(Act::Forward);
            NetClient_Step(S.bob, c.world, *S.self, in);
        }
        const bool have = Host_PlayerLocal(c.world, sid, body, local);
        const Planetoid* b = have ? Planetoid::findNet(body) : nullptr;
        const double moved = b ? (local - S.start).length() * b->scale : 0.0;
        const double paid = Host_TestXpOf(sid, "athletics") - S.walkXp0;
        c.waitingFor(TextFormat("bob walked %.1f m, %.1f Athletics XP", moved, paid));
        if (c.clock - S.t0 < 20.0 && (moved < 25.0 || paid <= 0.0)) return false;
        c.gt("bob walked (m)", moved, 10.0);
        c.gt("walking pays Athletics XP", paid, 0.0);
        S.self.reset();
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
        NetClient_Disconnect(S.bob);
        return true;
    });
}
