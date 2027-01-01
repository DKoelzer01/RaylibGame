// net/status-hit (#4021): a creature's hit on a joined player keeps hurting and slows him on the host. The game hosts
// (--host; needs a GameNetworkingSockets build, else one SKIP check passes); bob joins and walks, is then hit through the
// server's hook (gAnimalDamageRemote) by a cold blow and walks again, then by a bite. Checked on the host: chilled, he
// covers less ground; poisoned, his health falls after the hit, and the fall reaches his client in Vitals.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "animals.h"
#include "combat.h"
#include "damage.h"
#include "player.h"
#include "survival.h"
#include "world.h"
#include "simclock.h"
#include <raymath.h>
#include <chrono>
#include <memory>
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
constexpr uint16_t kPort = 27989;
constexpr long long kWalkTicks = 120; // 2 s, inside the chill's 3 s
struct State {
    NetClient bob;
    std::unique_ptr<Player> bobSelf;
    long long stepped = 0, from = 0;
    double t0 = 0.0;
    bool skip = false, walking = false;
    DVec3 start{};
    double plain = 0.0;
    float bitten = 0.0f;
} S;
uint32_t Bob() { return S.bob.welcome.session; }
// Bob's client steps up to now, holding forward or nothing.
void Drive(ScenarioCtx& c, bool forward) {
    RealTime(); NetClient_Update(S.bob);
    for (; S.stepped < SimTick(); ++S.stepped) {
        PlayerInput in; in.enabled = true;
        if (forward) in.hold(Act::Forward);
        NetClient_Step(S.bob, c.world, *S.bobSelf, in);
    }
}
// Holds forward for kWalkTicks; true when done, `metres` what the host moved him.
bool Walk(ScenarioCtx& c, double& metres) {
    Drive(c, true);
    uint64_t body = 0; DVec3 feet;
    if (!Host_PlayerLocal(c.world, Bob(), body, feet)) return false;
    if (!S.walking) { S.walking = true; S.from = SimTick(); S.start = feet; return false; }
    if (SimTick() - S.from < kWalkTicks) return false;
    S.walking = false;
    metres = Vector3Length((feet - S.start).toFloat());
    return true;
}
}

SCENARIO("net/status-hit") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-status-hit.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 150.0;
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
        if (S.bob.state != NetClient::State::Joined || !S.bob.haveOwn || S.bob.syncing) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        Planetoid* b = Planetoid::findNet(S.bob.own.body);
        if (!b) return false;
        S.bobSelf = std::make_unique<Player>();
        S.bobSelf->spawnOn(c.world, *b, b->dirToWorld(Vector3Normalize(S.bob.own.local.toFloat())));
        S.bobSelf->applyNetState(c.world, NetClient_FromMsg(S.bob.own));
        S.bobSelf->flyMode = false;
        S.stepped = SimTick(); S.t0 = c.clock;
        return true;
    });
    s.step("bob settles", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Drive(c, false);
        return c.clock - S.t0 > 2.0;
    });
    s.step("bob walks", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        c.waitingFor("2 s of walking");
        return Walk(c, S.plain);
    });
    s.step("a cold hit; bob walks chilled", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        c.waitingFor("2 s of walking");
        if (!S.walking) {
            DamageEvent e; e.amount = 1.0f; e.kind = DamageKind::Melee; e.type = DamageType::Cold;
            c.check("the cold hit lands", gAnimalDamageRemote && gAnimalDamageRemote(Bob(), e).dealt > 0.0f);
        }
        double chilled = 0.0;
        if (!Walk(c, chilled)) return false;
        c.gt("he walked", (float)S.plain, 1.0f);
        c.check(TextFormat("chilled he covers less ground (%.2f m, plain %.2f m)", chilled, S.plain), chilled < 0.85 * S.plain);
        S.t0 = c.clock;
        return true;
    });
    s.step("bob walks again, unchilled", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (c.clock - S.t0 <= 1.5) { Drive(c, false); return false; } // >3.5 s since the hit: past the 3 s chill
        double recovered = 0.0;
        if (!Walk(c, recovered)) return false;
        c.check(TextFormat("unchilled he covers plain ground again (%.2f m, plain %.2f m)", recovered, S.plain), recovered >= 0.85 * S.plain);
        return true;
    });
    s.step("a bite; its poison keeps hurting", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Drive(c, false);
        HostSpellCaster h;
        if (!c.check("the host sees bob", Host_SpellCaster(Bob(), h) && h.survival)) return true;
        if (S.bitten == 0.0f) {
            h.survival->food = 50.0f; // below 80: no well-fed healing under the poison
            DamageEvent e; e.amount = 2.0f; e.kind = DamageKind::Bite;
            c.check("the bite lands", gAnimalDamageRemote(Bob(), e).dealt > 0.0f);
            S.bitten = h.survival->health;
            S.t0 = c.clock;
            return false;
        }
        c.waitingFor("5 health lost to poison, at bob too");
        if (h.survival->health > S.bitten - 5.0f || S.bob.vitals.health > S.bitten - 5.0f) return false;
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
