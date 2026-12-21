// net/parry-stagger (#3433): a joined player's parry staggers the creature that rams him. The game hosts (--host; needs a
// GameNetworkingSockets build, else one SKIP check passes); bob joins, a thornback is pinned 1.2 m in front of him with a
// shield in his off hand, and he taps RMB on its ram. Checked: the thornback breaks its poise, staggers for
// PoiseTune::kParryStaggerTime, and no send was refused.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "animals.h"
#include "damage.h"
#include "inventory.h"
#include "player.h"
#include "world.h"
#include "simclock.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <memory>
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
constexpr uint16_t kPort = 27968;
struct State {
    NetClient bob;
    std::unique_ptr<Player> bobSelf;
    Planetoid* body = nullptr;
    long long stepped = 0;
    double t0 = 0.0;
    bool skip = false, spawned = false;
    uint64_t net = 0;
    Vector3 at{}, face{};
} S;
uint32_t Bob() { return S.bob.welcome.session; }
int Idx() { return S.net ? (int)Animals_FindNet(S.net) : -1; }
}

SCENARIO("net/parry-stagger") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-parry-stagger.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 150.0;
    s.realTime = true; // joins over real sockets
    s.step("bob joins", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (the harness has no SKIP verdict: one passing check, said plainly)
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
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
    s.step("a thornback pinned 1.2 m from bob; a shield in his off hand", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.bob);
        uint64_t bodyId = 0; DVec3 feet;
        if (!Host_PlayerLocal(c.world, Bob(), bodyId, feet) || bodyId != c.body->netId) {
            c.waitingFor("bob's player on the scenario body"); return false;
        }
        if (!S.spawned) {
            if (!S.bob.haveOwn) { c.waitingFor("bob's newest state"); return false; } // his forward comes from it
            // 1.2 m: its 1.0 m reach plus the 0.4 m gate of a strike (creatures.h, animals.cpp), so its ram can land.
            // In front of bob: his view (yaw, pitch, as netclient.cpp), flattened onto the tangent at his feet; the
            // surface point 1.2 m along it (net/remote-shot).
            const Vector3 up = Vector3Normalize(feet.toFloat());
            const Vector3 view{ sinf(S.bob.own.yaw) * cosf(S.bob.own.pitch), sinf(S.bob.own.pitch),
                                cosf(S.bob.own.yaw) * cosf(S.bob.own.pitch) };
            const Vector3 fwd = Vector3Normalize(Vector3Subtract(view, Vector3Scale(up, Vector3DotProduct(view, up))));
            const Vector3 dir = Vector3Normalize(Vector3Add(up, Vector3Scale(fwd, 1.2f / c.field->radius)));
            S.at = Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
            S.face = Vector3Normalize(Vector3Subtract(feet.toFloat(), S.at)); // facing bob: a strike counts as in front
            // The host save persists between runs: no stale thornback from a previous run is left to be rammed instead.
            for (int i = Animals_Count() - 1; i >= 0; --i)
                if (Animals_SpeciesOf(i).first == "thornback") Animals_Despawn(Animals_NetId(i));
            if (Animals_Spawn(c.world, *c.body, "thornback", S.at, 1, false, 0.01f) <= 0)
                return false; // none made (Ground failed, terrain not loaded yet): retry next tick
            S.net = Animals_NetId(Animals_Count() - 1); // the thornback just pushed back
            if (S.net == 0) return false; // retry next tick
            S.spawned = true;
            if (!c.check("a thornback spawned", Idx() >= 0)) return true;
        }
        HostSpellCaster h;
        if (!c.check("the host sees bob", Host_SpellCaster(Bob(), h) && h.inventory)) return true;
        // The off-hand cell is filled by hand only (inventory.h): the shield is what makes RMB a parry.
        h.inventory->grid()[Inventory::kOffHand].id = "wooden_shield";
        h.inventory->grid()[Inventory::kOffHand].centi = 100;
        if (!S.bobSelf && S.bob.state == NetClient::State::Joined && S.bob.haveOwn && !S.bob.syncing)
            if (Planetoid* b = Planetoid::findNet(S.bob.own.body)) {
                S.bobSelf = std::make_unique<Player>();
                S.bobSelf->spawnOn(c.world, *b, b->dirToWorld(Vector3Normalize(S.bob.own.local.toFloat())));
                S.bobSelf->applyNetState(c.world, NetClient_FromMsg(S.bob.own));
                S.bobSelf->flyMode = false;
                S.stepped = SimTick(); S.t0 = c.clock; S.body = b;
            }
        c.waitingFor("bob in the game");
        if (!S.bobSelf) {
            if (c.clock - S.t0 > 20.0) c.fail("bob not in the game after 20 s");
            return false;
        }
        return true;
    });
    s.step("bob parries its ram; the thornback staggers", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        // Scenario runs pass --bench 0.1 and main.cpp turns threats off for bench runs (peaceful brain):
        // back on, else the pinned thornback never hunts bob (no ram, no parry).
        Animals_SetThreats(true);
        RealTime(); NetClient_Update(S.bob);
        if (S.spawned && Idx() < 0) { c.fail("the thornback is gone"); return true; }
        // Every step faces the creature: the host takes the view from the input message (hostserver.cpp), so the parry
        // (a hit from in front) needs his eye looking at it. The eye is 1.6 m above the feet, along the body's up.
        uint64_t bodyId = 0; DVec3 feet;
        if (Host_PlayerLocal(c.world, Bob(), bodyId, feet)) {
            const Vector3 up = Vector3Normalize(feet.toFloat());
            // Re-pin near bob's current feet (#3872): a landed ram throws him metres away (knock=6) and the
            // creature left at the fixed spawn point is then out of the 2.2 m strike gate. Hold it 1.2 m
            // from where bob is now, the same offset step 2 used.
            Vector3 away = Vector3Subtract(S.at, feet.toFloat());
            away = Vector3Subtract(away, Vector3Scale(up, Vector3DotProduct(away, up)));
            if (Vector3LengthSqr(away) > 1e-8f) {
                const Vector3 dir = Vector3Normalize(Vector3Add(up, Vector3Scale(Vector3Normalize(away), 1.2f / c.field->radius)));
                S.at = Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
            }
            S.face = Vector3Normalize(Vector3Subtract(feet.toFloat(), S.at));
            const Vector3 eyeLocal = feet.toFloat() + Vector3Scale(up, 1.6f);
            S.bobSelf->forward = Vector3Normalize(Vector3Subtract(S.body->dirToWorld(S.at), S.body->dirToWorld(eyeLocal)));
        }
        if (Idx() >= 0) Animals_TestPin(Idx(), S.at, S.face); // held near bob: the ram keeps coming
        // A tap of RMB: 0.4 s held, 0.8 s up (#3872: a 1.2 s cycle keeps taps more than kRepeatTapWindow
        // (1.0 s, combat.cpp) apart, so the #3688 anti-spam does not degrade the ~330 ms parry window to its
        // 0.4x floor); the winded state does not lock it out.
        for (; S.stepped < SimTick(); ++S.stepped) {
            PlayerInput in; in.enabled = true;
            if ((S.stepped % 72) < 24) in.hold(Act::Secondary);
            NetClient_Step(S.bob, c.world, *S.bobSelf, in);
        }
        if (const PoiseState* p = Animals_Poise(Idx()))
            if (Poise_Staggered(*p)) {
                c.gt("the poise break is counted", (int)p->staggers, 0);
                c.check("the stagger is PoiseTune::kParryStaggerTime (2 s)", p->stagger > 1.7f && p->stagger <= 2.0f);
                c.eq("sends the transport refused", Net_SendFailures(), 0);
                NetClient_Disconnect(S.bob);
                return true;
            }
        if (c.clock - S.t0 > 45.0) c.fail(TextFormat("no parry in 45 s: bob took %d damage (last hit %.1f, blocked %s)",
            S.bob.damageTaken, S.bob.lastDamage, S.bob.lastDamageBlocked ? "yes" : "no"));
        return false;
    });
}
