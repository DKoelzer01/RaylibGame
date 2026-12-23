// net/torch-methane (#3910): a joined player's held torch sets off a methane pocket above his head. The game hosts (--host;
// needs a GameNetworkingSockets build, else one SKIP check passes); bob joins with a torch in his hand, a methane pocket
// is placed round his head on the host's body, and the host steps his survival. Checked: the host blasts exactly one
// pocket, bob's health drops from it, and no send was refused. Then (#5567) the host's own player dies and a second pocket
// is placed round bob's head: the host still blasts it. Last (#5763), placed torches by bob, each in a pocket clear of his
// head: they set it off with the host's player dead, and alive 400 m above.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "cavegas.h"
#include "playersession.h"
#include "plots.h"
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
constexpr uint16_t kPort = 27969;
struct State {
    NetClient bob;
    std::unique_ptr<Player> bobSelf;
    long long stepped = 0;
    double t0 = 0.0;
    bool skip = false, pocket = false, deadPocket = false, flame = false;
    DVec3 hostAt{};
    uint32_t blasts0 = 0;
    float hp0 = 100.0f;
} S;
uint32_t Bob() { return S.bob.welcome.session; }
// A placed torch `side` m from bob's feet, in a methane pocket of its own (too small to reach his head).
bool PlaceTorchInMethane(ScenarioCtx& c, float side) {
    uint64_t bodyId = 0; DVec3 feet;
    if (!Host_PlayerLocal(c.world, Bob(), bodyId, feet) || bodyId != c.body->netId) return false;
    const Vector3 up = Vector3Normalize(feet.toFloat());
    const Vector3 east = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 at = Vector3Add(feet.toFloat(), Vector3Scale(east, side));
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    Plot* plot = c.body->plots->plotFor(at, 0.0f, true);
    if (!plot || plot->place({ PartType::Torch, { 0, 0, 0 }, 0 }) < 0) return false;
    CaveGasPocket p;
    p.centre = plot->toBody({ 0.5f * kCellSize, 0.5f * kCellSize, 0.5f * kCellSize });
    p.up = Vector3Normalize(p.centre);
    p.radius = 3.0f;
    p.kind = CaveGasKind::Methane;
    CaveGas_TestAdd(*c.body, p);
    return true;
}
}

SCENARIO("net/torch-methane") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-torch-methane.sav", "--port", std::to_string(kPort), "--day" };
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
    s.step("a torch in bob's hand, a methane pocket round his head", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.bob);
        // The host holds the torches for him; his own client then says it holds one (netclient.cpp, #1868).
        if (Host_TestGive(Bob(), "torch", 3)) NetClient_SetLoadout(S.bob, "torch", false, 0);
        c.waitingFor("bob holding a torch");
        if (Host_HeldItem(Bob()) != "torch") return false;
        uint64_t bodyId = 0; DVec3 feet;
        if (!Host_PlayerLocal(c.world, Bob(), bodyId, feet) || bodyId != c.body->netId) {
            c.waitingFor("bob's player on the scenario body"); return false;
        }
        if (!S.pocket) {
            // Methane is light: the pocket sits 2.0 m above his feet, so his head is in its upper half.
            CaveGas_Reset();
            CaveGasPocket p;
            p.up = Vector3Normalize(feet.toFloat());
            p.centre = Vector3Add(feet.toFloat(), Vector3Scale(p.up, 2.0f));
            p.radius = 5.0f;
            p.kind = CaveGasKind::Methane;
            CaveGas_TestAdd(*c.body, p);
            S.blasts0 = (uint32_t)CaveGas_Stats().blasts;
            S.hp0 = S.bob.vitals.health;
            S.pocket = true;
        }
        return true;
    });
    s.step("the pocket blasts on the host; bob sees it", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.bob);
        // A local player of bob's own, so the host's step drives his survival (as net/parry-stagger).
        if (!S.bobSelf && S.bob.state == NetClient::State::Joined && S.bob.haveOwn && !S.bob.syncing)
            if (Planetoid* b = Planetoid::findNet(S.bob.own.body)) {
                S.bobSelf = std::make_unique<Player>();
                S.bobSelf->spawnOn(c.world, *b, b->dirToWorld(Vector3Normalize(S.bob.own.local.toFloat())));
                S.bobSelf->applyNetState(c.world, NetClient_FromMsg(S.bob.own));
                S.bobSelf->flyMode = false;
                S.stepped = SimTick(); S.t0 = c.clock;
            }
        c.waitingFor("bob in the game");
        if (!S.bobSelf) return false;
        for (; S.stepped < SimTick(); ++S.stepped) {
            PlayerInput in; in.enabled = true;
            NetClient_Step(S.bob, c.world, *S.bobSelf, in);
        }
        if ((uint32_t)CaveGas_Stats().blasts > S.blasts0) {
            c.eq("the host set off exactly one pocket", (int)(CaveGas_Stats().blasts - S.blasts0), 1);
            c.waitingFor("the blast reaching bob's vitals");
            if (!(S.bob.vitalsMsgs > 0 && S.bob.vitals.health < S.hp0 - 1.0f)) return false;
            c.check("bob saw the blast: his health dropped", true);
            return true;
        }
        if (c.clock - S.t0 > 45.0)
            c.fail(TextFormat("no blast in 45 s: %d blasts, health %.1f of %.1f (vitals msgs %d)",
                CaveGas_Stats().blasts - (int)S.blasts0, S.bob.vitals.health, S.hp0, S.bob.vitalsMsgs));
        return false;
    });
    s.step("the host's player is dead: bob's torch still sets off a second pocket", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.bob);
        if (S.bobSelf)
            for (; S.stepped < SimTick(); ++S.stepped) {
                PlayerInput in; in.enabled = true;
                NetClient_Step(S.bob, c.world, *S.bobSelf, in);
            }
        if (!S.deadPocket) {
            uint64_t bodyId = 0; DVec3 feet;
            if (!Host_PlayerLocal(c.world, Bob(), bodyId, feet) || bodyId != c.body->netId) {
                c.waitingFor("bob's player on the scenario body"); return false;
            }
            c.check("bob still holds the torch", Host_HeldItem(Bob()) == "torch");
            LocalSession().survival.dead = true;
            LocalSession().survival.deathTime = SimTime(); // he respawns 3 s after it
            CaveGasPocket p;
            p.up = Vector3Normalize(feet.toFloat());
            p.centre = Vector3Add(feet.toFloat(), Vector3Scale(p.up, 2.0f));
            p.radius = 5.0f;
            p.kind = CaveGasKind::Methane;
            CaveGas_TestAdd(*c.body, p);
            S.deadPocket = true; S.t0 = c.clock;
            return false;
        }
        const int blasts = CaveGas_Stats().blasts - (int)S.blasts0;
        if (!LocalSession().survival.dead) { c.fail("the host's player respawned before the second blast"); return false; }
        if (blasts < 2) {
            c.waitingFor("the second blast");
            if (c.clock - S.t0 > 10.0) c.fail("no blast in 10 s with the host's player dead");
            return false;
        }
        c.eq("the host set off the second pocket while dead", blasts, 2);
        return true;
    });
    s.step("the host's player is dead: a placed torch by bob sets off its pocket", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.bob);
        LocalSession().survival.dead = true;
        LocalSession().survival.deathTime = SimTime(); // held dead for the whole step
        if (!S.flame) {
            c.waitingFor("a torch placed by bob");
            S.flame = PlaceTorchInMethane(c, 10.0f);
            return false;
        }
        c.waitingFor("the third blast");
        if (CaveGas_Stats().blasts - (int)S.blasts0 < 3) return false;
        c.eq("the placed torch set its pocket off while the host was dead", CaveGas_Stats().blasts - (int)S.blasts0, 3);
        LocalSession().survival.dead = false;
        S.flame = false;
        S.hostAt = player.position;
        return true;
    });
    s.step("the host's player is 400 m away: a placed torch by bob sets off its pocket", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.bob);
        const DVec3 hostLocal = c.body->toLocalD(S.hostAt);
        const Vector3 up = Vector3Normalize(hostLocal.toFloat());
        player.position = c.body->toWorldD(DVec3(Vector3Add(hostLocal.toFloat(), Vector3Scale(up, 400.0f))));
        player.velocity = {};
        if (!S.flame) {
            c.waitingFor("a torch placed by bob");
            S.flame = PlaceTorchInMethane(c, -10.0f);
            return false;
        }
        c.waitingFor("the fourth blast");
        if (CaveGas_Stats().blasts - (int)S.blasts0 < 4) return false;
        c.eq("the placed torch set its pocket off far from the host", CaveGas_Stats().blasts - (int)S.blasts0, 4);
        player.position = S.hostAt;
        c.eq("no send refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
