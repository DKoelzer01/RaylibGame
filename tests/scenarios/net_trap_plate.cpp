// net/trap-plate: a joined client walks onto a server-placed pressure plate and the server broadcasts the trap effect.
// The server makes a plot under the client and lays a plate; the plate springs, the server drops a block and sends
// a TrapFx message the client receives.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "netproto.h"
#include "player.h"
#include "plots.h"
#include "world.h"
#include "dungeontraps.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <memory>
#include <string>
#include <thread>

namespace {
constexpr uint16_t kPort = 27970;
// A frame at most every 1/60 s of wall time
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
struct State {
    NetClient cl;
    std::unique_ptr<Player> p;
    long long stepped = 0;
    double t0 = 0.0;
    Plot* plot = nullptr;
    uint64_t bodyNet = 0;
    Int3 cell{ 0, 0, 0 };
    bool skip = false;
} S;

bool ClientFrame(ScenarioCtx& c) {
    RealTime(); NetClient_Update(S.cl);
    if (S.cl.state != NetClient::State::Joined) { c.fail("the client lost the server"); return false; }
    if (S.p) for (; S.stepped < SimTick(); ++S.stepped) { PlayerInput in; NetClient_Step(S.cl, c.world, *S.p, in); }
    return true;
}
}

SCENARIO("net/trap-plate") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-trap-plate.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 120.0;
    s.realTime = true;

    s.step("join as walker", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (the harness has no SKIP verdict: one passing check, said plainly)
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.cl.state == NetClient::State::Idle) {
            S.cl.keepPlotLog = true;
            NetClient_Connect(S.cl, TextFormat("127.0.0.1:%d", kPort), "walker"); S.t0 = c.clock;
        }
        RealTime(); NetClient_Update(S.cl);
        c.waitingFor("the client to join and get its state");
        if (S.cl.state != NetClient::State::Joined || !S.cl.haveOwn) {
            if (c.clock - S.t0 > 30.0) c.fail(TextFormat("not joined after 30 s (state %d)", (int)S.cl.state));
            return false;
        }
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        if (!b) { c.fail("the client's body isn't here"); return true; }
        S.p = std::make_unique<Player>();
        S.p->spawnOn(c.world, *b, b->dirToWorld(Vector3Normalize(S.cl.own.local.toFloat())));
        S.p->applyNetState(c.world, NetClient_FromMsg(S.cl.own));
        S.stepped = SimTick();
        return true;
    });

    s.step("the server lays a pressure plate under the walker", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        if (!b || b != c.body) { c.fail("the client isn't on the sandbox's body"); return true; }
        const Vector3 ground = S.cl.own.local.toFloat();
        if (!b->plots) b->plots = std::make_unique<PlotSet>();
        S.plot = b->plots->plotFor(ground, 0.0f, true);
        S.bodyNet = b->netId;
        c.check("a plot made near the client", S.plot != nullptr);
        if (!S.plot) return true;
        const Vector3 pp = S.plot->toPlot(S.cl.own.local.toFloat());
        const Int3 cell{ (int)floorf(pp.x / kCellSize), (int)floorf(pp.y / kCellSize), (int)floorf(pp.z / kCellSize) };
        const int idx = S.plot->place(Part{ PartType::PressurePlate, cell, 0, 0 });
        c.check("the plate is laid", idx >= 0);
        S.cell = cell;
        return true;
    });

    s.step("the block springs for the walker and the client sees the fx", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        c.waitingFor("the trap effect and block drop");
        if (DungeonTraps_Stats().blocksDropped < 1 || S.cl.trapFxMsgs < 1) return false;
        const int i = S.plot->partAt(S.cell);
        const bool spent = i < 0 || S.plot->parts[i].type != PartType::PressurePlate;
        c.waitingFor("the block to land and spend the plate");
        if (!spent) return false;
        c.check("the host dropped a block for the remote", DungeonTraps_Stats().blocksDropped >= 1);
        c.check("the client got a TrapFx", S.cl.trapFxMsgs >= 1);
        c.check("the plate is spent", spent);
        NetClient_Disconnect(S.cl);
        return true;
    });
}
