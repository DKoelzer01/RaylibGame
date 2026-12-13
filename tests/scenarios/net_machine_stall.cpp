// net/machine-stall (#3907): the host mirrors a plot's machine lists to the players near it - the parts stopped for a
// reason (stalled) and the ones of them stopped for no power (unpowered) - and the client keeps what it last heard, as
// NetClient::lastMachineStates. The game hosts (--host; needs a GameNetworkingSockets build, else one SKIP check passes);
// bob joins; the host puts a lone macerator at his feet with stone in it and no cable or generator on the plot, so its
// status is NoPower: the macerator goes out in both lists. (The host sends them twice a second, only when one changes:
// hostserver.cpp.) bob watches the lists through the client's own copy of the message, the wire form of what arrived.
#include "scenario.h"
#include "factory.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "plots.h"
#include "world.h"
#include "worldtypes.h"
#include <algorithm>
#include <chrono>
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
constexpr uint16_t kPort = 27970; // (27953-27969: the other net scenarios'; 27971+: the tools')
struct State {
    NetClient bob;
    uint64_t body = 0;
    uint32_t plot = 0;
    Int3 cell{ 0, 0, 0 }; // the macerator's cell: the one bob stands in
    DVec3 feet;           // bob's spot on the host when the machine was placed (body-local)
    int mac = -1;
    double t0 = 0.0;
    bool skip = false;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void UpdateAll() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
Planetoid* TheBody() { return Planetoid::findNet(S.body); }
// Whether a list carries a part index.
bool Has(const std::vector<int32_t>& list, int part) { return std::find(list.begin(), list.end(), part) != list.end(); }
}

SCENARIO("net/machine-stall") {
    s.tags = { "multiplayer", "net", "factory" };
    s.args = { "--host", "saves/scenario-net-machine-stall.sav", "--port", std::to_string(kPort) };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 120.0;
    s.realTime = true; // (#1972) the join goes over real sockets: headless, sim time runs far ahead of them
    s.step("bob joins; a lone macerator at his feet with stone in it, no power on the plot", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (the harness has no SKIP verdict: one passing check, said plainly)
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
            S.t0 = c.t;
        }
        UpdateAll();
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (!(Joined(S.bob) && Host_PlayerLocal(c.world, S.bob.welcome.session, S.body, S.feet))) {
            if (c.t - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        Planetoid* b = TheBody();
        if (!c.check("bob's body on the host", b != nullptr)) return true;
        if (!b->plots) b->plots = std::make_unique<PlotSet>();
        // (the host's save outlives a run on the runner: a fresh plot each time, at bob's feet now)
        Plot* p = b->plots->plotFor(S.feet.toFloat(), 0.0f, true);
        S.plot = p->id;
        S.cell = p->cellAt(p->toPlot(S.feet));
        for (int i = p->partAt(S.cell); i >= 0; i = p->partAt(S.cell)) p->remove(i); // nothing else stands where it goes
        S.mac = p->place({ PartType::Macerator, S.cell, 0 });
        Host_TeleportPlayer(c.world, S.bob.welcome.session, S.body, S.feet, false); // (these clients don't play: the host puts bob there)
        if (!c.check("the macerator placed", S.mac >= 0)) return true;
        Factory::Insert(b->id, S.plot, S.mac, "stone", 16); // the recipe stone 1 -> sand 2 (machine_recipes.txt): 4 EU/t, which needs a cable
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        return true;
    });
    s.step("bob's mirror gets the part in the stalled and the unpowered lists", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgMachineStates& m = S.bob.lastMachineStates;
        c.waitingFor(TextFormat("bob's states %d, plot %u of %u, stalled %d, unpowered %d", S.bob.machineStates, m.plot, S.plot, (int)m.stalled.size(), (int)m.unpowered.size()));
        // (the host sends the lists twice a second, only when one of them changed)
        if (!(m.plot == S.plot && Has(m.stalled, S.mac))) {
            if (c.t - S.t0 > 20.0) c.fail(TextFormat("no stalled macerator after 20 s: %d states, plot %u of %u, %d stalled", S.bob.machineStates, m.plot, S.plot, (int)m.stalled.size()));
            return false;
        }
        c.check("the macerator is in bob's stalled list", Has(m.stalled, S.mac));
        c.check("and in the unpowered list too", Has(m.unpowered, S.mac)); // no cable and no generator on the plot: NoPower (factory.cpp)
        NetClient_Disconnect(S.bob);
        return true;
    });
}
