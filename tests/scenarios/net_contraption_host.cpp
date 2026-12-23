// net/contraption-host (#3839): a game is opened to others while a piston holds a kiln and a chest in the air. The lifted
// load goes back where it was lifted before anyone is sent the world; a client joins, leaves and joins again; once hosting
// stops the drive lifts it again and finishes. Same part indices and items throughout, one drive, no body left over.
// The drive's shaft speed is given to it directly (contraption/piston covers the rotation network).
// (--host; needs a GameNetworkingSockets build, else one SKIP check passes. Hosting is stopped first so the drive can lift.)
#include "scenario.h"
#include "buildtool.h"
#include "contraption.h"
#include "factory.h"
#include "hostserver.h"
#include "net.h"
#include "netclient.h"
#include "player.h"
#include "plots.h"
#include "rotationplot.h"
#include "world.h"
#include <string>
#include <thread>

namespace {
void RealTime() { // a frame at most every 1/60 s of wall time (see net/late-join-lag)
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27958;
struct State { NetClient bob, bob2; uint32_t plotId = 0; Int3 base{}; int kiln = -1, chest = -1, parts = 0; bool skip = false; double t0 = 0.0; } S;

Plot* PlotOf(ScenarioCtx& c) { return c.body->plots ? c.body->plots->byId(S.plotId) : nullptr; }
int Count(const std::vector<std::pair<std::string, int>>& slots, const std::string& item) {
    int n = 0;
    for (const auto& [name, k] : slots) if (name == item) n += k;
    return n;
}
int LiftedBodies(ScenarioCtx& c) {
    int n = 0;
    for (const auto& o : c.world.objects)
        if (auto* p = dynamic_cast<Planetoid*>(o.get()); p && p->contraption) ++n;
    return n;
}
// The load is on its plot, `on` cells along from where it was built, with what it held.
void OnPlot(ScenarioCtx& c, const std::string& when, int on) {
    const Plot* p = PlotOf(c);
    c.eq(when + ": one drive", (double)Contraption_All().size(), 1);
    c.eq(when + ": it is at rest", Contraption_All().empty() ? -1 : Contraption_All()[0].state, kContraptionIdle);
    c.eq(when + ": no lifted body left", LiftedBodies(c), 0);
    c.eq(when + ": the kiln, same index", p->partAt({ S.base.x + 1 + on, S.base.y, S.base.z }), S.kiln);
    c.eq(when + ": the chest, same index", p->partAt({ S.base.x + 3 + on, S.base.y, S.base.z }), S.chest);
    c.eq(when + ": no part lost or doubled", p->partCount(), S.parts);
    Factory::Sync(c.world);
    Factory::WaitTicks(3);
    // The watched view, not ChestContents: a host publishes chest lists only for plots near a joined player.
    Factory::View(c.body->id, S.plotId, S.chest);
    Factory::WaitTicks(2);
    c.eq(when + ": iron ingots in the chest", Count(Factory::View(c.body->id, S.plotId, S.chest).inSlots, "iron_ingot"), 40);
    Factory::View(c.body->id, S.plotId, S.kiln);
    Factory::WaitTicks(2);
    const MachineView v = Factory::View(c.body->id, S.plotId, S.kiln);
    c.between(when + ": clay plus bricks/2 in the kiln", Count(v.inSlots, "clay") + Count(v.outSlots, "brick") / 2, 39, 40);
}
// True once `n` is in the game and has its world.
bool Synced(ScenarioCtx& c, NetClient& n) {
    if (n.state == NetClient::State::Idle) { NetClient_Connect(n, TextFormat("127.0.0.1:%d", kPort), "bob"); n.syncAssumeEmpty = true; S.t0 = c.clock; }
    RealTime(); NetClient_Update(n);
    c.waitingFor(TextFormat("bob in the game (%s, syncing %d)", NetClient_StateName(n.state), (int)n.syncing));
    if (n.state == NetClient::State::Joined && n.haveOwn && !n.syncing) return true;
    if (c.clock - S.t0 > 50.0) c.fail(TextFormat("bob not in the game after 50 s (%s)", NetClient_StateName(n.state)));
    return false;
}
// (#5665) The shaft turns the piston out, whether or not the drive is engaged.
void Turn(ScenarioCtx& c) {
    gContraptionSpeed = [world = &c.world](uint64_t netId, uint32_t plotId, int drive, int& milli) {
        for (const auto& o : world->objects) {
            auto* b = dynamic_cast<Planetoid*>(o.get());
            const Plot* p = b && b->netId == netId && b->plots ? b->plots->byId(plotId) : nullptr;
            RotationPartMsg m;
            if (p && drive < (int)p->parts.size() && RotationPlot_Describe(p->parts[drive], drive, m)) { milli = 12750 * m.axisSign; return true; }
        }
        return false;
    };
}
// Offline: build the drive with its load and wait until it is in the air.
bool LiftStep(ScenarioCtx& c) {
    c.waitingFor("an idle world");
    if (S.plotId == 0) {
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { Scenario_NotListening(c); S.skip = true; return true; }
        Host_Stop();
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* p = c.body->plots->plotFor(feet, 0.0f, true);
        S.plotId = p->id;
        S.base = p->cellAt(p->toPlot(feet));
        S.base.x += 3; S.base.y += 2; // (clear of the ground)
        const Int3 b = S.base;
        const int piston = p->place({ PartType::Piston, b, (uint8_t)RotationPlot_OrientFor({ 1, 0, 0 }), 0 });
        S.kiln = p->place(RotationPlot_PartAt(PartType::Kiln, { b.x + 1, b.y, b.z }, 0));
        S.chest = p->place(RotationPlot_PartAt(PartType::Chest, { b.x + 3, b.y, b.z }, 0));
        if (!c.check("piston, kiln and chest placed", piston >= 0 && S.kiln >= 0 && S.chest >= 0)) return true;
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::Insert(c.body->id, S.plotId, S.chest, "iron_ingot", 40);
        Factory::Insert(c.body->id, S.plotId, S.kiln, "clay", 40);
        Factory::InsertFuel(c.body->id, S.plotId, S.kiln, "coal", 20);
        Factory::WaitTicks(40);
        Contraption r;
        if (!c.check("the drive registers", Contraption_Assemble(*p, c.body->netId, piston, r))) return true;
        Turn(c);
        S.parts = p->partCount();
        return false;
    }
    return !Contraption_All().empty() && Contraption_All()[0].progress > 100;
}
}

SCENARIO("net/contraption-host") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-contraption-host.sav", "--port", std::to_string(kPort) };
    s.timeout = 240.0;
    s.realTime = true; // (#1972) joins over real sockets
    s.step("offline: a piston lifts a kiln and a chest", 60.0, LiftStep);
    s.step("hosting starts mid-move; bob joins", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!Host_Listening()) {
            c.eq("the load is in the air", LiftedBodies(c), 1);
            std::string status;
            if (!c.check("hosting starts", Host_Start(kPort, status), status)) return true;
        }
        if (!Synced(c, S.bob)) return false;
        c.eq("bob's sync has no bad entry", S.bob.syncHashBad, 0);
        c.check("bob fetched the world's plots", S.bob.syncEntriesDone > 0 && S.bob.syncEntriesDone == S.bob.syncEntriesWanted);
        OnPlot(c, "bob joined", 0);
        NetClient_Disconnect(S.bob);
        S.t0 = 0.0; // (the next step's clock starts at 0)
        return true;
    });
    s.step("bob rejoins", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (S.bob2.state == NetClient::State::Idle && c.clock - S.t0 < 1.0) { RealTime(); return false; }
        if (!Synced(c, S.bob2)) return false;
        c.eq("bob's second sync has no bad entry", S.bob2.syncHashBad, 0);
        OnPlot(c, "bob rejoined", 0);
        NetClient_Disconnect(S.bob2);
        Host_Stop();
        return true;
    });
    s.step("offline again: the drive finishes the move", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        c.waitingFor("the piston out");
        if (Contraption_All().empty() || Contraption_All()[0].state != kContraptionIdle || Contraption_All()[0].progress != kPistonStroke) return false;
        OnPlot(c, "landed", 2);
        gContraptionSpeed = nullptr;
        return true;
    });
}

// net/contraption-host-filled (#5426): the kiln's cell is filled before the game is hosted, so the load stays lifted and a
// client is sent the plot without it. Once the cell is freed the load lands, and the client's copy of the plot (its plot
// as synced plus the edits it is then sent) holds the same parts at the same indices as the host's.
namespace {
struct Filled { int blocker = -1; Plot copy; } F;
}

SCENARIO("net/contraption-host-filled") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-contraption-host-filled.sav", "--port", std::to_string(kPort) };
    s.timeout = 240.0;
    s.realTime = true; // (#1972) joins over real sockets
    s.step("offline: a piston lifts a kiln and a chest", 60.0, LiftStep);
    s.step("the kiln's cell is filled, hosting starts, bob joins", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!Host_Listening()) {
            F.blocker = PlotOf(c)->place({ PartType::Shaft, { S.base.x + 1, S.base.y, S.base.z }, 0, 0 });
            if (!c.check("the cell is filled", F.blocker >= 0)) return true;
            std::string status;
            if (!c.check("hosting starts", Host_Start(kPort, status), status)) return true;
            S.bob.keepPlotLog = true;
        }
        if (!Synced(c, S.bob)) return false;
        c.eq("the load is still lifted", LiftedBodies(c), 1);
        const Plot* p = PlotOf(c); // bob's copy is built from the host plot, not the synced blob: every slot, the lifted ones empty
        for (int i = 0; i < (int)p->parts.size(); ++i)
            if (p->parts[i].type != PartType::Count) F.copy.putAt(i, p->parts[i]);
        F.copy.parts.resize(p->parts.size(), Part{ PartType::Count, { 0, 0, 0 }, 0, 0 });
        S.bob.plotLog.clear();
        PlotOf(c)->remove(F.blocker);
        Host_BroadcastPartEdits(*c.body, *PlotOf(c), { PartEdit{ true, F.blocker, {} } });
        S.t0 = 0.0;
        return true;
    });
    s.step("the load lands and bob is told", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.bob);
        c.waitingFor("the load down");
        if (LiftedBodies(c) != 0) { S.t0 = c.clock; return false; }
        if (S.bob.plotLog.size() < 3 && c.clock - S.t0 < 5.0) return false; // the freed cell, the kiln, the chest
        for (const MsgPlotEdit& e : S.bob.plotLog) {
            if (e.plot != S.plotId) continue;
            if (e.op == NetPartOp::Place) F.copy.place({ (PartType)e.part.type, { e.part.x, e.part.y, e.part.z }, e.part.orient, e.part.material });
            else if (e.op == NetPartOp::Remove) F.copy.remove((int)e.partIndex);
        }
        const Plot* p = PlotOf(c);
        const int kiln = p->partAt({ S.base.x + 1, S.base.y, S.base.z }), chest = p->partAt({ S.base.x + 3, S.base.y, S.base.z });
        c.check("the host has the kiln and the chest back", kiln >= 0 && chest >= 0);
        c.eq("bob: the kiln, at the host's index", F.copy.partAt({ S.base.x + 1, S.base.y, S.base.z }), kiln);
        c.eq("bob: the chest, at the host's index", F.copy.partAt({ S.base.x + 3, S.base.y, S.base.z }), chest);
        c.eq("bob: as many parts as the host", F.copy.partCount(), p->partCount());
        c.eq("bob: as many part slots as the host", (double)F.copy.parts.size(), (double)p->parts.size());
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::View(c.body->id, S.plotId, chest);
        Factory::WaitTicks(2);
        c.eq("iron ingots in the chest", Count(Factory::View(c.body->id, S.plotId, chest).inSlots, "iron_ingot"), 40);
        Factory::View(c.body->id, S.plotId, kiln);
        Factory::WaitTicks(2);
        const MachineView v = Factory::View(c.body->id, S.plotId, kiln);
        c.between("clay plus bricks/2 in the kiln", Count(v.inSlots, "clay") + Count(v.outSlots, "brick") / 2, 39, 40);
        NetClient_Disconnect(S.bob);
        Host_Stop();
        gContraptionSpeed = nullptr;
        return true;
    });
}
