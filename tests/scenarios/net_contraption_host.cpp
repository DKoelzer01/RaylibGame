// net/contraption-host (#3839): a game is opened to others while a piston holds a kiln and a chest in the air. The host goes
// on moving it: a client that joins mid-move is sent the lifted load and hears it land; another joins while it comes back,
// hears that landing too and releases the drive. Same part indices and items throughout, one drive, no body left over.
// (--host; needs a GameNetworkingSockets build, else one SKIP check passes. Hosting is stopped first to build offline.)
#include "scenario.h"
#include "buildtool.h"
#include "contraption.h"
#include "factory.h"
#include "hostserver.h"
#include "machineact.h"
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
struct State { NetClient bob, bob2; uint32_t plotId = 0; Int3 base{}; int piston = -1, kiln = -1, chest = -1, shaft = -1, parts = 0, blocker = -1; bool skip = false, asked = false; double t0 = 0.0; } S;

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
// A cube that holds the load part way (so a join takes as long as it takes), put down and taken away as the clients hear it.
void Block(ScenarioCtx& c, int x) {
    S.blocker = PlotOf(c)->place({ PartType::Cube, { x, S.base.y, S.base.z }, 0, 0 });
    c.check("the way is blocked", S.blocker >= 0);
    if (Host_Listening()) Host_BroadcastPartEdits(*c.body, *PlotOf(c), { PartEdit{ false, S.blocker, PlotOf(c)->parts[S.blocker] } });
}
void Unblock(ScenarioCtx& c) {
    PlotOf(c)->remove(S.blocker);
    Host_BroadcastPartEdits(*c.body, *PlotOf(c), { PartEdit{ true, S.blocker, {} } });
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
        S.piston = p->place({ PartType::Piston, b, (uint8_t)RotationPlot_OrientFor({ 1, 0, 0 }), 0 });
        S.kiln = p->place(RotationPlot_PartAt(PartType::Kiln, { b.x + 1, b.y, b.z }, 0));
        S.chest = p->place(RotationPlot_PartAt(PartType::Chest, { b.x + 3, b.y, b.z }, 0));
        if (!c.check("piston, kiln and chest placed", S.piston >= 0 && S.kiln >= 0 && S.chest >= 0)) return true;
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::Insert(c.body->id, S.plotId, S.chest, "iron_ingot", 40);
        Factory::Insert(c.body->id, S.plotId, S.kiln, "clay", 40);
        Factory::InsertFuel(c.body->id, S.plotId, S.kiln, "coal", 20);
        Factory::WaitTicks(40);
        Contraption r;
        if (!c.check("the drive registers", Contraption_Assemble(*p, c.body->netId, S.piston, r))) return true;
        S.shaft = p->place({ PartType::Shaft, { b.x, b.y, b.z - 1 }, 0, 0 });
        S.parts = p->partCount();
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(p->parts[S.chest], fp);
        int last = b.x + 3;
        for (const auto& cell : fp) last = std::max(last, cell.first.x);
        Block(c, last + 2); // one cell of travel free, the second taken
        return false;
    }
    return !Contraption_All().empty() && Contraption_All()[0].progress > kContraptionUnit / 2;
}
// What a client that joined mid-move has been sent once the drive is at rest: the lifted load first, then the landing.
bool HeardLanding(ScenarioCtx& c, NetClient& n, const std::string& who) {
    RealTime(); NetClient_Update(n);
    c.waitingFor("the load down and the client told");
    if (Contraption_All().empty() || Contraption_All()[0].state != kContraptionIdle) return false;
    if ((n.contraptionLog.empty() || !n.contraptionLog.back().landed) && c.clock - S.t0 < 50.0) return false;
    if (!c.check(who + " was sent the move", n.contraptionLog.size() >= 3, TextFormat("%d messages", (int)n.contraptionLog.size()))) return true;
    const MsgContraption& first = n.contraptionLog.front();
    c.eq(who + ": the join sends the two lifted parts", (double)first.parts.size(), 2);
    c.check(who + ": and the plot they ride on", !first.blob.empty() && !first.landed);
    c.check(who + ": the load advances", n.contraptionLog[1].progress != n.contraptionLog[n.contraptionLog.size() - 2].progress);
    c.check(who + ": the last message is the landing", n.contraptionLog.back().landed);
    return true;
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
            S.bob.keepContraptionLog = true;
        }
        if (!Synced(c, S.bob)) return false;
        c.eq("bob's sync has no bad entry", S.bob.syncHashBad, 0);
        c.eq("the load is still in the air once bob is in", LiftedBodies(c), 1);
        S.t0 = c.clock;
        Unblock(c);
        return true;
    });
    s.step("the load lands and bob hears it", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!HeardLanding(c, S.bob, "bob")) return false;
        OnPlot(c, "landed out", 2);
        NetClient_Disconnect(S.bob);
        Block(c, S.base.x + 1); // hold the way back
        PlotOf(c)->remove(S.shaft); // the power goes: the host brings the load back
        Host_BroadcastPartEdits(*c.body, *PlotOf(c), { PartEdit{ true, S.shaft, {} } });
        S.parts -= 1;
        S.t0 = 0.0;
        return true;
    });
    s.step("bob rejoins while it comes back", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (S.bob2.state == NetClient::State::Idle && (Contraption_All().empty() || Contraption_All()[0].state != kContraptionRetracting)) return false;
        S.bob2.keepContraptionLog = true;
        if (!Synced(c, S.bob2)) return false;
        c.eq("bob's second sync has no bad entry", S.bob2.syncHashBad, 0);
        c.eq("the load is still in the air once bob is back", LiftedBodies(c), 1);
        Unblock(c);
        S.t0 = c.clock;
        return true;
    });
    s.step("it lands, and bob releases the drive", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!S.asked) {
            if (!HeardLanding(c, S.bob2, "bob again")) return false;
            OnPlot(c, "landed back", 0);
            NetClient_MachineAction(S.bob2, c.body->netId, S.plotId, S.piston, kMachineActDrive, "", 0, 0, 0);
            S.asked = true; S.t0 = c.clock;
        }
        RealTime(); NetClient_Update(S.bob2);
        c.waitingFor("the drive released");
        if (!Contraption_All().empty() && c.clock - S.t0 < 10.0) return false;
        c.eq("the joined player's request releases the drive", (double)Contraption_All().size(), 0);
        NetClient_Disconnect(S.bob2);
        Host_Stop();
        return true;
    });
}
