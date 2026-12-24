// net/contraption-host (#3839 slice c): contraptions in a hosted game. A joined player engages a piston with a kiln and a
// chest in front of it; the host lifts them, sends the lift (with the moving plot), the progress and the rate, and the
// landing. A second client joins mid-move and is sent the lifted body after its join sync. The load lands under the same
// part indices with its items. The drive's shaft speed is given to it directly (contraption/piston covers the rotation
// network). Joined clients here share the host's process, so what they are sent is checked, not applied: the applying is
// covered by the Contraption unit tests. (--host; needs a GameNetworkingSockets build, else one SKIP check passes.)
#include "scenario.h"
#include "contraption.h"
#include "factory.h"
#include "hostserver.h"
#include "machineact.h"
#include "net.h"
#include "netclient.h"
#include "plots.h"
#include "rotationplot.h"
#include "world.h"
#include <algorithm>
#include <raymath.h>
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
struct State {
    NetClient bob, carol;
    uint32_t plotId = 0;
    int piston = -1, kiln = -1, chest = -1, parts = 0;
    int milli = 0; // the shaft's speed
    bool skip = false;
} S;

Plot* PlotOf(ScenarioCtx& c) { return c.body->plots ? c.body->plots->byId(S.plotId) : nullptr; }
int Count(const std::vector<std::pair<std::string, int>>& slots, const std::string& item) {
    int n = 0;
    for (const auto& [name, k] : slots) if (name == item) n += k;
    return n;
}
void Update() {
    RealTime();
    for (NetClient* n : { &S.bob, &S.carol })
        if (n->state != NetClient::State::Idle) NetClient_Update(*n);
}
void Connect(NetClient& n, const char* name) {
    n.keepContraptionLog = true;
    NetClient_Connect(n, TextFormat("127.0.0.1:%d", kPort), name);
    n.syncAssumeEmpty = true;
}
bool In(ScenarioCtx& c, const NetClient& n) {
    c.waitingFor(TextFormat("a client in the game (%s, syncing %d)", NetClient_StateName(n.state), (int)n.syncing));
    return n.state == NetClient::State::Joined && n.haveOwn && !n.syncing;
}
// The client's first message that carries a lift (parts and the moving plot), or nullptr.
const MsgContraption* Lift(const NetClient& n) {
    for (const MsgContraption& m : n.contraptionLog) if (!m.parts.empty()) return &m;
    return nullptr;
}
bool LiftIsRight(const MsgContraption& m) {
    std::vector<uint32_t> want{ (uint32_t)S.kiln, (uint32_t)S.chest };
    std::sort(want.begin(), want.end());
    return m.parts == want && !m.blob.empty() && !m.landed && m.anchor == (uint32_t)S.piston && m.plot == S.plotId;
}
}

SCENARIO("net/contraption-host") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-contraption-host.sav", "--port", std::to_string(kPort) };
    s.timeout = 240.0;
    s.realTime = true; // (#1972) joins over real sockets
    s.step("bob joins", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { Scenario_NotListening(c); S.skip = true; return true; }
        if (S.bob.state == NetClient::State::Idle) Connect(S.bob, "bob");
        Update();
        return In(c, S.bob);
    });
    s.step("a piston with a kiln and a chest by him; he engages it", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        if (S.plotId == 0) {
            uint64_t body = 0; DVec3 local;
            if (!c.check("bob is in the world on the host", Host_PlayerLocal(c.world, S.bob.welcome.session, body, local) && body == c.body->netId)) return true;
            const Vector3 up = Vector3Normalize(local.toFloat());
            const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
            const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(up, Vector3Length(local.toFloat())), Vector3Scale(east, 3.0f)));
            if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
            Plot* p = c.body->plots->plotFor(Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f), 0.0f, true);
            S.plotId = p->id;
            S.piston = p->place({ PartType::Piston, { 0, 2, 0 }, (uint8_t)RotationPlot_OrientFor({ 1, 0, 0 }), 0 });
            S.kiln = p->place(RotationPlot_PartAt(PartType::Kiln, { 1, 2, 0 }, 0));
            S.chest = p->place(RotationPlot_PartAt(PartType::Chest, { 3, 2, 0 }, 0));
            if (!c.check("piston, kiln and chest placed", S.piston >= 0 && S.kiln >= 0 && S.chest >= 0)) return true;
            S.parts = p->partCount();
            Factory::Sync(c.world);
            Factory::WaitTicks(3);
            Factory::Insert(c.body->id, S.plotId, S.chest, "iron_ingot", 40);
            Factory::WaitTicks(3);
            gContraptionSpeed = [](uint64_t, uint32_t, int drive, int& milli) {
                RotationPartMsg m;
                const Plot* plot = nullptr;
                for (Planetoid* b : Planetoid::All()) if (b->plots && !b->contraption) if (const Plot* q = b->plots->byId(S.plotId)) plot = q;
                if (!plot || !RotationPlot_Describe(plot->parts[drive], drive, m)) return false;
                milli = S.milli * m.axisSign;
                return true;
            };
            Host_TestPutPlayerAt(c.world, S.bob.welcome.session, S.bob.welcome.session);
            NetClient_MachineAction(S.bob, c.body->netId, S.plotId, S.piston, kMachineActDrive, std::string(), 0, 0, 0);
        }
        c.waitingFor("bob's drive engaged on the host");
        if (Contraption_All().size() != 1) return false;
        c.eq("it is bob's piston", Contraption_All()[0].anchor, S.piston);
        S.milli = 750; // 1 unit a tick: the move lasts half a minute
        return true;
    });
    s.step("the host lifts the load; bob is sent the lift and its progress", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        c.waitingFor(TextFormat("the lift and progress (%d messages)", (int)S.bob.contraptionLog.size()));
        const MsgContraption* lift = Lift(S.bob);
        if (!lift || S.bob.contraptionLog.size() < 4) return false;
        c.check("the lift names the kiln and the chest and carries their plot", LiftIsRight(*lift));
        const MsgContraption& last = S.bob.contraptionLog.back();
        c.check("progress goes up at the shaft's rate", last.parts.empty() && !last.landed && last.rate == 750 && last.progress > lift->progress);
        c.check("the parts are off the host's plot", PlotOf(c)->parts[S.kiln].type == PartType::Count && PlotOf(c)->parts[S.chest].type == PartType::Count);
        NetClient_RequestPart(S.bob, *c.body, PlotOf(c), {}, PlotOf(c)->parts[S.piston], true, S.piston);
        return true;
    });
    s.step("bob cannot break off the drive while it holds the load", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        c.waitingFor("the host's refusal");
        if (S.bob.partsRefused == 0 && PlotOf(c)->parts[S.piston].type == PartType::Piston) return false;
        c.check("refused as blocked", (S.bob.partRefusedWhy & (1u << (unsigned)NetPartRefusal::Blocked)) != 0, TextFormat("why bits %u", (unsigned)S.bob.partRefusedWhy));
        c.check("the piston stays", PlotOf(c)->parts[S.piston].type == PartType::Piston);
        Connect(S.carol, "carol");
        return true;
    });
    s.step("carol joins mid-move and is sent the lifted body", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        if (!In(c, S.carol)) return false;
        c.waitingFor("carol's lift");
        const MsgContraption* lift = Lift(S.carol);
        if (!lift) return false;
        c.eq("carol's sync has no bad entry", S.carol.syncHashBad, 0);
        c.check("carol is sent the lift", LiftIsRight(*lift) && lift->progress > 0);
        c.check("still moving", !Contraption_All().empty() && Contraption_All()[0].state == kContraptionExtending);
        S.milli = 12750;
        return true;
    });
    s.step("the load lands with its items; both are told", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        c.waitingFor("the landing on both clients");
        auto landed = [](const NetClient& n) { return !n.contraptionLog.empty() && n.contraptionLog.back().landed; };
        if (!landed(S.bob) || !landed(S.carol)) return false;
        c.eq("landed two cells out", (double)S.bob.contraptionLog.back().progress, kPistonStroke);
        const Plot* p = PlotOf(c);
        c.eq("the kiln, same index", p->partAt({ 3, 2, 0 }), S.kiln);
        c.eq("the chest, same index", p->partAt({ 5, 2, 0 }), S.chest);
        c.eq("no part lost or doubled", p->partCount(), S.parts);
        Factory::Sync(c.world);
        Factory::View(c.body->id, S.plotId, S.chest);
        Factory::WaitTicks(3);
        c.eq("iron ingots in the chest", Count(Factory::View(c.body->id, S.plotId, S.chest).inSlots, "iron_ingot"), 40);
        NetClient_Disconnect(S.bob);
        NetClient_Disconnect(S.carol);
        Host_Stop();
        gContraptionSpeed = nullptr;
        return true;
    });
}
