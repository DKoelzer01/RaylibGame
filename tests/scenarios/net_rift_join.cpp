// net/rift-join (#3859): does a rift end the host builds reach a player who had ALREADY joined? The game hosts (--host;
// needs a GameNetworkingSockets build). bob joins; then the host flies to the rift end, whose arch is built round its
// player. bob's part edits are read for that plot. carol joins afterwards as the control: her join snapshot lists plots.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "plots.h"
#include "player.h"
#include "structures.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <string>
#include <thread>

namespace {
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27991;
struct State {
    NetClient bob, carol;
    Vector3 at{}, start{};
    bool skip = false;
    uint32_t plot = 0;
    int parts = 0;
    double t0 = -1.0;
} S;
void UpdateAll() { RealTime(); for (NetClient* n : { &S.bob, &S.carol }) if (n->state != NetClient::State::Idle) NetClient_Update(*n); }
const Plot* RiftPlot(const ScenarioCtx& c) {
    if (c.body->plots)
        for (const auto& p : c.body->plots->plots)
            if (Vector3Distance(p->origin.toFloat(), S.at) < 8.0f) return p.get();
    return nullptr;
}
Vector3 Beside(const ScenarioCtx& c, float metres, float height) {
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Normalize(S.at), { 0, 1, 0 }));
    const Vector3 d = Vector3Normalize(Vector3Add(S.at, Vector3Scale(side, metres)));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + height);
}
}

SCENARIO("net/rift-join") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--host", "saves/scenario-net-rift-join.sav", "--port", std::to_string(kPort) };
    s.timeout = 600.0;
    s.realTime = true;

    s.step("bob joins before the rift is built", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { Scenario_NotListening(c); S.skip = true; return true; }
        if (S.bob.state == NetClient::State::Idle) {
            S.bob.keepPlotLog = true;
            NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
        }
        UpdateAll();
        c.waitingFor(TextFormat("bob %s, syncing %d", NetClient_StateName(S.bob.state), S.bob.syncing ? 1 : 0));
        if (S.bob.state != NetClient::State::Joined || S.bob.syncing) return false;
        if (!c.check("Terra has a rift end", Structures_TestRiftEnd(*c.body, 0, S.at, S.start))) { S.skip = true; return true; }
        c.check("no rift plot on the host when bob joined", RiftPlot(c) == nullptr);
        return true;
    });
    s.step("the host goes to the rift end: the arch is built", 300.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        static bool put = false;
        if (!put) { // on foot by it, as world/rift-repair: sites are built round a player on foot
            put = true;
            player.flyMode = false;
            player.placeAt(c.world, *c.body, c.body->toWorld(Beside(c, 6.0f, 1.0f)));
        }
        const Plot* p = RiftPlot(c);
        c.waitingFor(TextFormat("the rift plot (%s, %d jobs, skip '%s')", p ? "there" : "not there", Structures_JobsPending(), Structures_LastSkip()));
        if (!p || p->partCount() == 0 || Structures_JobsPending() > 0 || !WorldIdle()) { S.t0 = -1.0; return false; }
        S.plot = p->id;
        S.parts = p->partCount();
        if (S.t0 < 0.0) S.t0 = c.t;
        return c.t - S.t0 > 10.0; // time for anything the host sends
    });
    s.step("what bob got; carol joins late", 120.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (S.carol.state == NetClient::State::Idle) NetClient_Connect(S.carol, TextFormat("127.0.0.1:%d", kPort), "carol");
        UpdateAll();
        c.waitingFor("carol's join snapshot");
        if (S.carol.state != NetClient::State::Joined || S.carol.syncing) return false;
        int edits = 0, made = 0;
        for (const MsgPlotEdit& e : S.bob.plotLog)
            if (e.plot == S.plot) { if (e.op == NetPartOp::NewPlot) ++made; else if (e.op == NetPartOp::Place) ++edits; }
        c.note(TextFormat("host's rift plot %u: %d parts; bob (joined before) got %d NewPlot, %d Place of it, %d plot edits in all",
                          S.plot, S.parts, made, edits, (int)S.bob.plotLog.size()));
        c.check("bob, joined before, was told of the rift plot", made > 0 && edits >= S.parts);
        bool listed = false;
        for (const NetSyncEntry& e : S.carol.syncIndex) listed = listed || (e.kind == NetSyncKind::Plots && e.body == c.body->netId);
        c.check("carol, joining after, has the body's plots in her snapshot", listed);
        NetClient_Disconnect(S.bob);
        NetClient_Disconnect(S.carol);
        return true;
    });
}
