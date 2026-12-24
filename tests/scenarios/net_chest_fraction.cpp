// net/chest-fraction (#1324): a joined player puts 2.5 dirt into a chest slot; the host takes exactly that from his inventory
// and the chest's view carries the fraction back to him.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "hostserver.h"
#include "machineact.h"
#include "netclient.h"
#include "net.h"
#include "playerrecord.h"
#include "plots.h"
#include "teamquests.h"
#include "world.h"
#include "terraintool.h"
#include <raymath.h>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time (as net/late-join-lag: a client polled thousands of times a second floods).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client, not a deadline
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27995;
struct State {
    NetClient bob;
    uint64_t bodyNet = 0;
    uint32_t plotId = 0;
    int chest = -1;
    double t0 = 0.0;
    bool skip = false;
    bool sent = false;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void UpdateAll() { RealTime(); for (NetClient* n : { &S.bob }) if (n->state != NetClient::State::Idle) NetClient_Update(*n); }
}

SCENARIO("net/chest-fraction") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-chest-fraction.sav", "--port", std::to_string(kPort) };
    s.timeout = 120.0;
    s.realTime = true;
    s.step("bob joins; a chest by him on the host", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) {
            Scenario_NotListening(c);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            Teams_CreateSolo(PlayerId_FromName("bob"), "bob");
            const std::string addr = TextFormat("127.0.0.1:%d", kPort);
            NetClient_Connect(S.bob, addr.c_str(), "bob");
            S.t0 = c.clock;
        }
        UpdateAll();
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (!(Joined(S.bob))) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        Host_TestPutPlayerAt(c.world, S.bob.welcome.session, S.bob.welcome.session);
        uint64_t body = 0; DVec3 local;
        if (!c.check("bob is in the world on the host", Host_PlayerLocal(c.world, S.bob.welcome.session, body, local))) return true;
        Planetoid* b = Planetoid::findNet(body);
        if (!c.check("on the scenario's body", b == c.body)) return true;
        S.bodyNet = body;
        terrainTool.creative = true;
        const Vector3 up = Vector3Normalize(local.toFloat());
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(up, Vector3Length(local.toFloat())), Vector3Scale(east, 3.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(ground, 0.0f, true);
        if (!c.check("chest placed", BuildTool_Place(*c.body, *plot, { PartType::Chest, { 0, 0, 0 }, 0 }, false))) return true;
        S.plotId = plot->id;
        S.chest = plot->partAt({ 0, 0, 0 });
        Factory::Sync(c.world);
        Factory::WaitTicks(3); // the sim takes the layout only on granted ticks
        gFactoryDeliver(S.bob.welcome.session, "dirt", 2.5, 0.0f, std::string(), -1); // the host gives him 2.5 dirt
        S.sent = false;
        S.t0 = 0.0;
        return true;
    });
    s.step("his 2.5 dirt goes into slot 3, and the view says so", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!S.sent) {
            if (c.t - S.t0 < 0.5) return false;
            Host_TestPutPlayerAt(c.world, S.bob.welcome.session, S.bob.welcome.session);
            NetClient_MachineAction(S.bob, S.bodyNet, S.plotId, S.chest, 8, "dirt", 2, 3, 0, {}, 50);
            NetClient_MachineAction(S.bob, S.bodyNet, S.plotId, S.chest, 6, std::string(), 0, 0, 0); // watch it
            S.sent = true;
            S.t0 = c.t;
            return false;
        }
        const MachineView& v = S.bob.lastMachineView.view;
        c.waitingFor("the chest's view to show the dirt");
        if (v.inSlots.size() <= 3 || v.inSlots[3].first != "dirt") {
            if (c.t - S.t0 > 5.0) c.fail("no dirt in the chest's view after 5 s");
            return false;
        }
        c.eq("whole dirt in the slot", v.inSlots[3].second, 2);
        c.eq("hundredths in the slot", v.inCenti.size() > 3 ? v.inCenti[3] : -1, 50);
        c.eq("dirt left on the host", Host_ItemCount(S.bob.welcome.session, "dirt"), 0);
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
