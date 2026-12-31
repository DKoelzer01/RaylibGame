// net/remote-crank (#1311): a joined player turns a hand crank (MachineAction 21) and reads the shaft it drives. The game
// hosts (--host; needs a GameNetworkingSockets build, else one SKIP check passes); bob joins and stands by a crank and a
// shaft on the host. He watches the shaft (6) and gets it stopped; while he keeps cranking, the host's shaft turns and his
// view says so, and MachineStates carries the shaft's speed (what turns his models) until it stops, again after a rejoin,
// as is an anvil's piece with nothing turning.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "hostserver.h"
#include "machineact.h"
#include "netclient.h"
#include "net.h"
#include "plots.h"
#include "rotationplot.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time (as net/alt-recipe).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client, not a deadline
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27986;
struct State {
    NetClient bob;
    NetClient carol; // stays by the plot while bob is away, so the host keeps turning it and publishing its speeds
    uint64_t bodyNet = 0;
    uint32_t plotId = 0;
    int crank = -1, shaft = -1, wheel = -1, anvil = -1;
    double t0 = 0.0, sent = 0.0;
    bool skip = false;
    bool heard = false;   // bob got the shaft's speed in MachineStates
} S;
// The shaft's signed tenths of RPM in the last MachineStates that carried speeds; false when that message is another's.
bool ShaftSpeed(int& tenths) {
    const MsgMachineStates& m = S.bob.lastMachineStates;
    if (!m.hasSpeeds || m.plot != S.plotId) return false;
    tenths = 0;
    for (const auto& [part, v] : m.speeds) if (part == S.shaft) tenths = v;
    return true;
}
bool WheelHeard() { // bob's last speeds for the plot have the wheel turning
    const MsgMachineStates& m = S.bob.lastMachineStates;
    if (!m.hasSpeeds || m.plot != S.plotId) return false;
    for (const auto& [part, v] : m.speeds) if (part == S.wheel) return v != 0;
    return false;
}
bool AnvilHeard() { // bob's last message for the plot shows the piece on the anvil
    const MsgMachineStates& m = S.bob.lastMachineStates;
    if (m.plot != S.plotId) return false;
    for (const auto& [part, item] : m.anvils) if (part == S.anvil) return true;
    return false;
}
void Update() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
void Send(int part, int action) { NetClient_MachineAction(S.bob, S.bodyNet, S.plotId, part, action, std::string(), 0, 0, 0); }
}

SCENARIO("net/remote-crank") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-remote-crank.sav", "--port", std::to_string(kPort) };
    s.timeout = 180.0;
    s.realTime = true; // (#1972) joins over real sockets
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
        Update();
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (S.bob.state != NetClient::State::Joined) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        return true;
    });
    s.step("a crank and a shaft by him on the host; he watches the shaft", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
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
        const uint8_t alongX = (uint8_t)RotationPlot_OrientFor({ 1, 0, 0 });
        const bool placed = BuildTool_Place(*c.body, *plot, { PartType::HandCrank, { 0, 0, 0 }, alongX }, false)
            && BuildTool_Place(*c.body, *plot, { PartType::Shaft, { 1, 0, 0 }, alongX }, false)
            && BuildTool_Place(*c.body, *plot, { PartType::WaterWheel, { 0, 0, 4 }, alongX }, false); // a net of its own
        if (!c.check("crank and shaft placed", placed)) return true;
        S.plotId = plot->id;
        S.crank = plot->partAt({ 0, 0, 0 });
        S.shaft = plot->partAt({ 1, 0, 0 });
        S.wheel = (int)plot->parts.size() - 1; // the last placed
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Host_TestPutPlayerAt(c.world, S.bob.welcome.session, S.bob.welcome.session);
        Send(S.shaft, 6);
        S.t0 = c.t;
        return true;
    });
    s.step("the shaft he watches stands still", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        const MsgMachineView& v = S.bob.lastMachineView;
        c.waitingFor("the shaft's view");
        if (!(v.view.valid && v.part == S.shaft)) {
            if (c.t - S.t0 > 5.0) c.fail("no view of the shaft after 5 s");
            return false;
        }
        c.check("a rotation line, not turning", v.view.rotation && v.view.rpm == 0.0f, TextFormat("rpm %.1f %s", v.view.rpm, v.view.rotStatus));
        S.t0 = c.t;
        return true;
    });
    s.step("he cranks: the host's shaft turns and his view says so", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        if (GetTime() - S.sent >= kCrankSendEvery) { // wall-clock: the client's send rate
            Host_TestPutPlayerAt(c.world, S.bob.welcome.session, S.bob.welcome.session);
            Send(S.crank, kMachineActCrank);
            S.sent = GetTime(); // wall-clock: the send rate's last send
        }
        const float host = Factory::RotationAt(c.body->id, S.plotId, S.shaft).rpm;
        const MsgMachineView& v = S.bob.lastMachineView;
        int tenths = 0;
        if (ShaftSpeed(tenths) && tenths != 0) S.heard = true;
        c.waitingFor(TextFormat("host shaft %.1f rpm, bob's view %.1f, speeds %s", host, v.view.rpm, S.heard ? "heard" : "not heard"));
        if (!(host != 0.0f && v.part == S.shaft && v.view.rpm > 0.0f && S.heard)) {
            if (c.t - S.t0 > 10.0) c.fail(TextFormat("no turning after 10 s (host %.1f, view %.1f)", host, v.view.rpm));
            return false;
        }
        c.check("the view's status", std::string(v.view.rotStatus) == "Running", v.view.rotStatus);
        S.t0 = c.t;
        return true;
    });
    s.step("he lets go: bob hears the shaft stop", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        int tenths = 0;
        c.waitingFor("a stopped shaft in MachineStates");
        if (!(ShaftSpeed(tenths) && tenths == 0)) {
            if (c.t - S.t0 > 10.0) c.fail("no stop after 10 s");
            return false;
        }
        S.t0 = c.t;
        return true;
    });
    // A wheel with its speed set from the host turns at exactly that until told otherwise: nothing changes while he is away.
    s.step("a steadily turning wheel: bob hears it", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        if (S.carol.state == NetClient::State::Idle) NetClient_Connect(S.carol, TextFormat("127.0.0.1:%d", kPort), "carol");
        NetClient_Update(S.carol);
        if (S.carol.state != NetClient::State::Joined) {
            c.waitingFor(TextFormat("carol %s", NetClient_StateName(S.carol.state)));
            if (c.t - S.t0 > 30.0) c.fail("carol not joined after 30 s");
            return false;
        }
        if (!WheelHeard()) {
            Factory::SetSourceRpm(c.body->id, S.plotId, S.wheel, 16);
            c.waitingFor("the wheel's speed");
            if (c.t - S.t0 > 30.0) c.fail("no wheel speed after 30 s");
            return false;
        }
        NetClient_Disconnect(S.bob);
        S.bob = NetClient{};
        S.t0 = c.clock;
        return true;
    });
    s.step("he rejoins: the host tells him its speed again", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime();
        NetClient_Update(S.carol);
        if (c.clock - S.t0 < 1.0) { c.waitingFor("bob away"); return false; }
        if (S.bob.state == NetClient::State::Idle) NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
        NetClient_Update(S.bob);
        c.waitingFor(TextFormat("bob %s, the wheel's speed", NetClient_StateName(S.bob.state)));
        if (!(S.bob.state == NetClient::State::Joined && WheelHeard())) {
            if (c.clock - S.t0 > 30.0) c.fail(TextFormat("no wheel speed after the rejoin (bob %s)", NetClient_StateName(S.bob.state)));
            return false;
        }
        S.t0 = c.clock;
        return true;
    });
    // Nothing turns now and the anvil's piece lies still: no list changes while he is away, so only a forgotten record resends it.
    s.step("an anvil with a piece on it, nothing turning: bob hears it", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime();
        NetClient_Update(S.carol);
        NetClient_Update(S.bob);
        if (S.anvil < 0) {
            Factory::SetSourceRpm(c.body->id, S.plotId, S.wheel, 0);
            Plot* plot = c.body->plots->plots.front().get();
            if (!c.check("anvil placed", BuildTool_Place(*c.body, *plot, { PartType::Anvil, { 4, 0, 4 }, 0, 0 }, false))) return true;
            S.anvil = plot->partAt({ 4, 0, 4 });
            Factory::Sync(c.world);
            Factory::WaitTicks(3);
            Factory::SetPick(c.body->id, S.plotId, S.anvil, "iron_hammer_head");
            Factory::Insert(c.body->id, S.plotId, S.anvil, "iron_ingot", 1);
            S.t0 = c.clock;
        }
        c.waitingFor("the anvil's piece, no wheel speed");
        if (!(AnvilHeard() && !WheelHeard())) {
            if (c.clock - S.t0 > 30.0) c.fail("no anvil piece after 30 s");
            return false;
        }
        NetClient_Disconnect(S.bob);
        S.bob = NetClient{};
        S.t0 = c.clock;
        return true;
    });
    s.step("he rejoins: the host tells him the anvil's piece again", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime();
        NetClient_Update(S.carol);
        if (c.clock - S.t0 < 1.0) { c.waitingFor("bob away"); return false; }
        if (S.bob.state == NetClient::State::Idle) NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
        NetClient_Update(S.bob);
        c.waitingFor(TextFormat("bob %s, the anvil's piece", NetClient_StateName(S.bob.state)));
        if (!(S.bob.state == NetClient::State::Joined && AnvilHeard())) {
            if (c.clock - S.t0 > 20.0) c.fail(TextFormat("no anvil piece after the rejoin (bob %s)", NetClient_StateName(S.bob.state)));
            return false;
        }
        NetClient_Disconnect(S.bob);
        NetClient_Disconnect(S.carol);
        return true;
    });
}
