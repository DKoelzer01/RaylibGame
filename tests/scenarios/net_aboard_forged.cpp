// net/aboard-forged (#5538): the host checks a joined player's "aboard" pose. The game hosts, one in-process client (not
// creative) joins and claims rides. Refused: a pose with no craft built, one 200 m from a cockpit that can't fly, and a
// velocity on it. A flight goes on through a respawn of the host's copy.
// Accepted: boarding that cockpit; a flight at 1800 m/s once it has guidance and an engine; and, after that flight ended,
// boarding again where it came down (the host still has the plot on its pad). Needs GameNetworkingSockets (else SKIP).
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "player.h"
#include "plots.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <memory>
#include <string>
#include <thread>

namespace {
constexpr int kPort = 27984;
struct State {
    NetClient cl;
    std::unique_ptr<Player> p;
    bool skip = false;
    DVec3 up{}, east{}, start{}; // body-local: the spawn's frame and feet
    Plot* plot = nullptr;
    Int3 cell{};
    int sent = 0;
    long long stepped = 0;
} S;

void RealTime() { // (as net/rider-pose: a socket client at most 60 frames a second)
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}

// `steps` steps, one a frame, aboard at from + east * (metres per step) (or on foot there), then 20 ticks, then `then`
// with the host's distance to the last pose (m).
template <class F>
void Ride(ScenarioDef& s, const char* name, double up, double east, double perStep, int steps, bool aboard, F then) {
    s.step(name, 60.0, [=](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.cl);
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        if (S.cl.state != NetClient::State::Joined || !b) { c.fail("the client lost the server or its body"); return true; }
        c.waitingFor("the steps to be sent and worked off");
        if (S.sent < steps) {
            const DVec3 at = S.start + S.up * up + S.east * (east + perStep * S.sent);
            S.p->position = b->toWorldD(at); S.p->velocity = {};
            c.world.camera.position = (S.p->position - c.world.renderOrigin).toFloat();
            if (aboard) NetClient_AboardStep(S.cl, c.world, *S.p, PlayerInput::None());
            else NetClient_Step(S.cl, c.world, *S.p, PlayerInput::None());
            ++S.sent; S.stepped = SimTick();
            return false;
        }
        if (SimTick() - S.stepped < 20) return false;
        uint64_t sb = 0; DVec3 sl{};
        if (!Host_PlayerLocal(c.world, S.cl.welcome.session, sb, sl)) { c.fail("the host has no player"); return true; }
        const DVec3 pose = S.start + S.up * up + S.east * (east + perStep * (steps - 1));
        then(c, (sl - pose).length() * b->scale);
        S.sent = 0;
        return true;
    });
}
}

SCENARIO("net/aboard-forged") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-aboard-forged.sav", "--port", std::to_string(kPort) };
    s.timeout = 150.0;
    s.realTime = true;
    s.step("join", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { Scenario_NotListening(c); S.skip = true; return true; }
        if (S.cl.state == NetClient::State::Idle) NetClient_Connect(S.cl, TextFormat("127.0.0.1:%d", kPort), "forger");
        RealTime(); NetClient_Update(S.cl);
        c.waitingFor("the client to join and get its state");
        if (S.cl.state != NetClient::State::Joined || !S.cl.haveOwn) return false;
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        if (!b) { c.fail("the client's body isn't here"); return true; }
        if (!b->plots) b->plots = std::make_unique<PlotSet>();
        S.p = std::make_unique<Player>();
        S.p->spawnOn(c.world, *b, b->dirToWorld(Vector3Normalize(S.cl.own.local.toFloat())));
        S.p->applyNetState(c.world, NetClient_FromMsg(S.cl.own));
        S.start = b->toLocalD(S.p->position);
        S.up = DVec3(Vector3Normalize(S.cl.own.local.toFloat()));
        const Vector3 u = S.up.toFloat(), pole = fabsf(u.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
        S.east = DVec3(Vector3Normalize(Vector3CrossProduct(pole, u)));
        return true;
    });
    Ride(s, "forged: no craft", 2.0, 200.0, 0.0, 5, true, [](ScenarioCtx& c, double off) {
        c.gt("no craft: the host refused the pose (m from it)", off, 150.0);
    });
    s.step("build a cockpit that can't fly", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        const DVec3 seat = S.start + S.up * 2.0;
        S.plot = b ? b->plots->plotFor(seat.toFloat(), 0.0f, true) : nullptr;
        if (!S.plot) { c.fail("no plot"); return true; }
        const Vector3 at = S.plot->toPlot(seat);
        S.cell = { (int)floorf(at.x / kCellSize) - 1, (int)floorf(at.y / kCellSize) - 1, (int)floorf(at.z / kCellSize) - 1 };
        c.check("the cockpit is built", S.plot->place(Part{ PartType::Cockpit, S.cell, 0, 0 }) >= 0);
        return true;
    });
    Ride(s, "legitimate boarding", 2.0, 0.0, 0.0, 5, true, [](ScenarioCtx& c, double off) {
        c.lt("boarding the cockpit is accepted (m)", off, 0.05);
    });
    Ride(s, "forged: beyond a grounded craft", 2.0, 200.0, 0.0, 5, true, [](ScenarioCtx& c, double off) {
        c.gt("a craft that can't fly: a far pose is refused (m from it)", off, 150.0);
    });
    s.step("forged: a velocity on a grounded craft", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.cl);
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        if (S.cl.state != NetClient::State::Joined || !b) { c.fail("the client lost the server or its body"); return true; }
        c.waitingFor("the steps to be sent and worked off");
        const DVec3 seat = S.start + S.up * 2.0;
        if (S.sent < 40) { // 5 aboard, then on foot (the first of those carries the exit pose): 300 m/s up on all
            S.p->position = b->toWorldD(seat); S.p->velocity = b->dirToWorld((S.up * 300.0).toFloat());
            c.world.camera.position = (S.p->position - c.world.renderOrigin).toFloat();
            if (S.sent < 5) NetClient_AboardStep(S.cl, c.world, *S.p, PlayerInput::None());
            else NetClient_Step(S.cl, c.world, *S.p, PlayerInput::None());
            ++S.sent; S.stepped = SimTick();
            return false;
        }
        if (SimTick() - S.stepped < 20) return false;
        uint64_t sb = 0; DVec3 sl{};
        if (!Host_PlayerLocal(c.world, S.cl.welcome.session, sb, sl)) { c.fail("the host has no player"); return true; }
        c.lt("a forged velocity doesn't launch the host's player (m from the seat)", (sl - seat).length() * b->scale, 20.0);
        S.sent = 0;
        return true;
    });
    s.step("give it guidance and an engine", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        c.check("the rocket is complete",
                S.plot->place(Part{ PartType::Guidance, { S.cell.x + 4, S.cell.y, S.cell.z }, 0, 0 }) >= 0 &&
                S.plot->place(Part{ PartType::RocketEngine, { S.cell.x - 4, S.cell.y, S.cell.z }, 0, 0 }) >= 0);
        return true;
    });
    Ride(s, "board the rocket", 2.0, 0.0, 0.0, 5, true, [](ScenarioCtx& c, double off) {
        c.lt("boarding the rocket is accepted (m)", off, 0.05);
    });
    Ride(s, "a fast flight", 6.0, 0.0, 30.0, 20, true, [](ScenarioCtx& c, double off) {
        c.lt("30 m a step (1800 m/s), 570 m from the pad, is accepted (m)", off, 0.05);
    });
    s.step("the host's copy respawns mid-flight", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        c.check("respawned", Host_TestRespawn(c.world, S.cl.welcome.session));
        return true;
    });
    Ride(s, "the flight goes on", 6.0, 570.0, 0.0, 5, true, [](ScenarioCtx& c, double off) {
        c.lt("after a host respawn the flight's pose is still accepted (m)", off, 0.05);
    });
    Ride(s, "the ride ends there", 6.0, 570.0, 0.0, 3, false, [](ScenarioCtx&, double) {});
    Ride(s, "board again where it came down", 6.0, 572.0, 0.0, 5, true, [](ScenarioCtx& c, double off) {
        if (S.skip) return;
        c.lt("boarding the landed rocket is accepted (m)", off, 0.05);
        NetClient_Disconnect(S.cl);
    });
}
