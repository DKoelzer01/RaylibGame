// net/rider-pose (#3701): a rider (not creative) rides a craft and the host's copy of it rides too; when the ride ends the
// exit does not snap back to where the player boarded. The host stepped a remote from the spot it boarded at (the seat
// pose only ever reached it as a creative flyer's, #1922), so every state after the ride pulled the client back by the
// ride's length. Now each aboard step carries the seat pose flagged aboard (NetClient_AboardStep) and the host takes it
// (hostserver's RiderPoseTo), and the first on-foot step after the ride carries the exit spot's pose (NetClient_Step's
// aboardLast).
//
// The game hosts (--host, needs a GameNetworkingSockets build; without one the scenario notes SKIP and passes) and one
// in-process client, "rider", joins and is left alone: no /gamemode, so the ride is only ever a rider's. The craft is
// simulated here: 120 ticks at 10 m/s east, 5 m up, then 30 ticks of no steps at all, then the exit on foot. Checked:
// (1) the host's copy is at the client's during the ride and across the rest gap (a gap: the host refreshes its rest
// pose after the last one and applies it again, #844), (2) it followed the ride, (3) the client was barely corrected,
// (4) the exit spot carried the first on-foot step's pose, and (5) the host's copy stays there: no snap-back.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "commandline.h"
#include "player.h"
#include "plots.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <memory>
#include <string>
#include <thread>

namespace {
constexpr int kPort = 27969; // (#3701) 27953-27968 are taken by the other net scenarios
constexpr int kPortRot = 27982; // (#3701) 27972 is net/craft-chests'
// A frame at most every 1/60 s of wall time: scenarios step a fixed 1/60 s a frame as fast as the machine goes (thousands
// a second headless), and a client sending an input a frame that fast is a flood the server kicks. A game is real time.
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
struct State {
    NetClient cl;
    std::unique_ptr<Player> p;
    long long stepped = 0;
    int correctionsAtStart = 0;
    bool skip = false;
    Plot* craft = nullptr;                // (#5538) on its pad in the host's world
    Vector3 up{}, east{};                 // body-local
    DVec3 start{};                        // body-local: the spawn's feet (where the ride starts)
    int ride = 0, exitN = 0;              // steps sent so far: the ride's, the exit's (one a frame, as a game does)
    DVec3 spot{};                         // body-local: where the rider steps off
    double spin0 = 0.0;
} S;
}

static void BuildRide(ScenarioDef& s, bool rotFrame) {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    if (rotFrame) { s.lod = 1.5; s.env = { { "RAYLIBGAME_FRAMES", "1" } }; } // (#3701) net/frames-walk's setup
    s.args = { "--host", rotFrame ? "saves/scenario-net-rider-pose-rotframe.sav" : "saves/scenario-net-rider-pose.sav", "--port", std::to_string(rotFrame ? kPortRot : kPort) };
    s.timeout = 120.0;
    s.realTime = true; // (#1972) the join is over real sockets
    s.step("join as rider", 40.0, [rotFrame](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (#3435: a skip without GNS, a failure with it)
            Scenario_NotListening(c);
            S.skip = true; return true;
        }
        if (S.cl.state == NetClient::State::Idle) NetClient_Connect(S.cl, TextFormat("127.0.0.1:%d", rotFrame ? kPortRot : kPort), "rider");
        RealTime(); NetClient_Update(S.cl);
        c.waitingFor("the client to join and get its state");
        if (S.cl.state != NetClient::State::Joined || !S.cl.haveOwn) return false;
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        if (!b) { c.fail("the client's body isn't here"); return true; }
        S.p = std::make_unique<Player>();
        S.p->spawnOn(c.world, *b, b->dirToWorld(Vector3Normalize(S.cl.own.local.toFloat())));
        S.p->applyNetState(c.world, NetClient_FromMsg(S.cl.own));
        if (rotFrame) { // (#3701) 5 m/s of surface speed at its radius, about Y (net/frames-walk)
            const double wDeg = 5.0 / (2.0 * 3.141592653589793 * (double)b->radius) * 360.0;
            b->spin = { 0.0f, (float)wDeg, 0.0f };
            S.spin0 = b->spinAngle[1]; // Planetoid::spinAngle is double[3], degrees
            c.note(TextFormat("the body spins at %.3f deg/s about Y (5 m/s at r %.0f m)", wDeg, b->radius));
        }
        // (no Host_SetCreative: a rider is not creative, that is what this scenario is about)
        S.up = Vector3Normalize(S.cl.own.local.toFloat());
        const Vector3 pole = fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
        S.east = Vector3Normalize(Vector3CrossProduct(pole, S.up));
        S.start = b->toLocalD(S.p->position); // (the spawn's feet, body-local: the ride starts here)
        // (#5538) The host takes a rider's pose only from a craft it knows: a flyable one with its seat where the ride starts.
        const DVec3 seat = S.start + S.up * 5.0;
        if (!b->plots) b->plots = std::make_unique<PlotSet>();
        Plot* plot = b->plots->plotFor(seat.toFloat(), 0.0f, true);
        if (!plot) { c.fail("no plot for the craft"); return true; }
        const Vector3 at = plot->toPlot(seat);
        const Int3 o{ (int)floorf(at.x / kCellSize) - 1, (int)floorf(at.y / kCellSize) - 1, (int)floorf(at.z / kCellSize) - 1 };
        S.craft = plot;
        c.check("the craft is built", plot->place(Part{ PartType::Cockpit, o, 0, 0 }) >= 0 &&
                plot->place(Part{ PartType::Guidance, { o.x + 4, o.y, o.z }, 0, 0 }) >= 0 &&
                plot->place(Part{ PartType::RocketEngine, { o.x - 4, o.y, o.z }, 0, 0 }) >= 0);
        S.correctionsAtStart = S.cl.corrections;
        S.stepped = SimTick();
        return true;
    });
    s.step("the ride: 20 m east, 5 m up", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.cl);
        if (S.cl.state != NetClient::State::Joined) { c.fail("the client lost the server"); return true; }
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        if (!b) { c.fail("the client's body is gone"); return true; }
        // The ride the craft gives it: 120 ticks (2 s) at 10 m/s east and 5 m up, every one a rider's seat pose.
        c.waitingFor("120 ride steps, one a frame");
        if (S.ride >= 120) { S.stepped = SimTick(); return true; }
        const DVec3 feet = S.start + S.up * 5.0 + S.east * (10.0 * (double)S.ride / 60.0);
        c.world.camera.position = (b->toWorldD(feet) - c.world.renderOrigin).toFloat(); // (the rider's view: as a player's is)
        S.p->position = b->toWorldD(feet); // (the craft carries the player: main.cpp's player.position = ship.position)
        S.p->velocity = b->dirToWorld(S.east * 10.0f);
        NetClient_AboardStep(S.cl, c.world, *S.p, PlayerInput::None());
        ++S.ride;
        return false;
    });
    s.step("the end of the ride", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        c.waitingFor("the host to work the last ride steps off");
        RealTime(); NetClient_Update(S.cl);
        if (SimTick() - S.stepped < 10) return false;
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        uint64_t sb = 0; DVec3 sl{};
        const bool have = b && Host_PlayerLocal(c.world, S.cl.welcome.session, sb, sl);
        c.check("the host has the rider", have && sb == b->netId);
        if (!have) return true;
        const double off = (sl - S.cl.history.back().local).length() * b->scale;
        const double moved = (sl - S.start).length() * b->scale; // (body-local units times the body's scale are metres)
        c.lt("the host's rider is at the client's at the end of the ride (m)", off, 0.05);
        c.gt("the host's rider rode the craft (m from the ride's start; 20 m ridden)", moved, 18.0);
        c.lt("corrections during the ride", S.cl.corrections - S.correctionsAtStart, 0.5);
        // (#5538) The craft flew off: the exit below starts at rest in world space, and drifts back through the pad.
        for (int i = 0; i < (int)S.craft->parts.size(); ++i) S.craft->remove(i);
        return true;
    });
    s.step("the rest gap: 30 ticks, no steps", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        if (!b) { c.fail("the client's body is gone"); return true; }
        // 30 ticks of nothing: no step at all, only the client's own update, so the world runs them by. (#844) The host
        // refreshes its rest pose after the last one and puts the rider back on it after 6 ticks without a step, so the
        // planet's spin must not carry the host's copy off the pose the ride ended on.
        c.waitingFor("the gap's 30 ticks");
        if (SimTick() - S.stepped < 30) return false;
        RealTime(); NetClient_Update(S.cl);
        if (S.cl.state != NetClient::State::Joined) { c.fail("the client lost the server"); return true; }
        uint64_t sb = 0; DVec3 sl{};
        const DVec3 cl = S.cl.history.back().local; // (the last seat pose: no step since)
        const bool have = Host_PlayerLocal(c.world, S.cl.welcome.session, sb, sl);
        c.check("the host has the rider", have);
        if (have) c.lt("the host's rider is at the client's after the gap (m)", (sl - cl).length() * b->scale, 0.05);
        return true;
    });
    s.step("the exit: no snap-back", 60.0, [rotFrame](ScenarioCtx& c) {
        if (S.skip) return true;
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        if (!b) { c.fail("the client's body is gone"); return true; }
        RealTime(); NetClient_Update(S.cl);
        if (S.cl.state != NetClient::State::Joined) { c.fail("the client lost the server"); return true; }
        c.waitingFor("30 on-foot steps, one a frame, then 30 ticks to settle");
        if (S.exitN < 30) {
            if (S.exitN == 0) { S.spot = S.cl.history.back().local; S.p->position = b->toWorldD(S.spot); S.p->velocity = {}; } // (where the rider steps off: the last seat pose, carried by the planet's spin through the gap; at rest)
            NetClient_Step(S.cl, c.world, *S.p, PlayerInput::None()); // (the first one carries the exit spot's pose)
            if (S.exitN == 0) c.check("the exit spot rode the first on-foot step", S.cl.history.back().aboard);
            ++S.exitN; S.stepped = SimTick();
            return false;
        }
        if (SimTick() - S.stepped < 30) return false; // (the host works the steps off and the last state settles on the spot)
        const DVec3 spot = S.spot;
        uint64_t sb = 0; DVec3 sl{};
        const bool have = Host_PlayerLocal(c.world, S.cl.welcome.session, sb, sl);
        c.check("the host has the rider", have);
        if (have) {
            // (The rider walks on for 60 ticks after the first step, so the host's copy is where the client's prediction ended,
            // near the exit spot: not at the boarding point, 20 m back, which is what a snap-back would give.)
            c.lt("the host's rider is at the client's after the exit (m)", (sl - S.cl.history.back().local).length() * b->scale, 0.05);
            c.gt("the host's rider is not back at the boarding point (m; the exit spot is 20 m from it)", (sl - S.start).length() * b->scale, 10.0);
            c.lt("corrections over the whole ride (before #3701: one per state, the ride's length)", S.cl.corrections - S.correctionsAtStart, 0.5);
        }
        if (rotFrame) { // (#3701) the variant really spun
            c.check("the body spins about Y", b->spin.y > 0.0f);
            c.gt("the body turned during the ride (deg)", fabs(b->spinAngle[1] - S.spin0), 1e-6);
        }
        NetClient_Disconnect(S.cl);
        return true;
    });
}

SCENARIO("net/rider-pose") { BuildRide(s, false); }
SCENARIO("net/rider-pose-rotframe") { BuildRide(s, true); } // (#3701) the same ride, seat pose turning with the spinning body
