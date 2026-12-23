// net/reparent (#3701): the client's reconcile across a change of body and across a ride, and the prediction-off fallback.
// The game hosts (--host, needs a GameNetworkingSockets build; without one the scenario notes SKIP and passes) and one
// in-process client, "walker", joins. The host's answers that set up a case are written into the client by hand (own +
// haveOwn), so no case depends on timing. Checked:
// (1) a step recorded on another body than the host names is no correction when both mean the same place;
// (2) a correction replayed over a ride's steps poses them (no walking), so the player ends at the exit spot;
// (3) correction after correction switches prediction off; the player then follows the host, with no corrections, and
// (4) prediction comes back.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "commandline.h"
#include "player.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>
#include <memory>
#include <thread>

namespace {
constexpr int kPort = 28037; // (#3701)
void RealTime() { // at most one frame per 1/60 s of wall time (net/rider-pose)
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
struct State {
    NetClient cl;
    std::unique_ptr<Player> p;
    bool skip = false;
    int n = 0, corrections = 0;
    Vector3 up{}, east{};  // body-local
    DVec3 start{}, spot{}; // body-local
    uint32_t rideTick = 0;
} S;

Planetoid* Body() { return Planetoid::findNet(S.cl.own.body); }
void Step(ScenarioCtx& c, bool walk) {
    PlayerInput in;
    if (walk) { in.hold(Act::Forward); S.p->forward = Body()->dirToWorld(S.east); }
    NetClient_Step(S.cl, c.world, *S.p, in);
}
// The host's answer to step `tick`, by hand: at `local` on the body it last named.
void Answer(uint32_t tick, DVec3 local) { S.cl.own.ackInput = tick; S.cl.own.local = local; S.cl.haveOwn = true; }
// One frame of a joined client: false once the case is over (skipped, or the link lost).
bool Pump(ScenarioCtx& c) {
    RealTime(); NetClient_Update(S.cl);
    if (S.cl.state == NetClient::State::Joined && Body()) return true;
    c.fail("the client lost the server");
    return false;
}
double HostGap(ScenarioCtx& c) { // m: the host's copy against the client's player
    uint64_t sb = 0; DVec3 sl{};
    Planetoid* b = Body();
    if (!Host_PlayerLocal(c.world, S.cl.welcome.session, sb, sl) || sb != b->netId) return 1e9;
    return (sl - b->toLocalD(S.p->position)).length() * b->scale;
}
}

SCENARIO("net/reparent") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-reparent.sav", "--port", std::to_string(kPort) };
    s.timeout = 150.0;
    s.realTime = true; // (#1972) the join is over real sockets
    s.step("join as walker", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (#3435: a skip without GNS, a failure with it)
            Scenario_NotListening(c);
            S.skip = true; return true;
        }
        if (S.cl.state == NetClient::State::Idle) NetClient_Connect(S.cl, TextFormat("127.0.0.1:%d", kPort), "walker");
        RealTime(); NetClient_Update(S.cl);
        c.waitingFor("the client to join and get its state");
        if (S.cl.state != NetClient::State::Joined || !S.cl.haveOwn) return false;
        Planetoid* b = Body();
        if (!b) { c.fail("the client's body isn't here"); return true; }
        S.p = std::make_unique<Player>();
        S.p->spawnOn(c.world, *b, b->dirToWorld(Vector3Normalize(S.cl.own.local.toFloat())));
        S.p->applyNetState(c.world, NetClient_FromMsg(S.cl.own));
        S.up = Vector3Normalize(S.cl.own.local.toFloat());
        const Vector3 pole = fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
        S.east = Vector3Normalize(Vector3CrossProduct(pole, S.up));
        return true;
    });
    s.step("stand 1 s", 30.0, [](ScenarioCtx& c) {
        if (S.skip || !Pump(c)) return true;
        Step(c, false);
        return ++S.n >= 60;
    });
    s.step("a change of body is no correction", 20.0, [](ScenarioCtx& c) {
        if (S.skip || !Pump(c)) return true;
        Planetoid* b = Body();
        Planetoid* other = nullptr;
        for (Planetoid* q : Planetoid::All()) if (q->netId != b->netId) { other = q; break; }
        if (!other) { c.fail("no second body to record a step on"); return true; }
        S.p->nearest = other; // the step is recorded on the body the player was nearest to before it
        Step(c, false);
        S.corrections = S.cl.corrections;
        Answer(S.cl.history.back().tick, b->toLocalD(S.p->position)); // ...and the host names the real one
        Step(c, false);
        c.lt("prediction error across the two bodies (m)", S.cl.lastError, 0.05);
        c.lt("corrections across the two bodies", S.cl.corrections - S.corrections, 0.5);
        S.start = b->toLocalD(S.p->position);
        S.n = 0;
        return true;
    });
    s.step("a ride, then a correction replayed over it", 30.0, [](ScenarioCtx& c) {
        if (S.skip || !Pump(c)) return true;
        Planetoid* b = Body();
        if (S.n < 60) { // 1 s at 10 m/s east, 5 m up
            const DVec3 feet = S.start + S.up * 5.0 + S.east * (10.0 * (double)S.n / 60.0);
            S.p->position = b->toWorldD(feet);
            S.p->velocity = b->dirToWorld(S.east * 10.0f);
            NetClient_AboardStep(S.cl, c.world, *S.p, PlayerInput::None());
            if (S.n == 0) S.rideTick = S.cl.history.back().tick;
            ++S.n;
            return false;
        }
        const DVec3 seat = S.cl.history.back().local;
        S.p->position = b->toWorldD(seat); S.p->velocity = {};
        Step(c, false); // the exit
        S.spot = S.cl.history.back().local;
        c.note(TextFormat("exit step: moved %.3f m from the seat, grounded %d", (S.spot - seat).length() * b->scale, (int)S.p->grounded));
        S.corrections = S.cl.corrections;
        Answer(S.rideTick, S.start + S.up * 6.0); // the host has the ride's first step 1 m higher
        Step(c, false);
        c.note(TextFormat("after the correction: %.3f m from the exit, %.3f m from the seat, %.3f m from the ride's start",
                          (b->toLocalD(S.p->position) - S.spot).length() * b->scale, (b->toLocalD(S.p->position) - seat).length() * b->scale,
                          (b->toLocalD(S.p->position) - S.start).length() * b->scale));
        c.gt("the host's answer was a correction", S.cl.corrections - S.corrections, 0.5);
        c.lt("after the replay the player is at the exit spot, not walked from the boarding point (m)",
             (b->toLocalD(S.p->position) - S.spot).length() * b->scale, 0.5);
        S.n = 0;
        return true;
    });
    s.step("land, 3 s", 30.0, [](ScenarioCtx& c) {
        if (S.skip || !Pump(c)) return true;
        Step(c, false);
        return ++S.n >= 180;
    });
    s.step("correction after correction: prediction off", 20.0, [](ScenarioCtx& c) {
        if (S.skip || !Pump(c)) return true;
        c.check("prediction is on before", S.cl.fallbacks == 0);
        for (int i = 0; i < kFallbackCorrections; ++i) {
            const NetPredicted& h = S.cl.history.back();
            Answer(h.tick, h.local + S.up * 0.2);
            Step(c, false);
        }
        c.check("prediction was switched off", S.cl.fallbacks == 1 && S.cl.followUntil > GetTime()); // wall-clock: the hold time is the client's
        S.corrections = S.cl.corrections;
        S.start = Body()->toLocalD(S.p->position);
        S.n = 0;
        return true;
    });
    s.step("prediction off: walk 2 s, stop", 30.0, [](ScenarioCtx& c) {
        if (S.skip || !Pump(c)) return true;
        Step(c, S.n < 120);
        if (++S.n < 180) return false;
        Planetoid* b = Body();
        uint64_t sb = 0; DVec3 sl{};
        Host_PlayerLocal(c.world, S.cl.welcome.session, sb, sl);
        const DVec3 me = b->toLocalD(S.p->position);
        c.note(TextFormat("off: own-host %.3f m, me-own %.3f m, me-host %.3f m; own ack %u, client tick %u, exit tick %u, own states %d",
                          (S.cl.own.local - sl).length(), (me - S.cl.own.local).length(), (me - sl).length(), S.cl.own.ackInput, S.cl.tick, S.cl.exitTick, S.cl.states));
        c.check("prediction still off", GetTime() < S.cl.followUntil); // wall-clock: the hold time is the client's
        c.gt("the player followed the host's walk (m)", (b->toLocalD(S.p->position) - S.start).length() * b->scale, 3.0);
        c.lt("host against client, at rest (m)", HostGap(c), 0.2);
        c.lt("corrections while off", S.cl.corrections - S.corrections, 0.5);
        S.cl.followUntil = -1.0; // (the hold time's end, without waiting for it)
        S.n = 0;
        return true;
    });
    s.step("prediction back: walk 1 s, stop", 30.0, [](ScenarioCtx& c) {
        if (S.skip || !Pump(c)) return true;
        Step(c, S.n < 60);
        if (++S.n < 120) return false;
        c.lt("host against client (m)", HostGap(c), 0.2);
        c.lt("corrections after prediction came back", S.cl.corrections - S.corrections, 3.0);
        c.check("not switched off again", S.cl.fallbacks == 1);
        NetClient_Disconnect(S.cl);
        return true;
    });
}
