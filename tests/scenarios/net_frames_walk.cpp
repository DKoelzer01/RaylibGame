// net/frames-walk (#3701): a walker on a spinning body, predicted by the client and reconciled by the server, with
// RAYLIBGAME_FRAMES=1 (the body-frame physics path, #667) on both sides. Walking on a body that turns means the client's
// prediction happens in a frame that rotates under it: this measures how far that takes the prediction (#327) - the
// largest error the client sees while it walks - beside where the server's copy of the walker ends up.
//
// The game hosts (--host, needs a GameNetworkingSockets build; without one the scenario notes SKIP and passes) and one
// in-process client, "walker", joins on a planet world; its body is spun so its surface carries 5 m/s (deg/s about Y,
// from the radius), the walker walks forward for 5 s and the numbers are the client's prediction against the server's.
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
#include <string>
#include <thread>

namespace {
constexpr uint16_t kPort = 27968;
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
    double t0 = 0.0, tWalk = -1.0;
    Vector3 up{}, east{};                 // body-local
    DVec3 start{};                        // body-local: where the walk began (feet)
    int correctionsAtStart = 0;
    double worstError = 0.0;              // m: the largest prediction error the client saw while walking
    bool skip = false;
} S;
}

static void BuildWalk(ScenarioDef& s) {
    s.tags = { "multiplayer", "net" }; // (not "frames": the runner's frames step takes that tag, the net step takes "net")
    s.world = ScenarioWorld::Sandbox; // (the Planet world's erosion bake stalls the host past the socket timeout: the client is closed)
    s.lod = 1.5;
    s.env = { { "RAYLIBGAME_FRAMES", "1" } };
    s.args = { "--host", "saves/scenario-net-frames-walk.sav", "--port", std::to_string(kPort) };
    s.realTime = true; // (#1972) the join is over real sockets
    s.timeout = 180.0;
    s.step("join as walker", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (the harness has no SKIP verdict: one passing check, said plainly)
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.cl.state == NetClient::State::Idle) {
            NetClient_Connect(S.cl, TextFormat("127.0.0.1:%d", kPort), "walker");
            S.t0 = c.clock;
        }
        RealTime(); NetClient_Update(S.cl);
        c.waitingFor("the client to join and get its state");
        if (S.cl.state != NetClient::State::Joined || !S.cl.haveOwn) {
            if (c.clock - S.t0 > 30.0) c.fail(TextFormat("not joined after 30 s (state %d)", (int)S.cl.state));
            return false;
        }
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        if (!b) { c.fail("the client's body isn't here"); return true; }
        S.p = std::make_unique<Player>();
        S.p->spawnOn(c.world, *b, b->dirToWorld(Vector3Normalize(S.cl.own.local.toFloat())));
        S.p->applyNetState(c.world, NetClient_FromMsg(S.cl.own));
        // (#3701) the body turns under the walker: 5 m/s of surface speed at its radius, about Y.
        const double wDeg = 5.0 / (2.0 * 3.141592653589793 * (double)b->radius) * 360.0;
        b->spin = { 0.0f, (float)wDeg, 0.0f };
        S.up = Vector3Normalize(S.cl.own.local.toFloat());
        const Vector3 pole = fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
        S.east = Vector3Normalize(Vector3CrossProduct(pole, S.up));
        S.start = S.cl.own.local;
        S.p->forward = b->dirToWorld(S.east);
        S.correctionsAtStart = S.cl.corrections;
        S.stepped = SimTick();
        c.note(TextFormat("the body spins at %.3f deg/s about Y (5 m/s at r %.0f m)", wDeg, b->radius));
        return true;
    });
    s.step("walk 5 s on the spinning body", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.cl);
        if (S.cl.state != NetClient::State::Joined) { c.fail("the client lost the server"); return true; }
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        if (!b) { c.fail("the client's body is gone"); return true; }
        if (S.tWalk < 0.0) S.tWalk = c.t;
        const double ft = c.t - S.tWalk;
        // The client's steps: W held, the walking input sent as the game sends it.
        for (; S.stepped < SimTick(); ++S.stepped) {
            PlayerInput in; in.hold(Act::Forward);
            NetClient_Step(S.cl, c.world, *S.p, in);
            if (ft > 0.3) S.worstError = std::max(S.worstError, S.cl.lastError); // (past the first states, sent before it walked)
        }
        c.waitingFor("5 s of walking on the spinning body");
        return ft > 5.0;
    });
    s.step("the server's walker is where the client is", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        uint64_t sb = 0; DVec3 sl{};
        const bool have = b && Host_PlayerLocal(c.world, S.cl.welcome.session, sb, sl);
        c.check("the server has the walker", have && sb == b->netId);
        if (!have) return true;
        // The client's last stepped position, body-local (not its world position now: no step since, and the spinning body
        // has carried the ground under an unstepped walker).
        const DVec3 cl = S.cl.history.empty() ? b->toLocalD(S.p->position) : S.cl.history.back().local;
        const double off = (sl - cl).length() * b->scale, moved = (sl - S.start).length() * b->scale;
        const double wDeg = 5.0 / (2.0 * 3.141592653589793 * (double)b->radius) * 360.0;
        c.note(TextFormat("server vs client %.3f m; the server's walker moved %.1f m over the walk; %d corrections while walking, "
                          "worst prediction error %.3f m; %d own states; body %llx spins at %.3f deg/s about Y%s",
                          off, moved, S.cl.corrections - S.correctionsAtStart, S.worstError, S.cl.states,
                          (unsigned long long)b->netId, wDeg,
                          Frames_On() ? TextFormat(", frame %s", S.p->frame.frame.kind == FrameKind::Fixed ? "Fixed" : "Centred") : ""));
        c.lt("server vs client (m)", off, 1.0);
        c.gt("walker moved (m)", moved, 3.0);
        c.lt("worst prediction error (m)", S.worstError, 0.5);
        c.lt("corrections while walking", S.cl.corrections - S.correctionsAtStart, 3);
        NetClient_Disconnect(S.cl);
        return true;
    });
}

SCENARIO("net/frames-walk") { BuildWalk(s); }
