// net/voice (#3134, part 3): the host relays proximity voice. The game hosts (--host; needs a GameNetworkingSockets build,
// else one SKIP check passes); bob, carol and dave join in this process. The host moves dave 90 m from bob, then bob sends
// voice frames: carol (beside him) hears them with bob's session as the speaker, dave (beyond 50 m) and bob hear nothing.
// Then dave is moved back and hears the next frames.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "netproto.h"
#include "net.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time (as net/remote-shot: a client polled thousands of times a second floods).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27980;
struct State {
    NetClient bob, carol, dave;
    double t0 = 0.0;
    bool skip = false;
    int sent = 0, carol0 = 0, dave0 = 0;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void Update() {
    RealTime();
    for (NetClient* n : { &S.bob, &S.carol, &S.dave }) if (n->state != NetClient::State::Idle) NetClient_Update(*n);
}
// dave to `metres` from bob, sideways along the ground (where the server has them).
bool PlaceDave(ScenarioCtx& c, double metres) {
    uint64_t body = 0; DVec3 feet;
    if (!Host_PlayerLocal(c.world, S.bob.welcome.session, body, feet)) return false;
    const Vector3 up = Vector3Normalize(feet.toFloat());
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.x) < 0.9f ? Vector3{ 1, 0, 0 } : Vector3{ 0, 0, 1 }));
    const DVec3 to = feet + Vector3Scale(side, (float)metres) + Vector3Scale(up, 2.0f);
    return Host_TeleportPlayer(c.world, S.dave.welcome.session, body, to, false);
}
// Ten frames from bob, one a harness frame.
bool Speak(ScenarioCtx& c) {
    const uint8_t frame[60] = { 1, 2, 3 };
    if (S.sent < 10) { c.check("bob's frame is sent", NetClient_SendVoice(S.bob, frame, (int)sizeof frame)); ++S.sent; S.t0 = c.T; return false; }
    return c.T - S.t0 > 1.0;
}
}

SCENARIO("net/voice") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-voice.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 120.0;
    s.realTime = true; // joins over real sockets
    s.step("three join", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (the harness has no SKIP verdict: one passing check, said plainly)
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            const std::string addr = "127.0.0.1:" + std::to_string(kPort);
            NetClient_Connect(S.bob, addr.c_str(), "bob");
            NetClient_Connect(S.carol, addr.c_str(), "carol");
            NetClient_Connect(S.dave, addr.c_str(), "dave");
        }
        Update();
        c.waitingFor("bob, carol and dave joined");
        return Joined(S.bob) && Joined(S.carol) && Joined(S.dave);
    });
    s.step("dave is moved 90 m away", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        if (S.t0 == 0.0) { S.t0 = c.T; return false; }
        if (c.T - S.t0 < 1.0) return false;
        c.check("dave is moved", PlaceDave(c, 90.0));
        S.sent = 0;
        return true;
    });
    s.step("bob speaks: carol hears, dave does not", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        if (!Speak(c)) return false;
        c.check("carol heard bob", S.carol.voiceMsgs > 0);
        c.check("the frames name bob as the speaker", !S.carol.voice.empty() && S.carol.voice.back().from == S.bob.welcome.session);
        c.check("dave, 90 m off, heard nothing", S.dave.voiceMsgs == 0);
        c.check("bob does not hear himself", S.bob.voiceMsgs == 0);
        c.check("dave is moved back", PlaceDave(c, 5.0));
        S.sent = 0;
        return true;
    });
    s.step("near again, dave hears", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        if (!Speak(c)) return false;
        c.check("dave heard bob", S.dave.voiceMsgs > 0);
        c.check("no send was refused", Net_SendFailures() == 0);
        NetClient_Disconnect(S.bob); NetClient_Disconnect(S.carol); NetClient_Disconnect(S.dave);
        return true;
    });
}
