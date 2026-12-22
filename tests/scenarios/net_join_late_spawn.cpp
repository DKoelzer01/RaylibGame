// net/join-late-spawn (#2256): a client that takes minutes to load still starts on its spawn. On the playtest the laptop
// joined a dedicated server, baked the erosion for 336 s, and started in the middle of the ocean at night: the server
// keeps a player's position in the world frame and only its steps (one per client input) moved it, so the planet turned
// under a player whose client was still loading, and the state handed to the client was wherever the spawn had gone.
// Here bob joins (--host; needs a GameNetworkingSockets build, else one SKIP check passes) and sends no input for 20 s
// at --time-scale 30 (10 minutes of spin), pinging as a loading client does; his place on the planet must not move.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "player.h"
#include "world.h"
#include <cmath>
#include <string>
#include <thread>

namespace {
void RealTime() { // a frame at most every 1/60 s of wall time (a client pinging that fast is fine; see net/late-join-lag)
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
double Dist(const DVec3& a, const DVec3& b) { const double x = a.x - b.x, y = a.y - b.y, z = a.z - b.z; return std::sqrt(x * x + y * y + z * z); }
constexpr uint16_t kPort = 27956;
constexpr double kLoadSeconds = 20.0; // wall seconds bob "loads" (no inputs)
struct State {
    NetClient bob, bob2;
    bool skip = false;
    uint64_t body = 0;
    DVec3 local0{}, world0{};
    double t0 = -1.0, world0Time = 0.0;
} S;
}

SCENARIO("net/join-late-spawn") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.lod = 1.5;
    s.args = { "--host", "saves/scenario-net-join-late-spawn.sav", "--port", std::to_string(kPort), "--time-scale", "30" };
    s.timeout = 240.0;
    s.realTime = true; // (#1972) a join over real sockets
    s.step("bob joins, and the server places him", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { Scenario_NotListening(c); S.skip = true; return true; }
        if (S.bob.state == NetClient::State::Idle) { NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob"); S.t0 = c.clock; }
        RealTime(); NetClient_Update(S.bob);
        c.waitingFor(TextFormat("bob joined (%s)", NetClient_StateName(S.bob.state)));
        if (S.bob.state != NetClient::State::Joined || !S.bob.haveOwn) {
            if (c.clock - S.t0 > 50.0) c.fail(TextFormat("bob not joined after 50 s (%s)", NetClient_StateName(S.bob.state)));
            return false;
        }
        if (!Host_PlayerLocal(c.world, S.bob.welcome.session, S.body, S.local0)) return false;
        Planetoid* b = Planetoid::findNet(S.body);
        if (!c.check("bob's body is here", b != nullptr)) return true;
        S.world0 = b->toWorldD(S.local0); S.world0Time = WorldTime(); S.t0 = 0.0; // (the next step's clock starts at 0)
        return true;
    });
    s.step("bob loads: no inputs for a while, the planet turns", kLoadSeconds + 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.bob); // pings, as the loading screen sends them; no NetClient_Step: no inputs
        c.waitingFor(TextFormat("%.0f of %.0f s", c.clock - S.t0, kLoadSeconds));
        if (S.bob.state != NetClient::State::Joined) { c.fail(TextFormat("bob lost the server (%s)", NetClient_StateName(S.bob.state))); return true; }
        return c.clock - S.t0 >= kLoadSeconds;
    });
    s.step("checks", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        for (int i = 0; i < 30; ++i) { RealTime(); NetClient_Update(S.bob); } // the newest own state
        Planetoid* b = Planetoid::findNet(S.body);
        if (!c.check("bob's body is still here", b != nullptr)) return true;
        const double swept = Dist(b->toWorldD(S.local0), S.world0);
        c.note(TextFormat("world time %.0f s on; the spawn point moved %.0f m in the world frame", WorldTime() - S.world0Time, swept));
        c.check("the planet turned under bob meanwhile (the test means something)", swept > 50.0, TextFormat("%.0f m", swept));
        uint64_t body = 0; DVec3 local{};
        c.check("the server still has bob", Host_PlayerLocal(c.world, S.bob.welcome.session, body, local));
        c.eq("bob is on the same body", (double)(body == S.body), 1.0);
        c.lt("the server's bob is where he spawned, body-local (m)", Dist(local, S.local0), 1.0);
        c.eq("bob's own state is on the same body", (double)(S.bob.own.body == S.body), 1.0);
        c.lt("the state bob would start from is his spawn, body-local (m)", Dist(S.bob.own.local, S.local0), 1.0);
        NetClient_Disconnect(S.bob);
        S.t0 = c.clock;
        return true;
    });
    // The playtest's failing joins were reconnects ("their record loaded"): bob leaves, the planet turns on, he comes back
    // and loads for a while again. He must come back where he left, on the same spot of the planet.
    s.step("bob is away while the planet turns, then rejoins", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime();
        if (c.clock - S.t0 < 10.0) { c.waitingFor("bob away"); return false; }
        if (S.bob2.state == NetClient::State::Idle) NetClient_Connect(S.bob2, TextFormat("127.0.0.1:%d", kPort), "bob");
        NetClient_Update(S.bob2);
        c.waitingFor(TextFormat("bob back (%s)", NetClient_StateName(S.bob2.state)));
        if (S.bob2.state != NetClient::State::Joined || !S.bob2.haveOwn) {
            if (c.clock - S.t0 > 50.0) c.fail(TextFormat("bob not back after 40 s (%s)", NetClient_StateName(S.bob2.state)));
            return false;
        }
        c.note(TextFormat("bob rejoined as session %u (%s)", S.bob2.welcome.session, S.bob2.welcome.reconnected ? "reconnected" : "new"));
        S.t0 = 0.0; // (the next step's clock starts at 0)
        return true;
    });
    s.step("bob loads again: no inputs", kLoadSeconds + 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.bob2);
        c.waitingFor(TextFormat("%.0f of %.0f s", c.clock - S.t0, kLoadSeconds));
        if (S.bob2.state != NetClient::State::Joined) { c.fail(TextFormat("bob lost the server (%s)", NetClient_StateName(S.bob2.state))); return true; }
        return c.clock - S.t0 >= kLoadSeconds;
    });
    s.step("checks after the rejoin", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        for (int i = 0; i < 30; ++i) { RealTime(); NetClient_Update(S.bob2); }
        uint64_t body = 0; DVec3 local{};
        c.check("the server has bob again", Host_PlayerLocal(c.world, S.bob2.welcome.session, body, local));
        c.lt("the server's bob is where he left, body-local (m)", Dist(local, S.local0), 1.0);
        c.eq("bob's own state is on the same body", (double)(S.bob2.own.body == S.body), 1.0);
        c.lt("the state bob would start from is where he left, body-local (m)", Dist(S.bob2.own.local, S.local0), 1.0);
        NetClient_Disconnect(S.bob2);
        return true;
    });
}
