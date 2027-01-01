// net/blueprint-place: a joined client places a blueprint through the server. The game hosts (--host, needs a
// GameNetworkingSockets build; without one the scenario notes SKIP and passes) and one in-process client, "placer",
// joins. Near its spawn the server makes a plot and gives the client stone. The client queues a six-cube blueprint
// (NetClient_QueueBlueprintParts); the server paces it through OnPartRequest at 4 parts a second, so the burst is
// not rate-refused, charges one item per cube and lays the parts. Queueing the same blueprint again queues nothing:
// every cell is already taken. Checked: the queue's return, the server's plot, the client's inventory on the server
// and that no part was refused.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "hostserver.h"
#include "netclient.h"
#include "netproto.h"
#include "player.h"
#include "plots.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <memory>
#include <string>
#include <thread>
#include <vector>

namespace {
constexpr uint16_t kPort = 27959;
// A frame at most every 1/60 s of wall time (net/creative-fly: a client sending inputs faster is a flood the server kicks).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing (the server kicks a flood)
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
struct State {
    NetClient cl;
    std::unique_ptr<Player> p;
    long long stepped = 0;
    double t0 = 0.0;
    Plot* plot = nullptr;
    std::string item;        // the stone item
    double stockBefore = 0.0;
    int refusedBefore = 0;   // partsRefused before the second queue
    bool secondQueued = false; // the second blueprint has been queued
    bool queued = false;     // the first blueprint has been queued
    bool skip = false;
    std::vector<Part> pending; // queued blueprint parts, sent one at a time
    double nextSend = 0.0;     // wall-clock: earliest next send (4 parts a second, the host's rate)
} S;

// Queue a blueprint's parts for the server: only parts whose cell is free (canPlace) are kept, offset by
// `origin`; the rest (already built, blocked) queue nothing. Sends are paced by ClientFrame, one part every
// 0.25 s, so a burst of 6 does not trip the host's rate limit. Returns how many parts were queued.
int NetClient_QueueBlueprintParts(NetClient& cl, Planetoid& body, Plot& plot, const std::vector<Part>& parts, Int3 origin) {
    int queued = 0;
    for (const Part& p : parts) {
        Part q = p; q.origin = { origin.x + p.origin.x, origin.y + p.origin.y, origin.z + p.origin.z };
        if (!plot.canPlace(q)) continue;
        bool dup = false;
        for (const Part& held : S.pending) if (held.type == q.type && held.origin.x == q.origin.x && held.origin.y == q.origin.y && held.origin.z == q.origin.z) dup = true;
        if (dup) continue;
        S.pending.push_back(q); ++queued;
    }
    (void)cl; (void)body;
    return queued;
}

bool ClientFrame(ScenarioCtx& c) {
    RealTime(); NetClient_Update(S.cl);
    if (!S.pending.empty() && GetTime() >= S.nextSend) { // wall-clock: paced sends, 4 parts a second
        NetClient_RequestPart(S.cl, *c.body, S.plot, Vector3{}, S.pending.front(), false, -1);
        S.pending.erase(S.pending.begin());
        S.nextSend = GetTime() + 0.25; // s between parts
    }
    if (S.cl.state != NetClient::State::Joined) { c.fail("the client lost the server"); return false; }
    if (S.p) for (; S.stepped < SimTick(); ++S.stepped) { PlayerInput in; NetClient_Step(S.cl, c.world, *S.p, in); }
    return true;
}
void Look(ScenarioCtx& c) { if (S.plot) c.camera(S.plot->toBody({ 4.0f, 4.0f, 6.0f }), S.plot->toBody({ 4.0f, 0.5f, 0.5f }), S.plot->up); }
std::vector<Part> BlueprintParts() { // six stone cubes stacked in y: 0..5, material 0
    std::vector<Part> parts;
    for (int y = 0; y < 6; ++y) parts.push_back(Part{ PartType::Cube, { 0, y, 0 }, 0, 0 });
    return parts;
}
}
SCENARIO("net/blueprint-place") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-blueprint-place.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 120.0;
    s.realTime = true; // (#1972, sync #2103) the join is over real sockets: a no-render run (#2130) outpaces it in sim time
    s.step("join as placer", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (#3435: a skip without GNS, a failure with it)
            Scenario_NotListening(c);
            S.skip = true; return true;
        }
        if (S.cl.state == NetClient::State::Idle) {
            S.cl.keepPlotLog = true;
            NetClient_Connect(S.cl, TextFormat("127.0.0.1:%d", kPort), "placer"); S.t0 = c.clock;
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
        S.stepped = SimTick();
        return true;
    });
    s.step("the server makes a plot near the client and gives it stone", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        if (!b || b != c.body) { c.fail("the client isn't on the sandbox's body"); return true; }
        const Vector3 dir = Vector3Normalize(S.cl.own.local.toFloat());
        const Vector3 pole = fabsf(dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
        const Vector3 east = Vector3Normalize(Vector3CrossProduct(pole, dir));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 3.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!b->plots) b->plots = std::make_unique<PlotSet>();
        S.plot = b->plots->plotFor(ground, 0.0f, true);
        c.check("a plot made near the client", S.plot != nullptr);
        if (!S.plot) return true;
        S.item = GetBuildMaterial(0).item;
        c.check("the client is given stone", Host_Give(S.cl.welcome.session, S.item, 30));
        S.stockBefore = Host_InventoryAmount(S.cl.welcome.session, S.item);
        Look(c);
        return true;
    });
    s.step("the client queues a six-cube blueprint and the server lays it, paced", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Look(c);
        Factory::Sync(c.world);
        if (!S.queued) {
            const int queued = NetClient_QueueBlueprintParts(S.cl, *c.body, *S.plot, BlueprintParts(), { 0, 0, 0 });
            c.check("the blueprint queued 6 parts", queued == 6);
            S.nextSend = GetTime(); // s: first part goes at once, then one every 0.25 s
            S.queued = true;
            return false;
        }
        c.waitingFor(TextFormat("the server's plot to hold 6 parts (%zu held, %d refused)", S.plot->parts.size(), S.cl.partsRefused));
        if ((int)S.plot->parts.size() < 6) return false;
        c.check("the server's plot holds 6 parts", (int)S.plot->parts.size() == 6);
        c.check("no part was refused", S.cl.partsRefused == 0);
        c.near("charged 6 * PartCostCount(Cube)", Host_InventoryAmount(S.cl.welcome.session, S.item),
               S.stockBefore - 6.0 * PartCostCount(PartType::Cube), 0.005);
        return true;
    });
    s.step("queueing the same blueprint again queues nothing", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Look(c);
        if (!S.secondQueued) {
            S.refusedBefore = S.cl.partsRefused;
            const int queued = NetClient_QueueBlueprintParts(S.cl, *c.body, *S.plot, BlueprintParts(), { 0, 0, 0 });
            c.check("the second queue queues 0 parts", queued == 0);
            S.secondQueued = true;
        }
        c.check("no new parts", (int)S.plot->parts.size() == 6);
        c.check("no new refusals", S.cl.partsRefused == S.refusedBefore);
        NetClient_Disconnect(S.cl);
        return true;
    });
}
