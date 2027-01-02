// net/decor-pose: a joined client places a Table with a free decor pose; the host validates and applies it and
// broadcasts it. The game hosts (--host, needs a GameNetworkingSockets build; without one the scenario notes SKIP
// and passes) and one in-process client joins. Near its spawn the server makes a plot and gives the client a Table.
// The client asks for a Table at {1,0,1} with FreeXform{5, 11, 2700}: the host plot's part carries that pose and the
// PlotEdit carries it. A request out of reach is refused, nothing placed.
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

namespace {
constexpr uint16_t kPort = 27959;
void RealTime() {
    static double next = 0.0;
    const double now = GetTime();
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
struct State {
    NetClient cl;
    std::unique_ptr<Player> p;
    long long stepped = 0;
    double t0 = 0.0;
    Plot* plot = nullptr;
    uint32_t seq = 0;
    int refusedBefore = 0;
    bool skip = false;
} S;

bool ClientFrame(ScenarioCtx& c) {
    RealTime(); NetClient_Update(S.cl);
    if (S.cl.state != NetClient::State::Joined) { c.fail("the client lost the server"); return false; }
    if (S.p) for (; S.stepped < SimTick(); ++S.stepped) { PlayerInput in; NetClient_Step(S.cl, c.world, *S.p, in); }
    return true;
}
void Look(ScenarioCtx& c) { if (S.plot) c.camera(S.plot->toBody({ 4.0f, 4.0f, 6.0f }), S.plot->toBody({ 4.0f, 0.5f, 0.5f }), S.plot->up); }
const MsgPlotEdit* OwnEdit(NetPartOp op) {
    for (const MsgPlotEdit& e : S.cl.plotLog) if (e.op == op && e.session == S.cl.welcome.session && e.seq == S.seq) return &e;
    return nullptr;
}
}
SCENARIO("net/decor-pose") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-decor-pose.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 120.0;
    s.realTime = true;
    s.step("join as placer", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) {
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
    s.step("the server makes a plot near the client and gives it a Table", 20.0, [](ScenarioCtx& c) {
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
        c.check("the client is given a Table", Host_Give(S.cl.welcome.session, PartItem(Part{ PartType::Table, {0,0,0}, 0, 0 }), 1));
        Look(c);
        return true;
    });
    s.step("the client places a Table with a free pose", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Look(c);
        Factory::Sync(c.world);
        static bool asked = false;
        if (!asked) {
            Part table{ PartType::Table, {1, 0, 1}, 0, 0 };
            S.seq = NetClient_RequestPart(S.cl, *c.body, S.plot, Vector3{}, table, false, -1, Vector3{}, true, FreeXform{ 5, 11, 2700 });
            asked = true; return false;
        }
        c.waitingFor(TextFormat("the Place edit (seq %u, %d plot edits heard, %d refused)", S.seq, S.cl.plotEdits, S.cl.partsRefused));
        const MsgPlotEdit* e = OwnEdit(NetPartOp::Place);
        if (!e) { if (S.cl.partsRefused) { c.fail("refused"); return true; } return false; }
        const int idx = S.plot->partAt(Int3{ 1, 0, 1 });
        c.check("the host plot has a Table at {1,0,1}", idx >= 0 && S.plot->parts[idx].type == PartType::Table);
        FreeXform got{};
        c.check("the host part carries the free pose", idx >= 0 && S.plot->freeXform(idx, got));
        c.eq("pose ox", (double)got.ox, 5.0);
        c.eq("pose oz", (double)got.oz, 11.0);
        c.eq("pose yaw10", (double)got.yaw10, 2700.0);
        c.check("the PlotEdit carried hasFree", e->hasFree);
        c.eq("edit freeOx", (double)e->freeOx, 5.0);
        c.eq("edit freeOz", (double)e->freeOz, 11.0);
        c.eq("edit freeYaw10", (double)e->freeYaw10, 2700.0);
        return true;
    });
    s.step("a request out of reach is refused, no part appears", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Look(c);
        if (S.refusedBefore == 0) {
            S.refusedBefore = S.cl.partsRefused + 1;
            Part table{ PartType::Table, {40, 0, 40}, 0, 0 };
            S.seq = NetClient_RequestPart(S.cl, *c.body, S.plot, Vector3{}, table, false, -1, Vector3{}, true, FreeXform{ 5, 11, 2700 });
            return false;
        }
        c.waitingFor("the refusal");
        if (S.cl.partsRefused < S.refusedBefore) return false;
        c.check("refused", S.cl.partsRefused == S.refusedBefore);
        c.check("no part at {40,0,40}", S.plot->partAt(Int3{ 40, 0, 40 }) < 0);
        NetClient_Disconnect(S.cl);
        return true;
    });
}
