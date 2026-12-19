// net/micro-place: a joined client places and chisels microblock bits through the server. The game hosts (--host,
// needs a GameNetworkingSockets build; without one the scenario notes SKIP and passes) and one in-process client, "placer",
// joins. Near its spawn the server makes a plot and gives the client stone. The client asks for one cell of bits
// (NetPartOp Micro, mode 0): the server checks it, charges one item and lays the bits, and every client gets the edit.
// Half the cell is then chiselled away (mode 1): half an item refunded. A request out of reach is refused, nothing
// charged. Checked: the server's plot, the client's inventory on the server and the PlotEdits the client got (replayed
// into a plot of its own, as a remote client applies them: the same bits).
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "hostserver.h"
#include "microcell.h"
#include "netclient.h"
#include "netproto.h"
#include "player.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <memory>
#include <string>
#include <thread>

namespace {
constexpr uint16_t kPort = 27958;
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
    uint64_t bodyNet = 0;
    std::string item;        // the stone item
    double stockBefore = 0.0;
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
std::string RefusedWhy() { // every refusal kind the client has heard
    std::string s;
    for (unsigned i = 0; i < (unsigned)NetPartRefusal::Count; ++i)
        if (S.cl.partRefusedWhy & (1u << i)) s += (s.empty() ? "" : ", ") + std::string(NetPartRefusalText((NetPartRefusal)i));
    return s.empty() ? "none" : s;
}
const MsgPlotEdit* OwnEdit(NetPartOp op) {
    for (const MsgPlotEdit& e : S.cl.plotLog) if (e.op == op && e.session == S.cl.welcome.session && e.seq == S.seq) return &e;
    return nullptr;
}
}
SCENARIO("net/micro-place") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-micro-place.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 120.0;
    s.realTime = true; // (#1972, sync #2103) the join is over real sockets: a no-render run (#2130) outpaces it in sim time
    s.step("join as placer", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (the harness has no SKIP verdict: one passing check, said plainly)
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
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
        S.bodyNet = b->netId;
        c.check("a plot made near the client", S.plot != nullptr);
        if (!S.plot) return true;
        S.item = GetBuildMaterial(0).item;
        c.check("the client is given stone", Host_Give(S.cl.welcome.session, S.item, 3));
        S.stockBefore = Host_InventoryAmount(S.cl.welcome.session, S.item);
        Look(c);
        return true;
    });
    s.step("the client places one cell of bits: charged exactly 1 item", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Look(c);
        Factory::Sync(c.world);
        static bool asked = false;
        if (!asked) {
            NetMicro m; m.mode = 0; m.material = 0; m.x = m.y = m.z = 0;
            m.boxes = { NetMicroBox{ 0, 0, 0, 16, 16, 16 } };
            S.seq = NetClient_RequestMicro(S.cl, *c.body, *S.plot, m); asked = true; return false;
        }
        c.waitingFor(TextFormat("the Micro edit (seq %u, %d plot edits heard, %d refused)", S.seq, S.cl.plotEdits, S.cl.partsRefused));
        const MsgPlotEdit* e = OwnEdit(NetPartOp::Micro);
        if (!e) { if (S.cl.partsRefused) { c.fail("refused (" + RefusedWhy() + ")"); return true; } return false; }
        c.check("the server's plot holds the bits", S.plot->micro.count(Int3{ 0, 0, 0 }) == 1);
        c.eq("the server's plot holds 4096 bits", (double)S.plot->micro.at(Int3{ 0, 0, 0 }).bitCount(), 4096);
        c.near("charged one item", Host_InventoryAmount(S.cl.welcome.session, S.item), S.stockBefore - 1.0, 0.005);
        return true;
    });
    s.step("the client chisels half away: refunded half an item", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Look(c);
        Factory::Sync(c.world);
        static bool asked = false;
        if (!asked) {
            NetMicro m; m.mode = 1; m.material = 0; m.x = m.y = m.z = 0;
            m.boxes = { NetMicroBox{ 0, 0, 0, 8, 16, 16 } };
            S.seq = NetClient_RequestMicro(S.cl, *c.body, *S.plot, m); asked = true; return false;
        }
        c.waitingFor(TextFormat("the chisel edit (seq %u)", S.seq));
        const MsgPlotEdit* e = OwnEdit(NetPartOp::Micro);
        if (!e) { if (S.cl.partsRefused) { c.fail("refused (" + RefusedWhy() + ")"); return true; } return false; }
        c.check("the server's plot holds the bits", S.plot->micro.count(Int3{ 0, 0, 0 }) == 1);
        c.eq("half the cell is gone", (double)S.plot->micro.at(Int3{ 0, 0, 0 }).bitCount(), 2048);
        c.near("refunded half an item", Host_InventoryAmount(S.cl.welcome.session, S.item), S.stockBefore - 0.5, 0.005);
        return true;
    });
    s.step("a request out of reach is refused, nothing charged", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Look(c);
        if (S.refusedBefore == 0) {
            S.refusedBefore = S.cl.partsRefused + 1; // the count once this one is refused
            NetMicro m; m.mode = 0; m.material = 0; m.x = 100000; m.y = m.z = 0; // far outside the plot's bits
            m.boxes = { NetMicroBox{ 0, 0, 0, 1, 1, 1 } };
            S.seq = NetClient_RequestMicro(S.cl, *c.body, *S.plot, m);
            return false;
        }
        c.waitingFor("the refusal");
        if (S.cl.partsRefused < S.refusedBefore) return false;
        c.check("refused (Reach)", S.cl.partsRefused == S.refusedBefore && (S.cl.partRefusedWhy & (1u << (unsigned)NetPartRefusal::Reach)), RefusedWhy());
        c.near("nothing charged", Host_InventoryAmount(S.cl.welcome.session, S.item), S.stockBefore - 0.5, 0.005);
        return true;
    });
    s.step("the edits replayed give the same bits", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Look(c);
        // As a remote client applies them, into a plot of its own: the same bits.
        PlotSet own;
        Plot* mine = own.createAt(S.plot->id, Vector3{ 0.0f, 100.0f, 0.0f });
        bool same = false;
        if (mine) for (const MsgPlotEdit& x : S.cl.plotLog)
            if (x.op == NetPartOp::Micro && x.plot == S.plot->id) mine->microApplyNet(x.micro);
        if (mine && mine->micro.count(Int3{ 0, 0, 0 }) == 1) same = mine->micro.at(Int3{ 0, 0, 0 }).bitCount() == 2048;
        c.check("the edits replayed give the same bits", same);
        NetClient_Disconnect(S.cl);
        return true;
    });
}
