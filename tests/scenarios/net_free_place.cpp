// net/free-place (#3289 follow-up): a joined client's free placement through the server, the path the build tool takes
// when joined (gFreeToolNetEdit calls NetClient_RequestFree). The game hosts (--host, needs a GameNetworkingSockets
// build; without one the scenario notes SKIP and passes) and one in-process client, "keeper", joins. Near its spawn the
// server makes a plot with a stone block in it. The client asks for a crate it holds no item for: refused (Cost). Given
// 2 oak planks, a crate on the plot's floor is added (FreeAdd) and one plank is spent; a crate inside the stone block is
// refused (Blocked); picking it up (FreeRemove) refunds the plank. Checked: the server's plot's free objects, the client's
// inventory on the server, and the edits the client heard. In-process clients apply nothing to the world (rule: host state
// with Host_* helpers, client state from what it heard).
#include "scenario.h"
#include "buildtool.h"
#include "freecatalog.h"
#include "freegeom.h"
#include "hostserver.h"
#include "netclient.h"
#include "player.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <memory>
#include <string>
#include <thread>

namespace {
constexpr uint16_t kPort = 27967;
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
    uint32_t crateId = 0;
    uint32_t seq = 0;
    int refusedBefore = 0;
    bool asked = false, skip = false;
    int editsBefore = 0; // the refusals counted before the ask of the step under way: a rise is that step's refusal
} S;

bool ClientFrame(ScenarioCtx& c) {
    RealTime(); NetClient_Update(S.cl);
    if (S.cl.state != NetClient::State::Joined) { c.fail("the client lost the server"); return false; }
    if (S.p) for (; S.stepped < SimTick(); ++S.stepped) { PlayerInput in; NetClient_Step(S.cl, c.world, *S.p, in); }
    return true;
}
std::string RefusedWhy() {
    std::string s;
    for (unsigned i = 0; i < (unsigned)NetPartRefusal::Count; ++i)
        if (S.cl.partRefusedWhy & (1u << i)) s += (s.empty() ? "" : ", ") + std::string(NetPartRefusalText((NetPartRefusal)i));
    return s.empty() ? "none" : s;
}
// The edit of this step's request: the first heard one with that op, this session and this seq.
const MsgPlotEdit* Heard(NetPartOp op) {
    for (const MsgPlotEdit& e : S.cl.plotLog) if (e.op == op && e.session == S.cl.welcome.session && e.seq == S.seq) return &e;
    return nullptr;
}
// A crate on the plot's floor: pos in 1/128 m units, the identity rotation, resting on the cell under it.
FreeObj Crate(int px, int py, int pz) {
    FreeObj o;
    o.kind = (uint16_t)FreeCatalog_Find("crate");
    o.pos[0] = px; o.pos[1] = py; o.pos[2] = pz;
    const float q[4] = { 0.0f, 0.0f, 0.0f, 1.0f };
    FreeRot_Encode(q, o.rot);
    o.anchor = Int3{ 1, 0, 1 };
    return o;
}
const FreeObj* Server(uint32_t id) {
    for (const FreeObj& f : S.plot->freeObjs) if (f.id == id) return &f;
    return nullptr;
}
}
SCENARIO("net/free-place") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-free-place.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 120.0;
    s.realTime = true; // the join is over real sockets
    s.step("join as keeper", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (the harness has no SKIP verdict: one passing check, said plainly)
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.cl.state == NetClient::State::Idle) {
            S.cl.keepPlotLog = true;
            NetClient_Connect(S.cl, TextFormat("127.0.0.1:%d", kPort), "keeper"); S.t0 = c.clock;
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
    s.step("the server makes a plot with a stone block near the client", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        if (!b || b != c.body) { c.fail("the client isn't on the sandbox's body"); return true; }
        const Vector3 dir = Vector3Normalize(S.cl.own.local.toFloat());
        const Vector3 pole = fabsf(dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
        const Vector3 east = Vector3Normalize(Vector3CrossProduct(pole, dir));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!b->plots) b->plots = std::make_unique<PlotSet>();
        S.plot = b->plots->plotFor(ground, 0.0f, true);
        const int block = S.plot->place(Part{ PartType::Block, Int3{ 4, 0, 0 }, 0, (uint8_t)std::max(0, BuildMaterialForItem("stone_brick")) });
        if (!c.check("the stone block placed", block >= 0)) return true; // (plot x 2..3 m, y 0..1 m, z 0..1 m)
        c.check("crate kind", FreeCatalog_Find("crate") >= 0);
        c.near("no oak planks (server-side)", Host_InventoryAmount(S.cl.welcome.session, "oak_planks"), 0.0, 0.005);
        return true;
    });
    s.step("a placement without the item is refused (Cost)", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        if (S.refusedBefore == 0) {
            S.refusedBefore = S.cl.partsRefused + 1;
            S.seq = NetClient_RequestFree(S.cl, *c.body, *S.plot, Crate(64, 64, 64), 0);
            return false;
        }
        c.waitingFor("the refusal");
        if (S.cl.partsRefused < S.refusedBefore) return false;
        c.check("refused (Cost)", S.cl.partsRefused == S.refusedBefore && (S.cl.partRefusedWhy & (1u << (unsigned)NetPartRefusal::Cost)), RefusedWhy());
        c.check("nothing added", S.plot->freeObjs.empty());
        return true;
    });
    s.step("give 2 oak planks; place a crate on the floor: added, one plank spent, heard", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        if (!S.asked) { c.check("the client is given 2 oak planks", Host_Give(S.cl.welcome.session, "oak_planks", 2)); S.editsBefore = S.cl.partsRefused; S.seq = NetClient_RequestFree(S.cl, *c.body, *S.plot, Crate(64, 64, 64), 0); S.asked = true; return false; }
        c.waitingFor(TextFormat("the FreeAdd edit (seq %u, %d plot edits heard, %d refused)", S.seq, S.cl.plotEdits, S.cl.partsRefused));
        const MsgPlotEdit* e = Heard(NetPartOp::FreeAdd);
        if (!e) { if (S.cl.partsRefused > S.editsBefore) { c.fail("refused (" + RefusedWhy() + ")"); return true; } return false; }
        c.check("one free object on the server", S.plot->freeObjs.size() == 1);
        S.crateId = e->free.id;
        const FreeObj* o = Server(S.crateId);
        c.check("the server's object is the crate asked for", o && o->kind == (uint16_t)FreeCatalog_Find("crate") && o->pos[0] == 64 && o->pos[1] == 64 && o->pos[2] == 64);
        c.check("the edit names that object", e->free.id == S.crateId && e->free.kind == (uint16_t)FreeCatalog_Find("crate") && e->free.pos[0] == 64);
        c.near("one plank left (server-side)", Host_InventoryAmount(S.cl.welcome.session, "oak_planks"), 1.0, 0.005);
        S.asked = false;
        return true;
    });
    s.step("a crate inside the stone block is refused (Blocked), nothing spent", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        if (!S.asked) {
            S.asked = true;
            S.refusedBefore = S.cl.partsRefused + 1;
            S.seq = NetClient_RequestFree(S.cl, *c.body, *S.plot, Crate(320, 64, 64), 0);
            return false;
        }
        c.waitingFor("the refusal");
        if (S.cl.partsRefused < S.refusedBefore) return false;
        c.check("refused (Blocked)", S.cl.partsRefused == S.refusedBefore && (S.cl.partRefusedWhy & (1u << (unsigned)NetPartRefusal::Blocked)), RefusedWhy());
        c.check("still one free object", S.plot->freeObjs.size() == 1);
        c.near("still one plank (server-side)", Host_InventoryAmount(S.cl.welcome.session, "oak_planks"), 1.0, 0.005);
        S.asked = false;
        return true;
    });
    s.step("pick it up: gone, the plank comes back, heard", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        if (!S.asked) { S.asked = true; S.seq = NetClient_RequestFree(S.cl, *c.body, *S.plot, FreeObj{}, S.crateId); return false; }
        c.waitingFor("the FreeRemove edit");
        const MsgPlotEdit* e = Heard(NetPartOp::FreeRemove);
        if (!e) return false;
        c.check("the server's object is gone", Server(S.crateId) == nullptr && S.plot->freeObjs.empty());
        c.near("the plank came back (server-side)", Host_InventoryAmount(S.cl.welcome.session, "oak_planks"), 2.0, 0.005);
        c.check("the edit names the object", e->free.id == S.crateId);
        NetClient_Disconnect(S.cl);
        return true;
    });
}
