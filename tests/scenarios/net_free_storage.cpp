// net/free-storage (#3289 P11b): a joined client puts items into a free storage object (a crate) and takes them out through
// the server. The game hosts (--host, needs a GameNetworkingSockets build; without one the scenario notes SKIP and passes)
// and one in-process client, "keeper", joins. Near its spawn the server adds a crate to a plot (Plot::addFree) and gives
// the client 30 stone. The client asks to put 20 stone into cell 0 (NetPartOp StorePut): the server checks reach and claim,
// moves them out of the client's inventory into the cell, and every client hears the changed cell (StoreCell). A put into
// cell 8 (a crate has 8) is refused (NoPart). Then the client takes 15 back (StoreTake): 5 stay. Checked: the server's
// crate cells, the client's inventory on the server, and the StoreCell edits the client heard (replayed into a plot of its
// own, as a remote client applies them: the same cells). In-process clients apply nothing to the world (rule: host state
// with Host_* helpers, client state from what it heard).
#include "scenario.h"
#include "freecatalog.h"
#include "freegeom.h"
#include "freestore.h"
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
constexpr uint16_t kPort = 27966;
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
    bool skip = false, asked = false;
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
const MsgPlotEdit* OwnEdit() {
    for (const MsgPlotEdit& e : S.cl.plotLog) if (e.op == NetPartOp::StoreCell && e.session == S.cl.welcome.session && e.seq == S.seq) return &e;
    return nullptr;
}
InvSlot Cell(int i) { return FreeStore_Cell(*S.plot, S.crateId, i); }
std::string Show(const InvSlot& s) { return s.empty() ? std::string("empty") : TextFormat("%s %lld centi", s.id.c_str(), (long long)s.centi); }
// The StoreCell edits heard, replayed into a plot of the client's own holding the same crate: its cell 0.
InvSlot Replayed() {
    PlotSet own;
    Plot* mine = own.createAt(S.plot->id, Vector3{ 0.0f, 100.0f, 0.0f });
    if (!mine) return InvSlot{};
    for (const FreeObj& f : S.plot->freeObjs) if (f.id == S.crateId) mine->addFreeWithId(f);
    for (const MsgPlotEdit& x : S.cl.plotLog) if (x.plot == S.plot->id && x.op == NetPartOp::StoreCell) NetClient_ApplyStoreEdit(*mine, x);
    return FreeStore_Cell(*mine, S.crateId, 0);
}
}

SCENARIO("net/free-storage") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-free-storage.sav", "--port", std::to_string(kPort), "--day" };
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
    s.step("the server adds a crate near the client and gives it stone", 20.0, [](ScenarioCtx& c) {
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
        const int crate = FreeCatalog_Find("crate");
        if (!c.check("crate kind", crate >= 0)) return true;
        FreeObj o;
        o.kind = (uint16_t)crate;
        o.pos[0] = 64; o.pos[1] = 64; o.pos[2] = 64; // 0.5 m: a box on the plot's floor
        const float q[4] = { 0.0f, 0.0f, 0.0f, 1.0f };
        FreeRot_Encode(q, o.rot);
        o.anchor = Int3{ 1, 0, 1 };
        S.crateId = S.plot->addFree(o);
        c.check("the crate added", S.crateId != 0 && FreeStore_Slots(*S.plot, S.crateId) == 8);
        c.check("the client is given 30 stone", Host_Give(S.cl.welcome.session, "stone", 30));
        c.near("it has 30 (server-side)", Host_InventoryAmount(S.cl.welcome.session, "stone"), 30.0, 0.005);
        return true;
    });
    s.step("put 20 stone into cell 0: moved, the cell heard", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        if (!S.asked) { S.seq = NetClient_RequestStore(S.cl, *c.body, *S.plot, S.crateId, true, 0, "stone", 2000); S.asked = true; return false; }
        c.waitingFor(TextFormat("the StoreCell edit (seq %u, %d plot edits heard, %d refused)", S.seq, S.cl.plotEdits, S.cl.partsRefused));
        if (!OwnEdit()) { if (S.cl.partsRefused) { c.fail("refused (" + RefusedWhy() + ")"); return true; } return false; }
        c.check("the server's cell 0: 20 stone", Cell(0).id == "stone" && Cell(0).centi == 2000, Show(Cell(0)));
        c.near("10 stone left with the client (server-side)", Host_InventoryAmount(S.cl.welcome.session, "stone"), 10.0, 0.005);
        const InvSlot r = Replayed();
        c.check("the edits replayed give the same cell", r.id == "stone" && r.centi == 2000, Show(r));
        S.asked = false;
        return true;
    });
    s.step("a put into cell 8 is refused (NoPart), nothing moved", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        if (S.refusedBefore == 0) {
            S.refusedBefore = S.cl.partsRefused + 1;
            S.seq = NetClient_RequestStore(S.cl, *c.body, *S.plot, S.crateId, true, 8, "stone", 500);
            return false;
        }
        c.waitingFor("the refusal");
        if (S.cl.partsRefused < S.refusedBefore) return false;
        c.check("refused (NoPart)", S.cl.partsRefused == S.refusedBefore && (S.cl.partRefusedWhy & (1u << (unsigned)NetPartRefusal::NoPart)), RefusedWhy());
        c.check("cell 0 still 20 stone", Cell(0).centi == 2000, Show(Cell(0)));
        c.near("still 10 stone with the client", Host_InventoryAmount(S.cl.welcome.session, "stone"), 10.0, 0.005);
        return true;
    });
    s.step("take 15 back from cell 0: 5 stay", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        if (!S.asked) { S.seq = NetClient_RequestStore(S.cl, *c.body, *S.plot, S.crateId, false, 0, "", 1500); S.asked = true; return false; }
        c.waitingFor("the StoreCell edit of the take");
        if (!OwnEdit()) return false;
        c.check("the server's cell 0: 5 stone", Cell(0).id == "stone" && Cell(0).centi == 500, Show(Cell(0)));
        c.near("25 stone with the client (server-side)", Host_InventoryAmount(S.cl.welcome.session, "stone"), 25.0, 0.005);
        const InvSlot r = Replayed();
        c.check("the edits replayed give the same cell", r.id == "stone" && r.centi == 500, Show(r));
        NetClient_Disconnect(S.cl);
        return true;
    });
}
