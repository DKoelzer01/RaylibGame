// net/belt-edit (#2054 part 2): a joined client lays and takes up belt runs through the server. The game hosts (--host,
// needs a GameNetworkingSockets build; without one the scenario notes SKIP and passes) and one in-process client, "layer",
// joins. Near its spawn the server builds two chests in a plot and gives the client conveyors. The client asks for a belt
// between them (NetPartOp BeltAdd): the server checks it, charges the conveyors and lays it, and every client gets the
// edit with the belt's id. A run through a chest is refused. Then the client takes the belt up (BeltRemove): refunded,
// gone from the plot. Then the server's own player lays and takes up belts and a tube (BeltTool_Place / Remove, #5877),
// reusing a run id: the client's replay of what it heard matches the server's plot. Checked: the server's plot, the client's inventory on the server, the PlotEdits the client got
// (replayed into a plot of its own, as a remote client applies them: the same belt, the same id) and the client's belt
// replica (the items' snapshot follows the new layout, #2059).
#include "scenario.h"
#include "belttool.h"
#include "buildtool.h"
#include "factory.h"
#include "hostserver.h"
#include "netclient.h"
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
constexpr uint16_t kPort = 27957;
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
    ConduitRun run;          // the run asked for
    std::string item;        // the conveyor item
    int cost = 0;
    double stockBefore = 0.0;
    uint32_t seq = 0;
    int beltId = 0;
    int refusedBefore = 0;
    bool skip = false, asked = false;
} S;

BeltClient::Key Key() { return { S.bodyNet, S.plot ? S.plot->id : 0u }; }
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
// Every belt edit the client heard for the plot, replayed into an empty plot of its own, as a remote client applies them:
// the server's runs, run for run (id, kind, material, points)?
bool ReplayMatches() {
    PlotSet own;
    Plot* mine = own.createAt(S.plot->id, Vector3{ 0.0f, 100.0f, 0.0f });
    if (!mine) return false;
    for (const MsgPlotEdit& x : S.cl.plotLog)
        if (x.plot == S.plot->id && (x.op == NetPartOp::BeltAdd || x.op == NetPartOp::BeltRemove || x.op == NetPartOp::TubeFilter)) NetClient_ApplyBeltEdit(*mine, x);
    return std::equal(mine->belts.begin(), mine->belts.end(), S.plot->belts.begin(), S.plot->belts.end(), [](const ConduitRun& a, const ConduitRun& b) {
        return a.id == b.id && a.kind == b.kind && a.material == b.material && a.points == b.points;
    });
}
}

SCENARIO("net/belt-edit") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-belt-edit.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 120.0;
    s.realTime = true; // (#1972, sync #2103) the join is over real sockets: a no-render run (#2130) outpaces it in sim time
    s.step("join as layer", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (#3435: a skip without GNS, a failure with it)
            Scenario_NotListening(c);
            S.skip = true; return true;
        }
        if (S.cl.state == NetClient::State::Idle) {
            S.cl.keepPlotLog = true;
            NetClient_Connect(S.cl, TextFormat("127.0.0.1:%d", kPort), "layer"); S.t0 = c.clock;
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
    s.step("the server builds two chests near the client and gives it conveyors", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        if (!b || b != c.body) { c.fail("the client isn't on the sandbox's body"); return true; }
        terrainTool.creative = true; // (the server's own player builds the chests free)
        const Vector3 dir = Vector3Normalize(S.cl.own.local.toFloat());
        const Vector3 pole = fabsf(dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
        const Vector3 east = Vector3Normalize(Vector3CrossProduct(pole, dir));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 3.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!b->plots) b->plots = std::make_unique<PlotSet>();
        S.plot = b->plots->plotFor(ground, 0.0f, true);
        S.bodyNet = b->netId;
        const bool ok = BuildTool_Place(*b, *S.plot, { PartType::Chest, { 0, 0, 0 }, 0 }, false)
                     && BuildTool_Place(*b, *S.plot, { PartType::Chest, { 6, 0, 0 }, 0 }, false);
        const int chestA = S.plot->partAt({ 0, 0, 0 }), chestB = S.plot->partAt({ 6, 0, 0 });
        if (!c.check("two chests placed", ok && chestA >= 0 && chestB >= 0)) return true;
        int xa = 0, xb = 6; // (factory/belts: A's east face to B's west face along z = 0)
        while (S.plot->partAt({ xa + 1, 0, 0 }) == chestA) ++xa;
        while (xb > 0 && S.plot->partAt({ xb - 1, 0, 0 }) == chestB) --xb;
        S.run.kind = ConduitKind::Belt; S.run.size = kBeltWidth; S.run.material = "basic"; S.run.points = { { xa * 8 + 6, 0, 4 }, { xb * 8, 0, 4 } };
        S.item = BeltTool_Item(S.run); S.cost = BeltTool_Cost(S.run);
        c.check("the client is given conveyors", Host_Give(S.cl.welcome.session, S.item, S.cost + 4));
        S.stockBefore = Host_InventoryAmount(S.cl.welcome.session, S.item);
        Look(c);
        return true;
    });
    s.step("the client asks for the belt: laid, charged, its edit heard with the server's id", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Look(c);
        Factory::Sync(c.world);
        if (!S.asked) {
            const ConduitPlaceResult fit = BeltTool_Check(*S.plot, S.run, BeltTool_Ground(*c.body, *S.plot));
            c.waitingFor("the run to fit locally: " + fit.why);
            if (!fit.ok) return false;
            S.seq = NetClient_RequestBelt(S.cl, *c.body, *S.plot, S.run, 0); S.asked = true; return false;
        }
        c.waitingFor(TextFormat("the BeltAdd edit (seq %u, %d plot edits heard, %d refused)", S.seq, S.cl.plotEdits, S.cl.partsRefused));
        const MsgPlotEdit* e = OwnEdit(NetPartOp::BeltAdd);
        if (!e) { if (S.cl.partsRefused) { c.fail("refused (" + RefusedWhy() + ")"); return true; } return false; }
        S.beltId = (int)e->belt.id;
        c.gt("the edit names the belt's id", S.beltId, 0);
        c.eq("the server's plot has one belt", (double)S.plot->belts.size(), 1);
        const ConduitRun* laid = S.plot->belts.empty() ? nullptr : &S.plot->belts[0];
        c.check("the server laid the run asked for, with that id", laid && laid->id == S.beltId && laid->points == S.run.points);
        c.near("the conveyors were charged (server-side inventory)", Host_InventoryAmount(S.cl.welcome.session, S.item), S.stockBefore - S.cost, 0.005);
        // As a remote client applies it, into a plot of its own: the same belt under the same id.
        PlotSet own;
        Plot* mine = own.createAt(S.plot->id, Vector3{ 0.0f, 100.0f, 0.0f });
        bool same = false;
        if (mine) for (const MsgPlotEdit& x : S.cl.plotLog) if (x.plot == S.plot->id && (x.op == NetPartOp::BeltAdd || x.op == NetPartOp::BeltRemove)) NetClient_ApplyBeltEdit(*mine, x);
        if (mine && mine->belts.size() == 1 && laid) same = mine->belts[0].id == laid->id && mine->belts[0].points == laid->points && mine->belts[0].material == laid->material;
        c.check("the edit replayed gives the same belt (id, points, material)", same);
        return true;
    });
    s.step("the client's belt replica follows the new layout", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Look(c);
        Factory::Sync(c.world);
        const BeltReplica* r = S.cl.belts.find(Key());
        c.waitingFor(TextFormat("a replica with the belt (%d snapshots)", S.cl.belts.snapshots));
        if (!r || r->lines().empty()) return false;
        c.gt("the replica has the belt's line", (double)r->lines().size(), 0);
        return true;
    });
    s.step("a run through a chest is refused, nothing charged", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Look(c);
        if (S.refusedBefore == 0) {
            S.refusedBefore = S.cl.partsRefused + 1; // the count once this one is refused
            ConduitRun bad = S.run; bad.points = { { 2, 0, 4 }, { 30, 0, 4 } }; // from inside chest A
            S.seq = NetClient_RequestBelt(S.cl, *c.body, *S.plot, bad, 0);
            S.stockBefore = Host_InventoryAmount(S.cl.welcome.session, S.item);
            return false;
        }
        c.waitingFor("the refusal");
        if (S.cl.partsRefused < S.refusedBefore) return false;
        c.check("refused (Blocked)", S.cl.partsRefused == S.refusedBefore && (S.cl.partRefusedWhy & (1u << (unsigned)NetPartRefusal::Blocked)), RefusedWhy());
        c.eq("still one belt", (double)S.plot->belts.size(), 1);
        c.near("nothing charged", Host_InventoryAmount(S.cl.welcome.session, S.item), S.stockBefore, 0.005);
        return true;
    });
    s.step("the client sets a tube's filter: the server checks it and everyone hears it (#1695)", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Look(c);
        static int tube = 0, refusedBefore = 0;
        if (tube == 0) {
            ConduitRun run; run.kind = ConduitKind::Tube; run.size = kTubeWidth; run.material = kTubeMaterial; run.points = { { 8, 0, 20 }, { 40, 0, 20 } };
            tube = S.plot->addRun(run); // (the server lays it: this checks the filter request alone)
            if (!c.check("the server has a tube", tube > 0)) return true;
            S.seq = NetClient_RequestTubeFilter(S.cl, *c.body, *S.plot, tube, { "stone" });
            return false;
        }
        const ConduitRun* r = nullptr;
        for (const ConduitRun& x : S.plot->belts) if (x.id == tube) r = &x;
        if (refusedBefore == 0) {
            c.waitingFor(TextFormat("the TubeFilter edit (%d refused)", S.cl.partsRefused));
            const MsgPlotEdit* e = OwnEdit(NetPartOp::TubeFilter);
            if (!e) { if (S.cl.partsRefused > 1) { c.fail("refused (" + RefusedWhy() + ")"); return true; } return false; }
            c.check("the server's run carries the filter", r && r->filter == std::vector<std::string>{ "stone" });
            c.check("the edit names the run and the filter", (int)e->belt.id == tube && e->belt.filter == std::vector<std::string>{ "stone" });
            refusedBefore = S.cl.partsRefused + 1;
            S.seq = NetClient_RequestTubeFilter(S.cl, *c.body, *S.plot, tube, { "no_such_item" });
            return false;
        }
        c.waitingFor("the refusal of an unknown item");
        if (S.cl.partsRefused < refusedBefore) return false;
        c.check("the filter is unchanged", r && r->filter == std::vector<std::string>{ "stone" });
        S.plot->removeBelt(tube);
        return true;
    });
    s.step("the server's own player lays and takes up a belt and a tube: the client hears each (#5877)", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Look(c);
        static int belt = 0, lastId = 0;
        if (lastId == 0) {
            auto lay = [&](int z, int variant) { // beside the client's belt, along its x, as the hotbar's item arms the tool
                ConduitRun run; run.points = { { S.run.points.front().x, 0, z }, { S.run.points.back().x, 0, z } };
                const int was = buildTool.variant;
                buildTool.variant = variant;
                std::string why;
                const bool ok = BeltTool_Place(*c.body, *S.plot, run, false, &why);
                buildTool.variant = was;
                c.check("the server's player lays a run", ok, why);
                return ok ? S.plot->belts.back().id : 0;
            };
            belt = lay(12, 0);
            const int tube = lay(20, kTubeVariant);
            c.check("the tube is taken up", BeltTool_Remove(*c.body, *S.plot, tube, false));
            lastId = lay(28, 0);
            c.eq("the newest run's id is reused", (double)lastId, (double)tube);
            c.check("two of the server's runs stay", belt > 0 && lastId > 0 && S.plot->belts.size() == 3);
            return false;
        }
        int heard = 0; // the server's own edits (session 0): three laid, one taken up
        for (const MsgPlotEdit& e : S.cl.plotLog)
            if (e.session == 0 && e.plot == S.plot->id && (e.op == NetPartOp::BeltAdd || e.op == NetPartOp::BeltRemove)) ++heard;
        c.waitingFor(TextFormat("4 belt edits from the server's player (%d heard)", heard));
        if (heard < 4) return false;
        c.check("the client's replay holds the server's runs, ids and all", ReplayMatches());
        // (leave the client's belt alone on the plot, for the last step)
        BeltTool_Remove(*c.body, *S.plot, lastId, false);
        BeltTool_Remove(*c.body, *S.plot, belt, false);
        return true;
    });
    s.step("the client takes the belt up: gone, refunded", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Look(c);
        static bool asked = false;
        if (!asked) { S.seq = NetClient_RequestBelt(S.cl, *c.body, *S.plot, ConduitRun{}, S.beltId); asked = true; return false; }
        c.waitingFor("the BeltRemove edit");
        const MsgPlotEdit* e = OwnEdit(NetPartOp::BeltRemove);
        if (!e) return false;
        c.eq("the edit names the belt", (double)e->belt.id, S.beltId);
        c.eq("the server's plot has no belt", (double)S.plot->belts.size(), 0);
        c.near("the conveyors were refunded", Host_InventoryAmount(S.cl.welcome.session, S.item), S.stockBefore + S.cost, 0.005);
        NetClient_Disconnect(S.cl);
        return true;
    });
}
