// net/host-structures (#5621): a structure the host builds reaches a player who had ALREADY joined, plots and ground
// both, and a later joiner, with equal hashes. The game hosts (--host; needs a GameNetworkingSockets build). bob joins,
// then the host goes to a rift end, whose arch is built round its player. A client in the host's process applies nothing,
// so bob's messages are replayed with the client's own functions over the ground and plots as they were when he joined;
// carol joins afterwards and her join snapshot's hashes are compared with the host's.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "plots.h"
#include "player.h"
#include "structures.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <map>
#include <memory>
#include <string>
#include <thread>
#include <vector>

namespace {
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27993;
struct State {
    NetClient bob, carol;
    Vector3 at{}, start{};
    bool skip = false;
    std::shared_ptr<const TerrainDeltas> ground; // as bob had it when he joined
    std::vector<uint8_t> plots;                  // the same for the plots ("": none)
    size_t heard = 0;
    double quietAt = -1.0;
} S;
void UpdateAll() { RealTime(); for (NetClient* n : { &S.bob, &S.carol }) if (n->state != NetClient::State::Idle) NetClient_Update(*n); }
// No site going down and nothing new heard by bob for `secs`.
bool Quiet(const ScenarioCtx& c, double secs) {
    const size_t heard = S.bob.plotLog.size() + S.bob.terrainLog.size();
    if (heard != S.heard || Structures_JobsPending() > 0 || !WorldIdle() || S.quietAt < 0.0) { S.heard = heard; S.quietAt = c.t; return false; }
    return c.t - S.quietAt > secs;
}
const Plot* RiftPlot(const ScenarioCtx& c) {
    if (c.body->plots)
        for (const auto& p : c.body->plots->plots)
            if (Vector3Distance(p->origin.toFloat(), S.at) < 8.0f) return p.get();
    return nullptr;
}
Vector3 Beside(const ScenarioCtx& c, float metres, float height) {
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Normalize(S.at), { 0, 1, 0 }));
    const Vector3 d = Vector3Normalize(Vector3Add(S.at, Vector3Scale(side, metres)));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + height);
}
std::map<uint64_t, uint64_t> GroundHashes(const TerrainDeltas& d) {
    std::map<uint64_t, uint64_t> out;
    for (TerrainDeltas::Key k : Regions_List(d)) out[(uint64_t)k] = Region_Hash(Region_Encode(d, k));
    return out;
}
uint64_t PlotsHash(const Planetoid& b) { return b.plots && b.plots->hasContent() ? Region_Hash(Plots_Blob(*b.plots)) : 0; }
}

SCENARIO("net/host-structures") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--host", "saves/scenario-net-host-structures.sav", "--port", std::to_string(kPort) };
    s.timeout = 600.0;
    s.realTime = true;

    s.step("bob joins before the rift is built", 180.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (S.bob.state == NetClient::State::Idle) {
            if (c.T < 1.0 || !WorldIdle()) return false;
            if (!Host_Listening()) { Scenario_NotListening(c); S.skip = true; return true; }
            S.bob.keepPlotLog = true;
            NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
        }
        UpdateAll();
        c.waitingFor(TextFormat("bob %s, syncing %d, %d site jobs", NetClient_StateName(S.bob.state), S.bob.syncing ? 1 : 0, Structures_JobsPending()));
        if (S.bob.state != NetClient::State::Joined || S.bob.syncing || !Quiet(c, 8.0)) return false;
        if (!c.check("Terra has a rift end", Structures_TestRiftEnd(*c.body, 0, S.at, S.start))) { S.skip = true; return true; }
        c.check("no rift plot on the host when bob joined", RiftPlot(c) == nullptr);
        S.ground = c.body->edits;
        if (c.body->plots && c.body->plots->hasContent()) S.plots = Plots_Blob(*c.body->plots);
        S.bob.plotLog.clear(); S.bob.terrainLog.clear();
        S.quietAt = -1.0;
        return true;
    });
    s.step("the host goes to the rift end: the arch is built", 300.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        static bool put = false;
        if (!put) { // on foot by it: sites are built round a player on foot
            put = true;
            player.flyMode = false;
            player.placeAt(c.world, *c.body, c.body->toWorld(Beside(c, 6.0f, 1.0f)));
        }
        const Plot* p = RiftPlot(c);
        c.waitingFor(TextFormat("the rift plot (%s, %d jobs, skip '%s')", p ? "there" : "not there", Structures_JobsPending(), Structures_LastSkip()));
        if (!p || p->partCount() == 0) { S.quietAt = -1.0; return false; }
        return Quiet(c, 8.0);
    });
    s.step("carol joins late", 120.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (S.carol.state == NetClient::State::Idle) NetClient_Connect(S.carol, TextFormat("127.0.0.1:%d", kPort), "carol");
        UpdateAll();
        c.waitingFor("carol's join snapshot");
        if (S.carol.state != NetClient::State::Joined || S.carol.syncing || !Quiet(c, 3.0)) return false;
        Planetoid& b = *c.body;
        const std::map<uint64_t, uint64_t> host = GroundHashes(*b.edits);
        const uint64_t hostPlots = PlotsHash(b);
        std::map<uint64_t, uint64_t> listed;
        uint64_t listedPlots = 0;
        for (const NetSyncEntry& e : S.carol.syncIndex) {
            if (e.body != b.netId) continue;
            if (e.kind == NetSyncKind::Region) listed[(uint64_t)e.key] = e.hash;
            else listedPlots = e.hash;
        }
        c.check("carol's snapshot has the host's ground", listed == host, TextFormat("%zu regions, the host %zu", listed.size(), host.size()));
        c.check("carol's snapshot has the host's plots", listedPlots == hostPlots && hostPlots != 0);
        c.eq("carol: entries with a wrong hash", S.carol.syncHashBad, 0);

        // bob: what he was told, over what he had.
        const std::shared_ptr<const TerrainDeltas> hostGround = b.edits;
        std::unique_ptr<PlotSet> hostSet = std::move(b.plots);
        b.edits = S.ground;
        if (!S.plots.empty()) c.check("bob's plots as he joined load", Plots_Install(b, S.plots));
        int other = 0;
        for (const MsgPlotEdit& e : S.bob.plotLog)
            if (e.body == b.netId && !NetClient_ApplyBuilt(b, e)) ++other;
        std::vector<TerrainEdit> edits;
        for (const MsgTerrainEdit& t : S.bob.terrainLog)
            if (t.body == b.netId) edits.push_back(NetClient_ToEdit(t));
        ApplyTerrainEdits(b, edits.data(), edits.size(), EditCause::Remote);
        const std::map<uint64_t, uint64_t> bobGround = GroundHashes(*b.edits);
        const uint64_t bobPlots = PlotsHash(b);
        b.edits = hostGround;
        b.plots = std::move(hostSet);
        c.note(TextFormat("bob was sent %zu plot edits and %zu terrain edits; %zu ground regions", S.bob.plotLog.size(), S.bob.terrainLog.size(), host.size()));
        c.check("the build changed the ground", GroundHashes(*S.ground) != host);
        c.eq("bob: plot edits of another kind", other, 0);
        c.check("bob, joined before, has the host's ground", bobGround == host, TextFormat("%zu regions, the host %zu", bobGround.size(), host.size()));
        c.check("bob, joined before, has the host's plots", bobPlots == hostPlots);
        NetClient_Disconnect(S.bob);
        NetClient_Disconnect(S.carol);
        return true;
    });
}
