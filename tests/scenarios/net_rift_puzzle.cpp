// net/rift-puzzle (#3859): a joined player and the host player fill the rift arches. The game hosts (--host; needs a
// GameNetworkingSockets build) and one in-process client, "bob", joins before any arch is built. Checked, with the server
// deciding: a stump does not break; an early keystone is not placed or charged; a wrong block stays and refunds; a filled
// arch without relics stays unlit, and a break then drops the keystone. Races, each queued in one tick (the host
// player's placing runs at once, bob's request on the server's next update): the keystone before the last piece drops;
// both placing the keystone, one inventory pays; the last piece before bob's keystone and E, one repair.
#include "scenario.h"
#include "buildtool.h"
#include "hostserver.h"
#include "inventory.h"
#include "netclient.h"
#include "net.h"
#include "plots.h"
#include "player.h"
#include "structures.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <memory>
#include <thread>
#include <vector>

namespace {
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27997;
struct State {
    NetClient bob;
    std::unique_ptr<Player> p;
    long long stepped = 0;
    Vector3 end[2]{}, start{};
    double sentAt = -1.0, settledAt = -1.0;
    int answers = 0, refused = 0, filled = 0, parts = 0;
    bool skip = false;
} S;

void Step(ScenarioCtx& c) {
    RealTime();
    NetClient_Update(S.bob);
    if (!S.p || S.bob.state != NetClient::State::Joined) return;
    for (; S.stepped < SimTick(); ++S.stepped) { PlayerInput in; in.enabled = true; NetClient_Step(S.bob, c.world, *S.p, in); }
}
uint32_t Bob() { return S.bob.welcome.session; }
int BobHas(const char* item) { return Host_ItemCount(Bob(), item); }
int BobRelics() { return BobHas("ancient_relic") + BobHas("relic_shard") + BobHas("relic_dust"); }
int HostRelics() { return inventory.count("ancient_relic") + inventory.count("relic_shard") + inventory.count("relic_dust"); }
RiftArch Arch(ScenarioCtx& c, int k) { RiftArch a; Structures_RiftArch(*c.body, S.start, k, a); return a; }
Plot* ArchPlot(ScenarioCtx& c, int k) { const RiftArch a = Arch(c, k); return a.plot && c.body->plots ? c.body->plots->byId(a.plot) : nullptr; }
int Parts(ScenarioCtx& c, int k) { const Plot* p = ArchPlot(c, k); return p ? p->partCount() : 0; }
Part Keystone(ScenarioCtx& c, int k) {
    for (const RiftPiece& rp : Arch(c, k).pieces) if (rp.keystone) return rp.part;
    return {};
}
std::vector<Part> Open(ScenarioCtx& c, int k) { // the missing pieces but the keystone
    std::vector<Part> out;
    for (const RiftPiece& rp : Arch(c, k).pieces) if (!rp.keystone && rp.state == RiftCell::Missing) out.push_back(rp.part);
    return out;
}
int IndexOf(ScenarioCtx& c, int k, const Part& p) {
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(p, fp);
    return ArchPlot(c, k)->partAt(fp.front().first);
}
void BobPlaces(ScenarioCtx& c, int k, const Part& p) { NetClient_RequestPart(S.bob, *c.body, ArchPlot(c, k), {}, p, false, -1); }
void BobBreaks(ScenarioCtx& c, int k, int at) { Plot* plot = ArchPlot(c, k); NetClient_RequestPart(S.bob, *c.body, plot, {}, plot->parts[at], true, at); }
bool HostPlaces(ScenarioCtx& c, int k, const Part& p) { return BuildTool_Place(*c.body, *ArchPlot(c, k), p, true); }
// `act` once, then true a second later, when the server has answered.
template <class F> bool Once(ScenarioCtx& c, F&& act) {
    if (S.sentAt < 0.0) {
        S.answers = S.bob.riftResultMsgs; S.refused = S.bob.partsRefused;
        S.sentAt = c.t;
        act();
        return false;
    }
    if (c.t - S.sentAt < 1.0) return false;
    S.sentAt = -1.0;
    return true;
}
bool Dropped() { return S.bob.riftResultMsgs == S.answers + 1 && S.bob.lastRift.code == NetRiftCode::KeystoneDropped; }
bool Arrive(ScenarioCtx& c, int k) {
    if (S.settledAt < 0.0) {
        const Vector3 up = Vector3Normalize(S.end[k]);
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, { 0, 1, 0 }));
        const Vector3 d = Vector3Normalize(Vector3Add(S.end[k], Vector3Scale(side, 3.0f)));
        const Vector3 at = Vector3Scale(d, c.field->radius + c.field->elevation(d) + 1.5f);
        Host_TeleportPlayer(c.world, Bob(), c.body->netId, DVec3{ at.x, at.y, at.z }, false);
        S.settledAt = c.t;
    }
    const auto it = S.bob.riftEnds.find({ c.body->netId, (uint8_t)k });
    c.waitingFor(TextFormat("end %d: %d parts, told %s, %d jobs", k, Parts(c, k), it != S.bob.riftEnds.end() ? "yes" : "no", Structures_JobsPending()));
    if (!ArchPlot(c, k) || Structures_JobsPending() > 0 || it == S.bob.riftEnds.end() || it->second.plot == 0) { if (c.t - S.settledAt > 5.0) S.settledAt = -1.0; return false; }
    if (c.t - S.settledAt < 4.0) return false;
    S.settledAt = -1.0;
    return true;
}
}

SCENARIO("net/rift-puzzle") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--host", "saves/scenario-net-rift-puzzle.sav", "--port", std::to_string(kPort) };
    s.timeout = 600.0;
    s.realTime = true;

    s.step("bob joins", 180.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (S.bob.state == NetClient::State::Idle) {
            if (c.T < 1.0 || !WorldIdle()) return false;
            if (!Host_Listening()) { Scenario_NotListening(c); S.skip = true; return true; }
            NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
        }
        Step(c);
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (S.bob.state != NetClient::State::Joined || S.bob.syncing || !S.bob.haveOwn) return false;
        Planetoid* b = Planetoid::findNet(S.bob.own.body);
        if (!c.check("bob is on the scenario's body", b == c.body) || !c.check("Terra has two rift ends", Structures_TestRiftEnd(*c.body, 0, S.end[0], S.start) && Structures_TestRiftEnd(*c.body, 1, S.end[1], S.start))) { S.skip = true; return true; }
        c.check("no arch is built yet", Parts(c, 0) == 0);
        S.p = std::make_unique<Player>();
        S.p->spawnOn(c.world, *b, b->dirToWorld(Vector3Normalize(S.bob.own.local.toFloat())));
        S.p->applyNetState(c.world, NetClient_FromMsg(S.bob.own));
        S.stepped = SimTick();
        return true;
    });
    s.step("bob goes to the first end: built round him, its plot and state told", 300.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Step(c);
        if (!Arrive(c, 0)) return false;
        c.eq("stumps", Parts(c, 0), 4);
        Host_TestGive(Bob(), "quartz_block", 12); Host_TestGive(Bob(), "amethyst_block", 2); Host_TestGive(Bob(), "stone_brick", 1);
        inventory.add("quartz_block", 12); inventory.add("amethyst_block", 2);
        for (const char* item : { "ancient_relic", "relic_shard", "relic_dust" }) inventory.remove(item, inventory.count(item));
        return true;
    });
    s.step("a stump does not break", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Step(c);
        if (!Once(c, [&] { BobBreaks(c, 0, 0); })) return false;
        c.check("refused", S.bob.partsRefused == S.refused + 1);
        c.eq("stumps still", Parts(c, 0), 4);
        return true;
    });
    s.step("an early keystone falls: not placed, not charged", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Step(c);
        if (!Once(c, [&] { BobPlaces(c, 0, Keystone(c, 0)); })) return false;
        c.check("KeystoneDropped", Dropped());
        c.eq("parts", Parts(c, 0), 4);
        c.eq("quartz blocks", BobHas("quartz_block"), 12);
        return true;
    });
    s.step("a wrong block stays, and breaks back", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Step(c);
        static int stage = 0;
        static Part wrong;
        if (stage == 0) {
            if (!Once(c, [&] { wrong = Open(c, 0).front(); wrong.material = (uint8_t)BuildMaterialForItem("stone_brick"); BobPlaces(c, 0, wrong); })) return false;
            c.eq("parts with the wrong block", Parts(c, 0), 5);
            const RiftArch a = Arch(c, 0);
            c.eq("cells wrong", (double)std::count_if(a.pieces.begin(), a.pieces.end(), [](const RiftPiece& rp) { return rp.state == RiftCell::Wrong; }), 1);
            stage = 1;
            return false;
        }
        if (!Once(c, [&] { BobBreaks(c, 0, IndexOf(c, 0, wrong)); })) return false;
        c.eq("parts after", Parts(c, 0), 4);
        c.eq("stone brick back", BobHas("stone_brick"), 1);
        return true;
    });
    s.step("bob fills the arch with no relics: unlit; a break drops the keystone", 90.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Step(c);
        static int stage = 0;
        static Part broken;
        if (stage == 0) { // the 8, one every 0.5 s (the server takes 4 parts a second)
            static double next = 0.0;
            const std::vector<Part> open = Open(c, 0);
            if (open.empty()) { stage = 1; return false; }
            if (c.t >= next) { next = c.t + 0.5; BobPlaces(c, 0, open.front()); }
            return false;
        }
        if (stage == 1) {
            if (!Once(c, [&] { BobPlaces(c, 0, Keystone(c, 0)); })) return false;
            c.eq("parts of the filled arch", Parts(c, 0), 13);
            c.check("unlit", !Structures_RiftEndRepaired(c.body->name, 0));
            stage = 2;
            return false;
        }
        if (!Once(c, [&] {
                for (const RiftPiece& rp : Arch(c, 0).pieces) if (!rp.keystone && !rp.stump) broken = rp.part;
                S.filled = BobHas("quartz_block") + BobHas("amethyst_block");
                BobBreaks(c, 0, IndexOf(c, 0, broken));
            })) return false;
        c.check("KeystoneDropped", Dropped());
        c.eq("the piece and the keystone are off", Parts(c, 0), 11);
        c.eq("both refunded", BobHas("quartz_block") + BobHas("amethyst_block"), S.filled + 2);
        for (auto [item, n] : { std::pair{ "ancient_relic", 1 }, std::pair{ "relic_shard", 1 }, std::pair{ "relic_dust", 2 } }) {
            Host_TestGive(Bob(), item, n);
            inventory.add(item, n);
        }
        return true;
    });
    s.step("same tick: the host's keystone before bob's last piece: it falls", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Step(c);
        if (!Once(c, [&] {
                BobPlaces(c, 0, Open(c, 0).front());
                c.check("the host's keystone is not placed", !HostPlaces(c, 0, Keystone(c, 0)));
            })) return false;
        c.eq("parts: bob's piece alone", Parts(c, 0), 12);
        c.check("unlit", !Structures_RiftEndRepaired(c.body->name, 0));
        c.eq("nobody's relics", BobRelics() + HostRelics(), 8);
        return true;
    });
    s.step("same tick: both place the keystone: one pays, the other is refused", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Step(c);
        if (!Once(c, [&] {
                const Part key = Keystone(c, 0);
                BobPlaces(c, 0, key);
                c.check("the host's keystone goes in", HostPlaces(c, 0, key));
            })) return false;
        c.check("bob's is refused", S.bob.partsRefused == S.refused + 1 && (S.bob.partRefusedWhy & (1u << (unsigned)NetPartRefusal::Blocked)));
        c.check("repaired", Structures_RiftEndRepaired(c.body->name, 0));
        c.eq("the host's relics are taken", HostRelics(), 0);
        c.eq("bob's are not", BobRelics(), 4);
        c.check("bob is told", S.bob.riftEnds[{ c.body->netId, 0 }].repaired);
        c.check("and hears the host's repair", S.bob.riftResultMsgs == S.answers + 1 && S.bob.lastRift.code == NetRiftCode::Repaired);
        return true;
    });
    s.step("bob goes to the other end", 300.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Step(c);
        if (!Arrive(c, 1)) return false;
        Host_TestGive(Bob(), "quartz_block", 12); Host_TestGive(Bob(), "amethyst_block", 2);
        inventory.add("quartz_block", 12); inventory.add("amethyst_block", 2);
        inventory.add("relic_shard", 1); inventory.add("relic_dust", 2);
        return true;
    });
    s.step("same tick: the host's last piece, then bob's keystone and E: one repair", 90.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Step(c);
        static int stage = 0;
        if (stage == 0) {
            static double next = 0.0;
            const std::vector<Part> open = Open(c, 1);
            if (open.size() <= 1) { stage = 1; return false; }
            if (c.t >= next) { next = c.t + 0.5; BobPlaces(c, 1, open.front()); }
            return false;
        }
        if (!Once(c, [&] {
                const Part key = Keystone(c, 1);
                BobPlaces(c, 1, key);
                NetClient_SendRift(S.bob, NetRiftOp::Complete, c.body->netId, 1);
                c.check("the host's last piece goes in", HostPlaces(c, 1, Open(c, 1).front()));
            })) return false;
        c.eq("parts of the arch", Parts(c, 1), 13);
        c.check("repaired", Structures_RiftEndRepaired(c.body->name, 1));
        c.check("E after it: AlreadyRepaired", S.bob.lastRift.code == NetRiftCode::AlreadyRepaired, TextFormat("code %d", (int)S.bob.lastRift.code));
        c.eq("bob pays for the second end: shard 1, dust 2", BobRelics(), 1); // the first end's ancient relic stays
        c.eq("the host pays nothing", HostRelics(), 3);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
