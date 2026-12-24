// net/craft-chests (#3912): a joined client asks the host to craft one item with useChests=true, and the host pays the
// shortfall out of the chests near it (hostserver.cpp ChestsNear, within kChestRange 10.0 m). The crafter joins, a
// chest with an iron ingot in it is laid at its feet and the craft comes back; a second chest ~20 m off is out of range, so
// the same request is refused ("Missing items for iron_plate") and that chest keeps its ingots. He leaves and rejoins and is
// sent the near chest's view again.
// The game hosts (--host; needs a GameNetworkingSockets build, else one SKIP check passes).
#include "scenario.h"
#include "factory.h"
#include "hostserver.h"
#include "inventory.h"
#include "net.h"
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
constexpr uint16_t kPort = 27972;
constexpr float kFarMetres = 20.0f; // (m) past the host's 10.0 m chest range: the second request has to be refused
// A frame at most every 1/60 s of wall time (as net/trap-plate: a socket client polled thousands of times a second floods).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client, not a deadline
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
struct State {
    NetClient cl;
    Inventory inv;                        // what the server's deltas land in (attached before the first craft)
    std::unique_ptr<Player> p;
    long long stepped = 0;
    double t0 = 0.0;
    uint64_t body = 0;
    uint32_t plotId = 0;
    int chest = -1;                       // the part index of the chest at its feet
    int recipe = -1;                      // the iron_plate row of recipes.txt
    bool skip = false;
    bool sent = false;                    // the current step's craft has gone out (a step body re-runs until it returns true)
    size_t chatFrom = 0;                  // chat lines before the second request: only a new refusal counts
    uint32_t farPlot = 0;
    bool left = false, rejoined = false;
    int farChest = -1;
} S;
bool ClientFrame(ScenarioCtx& c) {
    RealTime(); NetClient_Update(S.cl);
    if (S.cl.state != NetClient::State::Joined) { c.fail("the client lost the server"); return false; }
    if (S.p) for (; S.stepped < SimTick(); ++S.stepped) { PlayerInput in; NetClient_Step(S.cl, c.world, *S.p, in); }
    return true;
}
bool Heard(const NetClient& n, size_t from, const char* text) { for (size_t i = from; i < n.chat.size(); ++i) if (n.chat[i].text.find(text) != std::string::npos) return true; return false; }
std::string ChatTail(const NetClient& n) { std::string out; const size_t from = n.chat.size() > 4 ? n.chat.size() - 4 : 0; for (size_t i = from; i < n.chat.size(); ++i) out += (out.empty() ? "" : " | ") + n.chat[i].text; return out.empty() ? std::string("-") : out; }
int ChestIngot(uint64_t body, uint32_t plot, int part) {
    for (const auto& kv : Factory::ChestContents(body, plot, part)) if (kv.first == "iron_ingot") return kv.second;
    return 0;
}
bool NearChestHeard() { // the client's last chest view is the near chest, emptied
    const MsgMachineView& v = S.cl.lastMachineView;
    if (v.plot != S.plotId || v.part != S.chest || !v.view.valid) return false;
    for (const auto& slot : v.view.inSlots) if (slot.second > 0) return false;
    return true;
}
// The crafter's feet on the host, body-local (where its own player stands: the chest range is measured from there).
bool FeetOn(ScenarioCtx& c, Vector3& feetLocal) {
    uint64_t bodyNet; DVec3 local;
    if (!Host_PlayerLocal(c.world, S.cl.welcome.session, bodyNet, local)) return false;
    Planetoid* b = Planetoid::findNet(bodyNet);
    if (!b) return false;
    S.body = b->id; // Factory keys bodies by Planetoid::id, not netId (#3912)
    feetLocal = local.toFloat(); // already body-local
    return true;
}
// A chest laid where `at` points: net/alt-recipe's surface math, the plot's cell from toPlot over kCellSize.
bool ChestAt(ScenarioCtx& c, Planetoid& b, const Vector3& at, uint32_t& plotId, int& part) {
    if (!b.plots) b.plots = std::make_unique<PlotSet>();
    Plot* plot = b.plots->plotFor(at, 0.0f, true);
    if (!plot) return false;
    const Vector3 p = plot->toPlot(at);
    part = plot->place(Part{ PartType::Chest, Int3{ (int)floorf(p.x / kCellSize), (int)floorf(p.y / kCellSize), (int)floorf(p.z / kCellSize) }, 0, 0 });
    if (part < 0) return false;
    plotId = plot->id;
    return true;
}
}

SCENARIO("net/craft-chests") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-craft-chests.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 120.0;
    s.realTime = true; // (#1972) joins over real sockets

    s.step("crafter joins and stands on the sandbox body", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (the harness has no SKIP verdict: one passing check, said plainly)
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.cl.state == NetClient::State::Idle) {
            S.cl.inventory = &S.inv; // before any craft: the server's deltas land in this copy
            NetClient_Connect(S.cl, TextFormat("127.0.0.1:%d", kPort), "crafter");
            S.t0 = c.clock;
        }
        RealTime(); NetClient_Update(S.cl);
        c.waitingFor("the client to join and get its state");
        if (S.cl.state != NetClient::State::Joined || !S.cl.haveOwn) {
            if (c.clock - S.t0 > 30.0) c.fail(TextFormat("not joined after 30 s (state %d)", (int)S.cl.state));
            return false;
        }
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        if (!c.check("the client's body is the sandbox's", b == c.body)) return true;
        if (!S.p) {
            S.p = std::make_unique<Player>();
            S.p->spawnOn(c.world, *b, b->dirToWorld(Vector3Normalize(S.cl.own.local.toFloat())));
            S.stepped = SimTick();
        }
        Vector3 feet;
        return c.check("the host keeps the crafter on that body", FeetOn(c, feet));
    });

    s.step("a chest with an ingot is laid at its feet", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        c.waitingFor("the host to apply the crafter's first input"); // until then its feet lag the turning planet (#856)
        if (S.cl.own.ackInput == 0) return false;
        Vector3 feet;
        if (!c.check("the crafter's feet are known on the host", FeetOn(c, feet))) return true;
        if (!ChestAt(c, *c.body, feet, S.plotId, S.chest)) { c.fail("no chest laid at the crafter's feet"); return true; }
        c.check("an iron ingot went to the crafter", Host_TestGive(S.cl.welcome.session, "iron_ingot", 1)); // server-side only: no client delta
        for (size_t i = 0; i < itemDB.recipes().size(); ++i) if (itemDB.recipes()[i].output == "iron_plate") { S.recipe = (int)i; break; }
        if (S.recipe < 0) { c.fail("no iron_plate recipe"); return true; }
        const Recipe& rc = itemDB.recipes()[S.recipe];
        c.check("iron_plate is two iron ingots", rc.inputs.size() == 1 && rc.inputs[0].first == "iron_ingot" && rc.inputs[0].second == 2);
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::Insert(S.body, S.plotId, S.chest, "iron_ingot", 1);
        Factory::WaitTicks(5);
        c.eq("the near chest holds the ingot", (double)ChestIngot(S.body, S.plotId, S.chest), 1);
        return true;
    });

    s.step("the craft pays from the chest in range", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        if (!S.sent) {
            S.sent = true; S.t0 = c.clock;
            NetClient_Craft(S.cl, S.recipe, "iron_plate", 1, true, false); // useChests: what the inventory lacks comes from the chests near it
        }
        c.waitingFor("the plate to come back from the host");
        if (S.inv.count("iron_plate") < 1 || S.cl.inventoryDeltas < 1) {
            if (c.clock - S.t0 > 10.0) c.fail(TextFormat("no iron_plate after 10 s (%d plate, %d deltas; last chat: %s)", S.inv.count("iron_plate"), S.cl.inventoryDeltas, ChatTail(S.cl).c_str()));
            return false;
        }
        c.eq("the host made the plate", Host_InventoryAmount(S.cl.welcome.session, "iron_plate"), 1);
        // The host's inventory: Host_TestGive sends no delta, so the client's copy never held the first ingot.
        c.eq("the crafter's ingot paid for it", Host_InventoryAmount(S.cl.welcome.session, "iron_ingot"), 0);
        c.eq("the near chest is emptied", (double)ChestIngot(S.body, S.plotId, S.chest), 0);
        S.sent = false;
        return true;
    });

    s.step("a chest 20 m off is out of range: refused", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        if (!S.sent) {
            Vector3 feet;
            if (!c.check("the crafter's feet are known on the host", FeetOn(c, feet))) return true;
            const Vector3 up = Vector3Normalize(feet);
            const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
            const Vector3 at = Vector3Normalize(Vector3Add(up, Vector3Scale(east, kFarMetres / c.field->radius))); // (an angle: unit up + metres over radius)
            const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f); // (m above the field)
            if (!ChestAt(c, *c.body, ground, S.farPlot, S.farChest)) { c.fail("no chest laid 20 m off"); return true; }
            Factory::Sync(c.world);
            Factory::WaitTicks(3);
            Factory::Insert(S.body, S.farPlot, S.farChest, "iron_ingot", 2);
            Factory::WaitTicks(5);
            c.eq("the far chest holds its ingots", (double)ChestIngot(S.body, S.farPlot, S.farChest), 2);
            S.t0 = c.clock;
            S.chatFrom = S.cl.chat.size();
            S.sent = true;
            NetClient_Craft(S.cl, S.recipe, "iron_plate", 1, true, false);
        }
        c.waitingFor("the refusal for the far chest");
        if (!Heard(S.cl, S.chatFrom, "Missing items for iron_plate")) {
            if (c.clock - S.t0 > 4.0) c.fail(TextFormat("no refusal after 4 s (last chat: %s)", ChatTail(S.cl).c_str()));
            return false;
        }
        c.eq("the host still holds one plate", Host_InventoryAmount(S.cl.welcome.session, "iron_plate"), 1);
        c.eq("the client still holds one plate", (double)S.inv.count("iron_plate"), 1);
        c.eq("the far chest keeps its ingots", (double)ChestIngot(S.body, S.farPlot, S.farChest), 2);
        S.t0 = c.clock;
        return true;
    });

    // The near chest does not change while he is away, so only a forgotten record sends its view to the new client.
    s.step("he rejoins: the host tells him the near chest again", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!S.left) { // first he has its view as it now is: emptied
            if (!ClientFrame(c)) return true;
            c.waitingFor("the emptied near chest's view");
            if (!NearChestHeard()) {
                if (c.clock - S.t0 > 10.0) c.fail("no view of the emptied near chest after 10 s");
                return false;
            }
            NetClient_Disconnect(S.cl);
            S.left = true; S.t0 = c.clock;
            return false;
        }
        RealTime();
        if (c.clock - S.t0 < 1.0) { NetClient_Update(S.cl); c.waitingFor("the crafter away"); return false; }
        if (!S.rejoined) { S.rejoined = true; S.cl = NetClient{}; NetClient_Connect(S.cl, TextFormat("127.0.0.1:%d", kPort), "crafter"); }
        NetClient_Update(S.cl);
        c.waitingFor(TextFormat("crafter %s, the chest's view", NetClient_StateName(S.cl.state)));
        if (!(S.cl.state == NetClient::State::Joined && NearChestHeard())) {
            if (c.clock - S.t0 > 20.0) c.fail(TextFormat("no chest view after the rejoin (crafter %s)", NetClient_StateName(S.cl.state)));
            return false;
        }
        NetClient_Disconnect(S.cl);
        return true;
    });

    s.step("the transport stayed sound", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.cl);
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        return true;
    });
}
