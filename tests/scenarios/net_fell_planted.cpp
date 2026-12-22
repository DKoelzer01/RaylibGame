// net/fell-planted (#5337): a joined player fells a planted tree. The host must not throw, the record goes, both removal
// messages reach the client, and the feller gets logs and Woodcutting XP as for a wild tree.
// Then he plants the dropped sapling from his side (#5305).
#include "scenario.h"
#include "claims.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "inventory.h"
#include "terraintool.h"
#include "treeplants.h"
#include "trees.h"
#include "woodspecies.h"
#include "world.h"
#include <raymath.h>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time (as net/late-join-lag: a client polled thousands of times a second floods).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client, not a deadline
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27979;
struct State {
    NetClient bob;
    uint64_t bodyNet = 0, plant = 0;
    Vector3 ground{};
    std::string log; // the planted species' log item
    double t0 = 0.0, xp0 = 0.0;
    int logs0 = 0, plantLists0 = 0, treeMsgs0 = 0, saplings0 = 0;
    uint32_t claim = 0;
    bool skip = false, sent = false;
} S;
void UpdateAll() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
}

SCENARIO("net/fell-planted") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-fell-planted.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 300.0;
    s.realTime = true;
    s.step("bob joins; a tree is planted by him on the host", 200.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (S.bob.state == NetClient::State::Idle && (c.T < 1.0 || !WorldIdle())) return false; // (a planet streams on once bob is in)
        if (!Host_Listening()) {
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (!c.body->trees) // the sandbox has no foliage (a planet takes ~10 min to load on a busy box): give it the tree system
            c.body->trees = std::make_unique<TreeSystem>(std::dynamic_pointer_cast<const PlanetField>(c.body->field), 1u);
        if (S.bob.state == NetClient::State::Idle) {
            const std::string addr = TextFormat("127.0.0.1:%d", kPort);
            NetClient_Connect(S.bob, addr.c_str(), "bob");
            S.t0 = c.clock;
        }
        UpdateAll();
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (S.bob.state != NetClient::State::Joined) {
            if (c.clock - S.t0 > 90.0) c.fail("bob not joined after 90 s");
            return false;
        }
        Host_TestPutPlayerAt(c.world, S.bob.welcome.session, S.bob.welcome.session);
        uint64_t body = 0; DVec3 local;
        if (!c.check("bob is in the world on the host", Host_PlayerLocal(c.world, S.bob.welcome.session, body, local))) return true;
        if (!c.check("on the scenario's body", Planetoid::findNet(body) == c.body)) return true;
        S.bodyNet = body;
        const Vector3 me = local.toFloat();
        const Vector3 up = Vector3Normalize(me);
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
        const Vector3 north = Vector3CrossProduct(up, east);
        Inventory inv;
        inv.add("sapling", 1);
        std::string why;
        for (int i = 0; i < 64 && inv.count("sapling") > 0; ++i) { // the first free spot of soil in reach
            const float a = (float)i * 0.8f, r = 2.0f + (float)(i % 8);
            const Vector3 at = Vector3Normalize(Vector3Add(me, Vector3Add(Vector3Scale(east, r * cosf(a)), Vector3Scale(north, r * sinf(a)))));
            uint64_t id = 0; Vector3 ground{};
            if (!PlantedLocate(*c.field, *c.body->edits, Vector3Scale(at, c.field->radius + c.field->elevation(at)), id, ground)) continue;
            if (TerrainTool_PlantSaplingFor(inv, *c.body, ground, &why)) { S.plant = id; S.ground = ground; }
        }
        if (!c.check(TextFormat("a sapling was planted by bob (%s)", why.c_str()), S.plant != 0)) return true;
        S.t0 = 0.0;
        return true;
    });
    s.step("bob fells it", 30.0, [](ScenarioCtx& c) {
        if (S.skip || S.plant == 0) return true;
        UpdateAll();
        const uint32_t bob = S.bob.welcome.session;
        if (!S.sent) {
            Plant p;
            c.waitingFor("the planted tree in the host's tile");
            if (!c.body->trees->findPlant(S.plant, p)) return false;
            if (S.t0 == 0.0) S.t0 = c.t;
            const Vector3 by = Vector3Add(S.ground, Vector3Scale(Vector3Normalize(S.ground), 1.5f));
            if (c.t - S.t0 < 1.0) { // bob beside the tree; the join's snapshot and the planting reach him first
                Host_TeleportPlayer(c.world, bob, S.bodyNet, DVec3{ by.x, by.y, by.z }, true);
                return false;
            }
            S.log = WoodSpeciesInfo(SpeciesOfVariant(p.variant)).log;
            S.logs0 = Host_ItemCount(bob, S.log);
            S.xp0 = Host_TestXpOf(bob, "woodcutting");
            S.plantLists0 = S.bob.plantLists;
            S.treeMsgs0 = S.bob.treePlantMsgs;
            NetClient_PlantAction(S.bob, 1, S.bodyNet, S.plant, S.ground, std::string());
            S.sent = true;
            S.t0 = c.t;
            return false;
        }
        c.waitingFor(TextFormat("bob to hear it (lists %d, tree messages %d)", S.bob.plantLists - S.plantLists0, S.bob.treePlantMsgs - S.treeMsgs0));
        if (S.bob.plantLists == S.plantLists0 || S.bob.treePlantMsgs == S.treeMsgs0) {
            if (c.t - S.t0 > 5.0) c.fail("bob did not hear of the felling within 5 s");
            return false;
        }
        Plant p;
        c.check("the record is gone", gTreePlants.Find(S.bodyNet, S.plant) == nullptr);
        c.check("the tree no longer stands on the host", !c.body->trees->findPlant(S.plant, p));
        c.gt("bob got logs", Host_ItemCount(bob, S.log) - S.logs0, 0);
        c.gt("bob got woodcutting XP", Host_TestXpOf(bob, "woodcutting") - S.xp0, 0.0);
        S.sent = false;
        return true;
    });
    s.step("a claim on the cell's ground refuses a sapling asked for just outside it (#5305)", 30.0, [](ScenarioCtx& c) {
        if (S.skip || S.plant == 0) return true;
        UpdateAll();
        const uint32_t bob = S.bob.welcome.session;
        if (!S.sent) {
            const Vector3 up = Vector3Normalize(S.ground);
            const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
            const Vector3 north = Vector3CrossProduct(up, east);
            Vector3 beside{};
            float off = 0.0f;
            for (int i = 0; i < 8 && off == 0.0f; ++i) { // a point beside the cell's ground that snaps to the same cell
                const float a = (float)i * PI / 4.0f;
                const Vector3 at = Vector3Add(S.ground, Vector3Add(Vector3Scale(east, 0.3f * cosf(a)), Vector3Scale(north, 0.3f * sinf(a))));
                uint64_t id = 0; Vector3 ground{};
                if (PlantedLocate(*c.field, *c.body->edits, at, id, ground) && id == S.plant) { beside = at; off = 0.3f; }
            }
            if (!c.check("a second point in the same cell", off > 0.0f)) return true;
            std::string why;
            S.claim = Claims_Make(77, 1, c.body->name, S.ground, off * 0.5f, 1, why);
            if (!c.check(TextFormat("another team claims the cell's ground (%s)", why.c_str()), S.claim != 0)) return true;
            c.check("the asked point is outside the claim", Claims_At(c.body->name, beside) == nullptr);
            S.saplings0 = Host_ItemCount(bob, "sapling");
            S.bob.chat.clear();
            NetClient_PlantAction(S.bob, 2, S.bodyNet, 0, beside, "sapling");
            S.sent = true;
            S.t0 = c.t;
            return false;
        }
        c.waitingFor("the claim's refusal");
        bool refused = false;
        for (const MsgChat& m : S.bob.chat) refused = refused || m.text.find("claimed") != std::string::npos;
        if (!refused && !gTreePlants.Find(S.bodyNet, S.plant) && c.t - S.t0 <= 5.0) return false;
        c.check("bob is told the land is claimed", refused);
        c.check("nothing was planted", gTreePlants.Find(S.bodyNet, S.plant) == nullptr);
        c.eq("bob keeps his sapling", Host_ItemCount(bob, "sapling"), S.saplings0);
        Claims_Remove(S.claim);
        S.sent = false;
        return true;
    });
    s.step("bob plants the sapling the tree gave him (#5305)", 30.0, [](ScenarioCtx& c) {
        if (S.skip || S.plant == 0) return true;
        UpdateAll();
        const uint32_t bob = S.bob.welcome.session;
        if (!S.sent) {
            S.saplings0 = Host_ItemCount(bob, "sapling");
            S.treeMsgs0 = S.bob.treePlantMsgs;
            if (!c.check("the felled tree gave bob a sapling", S.saplings0 > 0)) return true;
            // The joined client's own call: as a client, with the request main.cpp wires to the connection.
            Inventory mine;
            mine.add("sapling", 1);
            std::string why;
            const NetRole role = gNetRole;
            gNetRole = NetRole::Client;
            gSaplingRequest = [](Planetoid& b, Vector3 ground) { NetClient_PlantAction(S.bob, 2, b.netId, 0, ground, "sapling"); };
            const bool asked = TerrainTool_PlantSaplingFor(mine, *c.body, S.ground, &why);
            gSaplingRequest = nullptr;
            gNetRole = role;
            if (!c.check(TextFormat("the client asks the host (%s)", why.c_str()), asked)) return true;
            S.sent = true;
            S.t0 = c.t;
            return false;
        }
        c.waitingFor("the planted record");
        if (!gTreePlants.Find(S.bodyNet, S.plant) || S.bob.treePlantMsgs == S.treeMsgs0 || Host_ItemCount(bob, "sapling") == S.saplings0) {
            if (c.t - S.t0 > 5.0) c.fail("the sapling was not planted on the host within 5 s");
            return false;
        }
        c.eq("one sapling taken from bob", S.saplings0 - Host_ItemCount(bob, "sapling"), 1);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
