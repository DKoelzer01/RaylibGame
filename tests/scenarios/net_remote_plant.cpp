// net/remote-plant (#5305): a joined player plants a sapling by request. The host checks it: a good request adds the record,
// takes one sapling and tells the client; a spot out of reach or too close to a plant is refused and the sapling is kept.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "treeplants.h"
#include "trees.h"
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
constexpr uint16_t kPort = 27981;
struct State {
    NetClient bob;
    uint64_t bodyNet = 0;
    Vector3 me{}, ground{}, far{};
    double t0 = 0.0;
    size_t records0 = 0;
    int treeMsgs0 = 0, stage = 0;
    bool skip = false;
} S;
void UpdateAll() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
bool Heard(const char* text) {
    for (const MsgChat& m : S.bob.chat) if (m.text.find(text) != std::string::npos) return true;
    return false;
}
size_t Records() { return gTreePlants.OnBody(S.bodyNet).size(); }
}

SCENARIO("net/remote-plant") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-remote-plant.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 300.0;
    s.realTime = true;
    s.step("bob joins with two saplings beside free soil", 200.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (S.bob.state == NetClient::State::Idle && (c.T < 1.0 || !WorldIdle())) return false; // (a planet streams on once bob is in)
        if (!Host_Listening()) {
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (!c.body->trees) // the sandbox has no foliage: give it the tree system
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
        const uint32_t bob = S.bob.welcome.session;
        Host_TestPutPlayerAt(c.world, bob, bob);
        uint64_t body = 0; DVec3 local;
        if (!c.check("bob is in the world on the host", Host_PlayerLocal(c.world, bob, body, local))) return true;
        if (!c.check("on the scenario's body", Planetoid::findNet(body) == c.body)) return true;
        S.bodyNet = body;
        S.me = local.toFloat();
        const Vector3 up = Vector3Normalize(S.me);
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
        const Vector3 north = Vector3CrossProduct(up, east);
        auto soil = [&](float nearest, float furthest, Vector3& out) { // the first spot of soil with ground, that far away
            for (float r = nearest; r <= furthest; r += 1.0f)
                for (int i = 0; i < 16; ++i) {
                    const float a = (float)i * 0.4f;
                    const Vector3 at = Vector3Normalize(Vector3Add(S.me, Vector3Add(Vector3Scale(east, r * cosf(a)), Vector3Scale(north, r * sinf(a)))));
                    uint64_t id = 0; Vector3 ground{};
                    if (!PlantedLocate(*c.field, *c.body->edits, Vector3Scale(at, c.field->radius + c.field->elevation(at)), id, ground)) continue;
                    const VoxelMaterial m = c.body->materialAt(Vector3Subtract(ground, Vector3Scale(at, 0.3f)));
                    if (m == VoxelMaterial::Grass || m == VoxelMaterial::Regolith) { out = ground; return true; }
                }
            return false;
        };
        if (!c.check("soil in reach and out of reach", soil(3.0f, 10.0f, S.ground) && soil(40.0f, 60.0f, S.far))) return true;
        Host_TestGive(bob, "sapling", 2);
        S.t0 = 0.0; // (the next step's clock starts at 0)
        S.stage = 1;
        return true;
    });
    s.step("bob plants, then is refused twice", 30.0, [](ScenarioCtx& c) {
        if (S.skip || S.stage == 0) return true;
        UpdateAll();
        const uint32_t bob = S.bob.welcome.session;
        auto send = [&](Vector3 at) { S.bob.chat.clear(); NetClient_PlantAction(S.bob, 4, S.bodyNet, 0, at, std::string()); S.t0 = c.t; ++S.stage; };
        if (S.stage == 1) { // bob beside the spot; the join's snapshot reaches him first
            c.waitingFor("bob settled");
            if (c.t - S.t0 < 1.0) {
                const Vector3 by = Vector3Add(S.ground, Vector3Scale(Vector3Normalize(S.ground), 1.5f));
                Host_TeleportPlayer(c.world, bob, S.bodyNet, DVec3{ by.x, by.y, by.z }, true);
                return false;
            }
            S.treeMsgs0 = S.bob.treePlantMsgs;
            S.records0 = Records();
            send(S.ground);
            return false;
        }
        if (c.t - S.t0 > 5.0) { c.fail(TextFormat("stage %d: no answer within 5 s (records %d, tree messages %d, chat '%s')", S.stage, (int)(Records() - S.records0), S.bob.treePlantMsgs - S.treeMsgs0, S.bob.chat.empty() ? "" : S.bob.chat.back().text.c_str())); return true; }
        if (S.stage == 2) {
            c.waitingFor("the planted record");
            if (Records() == S.records0 || S.bob.treePlantMsgs == S.treeMsgs0) return false;
            c.check("one record", Records() == S.records0 + 1);
            c.check("one sapling taken", Host_ItemCount(bob, "sapling") == 1);
            send(S.far);
            return false;
        }
        if (S.stage == 3) {
            c.waitingFor("the out-of-reach refusal");
            if (!Heard("out of reach")) return false;
            send(S.ground);
            return false;
        }
        c.waitingFor("the too-close refusal");
        if (!Heard("Too close") && !Heard("already growing")) return false;
        c.check("still one record", Records() == S.records0 + 1);
        c.check("the sapling is kept", Host_ItemCount(bob, "sapling") == 1);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
