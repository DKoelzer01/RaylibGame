// net/rock-tug (#1279 part 4): a joined player places the rock tug; the host's tug tethers a ring rock in range and
// then anchors it, and the client is told of the held rock. The game hosts (--host; needs a GameNetworkingSockets
// build, else one SKIP check passes) and one in-process client, "tugger", joins. The sandbox has no Belt, so the server
// makes a one-rock ring by hand (a distant parent with weak gravity, so the rock drifts at ~3 m/s) 80 m above the
// client. The client shares this process's world, so what it does with the message is the unit test's
// (RockTug.AClientMirrorsTheHostsHeldRocks); here it only has to receive it.
#include "scenario.h"
#include "factory.h"
#include "hostserver.h"
#include "netclient.h"
#include "player.h"
#include "plots.h"
#include "ring.h"
#include "bodies.h"
#include "netid.h"
#include "rocktug.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <memory>
#include <string>
#include <thread>

namespace {
constexpr uint16_t kPort = 27976;
// A frame at most every 1/60 s of wall time (net/belt-edit: a client sending inputs faster is a flood the server kicks).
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
    uint64_t parentId = 0, rockId = 0, rockNet = 0;
    bool skip = false;
} S;

bool ClientFrame(ScenarioCtx& c) {
    RealTime(); NetClient_Update(S.cl);
    if (S.cl.state != NetClient::State::Joined) { c.fail("the client lost the server"); return false; }
    if (S.p) for (; S.stepped < SimTick(); ++S.stepped) { PlayerInput in; NetClient_Step(S.cl, c.world, *S.p, in); }
    return true;
}
Planetoid* AddBody(Scene& world, const char* name, DVec3 at, float radius) {
    auto b = std::make_unique<Planetoid>(name, at, std::make_shared<EmptyField>(radius), radius);
    Planetoid* p = b.get();
    p->parent = &world.rootObject;
    p->vehicle = false; // (the EmptyField constructor makes a vehicle)
    world.objects.push_back(std::move(b));
    return p;
}
}

SCENARIO("net/rock-tug") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-rock-tug.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 120.0;
    s.realTime = true; // (#1972) joins over real sockets
    s.step("join as tugger", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (the harness has no SKIP verdict: one passing check, said plainly)
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.cl.state == NetClient::State::Idle) { NetClient_Connect(S.cl, TextFormat("127.0.0.1:%d", kPort), "tugger"); S.t0 = c.clock; }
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
    s.step("a rock above the client; the client places the tug", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Planetoid* b = Planetoid::findNet(S.cl.own.body);
        if (!b || b != c.body) { c.fail("the client isn't on the sandbox's body"); return true; }
        b->spin = { 0, 0, 0 }; // (a spinning planet carries the tug out of range of the still rock within the tether time)
        const Vector3 dir = Vector3Normalize(S.cl.own.local.toFloat());
        const Vector3 pole = fabsf(dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
        const Vector3 east = Vector3Normalize(Vector3CrossProduct(pole, dir));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 3.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        const DVec3 above = b->toWorldD(DVec3(Vector3Add(ground, Vector3Scale(at, 80.0f))));
        Planetoid* parent = AddBody(c.world, "tug-parent", DVec3{}, 10.0f);
        parent->surfaceGravity = 0.1f; parent->gravityRadius = 10000.0f; // ~3 m/s circular at 1e6 m
        BodyDef def; def.name = "tugbelt"; def.count = 1; def.radius = 10.0f; def.sizeMin = def.sizeMax = 1.0f;
        def.extent = 0.0f; def.thickness = 0.0f; def.orbitAltitude = 1.0e6f - 10.0f; def.maxSpinDegPerSec = 0.0f;
        Rings().push_back(std::make_unique<RingSystem>(def, *parent, 1u, (int)Rings().size()));
        RingSystem& ring = *Rings().back();
        parent->worldPos = above - (ring.rockPosition(0) - parent->worldPos); // the rock starts 80 m above the client
        Planetoid* rock = ring.ensurePromoted(c.world, 0);
        if (!rock) { c.fail("the ring rock was not built"); return true; }
        S.rockNet = rock->netId;
        S.parentId = parent->id; S.rockId = rock->id;
        c.check("the client is given a rock tug", Host_Give(S.cl.welcome.session, "rock_tug", 1));
        NetClient_RequestPart(S.cl, *b, nullptr, ground, Part{ PartType::RockTug, Int3{ 0, 0, 0 }, 0 }, false, -1);
        return true;
    });
    s.step("the server places the tug and it tethers the rock", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Planetoid* rock = Planetoid::find(S.rockId);
        if (!rock) { c.fail("the rock is gone"); return true; }
        c.waitingFor(TextFormat("the tether (%d refused)", S.cl.partsRefused));
        if (S.cl.partsRefused) { c.fail("the tug was refused"); return true; }
        if (!rock->captured) return false;
        bool placed = false;
        if (c.body->plots) for (auto& pl : c.body->plots->plots) for (const Part& part : pl->parts) placed = placed || part.type == PartType::RockTug;
        c.check("the server placed the client's tug", placed);
        c.check("the rock is tethered, not yet anchored", rock->tetheredAt >= 0.0);
        c.check("the rock is a ring rock", rock->ringRock == 0);
        c.near("velocity matched to the tug's body", Vector3Distance(rock->linearVelocity, c.body->linearVelocity), 0.0, 0.1);
        return true;
    });
    s.step("the tether time passes and the tug anchors the rock", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        Planetoid* rock = Planetoid::find(S.rockId);
        Planetoid* parent = Planetoid::find(S.parentId);
        if (!rock || !parent) { c.fail("the rock is gone"); return true; }
        c.waitingFor("the anchor, and the client told of it");
        if (rock->tetheredAt >= 0.0) return false;
        const NetTugRock* told = nullptr;
        for (const NetTugRock& k : S.cl.lastRockTug.rocks) if (k.id == S.rockNet && !k.tethered) told = &k;
        if (!told) return false;
        c.check("the client hears of the anchored rock", S.cl.rockTugMsgs > 0);
        const double v = std::sqrt(0.1 * 1.0e8 / (rock->worldPos - parent->worldPos).length());
        c.near("anchored at circular speed", Vector3Length(rock->linearVelocity), v, 0.5);
        const uint64_t rockId = S.rockId, parentId = S.parentId; // (not left in the world for the closing save)
        Rings().pop_back(); // the hand-made ring, before its bodies
        auto& objs = c.world.objects;
        objs.erase(std::remove_if(objs.begin(), objs.end(), [&](const auto& o) {
            const auto* p = dynamic_cast<const Planetoid*>(o.get());
            return p && (p->id == rockId || p->id == parentId);
        }), objs.end());
        return true;
    });
}
