#include "rocktug.h"
#include "beltcapture.h"
#include "net.h"
#include "netid.h"
#include "plots.h"
#include "ring.h"
#include "scene.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <optional>
#include <unordered_set>

namespace {
bool IsBeltRock(const Planetoid& p) {
    return p.kind == BodyKind::Asteroid && p.orbitParent && !p.vehicle && !p.freeFall;
}

double RangeTo(const Planetoid& p, const DVec3& tug) { // from the tug to the rock's surface
    return std::max(0.0, (p.worldPos - tug).length() - (double)p.radius * p.scale);
}

void Release(Planetoid& p) { // back to the analytic orbit (advanceBodies)
    p.captured = false;
    p.capturedAccum = 0.0;
    p.tetheredAt = -1.0;
}

void Act(RockTug::Objects& objects, const RockTug::Tug& tug) {
    Planetoid* best = nullptr;
    double bestRange = 0.0;
    for (auto& obj : objects) {
        auto* p = dynamic_cast<Planetoid*>(obj.get());
        if (!p || p == tug.base || !IsBeltRock(*p)) continue;
        if (p->captured && p->tetheredAt < 0.0) continue; // anchored: done
        const double range = RangeTo(*p, tug.pos);
        const double rel = p->captured ? 0.0 : (double)Vector3Length(Vector3Subtract(p->linearVelocity, tug.base->linearVelocity));
        if (!BeltCapture::CanCapture(range, rel) || (best && range >= bestRange)) continue;
        best = p; bestRange = range;
    }
    if (!best) return;
    if (!best->captured) {
        best->linearVelocity = tug.base->linearVelocity;
        best->captured = true;
        best->capturedAccum = 0.0;
        best->tetheredAt = WorldTime();
    } else if (WorldTime() - best->tetheredAt >= RockTug::kTetherSeconds && CaptureAnchor(*best)) {
        best->tetheredAt = -1.0;
    }
}

std::optional<MsgRockTugState> gMirror;

Planetoid* PromoteRingRock(Scene* world, uint64_t netId) {
    if (!world || NetId_Kind(netId) != NetKind::RingRock) return nullptr;
    const uint32_t hash = (uint32_t)(NetId_Value(netId) >> 32);
    for (auto& ring : Rings())
        if (NetId_NameHash(ring->name.c_str()) == hash) return ring->ensurePromoted(*world, (int)(uint32_t)netId);
    return nullptr;
}
}

void RockTug::StepTugs(Objects& objects, const std::vector<Tug>& tugs) {
    for (auto& obj : objects) {
        auto* p = dynamic_cast<Planetoid*>(obj.get());
        if (!p || !p->captured || p->tetheredAt < 0.0) continue;
        bool held = false;
        for (const Tug& t : tugs) held = held || (t.base != p && BeltCapture::CanCapture(RangeTo(*p, t.pos), 0.0));
        if (!held) Release(*p);
    }
    for (const Tug& t : tugs) Act(objects, t);
}

void RockTug::Step(Objects& objects) {
    std::vector<Tug> tugs;
    for (auto& obj : objects) {
        auto* body = dynamic_cast<Planetoid*>(obj.get());
        if (!body || !body->plots) continue;
        for (auto& pl : body->plots->plots)
            for (const Part& part : pl->parts) {
                if (part.type != PartType::RockTug) continue;
                const Vector3 centre{ (part.origin.x + 1.0f) * kCellSize, (part.origin.y + 1.0f) * kCellSize, (part.origin.z + 1.0f) * kCellSize };
                tugs.push_back({ body, body->toWorldD(DVec3(pl->toBody(centre))) });
            }
    }
    StepTugs(objects, tugs);
}

MsgRockTugState RockTug::State(const Objects& objects) {
    MsgRockTugState m;
    m.worldTime = WorldTime();
    for (const auto& obj : objects) {
        const auto* p = dynamic_cast<const Planetoid*>(obj.get());
        if (p && p->captured && p->netId && m.rocks.size() < kNetRockTugMax)
            m.rocks.push_back({ p->netId, p->worldPos, p->linearVelocity, p->tetheredAt >= 0.0 });
    }
    return m;
}

void RockTug::SetMirror(const MsgRockTugState& m) { gMirror = m; }

void RockTug::Apply(Objects& objects, const MsgRockTugState& m, Scene* world, Promote promote) {
    const double late = std::clamp(WorldTime() - m.worldTime, 0.0, 2.0); // s the message is old on this clock
    std::unordered_set<const Planetoid*> listed;
    for (const NetTugRock& k : m.rocks) {
        Planetoid* rock = nullptr;
        for (auto& obj : objects)
            if (auto* p = dynamic_cast<Planetoid*>(obj.get()); p && p->netId == k.id) { rock = p; break; }
        if (!rock && promote) rock = promote(world, k.id); // (may grow `objects`)
        if (!rock) continue;
        rock->captured = true;
        rock->capturedAccum = 0.0;
        rock->worldPos = k.pos + DVec3(k.vel) * late;
        rock->linearVelocity = k.vel;
        rock->tetheredAt = k.tethered ? m.worldTime : -1.0;
        listed.insert(rock);
    }
    for (auto& obj : objects)
        if (auto* p = dynamic_cast<Planetoid*>(obj.get()); p && p->captured && !listed.count(p)) Release(*p);
}

void RockTug::Update(Scene& world) {
    if (!Net_IsAuthority()) {
        if (!gMirror) return;
        Apply(world.objects, *gMirror, &world, PromoteRingRock);
        gMirror.reset();
        world.syncRenderPositions();
        return;
    }
    static double next = 0.0;
    const double now = WorldTime();
    if (now < next && next - now <= 1.0) return; // (a load can step the clock back)
    next = now + 0.5;
    Step(world.objects);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
std::unique_ptr<Planetoid> Body(DVec3 at, float radius) {
    auto b = std::make_unique<Planetoid>("unit", at, Vector3{ 0, 0, 0 }, 1.0f, 42u, radius);
    b->vehicle = false;
    return b;
}
struct RingWorld { // a parent, the body a tug stands on and a promoted ring rock 40 m from it, co-moving
    std::unique_ptr<Planetoid> parent = Body(DVec3(0, 0, 0), 1000.0f);
    RockTug::Objects objects;
    Planetoid* base = nullptr;
    Planetoid* rock = nullptr;
    DVec3 tug;
    RingWorld() {
        objects.push_back(Body(DVec3(4.0e6, 0, 0), 20.0f));
        base = static_cast<Planetoid*>(objects.back().get());
        tug = base->worldPos + DVec3(0.0, 20.0, 0.0);
        objects.push_back(Body(tug + DVec3(0.0, 40.0, 0.0), 10.0f));
        rock = static_cast<Planetoid*>(objects.back().get());
        rock->kind = BodyKind::Asteroid;
        rock->ringNo = 0; rock->ringRock = 7;
        rock->netId = NetId_Make(NetKind::RingRock, ((uint64_t)NetId_NameHash("belt") << 32) | 7u);
        rock->orbitParent = parent.get(); rock->orbitParentId = parent->id;
    }
};
}

TEST(RockTug, TethersARingRockAndReleasesItWithoutATug) {
    RingWorld w;
    RockTug::StepTugs(w.objects, { { w.base, w.tug } });
    ASSERT_TRUE(w.rock->captured);
    EXPECT_GE(w.rock->tetheredAt, 0.0);
    RockTug::StepTugs(w.objects, {}); // the tug is removed
    EXPECT_FALSE(w.rock->captured);
    EXPECT_LT(w.rock->tetheredAt, 0.0);
}

TEST(RockTug, ReleasesATetheredRockOutOfRangeButNotAnAnchoredOne) {
    RingWorld w;
    RockTug::StepTugs(w.objects, { { w.base, w.tug } });
    ASSERT_TRUE(w.rock->captured);
    w.rock->worldPos = w.tug + DVec3(0.0, 500.0, 0.0);
    RockTug::StepTugs(w.objects, { { w.base, w.tug } });
    EXPECT_FALSE(w.rock->captured);
    w.rock->captured = true; w.rock->tetheredAt = -1.0; // anchored
    RockTug::StepTugs(w.objects, {});
    EXPECT_TRUE(w.rock->captured);
}

// The client's world is its own: the message crosses the wire, a rock it has not built yet is promoted (late join), and
// a rock the host no longer holds is released.
TEST(RockTug, AClientMirrorsTheHostsHeldRocks) {
    RingWorld host, client;
    RockTug::StepTugs(host.objects, { { host.base, host.tug } });
    ASSERT_TRUE(host.rock->captured);
    host.rock->worldPos = host.rock->worldPos + DVec3(3.0, 0.0, 0.0);
    host.rock->linearVelocity = { 0.0f, 0.0f, 2.0f };

    NetWriter wire;
    NetWrite(wire, RockTug::State(host.objects));
    NetReader rd(wire.bytes.data() + 1, wire.bytes.size() - 1);
    MsgRockTugState got;
    ASSERT_TRUE(NetRead(rd, got));
    ASSERT_EQ(got.rocks.size(), 1u);

    static std::unique_ptr<Object> instance; // the client's rock before it has a body
    instance = std::move(client.objects.back());
    client.objects.pop_back();
    static RockTug::Objects* into = nullptr;
    into = &client.objects;
    RockTug::Apply(client.objects, got, nullptr, [](Scene*, uint64_t) -> Planetoid* {
        into->push_back(std::move(instance));
        return static_cast<Planetoid*>(into->back().get());
    });
    ASSERT_EQ(client.objects.size(), 2u);
    EXPECT_TRUE(client.rock->captured);
    EXPECT_GE(client.rock->tetheredAt, 0.0);
    EXPECT_NEAR((client.rock->worldPos - host.rock->worldPos).length(), 0.0, 1e-6);
    EXPECT_FLOAT_EQ(client.rock->linearVelocity.z, 2.0f);

    RockTug::Apply(client.objects, MsgRockTugState{}, nullptr, nullptr);
    EXPECT_FALSE(client.rock->captured);
}
#endif
