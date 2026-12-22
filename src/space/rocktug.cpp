#include "rocktug.h"
#include "beltcapture.h"
#include "plots.h"
#include "scene.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
bool IsBeltRock(const Planetoid& p) {
    return p.kind == BodyKind::Asteroid && p.orbitParent && p.ringRock < 0 && !p.vehicle && !p.freeFall;
}

void Act(RockTug::Objects& objects, const Planetoid& base, const DVec3& tug) {
    Planetoid* best = nullptr;
    double bestRange = 0.0;
    for (auto& obj : objects) {
        auto* p = dynamic_cast<Planetoid*>(obj.get());
        if (!p || p == &base || !IsBeltRock(*p)) continue;
        if (p->captured && p->tetheredAt < 0.0) continue; // anchored: done
        const double range = std::max(0.0, (p->worldPos - tug).length() - (double)p->radius * p->scale);
        const double rel = p->captured ? 0.0 : (double)Vector3Length(Vector3Subtract(p->linearVelocity, base.linearVelocity));
        if (!BeltCapture::CanCapture(range, rel) || (best && range >= bestRange)) continue;
        best = p; bestRange = range;
    }
    if (!best) return;
    if (!best->captured) {
        best->linearVelocity = base.linearVelocity;
        best->captured = true;
        best->capturedAccum = 0.0;
        best->tetheredAt = WorldTime();
    } else if (WorldTime() - best->tetheredAt >= RockTug::kTetherSeconds && CaptureAnchor(*best)) {
        best->tetheredAt = -1.0;
    }
}
}

void RockTug::Step(Objects& objects) {
    for (auto& obj : objects) {
        auto* body = dynamic_cast<Planetoid*>(obj.get());
        if (!body || !body->plots) continue;
        for (auto& pl : body->plots->plots)
            for (const Part& part : pl->parts) {
                if (part.type != PartType::RockTug) continue;
                const Vector3 centre{ (part.origin.x + 1.0f) * kCellSize, (part.origin.y + 1.0f) * kCellSize, (part.origin.z + 1.0f) * kCellSize };
                Act(objects, *body, body->toWorldD(DVec3(pl->toBody(centre))));
            }
    }
}

void RockTug::Update(Scene& world) {
    static double last = 0.0;
    const double now = WorldTime();
    if (now >= last && now - last < 0.5) return;
    last = now;
    Step(world.objects);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include <gtest/gtest.h>
#include <memory>

namespace {
Planetoid* AddBody(RockTug::Objects& objects, const char* name, DVec3 at, float radius) {
    auto b = std::make_unique<Planetoid>(name, at, std::make_shared<EmptyField>(radius), radius);
    Planetoid* p = b.get();
    p->vehicle = false; // (the EmptyField constructor makes a vehicle)
    objects.push_back(std::move(b));
    return p;
}
}

// (#1279 part 4) A tug captures the rock in range (velocity match), anchors it after the tether time, and
// leaves a rock out of range or too fast alone.
TEST(RockTug, CapturesThenAnchors) {
    RockTug::Objects world; // (a Scene needs a window)
    const double t0 = WorldTime();
    Planetoid* parent = AddBody(world, "tug-parent", DVec3(-1.0e6, 0.0, 0.0), 10.0f);
    parent->surfaceGravity = 9.8f; parent->gravityRadius = 10000.0f;
    Planetoid* base = AddBody(world, "tug-base", DVec3(0.0, 0.0, 0.0), 10.0f);
    base->plots = std::make_unique<PlotSet>();
    Plot* plot = base->plots->plotFor({ 0.0f, 10.0f, 0.0f }, 0.0f, true);
    ASSERT_NE(plot, nullptr);
    ASSERT_GE(plot->place(Part{ PartType::RockTug, Int3{ 0, 0, 0 }, 0 }), 0);
    auto rockAt = [&](const char* name, DVec3 at, float speed) {
        Planetoid* r = AddBody(world, name, at, 10.0f);
        r->orbitParent = parent; r->orbitParentId = parent->id;
        r->linearVelocity = { speed, 0.0f, 0.0f };
        return r;
    };
    Planetoid* rock = rockAt("tug-rock", DVec3(0.0, 80.0, 0.0), 3.0f);
    Planetoid* fast = rockAt("tug-fast", DVec3(0.0, 50.0, 0.0), 6.0f);
    Planetoid* distant = rockAt("tug-far", DVec3(0.0, 500.0, 0.0), 0.0f);
    RockTug::Step(world);
    EXPECT_TRUE(rock->captured);
    EXPECT_FLOAT_EQ(rock->linearVelocity.x, 0.0f) << "matched to the tug's body";
    EXPECT_FALSE(fast->captured);
    EXPECT_FALSE(distant->captured);
    RockTug::Step(world);
    EXPECT_GE(rock->tetheredAt, 0.0) << "still tethered before the tether time";
    SetWorldTime(t0 + RockTug::kTetherSeconds + 1.0);
    RockTug::Step(world);
    EXPECT_LT(rock->tetheredAt, 0.0) << "anchored";
    EXPECT_NEAR(Vector3Length(rock->linearVelocity), std::sqrt(9.8 * 1.0e8 / (rock->worldPos - parent->worldPos).length()), 0.01);
    SetWorldTime(t0);
}
#endif
