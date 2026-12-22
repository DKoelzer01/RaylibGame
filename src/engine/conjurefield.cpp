#include "conjurefield.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"

#include "spelleditbudget.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace {
struct Field {
    uint32_t id = 0;
    uint64_t body = 0;   // NetId: the body may go (a world change) while the field stands
    uint64_t bodyId = 0;
    Vector3 centre{};
    float radius = 0.0f;
    double expiresAt = 0.0;
    int kind = -1;
};
std::vector<Field> gFields;
uint32_t gNextId = 1;
ConjuredFieldSink gSink;
ConjuredFieldShellTint gShellTint = nullptr;

// The budget's apply: resolve the body by NetId (it may be gone while the edit waited), apply, then the sink.
void ApplyDeferred(uint64_t netId, const TerrainEdit& e) {
    Planetoid* body = Planetoid::findNet(netId);
    if (!body) return;
    ApplyTerrainEdit(*body, e, EditCause::Conjure);
    if (gSink) gSink(*body, e);
}
struct BudgetRegistrar { BudgetRegistrar() { SpellEditBudget::SetApply(&ApplyDeferred); } };
BudgetRegistrar gBudgetRegistrar;

void Apply(Planetoid& body, const TerrainEdit& e) {
    if (!SpellEditBudget::Allow()) { SpellEditBudget::Defer(body.netId, e); return; } // (#3696) over the frame budget: defer, order kept
    ApplyTerrainEdit(body, e, EditCause::Conjure);
    if (gSink) gSink(body, e);
}
}

void ConjuredField_SetSink(ConjuredFieldSink sink) { gSink = std::move(sink); }

uint32_t ConjuredField_Conjure(Planetoid& body, Vector3 centre, float radius, double seconds, double now, int kind) {
    if (!(radius > 0.0f && radius <= kConjuredFieldMaxRadius) || !(seconds > 0.0 && seconds <= kConjuredFieldMaxSeconds) || body.netId == 0) return 0;
    TerrainEdit e{};
    e.fill = true; e.center = centre; e.radius = radius; e.paint = (int)VoxelMaterial::ManaField;
    Apply(body, e);
    const uint32_t id = gNextId++;
    gFields.push_back(Field{ id, body.netId, body.id, centre, radius, now + seconds, kind });
    return id;
}

int ConjuredField_Update(double now) {
    SpellEditBudget::BeginFrame(); // (#3696) new frame: the per-frame spell-edit budget resets
    SpellEditBudget::Drain();      // last frame's deferred edits first, in order, so the edit order never changes
    int expired = 0;
    // In the order they were conjured: overlapping fields unfill in a fixed order on every machine (the host's edits).
    for (size_t i = 0; i < gFields.size();) {
        const Field f = gFields[i];
        if (f.expiresAt > now) { ++i; continue; }
        gFields.erase(gFields.begin() + (std::ptrdiff_t)i);
        Planetoid* body = Planetoid::findNet(f.body);
        if (!body) continue;
        // Unfill clears every translucent point in the sphere: an overlapping field still standing loses that part
        // early (rare: two casts at one spot; refilled below so it keeps its shape until its own expiry).
        TerrainEdit e{};
        e.unfill = true; e.center = f.centre; e.radius = f.radius;
        Apply(*body, e);
        for (const Field& o : gFields)
            if (o.body == f.body && Vector3Distance(o.centre, f.centre) < o.radius + f.radius + 1.0f) {
                TerrainEdit r{};
                r.fill = true; r.center = o.centre; r.radius = o.radius; r.paint = (int)VoxelMaterial::ManaField;
                Apply(*body, r);
            }
        ++expired;
    }
    return expired;
}

int ConjuredField_Count() { return (int)gFields.size(); }

double ConjuredField_ExpiresAt(uint32_t id) {
    for (const Field& f : gFields) if (f.id == id) return f.expiresAt;
    return -1.0;
}

int ConjuredField_Kind(uint32_t id) {
    for (const Field& f : gFields) if (f.id == id) return f.kind;
    return -1;
}

void ConjuredField_SetShellTint(ConjuredFieldShellTint fn) { gShellTint = fn; }

Color ConjuredField_ShellTint(int kind) {
    if (gShellTint) return gShellTint(kind);
    return { 150, 175, 255, 255 }; // the shell's default tint (#2868)
}

std::vector<ConjuredFieldSphere> ConjuredField_InBox(uint64_t bodyId, const Vector3& lo, const Vector3& hi) {
    std::vector<ConjuredFieldSphere> out;
    for (const Field& f : gFields) {
        if (f.bodyId != bodyId) continue;
        const Vector3 c = { std::clamp(f.centre.x, lo.x, hi.x), std::clamp(f.centre.y, lo.y, hi.y), std::clamp(f.centre.z, lo.z, hi.z) };
        if (Vector3Distance(c, f.centre) <= f.radius) out.push_back({ f.centre, f.radius, f.kind });
    }
    return out;
}

int ConjuredField_NearestSurface(const std::vector<ConjuredFieldSphere>& spheres, const Vector3& p) {
    int best = -1;
    float bestDist = 0.0f;
    for (int i = 0; i < (int)spheres.size(); ++i) {
        const float d = fabsf(Vector3Distance(p, spheres[i].centre) - spheres[i].radius);
        if (best < 0 || d < bestDist) { best = i; bestDist = d; }
    }
    return best;
}

void ConjuredField_Clear() { gFields.clear(); SpellEditBudget::Clear(); }

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include <memory>
TEST(ConjuredField, FieldEditsOverTheFrameBudgetDeferAndDrainInOrder) {
    SpellEditBudget::Clear();
    auto body = std::make_unique<Planetoid>("unit", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, 60000.0f);
    body->netId = 424242; // findNet scans the registry by netId (world.cpp:246)
    int sinkCalls = 0;
    ConjuredField_SetSink([&sinkCalls](const Planetoid&, const TerrainEdit&) { ++sinkCalls; });
    const int cap = SpellEditBudget::kMaxEditsPerFrame;
    const int n = cap + 8;
    SpellEditBudget::BeginFrame();
    for (int i = 0; i < n; ++i) ConjuredField_Conjure(*body, Vector3{ (float)(i * 20), 0.0f, 0.0f }, 1.0f, 5.0, 0.0);
    EXPECT_EQ(sinkCalls, cap); // the first cap fills applied at once; the last 8 deferred
    ConjuredField_Update(5.0);
    EXPECT_EQ(sinkCalls, 2 * cap); // the 8 fills drained, then cap - 8 unfills applied; 16 unfills deferred
    EXPECT_EQ(ConjuredField_Count(), 0);
    ConjuredField_Update(6.0);
    EXPECT_EQ(sinkCalls, 2 * n); // the drain finished: every edit applied, in order
    ConjuredField_SetSink(nullptr);
    ConjuredField_Clear();
}

TEST(ConjuredField, ConjurePassesItsKindToTheField) {
    ConjuredField_Clear();
    auto body = std::make_unique<Planetoid>("unit", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0, 0, 0 }, 1.0f, 43u, 60000.0f);
    body->netId = 434343;
    const uint32_t id = ConjuredField_Conjure(*body, Vector3{0,0,0}, 1.0f, 5.0, 0.0, 2);
    EXPECT_NE(id, 0u);
    EXPECT_EQ(ConjuredField_Kind(id), 2);
    const uint32_t idNoKind = ConjuredField_Conjure(*body, Vector3{0,0,0}, 1.0f, 5.0, 0.0);
    EXPECT_EQ(ConjuredField_Kind(idNoKind), -1);
    EXPECT_EQ(ConjuredField_Kind(999999), -1);
    ConjuredField_Clear();
}

static Color TestShellTint(int kind) { return { (unsigned char)(100 + kind), 7, 9, 255 }; }

TEST(ConjuredField, InBoxAndNearestSurfacePickTheFieldAPointLiesOn) {
    ConjuredField_Clear();
    auto bodyA = std::make_unique<Planetoid>("unit", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0, 0, 0 }, 1.0f, 44u, 60000.0f);
    bodyA->netId = 454545;
    ConjuredField_Conjure(*bodyA, Vector3{0,0,0}, 2.0f, 5.0, 0.0, 2);
    ConjuredField_Conjure(*bodyA, Vector3{7,0,0}, 1.0f, 5.0, 0.0, 9);
    auto bodyB = std::make_unique<Planetoid>("unit", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0, 0, 0 }, 1.0f, 45u, 60000.0f);
    bodyB->netId = 454546;
    ConjuredField_Conjure(*bodyB, Vector3{0,0,0}, 1.0f, 5.0, 0.0, 7);

    const auto both = ConjuredField_InBox(bodyA->id, Vector3{-1,-1,-1}, Vector3{8,1,1});
    ASSERT_EQ(both.size(), 2u); // the other body's field is not in it
    EXPECT_EQ(both[ConjuredField_NearestSurface(both, Vector3{2,0,0})].kind, 2);
    EXPECT_EQ(both[ConjuredField_NearestSurface(both, Vector3{6,0,0})].kind, 9);
    EXPECT_EQ(both[ConjuredField_NearestSurface(both, Vector3{0,-2.2f,0})].kind, 2); // a little off the surface
    EXPECT_TRUE(ConjuredField_InBox(bodyA->id, Vector3{3,3,3}, Vector3{4,4,4}).empty());
    EXPECT_EQ(ConjuredField_NearestSurface({}, Vector3{0,0,0}), -1);
    ConjuredField_Clear();
}

static Color TestShellTint(int kind) { return { (unsigned char)(100 + kind), 7, 9, 255 }; }

TEST(ConjuredField, ShellTintHookReturnsTheRegisteredTintOrTheDefault) {
    ConjuredField_SetShellTint(nullptr);
    Color def = ConjuredField_ShellTint(3);
    EXPECT_EQ(def.r, 150);
    EXPECT_EQ(def.g, 175);
    EXPECT_EQ(def.b, 255);
    EXPECT_EQ(def.a, 255);

    ConjuredField_SetShellTint(&TestShellTint);
    Color c = ConjuredField_ShellTint(4);
    EXPECT_EQ(c.r, 104);
    EXPECT_EQ(c.g, 7);
    EXPECT_EQ(c.b, 9);
    EXPECT_EQ(c.a, 255);

    ConjuredField_SetShellTint(nullptr);
    ConjuredField_Clear();
}
#endif
