// Placeholder humanoid settlers (#3776 slice 2 part 1): the definitions of settlerbody.h.
#include "settlerbody.h"
#include "net.h" // (#310) gNetRole: a client receives its settlers by replication (part 3)
#include "scene.h"    // Scene::objects: which bodies are in this scene
#include "worldtypes.h" // Planetoid: the body each settler stands on
#include <algorithm>
#include <cmath>    // cosf, sinf: the heading to facing
#include <vector>

std::vector<Settler>& Settlers() { static std::vector<Settler> v; return v; }

// Jitter RNG: the Rand01 construction of src/space/animals.cpp:335, fixed seed so the spawn order is reproducible
// (part 2 moves it to the host's world RNG).
static uint32_t sRng = 0x5EED;
static float Rand() { sRng = sRng * 1664525u + 1013904223u; return (sRng >> 8) * (1.0f / 16777216.0f); }

int Settler_Spawn(const std::string& bodyName, const SettlerGoals& goals) {
    if (gNetRole == NetRole::Client) return 0; // a client receives settlers by replication (part 3)
    // Where they land: beds first, then the kitchen furniture, then the workshops.
    std::vector<Vector3> pts;
    for (const Vector3& p : goals.bed) pts.push_back(p);
    for (const Vector3& p : goals.table) pts.push_back(p);
    for (const Vector3& p : goals.work) pts.push_back(p);
    if (pts.empty()) return 0;
    const int room = kSettlerCap - (int)Settlers().size();
    const int n = std::min((int)pts.size(), room);
    if (n <= 0) return 0;
    for (int i = 0; i < n; ++i) {
        const Vector3& p = pts[i];
        // One draw per axis, mapped to [-1,1] and scaled by spread / sqrt(3): the offset length stays <= kSettlerSpawnSpread.
        const float sx = (Rand() * 2.0f - 1.0f) * (kSettlerSpawnSpread / 1.7320508f);
        const float sy = (Rand() * 2.0f - 1.0f) * (kSettlerSpawnSpread / 1.7320508f);
        const float sz = (Rand() * 2.0f - 1.0f) * (kSettlerSpawnSpread / 1.7320508f);
        Settler s;
        s.netId = NetId_Allocate(NetKind::Settler);
        s.body = bodyName;
        s.pos = DVec3(p.x + sx, p.y + sy, p.z + sz);
        Settlers().push_back(s);
    }
    return n;
}

// (#3776 slice 2 part 1) One settler as an avatar state, drawn through the avatar rig like a humanoid creature
// (HumanoidOf, src/space/animals.cpp:3347). worldPos absolute, up/facing world unit vectors.
AvatarState Settler_AvatarOf(const Settler& s, DVec3 worldPos, Vector3 up, Vector3 facing) {
    AvatarState av;
    // Keyed like a humanoid creature's (animals.cpp:3349): the 0x40000000 bit separates it from player sessions.
    av.session = 0x40000000u | (uint32_t)(s.netId & 0x3FFFFFFFu);
    av.position = worldPos; // absolute world (body->toWorldD of s.pos), as AvatarState.position
    av.up = up; av.facing = facing;
    av.velocity = Vector3Scale(facing, s.moveSpeed); // the rig blends idle->walk by this; kSettlerWalkSpeed (1.5 m/s) is a full walk
    // Model stays "" (the default "avatar:player" rig), posture Stand, grounded true: the placeholder until #3167.
    return av;
}

// (#3776 slice 2 part 1) Append one avatar state per settler whose body is in world. Append semantics: `out` is never
// cleared, the caller owns it.
void Settler_SubmitArt(Scene& world, std::vector<AvatarState>& out) {
    for (const Settler& s : Settlers()) {
        // The BodyNamed construction of animals.cpp:345-348; no header declares it, so the loop is inlined here.
        Planetoid* body = nullptr;
        for (auto& o : world.objects) if (auto* p = dynamic_cast<Planetoid*>(o.get()); p && p->name == s.body) { body = p; break; }
        if (!body) continue; // a settler whose body is not in this scene is not drawn.
        const Vector3 upLocal = Vector3Normalize(s.pos.toFloat()); // radial up on a spherical planet, as animals.cpp:3317
        // Tangent frame, the same construction as TangentFrame (animals.cpp:337-343, not header-declared, so duplicated).
        Vector3 east, north;
        const Vector3 c = Vector3CrossProduct({ 0, 1, 0 }, upLocal);
        if (Vector3Length(c) < 1e-3f) { east = { 1, 0, 0 }; north = Vector3Normalize(Vector3CrossProduct(upLocal, east)); }
        else { east = Vector3Normalize(c); north = Vector3CrossProduct(upLocal, east); }
        const Vector3 fLocal = Vector3Add(Vector3Scale(east, cosf(s.heading)), Vector3Scale(north, sinf(s.heading))); // heading to body-local facing, as animals.cpp:3320
        out.push_back(Settler_AvatarOf(s, body->toWorldD(s.pos), body->dirToWorld(upLocal), body->dirToWorld(fLocal)));
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h" // UnitTest::FieldOnlyScene: a Scene for functions that read only its plain fields
#include <raymath.h>
#include <set>

TEST(SettlerBody, CapAndNetIds) {
    Settlers().clear();
    SettlerGoals g;
    for (int i = 0; i < 20; ++i) g.bed.push_back({ (float)(i * 4), 0, 0 });
    EXPECT_EQ(Settler_Spawn("b", g), 12);
    EXPECT_EQ(Settlers().size(), 12u);
    std::set<uint64_t> ids;
    for (const Settler& s : Settlers()) {
        EXPECT_EQ(NetId_Kind(s.netId), NetKind::Settler);
        ids.insert(s.netId);
    }
    EXPECT_EQ(ids.size(), 12u);
    EXPECT_EQ(Settler_Spawn("b", g), 0); // cap reached
    const NetRole role = gNetRole;
    gNetRole = NetRole::Client;
    EXPECT_EQ(Settler_Spawn("b", g), 0); // a client never spawns its own
    gNetRole = role;
}

TEST(SettlerBody, SpawnNearGoals) {
    Settlers().clear();
    SettlerGoals g;
    g.bed = { { 10.0f, 0.0f, 0.0f }, { 20.0f, 0.0f, 0.0f }, { 30.0f, 0.0f, 0.0f } };
    EXPECT_EQ(Settler_Spawn("b", g), 3);
    ASSERT_EQ(Settlers().size(), 3u);
    for (const Settler& s : Settlers()) {
        float best = 1e30f;
        for (const Vector3& b : g.bed) best = std::min(best, Vector3Distance(s.pos.toFloat(), b));
        EXPECT_LE(best, kSettlerSpawnSpread + 1e-3f);
    }
}

TEST(SettlerBody, AvatarOfCarriesNetIdAndSpeed) {
    Settler s;
    s.netId = NetId_Make(NetKind::Settler, 42);
    s.moveSpeed = kSettlerWalkSpeed;
    const AvatarState av = Settler_AvatarOf(s, DVec3{ 100.0, 200.0, 300.0 }, Vector3{ 0, 1, 0 }, Vector3{ 0, 0, 1 });
    EXPECT_EQ(av.session, 0x40000000u | 42u);
    EXPECT_DOUBLE_EQ(av.position.x, 100.0);
    EXPECT_DOUBLE_EQ(av.position.z, 300.0);
    EXPECT_FLOAT_EQ(av.facing.z, 1.0f);
    EXPECT_FLOAT_EQ(Vector3Length(av.velocity), kSettlerWalkSpeed); // the walk clip blends at the settler's speed
    EXPECT_FLOAT_EQ(Vector3DotProduct(av.velocity, Vector3{ 0, 0, 1 }), kSettlerWalkSpeed);
    EXPECT_EQ(av.model, std::string("")); // the default avatar:player rig until #3167
    EXPECT_TRUE(av.grounded);
}

TEST(SettlerBody, SubmitArtWithNoSettlersAppendsNothing) {
    Settlers().clear();
    std::vector<AvatarState> out;
    out.push_back(AvatarState{}); // a sentinel: SubmitArt appends, it does not clear
    Settler_SubmitArt(UnitTest::FieldOnlyScene(), out);
    EXPECT_EQ(out.size(), 1u);
}

#endif // RAYLIBGAME_UNIT_TESTS
