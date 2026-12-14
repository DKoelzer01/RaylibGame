// Placeholder humanoid settlers (#3776 slice 2 part 1): the definitions of settlerbody.h.
#include "settlerbody.h"
#include "net.h" // (#310) gNetRole: a client receives its settlers by replication (part 3)
#include <algorithm>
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

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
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

#endif // RAYLIBGAME_UNIT_TESTS
