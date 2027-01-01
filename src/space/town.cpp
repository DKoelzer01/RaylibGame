#include "town.h"

#include "../engine/detmath.h"

#include <algorithm>
#include <cmath>

namespace {
    float Length(Vector3 v) { return sqrtf(v.x * v.x + v.y * v.y + v.z * v.z); }
    Vector3 Normalize(Vector3 v) {
        const float l = Length(v);
        return l > 0.0f ? Vector3{ v.x / l, v.y / l, v.z / l } : v;
    }
    Vector3 Cross(Vector3 a, Vector3 b) {
        return { a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x };
    }
}

uint32_t Town_Hash(uint64_t seed, uint32_t salt) {
    // splitmix64 finalizer over seed combined with salt: avalanches both halves
    // of the seed (unlike seed ^ (seed >> 32), which collides for equal
    // high32 ^ low32) and spreads nearby seeds across the full range.
    uint64_t z = seed + (uint64_t)salt * 0x9e3779b97f4a7c15ull;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
    z ^= z >> 31;
    uint32_t h = (uint32_t)(z >> 32);
    if (h == 0) h = 0x9e3779b9u;
    return h;
}

float Town_Unit(uint32_t& h) {
    if (h == 0) h = 0x9e3779b9u;
    h ^= h << 13;
    h ^= h >> 17;
    h ^= h << 5;
    return (float)(h >> 8) * (1.0f / 16777216.0f);
}

const char* Town_RegionKey(int biome) {
    static const char* const kKeys[12] = {
        "Ocean", "Jungle", "Savanna", "Desert", "Badlands", "Forest",
        "Meadow", "Swamp", "Taiga", "Tundra", "Alpine", "Polar"
    };
    return (biome < 0 || biome >= 12) ? "" : kKeys[biome];
}

bool Town_Place(uint64_t seed, Vector3 start, float radius, int biome, TownBiomeAt biomeAt, const void* ctx, TownSite* out) {
    if (!out || !biomeAt || biome < 0 || biome >= 12 || radius <= 0.0f ||
        PI * radius <= kTownMinStartMeters || Length(start) < 1e-6f) return false;
    start = Normalize(start);
    // Tangent frame: avoid the degenerate cross product near the poles.
    const Vector3 ref = fabsf(start.y) < 0.9f ? Vector3{ 0.0f, 1.0f, 0.0f } : Vector3{ 1.0f, 0.0f, 0.0f };
    const Vector3 t1 = Normalize(Cross(start, ref));
    const Vector3 t2 = Normalize(Cross(start, t1));
    uint32_t h = Town_Hash(seed, (uint32_t)(biome + 1));
    const float maxArc = std::max(kTownMinStartMeters, std::min(PI * radius, radius * PI * 0.5f));
    for (int attempt = 0; attempt < 256; ++attempt) {
        const float bearing = Town_Unit(h) * 2.0f * PI;
        const float dist = kTownMinStartMeters + Town_Unit(h) * (maxArc - kTownMinStartMeters); // meters along the surface
        const float theta = dist / radius;
        const float ct = det::Cosf(theta), st = det::Sinf(theta);
        const float cb = det::Cosf(bearing), sb = det::Sinf(bearing);
        const Vector3 dir = Normalize(Vector3{
            start.x * ct + t1.x * (st * cb) + t2.x * (st * sb),
            start.y * ct + t1.y * (st * cb) + t2.y * (st * sb),
            start.z * ct + t1.z * (st * cb) + t2.z * (st * sb)
        });
        if (biomeAt(dir, ctx) == biome) {
            *out = { dir, biome, kTownFolkMin + (int)(Town_Unit(h) * (kTownFolkMax - kTownFolkMin + 1)), h };
            return true;
        }
    }
    return false;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

namespace {
    int FakeBiomeAt(Vector3 dir, const void* /*ctx*/) { return dir.x >= 0.0f ? 5 : 3; }
}

TEST(TownPlacement, DeterministicHash) {
    EXPECT_NE(Town_Hash(1, 2), Town_Hash(2, 2));
    EXPECT_NE(Town_Hash(1, 2), Town_Hash(1, 3));
    EXPECT_EQ(Town_Hash(42, 7), Town_Hash(42, 7));
    uint32_t h = 0;
    const float first = Town_Unit(h);
    EXPECT_NE(h, 0u);
    EXPECT_GE(first, 0.0f);
    EXPECT_LT(first, 1.0f);
    uint32_t h2 = 0;
    EXPECT_EQ(Town_Unit(h2), first);
    EXPECT_EQ(h2, h);
}

TEST(TownPlacement, HashSpreadQuarters) {
    int quarters[4] = { 0, 0, 0, 0 };
    for (uint64_t s = 0; s < 1000; ++s) {
        uint32_t h = Town_Hash(s, 6);
        const float u = Town_Unit(h);
        EXPECT_GE(u, 0.0f);
        EXPECT_LT(u, 1.0f);
        ++quarters[(int)(u * 4.0f)];
    }
    for (int q = 0; q < 4; ++q) EXPECT_GT(quarters[q], 150) << "quarter " << q;
}

TEST(TownPlacement, HashHighLowDistinct) {
    EXPECT_NE(Town_Hash((uint64_t)1 << 32, 6), Town_Hash(1, 6));
    EXPECT_NE(Town_Hash((uint64_t)1 << 32, 6), Town_Hash(0, 6));
}

TEST(TownPlacement, RegionKeys) {
    const char* const expected[12] = {
        "Ocean", "Jungle", "Savanna", "Desert", "Badlands", "Forest",
        "Meadow", "Swamp", "Taiga", "Tundra", "Alpine", "Polar"
    };
    for (int i = 0; i < 12; ++i) EXPECT_STREQ(Town_RegionKey(i), expected[i]);
    EXPECT_STREQ(Town_RegionKey(-1), "");
    EXPECT_STREQ(Town_RegionKey(12), "");
}

TEST(TownPlacement, Guards) {
    TownSite site{};
    const Vector3 start{ 1.0f, 0.0f, 0.0f };
    EXPECT_FALSE(Town_Place(7, start, 60000.0f, 5, FakeBiomeAt, nullptr, nullptr));
    EXPECT_FALSE(Town_Place(7, start, 60000.0f, 5, nullptr, nullptr, &site));
    EXPECT_FALSE(Town_Place(7, start, 60000.0f, -1, FakeBiomeAt, nullptr, &site));
    EXPECT_FALSE(Town_Place(7, start, 60000.0f, 12, FakeBiomeAt, nullptr, &site));
    EXPECT_FALSE(Town_Place(7, start, 0.0f, 5, FakeBiomeAt, nullptr, &site));
    EXPECT_FALSE(Town_Place(7, start, 100.0f, 5, FakeBiomeAt, nullptr, &site));
}

TEST(TownPlacement, PlacesInBiomeAndFolk) {
    TownSite site{};
    ASSERT_TRUE(Town_Place(7, { 1.0f, 0.0f, 0.0f }, 60000.0f, 5, FakeBiomeAt, nullptr, &site));
    EXPECT_EQ(FakeBiomeAt(site.dir, nullptr), 5);
    EXPECT_EQ(site.biome, 5);
    EXPECT_GE(site.folkCount, kTownFolkMin);
    EXPECT_LE(site.folkCount, kTownFolkMax);
    EXPECT_NEAR(sqrtf(site.dir.x * site.dir.x + site.dir.y * site.dir.y + site.dir.z * site.dir.z), 1.0f, 1e-5f);
}

TEST(TownPlacement, AbsentBiome) {
    TownSite site{};
    EXPECT_FALSE(Town_Place(7, { 1.0f, 0.0f, 0.0f }, 60000.0f, 1, FakeBiomeAt, nullptr, &site));
}

TEST(TownPlacement, DistanceOverManySeeds) {
    const Vector3 start{ 1.0f, 0.0f, 0.0f };
    // Radius 2000 m: maxArc is ~3142 m, so dropping the 2000 m minimum would
    // put ~64% of samples under it; at 60000 m only ~2% would.
    for (uint64_t seed = 0; seed < 64; ++seed) {
        TownSite site{};
        ASSERT_TRUE(Town_Place(seed, start, 2000.0f, 5, FakeBiomeAt, nullptr, &site)) << "seed " << seed;
        const float dot = std::clamp(start.x * site.dir.x + start.y * site.dir.y + start.z * site.dir.z, -1.0f, 1.0f);
        EXPECT_GE(acosf(dot) * 2000.0f, 2000.0f - 1e-3f) << "seed " << seed;
        EXPECT_GE(site.folkCount, kTownFolkMin) << "seed " << seed;
        EXPECT_LE(site.folkCount, kTownFolkMax) << "seed " << seed;
    }
}

TEST(TownPlacement, SameSeedSameSite) {
    TownSite a{}, b{};
    ASSERT_TRUE(Town_Place(42, { 1.0f, 0.0f, 0.0f }, 60000.0f, 5, FakeBiomeAt, nullptr, &a));
    ASSERT_TRUE(Town_Place(42, { 1.0f, 0.0f, 0.0f }, 60000.0f, 5, FakeBiomeAt, nullptr, &b));
    EXPECT_EQ(a.dir.x, b.dir.x);
    EXPECT_EQ(a.dir.y, b.dir.y);
    EXPECT_EQ(a.dir.z, b.dir.z);
    EXPECT_EQ(a.folkCount, b.folkCount);
    EXPECT_EQ(a.seed, b.seed);
}
#endif
