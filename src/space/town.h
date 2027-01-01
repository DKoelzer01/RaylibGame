#pragma once
#include <cstdint>
#include <raylib.h> // Vector3 only

// Town placement constants (meters / folk counts).
constexpr float kTownKeepOutMeters = 64.0f;
constexpr float kTownMinStartMeters = 2000.0f;
constexpr int kTownFolkMin = 5;
constexpr int kTownFolkMax = 10;

struct TownSite {
    Vector3 dir;    // unit direction on the planet
    int biome;
    int folkCount;
    uint32_t seed;  // hash state after placement (reproducible)
};

// Biome lookup by unit direction; ctx is owned by the caller.
using TownBiomeAt = int (*)(Vector3 dir, const void* ctx);

uint32_t Town_Hash(uint64_t seed, uint32_t salt);
float Town_Unit(uint32_t& h);
const char* Town_RegionKey(int biome);
bool Town_Place(uint64_t seed, Vector3 start, float radius, int biome, TownBiomeAt biomeAt, const void* ctx, TownSite* out);
