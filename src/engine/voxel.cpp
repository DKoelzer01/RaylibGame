#include <functional>
#include <unordered_map>
#include <filesystem>
#include <cstring>
#include "voxel.h"
#include "arcangle.h"
#include "terrainmaterial.h"
#include "depthtable.h"
#include "ores.h"
#include "oreveins.h"
#include "underground.h"
#include "cavekinds.h"
#include "underground.h"
#include "biomevariants.h"
#include "envflag.h"
#include "s0terrain.h"
#include "utils/logger.h"
#include "erosion.h"
#include "detmath.h"
#include "canyons.h"
#include <thread>
#include "rivers.h"
#include "foliage.h"
#include "terrainarena.h"
#include "trees.h"
#include "cubemarch.h"
#include "waterfield.h"
#include "watersurface.h"
#include "startphases.h"
#include "translucent.h"

// #1990: the biome shapes the bake (biomes.txt `bake`); RAYLIBGAME_BAKE_BIOME=0: the uncoupled bake (its own cache), A/B.
static bool BakeBiomeOn() { static const bool on = EnvFlagOr("RAYLIBGAME_BAKE_BIOME", true); return on; }

#include "utils/cputhreads.h" // (#4052) CpuThreads(): one cap for every thread pool

// (#4052) Erosion bake threads: RAYLIBGAME_CPU_THREADS caps the default (CpuThreads()),
// RAYLIBGAME_BAKE_THREADS overrides (#605: the determinism check bakes with other counts).
static int BakeThreads() {
    int threads = std::max(1, CpuThreads());
    if (const char* e = getenv("RAYLIBGAME_BAKE_THREADS")) threads = std::max(1, atoi(e));
    return threads;
}

#include <cstring>
#include <raymath.h>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <random>
#include <cstdlib>
#include <map>

// ---------------------------------------------------------------------------------------------
// PlanetoidField
// ---------------------------------------------------------------------------------------------

static SimplexNoise MakeShapeNoise(std::mt19937& rng, float radius) {
    std::uniform_real_distribution<float> unit(0.0f, 1.0f);
    const float frequencyJitter = unit(rng) - 0.5f; // -0.5..0.5, same range as the original generator
    const float sx = unit(rng) * 10000.0f, sy = unit(rng) * 10000.0f, sz = unit(rng) * 10000.0f;
    return SimplexNoise((1.5f + frequencyJitter) / radius, 1.0f, 2.0f, 0.5f, sx, sy, sz);
}

static SimplexNoise MakeDetailNoise(std::mt19937& rng) {
    std::uniform_real_distribution<float> unit(0.0f, 1.0f);
    return SimplexNoise(0.045f, 1.0f, 2.0f, 0.5f, unit(rng) * 10000.0f, unit(rng) * 10000.0f, unit(rng) * 10000.0f);
}

PlanetoidField::PlanetoidField(unsigned int seed, float radius_)
    : PlanetoidField(std::mt19937(seed), radius_) {}

PlanetoidField::PlanetoidField(std::mt19937 rng, float radius_)
    : shape(MakeShapeNoise(rng, radius_)), detail(MakeDetailNoise(rng)), radius(radius_) {
    std::uniform_real_distribution<float> unit(0.0f, 1.0f);
    iceAmount = (unit(rng) < 0.4f) ? 0.15f + 0.45f * unit(rng) : 0.0f; // ~40% of bodies have ice
}

float PlanetoidField::baseDensity(Vector3 p) const {
    // Displaced sphere: density rises DENSITY_GRADIENT per unit toward the centre, and 3D noise
    // pushes the surface in/out by up to ~25% of the radius (3D, so overhangs are possible).
    // A uniform gradient keeps surfaces crisp and makes dig strokes carve predictable depths;
    // the earlier (noise+1)*(1-d/R) field ramped ~0.02/unit and left mushy near-iso regions.
    const float d = sqrtf(p.x * p.x + p.y * p.y + p.z * p.z);
    const float displacement = radius * 0.25f * shape.fractal(4, p.x, p.y, p.z); // sampled in local space
    return ISO_LEVEL + DENSITY_GRADIENT * (radius * MEAN_SURFACE + displacement - d);
}

void DensityField::baseDensityBlock(Vector3 o, float stride, int S, float fp, float* out) const {
    size_t i = 0;
    for (int z = 0; z < S; ++z)
        for (int y = 0; y < S; ++y)
            for (int x = 0; x < S; ++x, ++i) out[i] = baseDensityLod({ o.x + x * stride, o.y + y * stride, o.z + z * stride }, fp);
}

float DensityField::density(Vector3 p, const TerrainDeltas* deltas, float footprint) const {
    const float base = footprint > 0.0f ? baseDensityLod(p, footprint) : baseDensity(p);
    return deltas ? base + deltas->sample(p) : base; // edits never reach a planet's mantle (folding skips it)
}

Vector3 DensityField::normal(Vector3 p, const TerrainDeltas* deltas, float h, float fp) const {
    const Vector3 g = {
        density({ p.x + h, p.y, p.z }, deltas, fp) - density({ p.x - h, p.y, p.z }, deltas, fp),
        density({ p.x, p.y + h, p.z }, deltas, fp) - density({ p.x, p.y - h, p.z }, deltas, fp),
        density({ p.x, p.y, p.z + h }, deltas, fp) - density({ p.x, p.y, p.z - h }, deltas, fp),
    };
    const float len = sqrtf(g.x * g.x + g.y * g.y + g.z * g.z);
    if (len < 1e-6f) {
        return fallbackUp(p);
    }
    return { -g.x / len, -g.y / len, -g.z / len };
}

// `base` is the unedited density at p: near ISO_LEVEL means "original surface", higher means
// deeper inside (exposed by digging), lower means material that was added by the player.
VoxelMaterial PlanetoidField::material(Vector3 p, float base) const {
    // Thin ore sheets: where the detail noise crosses zero.
    if (fabsf(detail.fractal(2, p.x, p.y, p.z)) < 0.035f) return VoxelMaterial::Ore;
    if (iceAmount > 0.0f && detail.fractal(2, p.x + 1000.0f, p.y, p.z) > 0.55f - iceAmount) return VoxelMaterial::Ice;
    if (base < ISO_LEVEL + 1.0f * DENSITY_GRADIENT && detail.fractal(1, p.x + 2000.0f, p.y, p.z) > -0.25f) return VoxelMaterial::Regolith;
    return VoxelMaterial::Rock;
}

Vector3 PlanetoidField::fallbackUp(Vector3 p) const {
    const float pl = sqrtf(p.x * p.x + p.y * p.y + p.z * p.z);
    return pl > 1e-6f ? Vector3{ p.x / pl, p.y / pl, p.z / pl } : Vector3{ 0, 1, 0 };
}

// ---------------------------------------------------------------------------------------------
// TerrainField (open world, +Y up)
// ---------------------------------------------------------------------------------------------

// #532: the seed offsets were drawn in [0, 10000) METRES, so a field with a long wavelength moved by only offset x
// frequency noise units between seeds (continents on a 60 km planet: at most 0.42 units, while the planet spans 5):
// every seed sampled nearly the same patch of the noise, and worlds looked alike. Now the span is max(10000 m, U /
// frequency): at least U = 64 noise units for every field. RAYLIBGAME_SEED_SPAN=U overrides it (0: the old 10 km).
float gSeedSpanUnits = -1.0f; // < 0: read the environment once
static float SeedSpan(float frequency) {
    if (gSeedSpanUnits < 0.0f) { const char* e = getenv("RAYLIBGAME_SEED_SPAN"); gSeedSpanUnits = e ? (float)atof(e) : 64.0f; }
    return gSeedSpanUnits > 0.0f ? std::max(10000.0f, gSeedSpanUnits / frequency) : 10000.0f;
}

float NoiseSeedSpanUnits() { SeedSpan(1.0f); return gSeedSpanUnits; }

// #1055: a process-wide counter for PlanetField::caveEpoch (never 0, so a default key never matches a field's).
static uint32_t NextCaveEpoch() { static std::atomic<uint32_t> n{ 0 }; return ++n; }

static SimplexNoise SeededNoise(std::mt19937& rng, float frequency) {
    std::uniform_real_distribution<float> unit(0.0f, 1.0f);
    const float span = SeedSpan(frequency);
    return SimplexNoise(frequency, 1.0f, 2.0f, 0.5f, unit(rng) * span, unit(rng) * span, unit(rng) * span);
}

TerrainField::TerrainField(unsigned int seed) {
    std::mt19937 rng(seed);
    hills = SeededNoise(rng, 0.0025f);  // ~400 m features: valleys and mountains
    detail = SeededNoise(rng, 0.02f);   // ~50 m lumps
    caves = SeededNoise(rng, 0.012f);   // tunnel network
    veins = SeededNoise(rng, 0.05f);    // crystal veins
}

float TerrainField::surfaceHeight(float x, float z) const {
    // (2D fractal in this noise library ignores the seed, so sample the 3D one on a plane.)
    const float h = hills.fractal(5, x, 0.0f, z);         // -1..1
    const float mountains = std::max(0.0f, h) * std::max(0.0f, h) * 140.0f; // sharpen peaks
    return 6.0f + h * 22.0f + mountains + detail.fractal(3, x, 100.0f, z) * 4.0f;
}

float TerrainField::baseDensity(Vector3 p) const {
    const float h = surfaceHeight(p.x, p.z);
    float d = ISO_LEVEL + DENSITY_GRADIENT * (h - p.y);
    // A little 3D variation for overhangs and crags.
    d += DENSITY_GRADIENT * 2.5f * detail.fractal(2, p.x, p.y * 1.5f, p.z);
    // Caves: tunnels where the cave noise crosses zero, kept a few metres below the surface.
    const float depth = h - p.y;
    if (depth > 4.0f) {
        const float c = fabsf(caves.fractal(3, p.x, p.y * 1.6f, p.z));
        const float tunnel = 1.0f - c / 0.07f;
        if (tunnel > 0.0f) d -= tunnel * std::min(1.0f, (depth - 4.0f) / 6.0f) * 3.0f;
    }
    return d;
}

VoxelMaterial TerrainField::material(Vector3 p, float base) const {
    const float depth = (base - ISO_LEVEL) / DENSITY_GRADIENT; // ~metres below the original surface
    if (depth > 6.0f && fabsf(veins.fractal(2, p.x, p.y, p.z)) < 0.03f) return VoxelMaterial::Ore; // crystal
    if (depth < 2.5f) {
        if (p.y > snowLine + detail.fractal(1, p.x, 300.0f, p.z) * 12.0f) return VoxelMaterial::Ice;  // snow
        return VoxelMaterial::Regolith;                                                               // grass / soil
    }
    return VoxelMaterial::Rock;
}

// ---------------------------------------------------------------------------------------------
// PlanetField (planets and moons)
// ---------------------------------------------------------------------------------------------

constexpr float kBand3DBelow = 16.0f, kBand3DAbove = 50.0f; // the 3D terrain band around the height map (Plan 5 C: up to 50 m up)
static float Smoothstep(float a, float b, float x) {
    const float t = std::clamp((x - a) / (b - a), 0.0f, 1.0f);
    return t * t * (3.0f - 2.0f * t);
}
// A sine-like wave from arithmetic only (two parabolas per period, within ~5% of sin): the density field avoids
// sinf / powf so its GPU port (resources/compute/terrain.glsl) computes exactly the same.
static float WaveSin(float x) {
    const float u = x * 0.15915494f, f = u - floorf(u);
    return f < 0.5f ? 16.0f * f * (0.5f - f) : -16.0f * (f - 0.5f) * (1.0f - f);
}

struct PlanetField::GridNodeCache {
    struct Key {
        long long i, j; uint32_t fp; int face; uint64_t ver; // ver: caveEpoch and caveBaked (a point query may come before the bake or setGenParams)
        bool operator==(const Key& o) const { return i == o.i && j == o.j && fp == o.fp && face == o.face && ver == o.ver; }
    };
    struct Hash {
        size_t operator()(const Key& k) const {
            uint64_t h = (uint64_t)k.i * 0x9E3779B97F4A7C15ull ^ (uint64_t)k.j * 0xC2B2AE3D27D4EB4Full ^ ((uint64_t)k.fp << 3 | (uint64_t)k.face) * 0x165667B19E3779F9ull ^ k.ver * 0x27D4EB2F165667C5ull;
            h ^= h >> 31; h *= 0xBF58476D1CE4E5B9ull; h ^= h >> 29;
            return (size_t)h;
        }
    };
    struct Node { float h; Column3D col; };
    static constexpr int kShards = 64;
    static constexpr size_t kShardCap = 1u << 14; // ~1M nodes in all (~60 MB)
    struct Shard { std::mutex m; std::unordered_map<Key, Node, Hash> map; };
    Shard shards[kShards];
    Shard& shardOf(const Key& k) { return shards[Hash()(k) >> 58]; }
};

static PlanetField::OreHook& DefaultOreHook() { static PlanetField::OreHook h; return h; }
void PlanetField::SetDefaultOreHook(OreHook h) { DefaultOreHook() = std::move(h); }
static PlanetField::ClearHook& DefaultClearHook() { static PlanetField::ClearHook h; return h; }
void PlanetField::SetDefaultClearHook(ClearHook h) { DefaultClearHook() = std::move(h); }
float PlanetField::rockClearance(Vector3 dir, float reach) const { return clearHook && tRawRocks == 0 ? clearHook(*this, dir, reach) : 1e9f; }

PlanetField::PlanetField(unsigned int seed, float radius_, bool moon_)
    : radius(radius_), mantleRadius(radius_ * (1.0f - 0.015f)), moon(moon_) {
    if (!moon_) oreHook = DefaultOreHook();
    if (!moon_) clearHook = DefaultClearHook();
    oreSeed = seed ^ 0x0e5e0e5u;
    riverSeed = seed;
    riverState = std::make_shared<RiverState>();
    gridCache = std::make_shared<GridNodeCache>();
    erosionState = std::make_shared<ErosionState>();
    fieldSeed = seed;
    caveEpoch = NextCaveEpoch();      // #1055
    std::mt19937 rng(seed);
    // Large features scale with the body (a moon gets proportionally sized basins and ridges);
    // hills, detail, caves and veins are absolute sizes, so they feel the same everywhere.
    continents = SeededNoise(rng, 2.5f / radius);  // ~24 km continents on a 60 km planet
    ridges = SeededNoise(rng, 8.5f / radius);      // mountain ranges
    hills = SeededNoise(rng, 1.0f / 900.0f);
    valleys = SeededNoise(rng, 6.5f / radius);     // river valleys: where this crosses zero
    detail = SeededNoise(rng, 1.0f / 70.0f);
    cavesA = SeededNoise(rng, 1.0f / 150.0f);      // tunnels run where both cave fields cross zero
    cavesB = SeededNoise(rng, 1.0f / 150.0f);
    veins = SeededNoise(rng, 1.0f / 30.0f);
    climate = SeededNoise(rng, 1.0f / 15000.0f);
    // Added later: drawn after the others so existing seeds keep their continents and mountains.
    caverns = SeededNoise(rng, 1.0f / 220.0f);       // rare underground chambers
    ravines = SeededNoise(rng, 5.0f / radius);       // narrow canyons where this crosses zero
    ravineMask = SeededNoise(rng, 3.0f / radius);    // ...only in some regions
    streams = SeededNoise(rng, 1.0f / 900.0f);        // small streams where this crosses zero (added last)
    rocks = SeededNoise(rng, 1.0f / 22.0f);           // outcrop fins and crags (playtest 4)
    rockMask = SeededNoise(rng, 1.0f / 340.0f);       // ...only in rocky patches
    rugged = SeededNoise(rng, 1.0f / 1600.0f);        // 3D terrain (plan item 6): where hills turn to cliffs
    cliffs = SeededNoise(rng, 1.0f / 45.0f);          // ...their shape (ridged, stretched upward)
    warp3 = SeededNoise(rng, 1.0f / 70.0f);           // ...and its domain warp (leaning crests, undercuts)
    tempNoise = SeededNoise(rng, 1.0f / 4200.0f);     // biomes (Plan 5 B): regional warm and cool patches
    moistNoise = SeededNoise(rng, 1.0f / 3200.0f);    // ...wet and dry ones
    biomeJitter = SeededNoise(rng, 1.0f / 90.0f);     // ...and a fine wobble that interleaves their borders
    caveMouths = SeededNoise(rng, 1.0f / 700.0f);     // Plan 5 C: regions where cave tunnels break the surface
    variantNoise = SeededNoise(rng, 1.0f / 2500.0f);  // biome variants (#1977): ~1-3 km patches inside each biome
    {   // The variant noise's distribution over the sphere (65 quantiles from 4096 Fibonacci directions), so its bands
        // cover the shares biomes.txt gives them; the same for a seed on every machine (a fixed sample set, a sort, and
        // det:: trig: MinGW's and glibc's sinf/cosf differ in the last bits, #1905).
        constexpr int N = 4096;
        std::vector<float> s(N);
        for (int i = 0; i < N; ++i) {
            const float y = 1.0f - 2.0f * (i + 0.5f) / N, r = sqrtf(std::max(0.0f, 1.0f - y * y)), a = 2.39996323f * i;
            s[i] = variantNoise.fractal(2, det::Cosf(a) * r * radius, y * radius, det::Sinf(a) * r * radius);
        }
        std::sort(s.begin(), s.end());
        for (int k = 0; k <= 64; ++k) variantQ[k] = s[std::min(N - 1, k * (N - 1) / 64)];
    }
    // Bounds of elevation() below (each noise term is in [-1, 1]).
    if (moon) { minElevation = -90.0f; maxElevation = 340.0f; }
    else { minElevation = -740.0f; maxElevation = 1690.0f + 50.0f + 15.0f; } // + the 3D terrain band + biome landforms (dunes, mesas)
}

void PlanetField::setGenParams(const WorldGenParams& p) {
    caveEpoch = NextCaveEpoch();      // #1055: the land changes: cave cells built before must not be reused
    gen = p;
    if (moon) return;
    // land(): 200 m of gentle land + the ranges (1400 m x mountains) + hills (85 m x roughness) + detail; the default
    // parameters give the bounds above exactly.
    if (p.isDefault()) { maxElevation = 1690.0f + 50.0f + 15.0f; return; }
    maxElevation = 200.0f + 1400.0f * std::max(p.mountains, 0.0f) + 90.0f * std::max(p.roughness, 1.0f) + 50.0f + 15.0f;
}

void PlanetField::setSandbox() {
    caveEpoch = NextCaveEpoch();      // #1055
    if (moon) return;
    sandbox = true;
    gen.erosion = false;               // no bake
    minElevation = kSandboxHeight - 2.0f; maxElevation = kSandboxHeight + 2.0f;
}

// River valleys: 70 m deep, with a flat floodplain floor (valley-noise units < kValleyFloor, room for
// the widest river) and sides rising over the next 0.04 units. (A V-shaped floor rose ~27 m across a
// river's width and tilted its water.)
static constexpr float kValleyFloor = 0.035f, kValleyEdge = 0.075f;
static float ValleyCarve(float v) {
    if (v >= kValleyEdge) return 0.0f;
    const float t = 1.0f - std::max(v - kValleyFloor, 0.0f) / (kValleyEdge - kValleyFloor);
    return t * t * 70.0f;
}


struct PlanetField::ErosionState {
    std::atomic<bool> active{ false }; PlanetErosion bake; std::once_flag pondOnce; std::unordered_map<uint64_t, int> pondByCell; // pondByCell: 260 m pond cell -> the bake's pond there (#360)
    CanyonGrade grade; bool gradeOn = false; // #544: the canyons' graded floors, while the bake reads its input (set before its threads start)
};

bool PlanetField::caveBaked() const { return erosion() != nullptr; }
uint64_t PlanetField::erosionHash() const { const PlanetErosion* e = erosion(); return e ? e->hash() : 0; }
float PlanetField::strataHeightScale() const { const PlanetErosion* e = erosion(); return e && e->heightScale > 0.0f ? e->heightScale : 1.0f; }
const PlanetErosion* PlanetField::erosion() const {
    if (tIgnoreBake) return nullptr;
    return erosionState && erosionState->active.load(std::memory_order_acquire) ? &erosionState->bake : nullptr;
}

// (#2524) The swamps' low floor is part of the bake's input ground: the bake routes its water over the ground the swamp
// really has, and nothing moves the baked ground afterwards (the rivers' levels were shifted to follow it, #903).
// RAYLIBGAME_SWAMP_BAKE=0: pulled down after the bake, as before (A/B; bakes its own cache).
static bool SwampInBake() {
    static const bool on = !(getenv("RAYLIBGAME_SWAMP_BAKE") && getenv("RAYLIBGAME_SWAMP_BAKE")[0] == '0');
    return on;
}

bool PlanetField::StillWater() {
    // =0: ponds as before #2526 (rim re-fit on the runtime ground, circles, the #2039 bank); A/B, runtime only, in no cache key.
    static const bool on = !(getenv("RAYLIBGAME_STILL_WATER") && getenv("RAYLIBGAME_STILL_WATER")[0] == '0');
    return on;
}

// (#5828) =1: in a lake's margin a river keeps its channel: its level where higher than the lake's, and no shore raise
// in it, both only up to kLakeRiverStep from the lake's level. Changes generated ground, so off by default; runtime only,
// in no cache key.
static std::atomic<bool>& LakeRiverFlag() {
    static std::atomic<bool> on{ getenv("RAYLIBGAME_LAKE_RIVER") && getenv("RAYLIBGAME_LAKE_RIVER")[0] == '1' };
    return on;
}
bool PlanetField::LakeRiver() { return LakeRiverFlag().load(std::memory_order_relaxed); }
void PlanetField::SetLakeRiver(bool on) { LakeRiverFlag().store(on, std::memory_order_relaxed); }
constexpr float kLakeRiverStep = 1.0f; // GUESS (#5828) m: the highest water step the switch may add, up or down
constexpr float kLakeRiverFade = 4.0f; // GUESS (#5828) m past the half width over which the shore raise comes back

// How much of a swamp a place is, 0..1: moist, warm lowland (the weight biomeShape pulls the ground down by).
float PlanetField::swampWeight(float temp, float moist, float h) {
    auto smooth = [](float a, float b, float x) { const float t = std::clamp((x - a) / (b - a), 0.0f, 1.0f); return t * t * (3.0f - 2.0f * t); };
    return smooth(0.7f, 0.82f, moist) * smooth(9.0f, 15.0f, temp) * (1.0f - smooth(60.0f, 110.0f, h));
}

void PlanetField::bakeErosion(const std::string& cachePath) {
    if (moon || !erosionState) return;
    // The whole planet (Plan 7 step 1, #355), on the raw land; then switched on. Loaded from cachePath when a bake of
    // this seed and radius is there (a world load reads it instead of baking again). Any river network built before
    // came from the raw land: start a fresh one, built on first use from the eroded land.
    PlanetErosion& b = erosionState->bake;
    ErosionParams p;
    auto envf = [](const char* n, float v) { const char* e = getenv(n); return e ? (float)atof(e) : v; }; // tuning
    p.k = envf("RAYLIBGAME_EROSION_K", p.k); p.steps = (int)envf("RAYLIBGAME_EROSION_STEPS", (float)p.steps);
    p.cell = envf("RAYLIBGAME_EROSION_CELL", p.cell); p.uplift = envf("RAYLIBGAME_EROSION_UPLIFT", p.uplift);
    p.start = envf("RAYLIBGAME_EROSION_START", p.start);
    p.glacial = envf("RAYLIBGAME_GLACIAL", p.glacial); p.glacialLine = envf("RAYLIBGAME_GLACIAL_LINE", p.glacialLine);
    p.wind = envf("RAYLIBGAME_WIND", p.wind); // #370: aeolian erosion (0: off, A/B)
    p.hillslope = envf("RAYLIBGAME_EROSION_HILLSLOPE", p.hillslope); // #1884 (0: off, A/B)
    p.coarseDt = envf("RAYLIBGAME_EROSION_DT", p.coarseDt); // #1957 (1: the old 400 small coarse steps, A/B)
    p.randomReceivers = envf("RAYLIBGAME_EROSION_RANDOM", p.randomReceivers ? 1.0f : 0.0f) != 0.0f; // #1884 (0: steepest descent, A/B)
    p.refine = (int)envf("RAYLIBGAME_EROSION_REFINE", (float)p.refine); p.refineSteps = (int)envf("RAYLIBGAME_EROSION_REFINE_STEPS", (float)p.refineSteps);
    p.bFace = (int)envf("RAYLIBGAME_TERRAIN_B", (float)p.bFace); // #1988: option B on face 0-5, 6 every face (default), -1 none (A)
    if (BakeBiomeOn()) p.biomeKey = BiomeVariants_BakeKey(BiomeVariants()); // #1990 (RAYLIBGAME_BAKE_BIOME=0: the uncoupled bake, A/B)
    if (!gen.isDefault()) { p.k *= gen.erosionStrength; p.uplift *= gen.mountains; p.landKey = gen.key(); } // #504: the world's parameters (defaults: the key and bake as before)
    // The cache must match the seed, radius, parameters and bake code version (#355 review): tuning runs and code
    // changes bake again instead of loading a stale bake.
    const auto tl0 = std::chrono::steady_clock::now();
    const bool loaded = !cachePath.empty() && b.load(cachePath, radius, fieldSeed, ErosionParamsKey(p));
    if (loaded) b.bFace = p.bFace; // #1988 (the key holds it)
    const float loadMs = std::chrono::duration<float, std::milli>(std::chrono::steady_clock::now() - tl0).count();
    const auto tBake0 = tl0;
    if (!loaded) {
        // (#2300) Say why a bake runs: a cold bake is minutes, and a cache that is silently missed (the wrong path) or
        // rejected looked the same in the logs.
        LOG_INFO("Erosion", "no usable bake cache at '%s' (%s): baking (seed %u, key %016llx)\n", cachePath.c_str(),
                 cachePath.empty() ? "no cache path" : ErosionCacheRejectReason(), fieldSeed, (unsigned long long)ErosionParamsKey(p));
        int threads = BakeThreads();
        // Canyon floors graded to drain end to end (#544, #547) before the bake reads its input; RAYLIBGAME_CANYON_GRADE=0: off (A/B).
        static const bool grade = !(getenv("RAYLIBGAME_CANYON_GRADE") && getenv("RAYLIBGAME_CANYON_GRADE")[0] == '0');
        if (grade) {
            CanyonGrade& g = erosionState->grade;
            g.build(radius, 100.0f, [this](Vector3 d) { return canyonFault(d.x * radius, d.y * radius, d.z * radius); },
                    [this](Vector3 d) { tBakeInput = true; const float h = land(d, 50.0f).h; tBakeInput = false; return h; }, threads);
            erosionState->gradeOn = true;
            LOG_INFO("Erosion", "canyons graded (#544): %d canyons (%d drain both ways from a divide), %.0f km, %d corridor cells of 100 m; floors cut %.1f m on average (up to %.0f m), filled %.1f m (up to %.0f m); %.2f s\n",
                     g.canyons, g.divided, g.lengthKm, g.corridorCells, g.meanCut, g.maxCut, g.meanFill, g.maxFill, g.seconds);
        }
        std::function<bool(const PlanetErosion::Pond&)> pondKeep; // #2526: the biome pond share, applied inside the bake before the hash
        if (BakeBiomeOn()) { // #1990: each variant keeps its `ponds` share of the bake's ponds (dry land few); a hash of the pond's place picks which
            const BiomeVariantTable* t = &BiomeVariants(); // the static table lives for the whole bake
            pondKeep = [t, this](const PlanetErosion::Pond& q) {
                const int v = variantAt(q.dir, q.level, q.dir, climateAt(q.dir, q.level));
                const float share = v >= 0 && v < (int)t->bake.size() ? t->bake[v].ponds : 1.0f;
                if (share >= 1.0f) return true;
                uint32_t hh = (uint32_t)(int)lroundf(q.dir.x * 1e5f) * 73856093u ^ (uint32_t)(int)lroundf(q.dir.y * 1e5f) * 19349663u ^ (uint32_t)(int)lroundf(q.dir.z * 1e5f) * 83492791u;
                hh ^= hh >> 13; hh *= 0x5bd1e995u; hh ^= hh >> 15;
                return (hh & 0xFFFFFF) / 16777215.0f < share;
            };
        }
        b.build([this](Vector3 d, float fp) { tBakeInput = true; const float h = land(d, fp).h; tBakeInput = false; return h; }, radius, fieldSeed, p, threads, [this](Vector3 d, float h0) { return bakeStrataColumn(d, h0); }, pondKeep); // + the rock strata (#587), the biome (#1990) and the pond share inside the bake (#2526)
        erosionState->gradeOn = false;
        { // #1990: the bake's ponds per biome type (the bake-free estimate at the water level)
            int n[(int)Biome::Count] = {};
            for (const auto& q : b.ponds()) ++n[(int)biomeOf(climateAt(q.dir, q.level), q.level)];
            std::string s;
            for (int t = 0; t < (int)Biome::Count; ++t) if (n[t]) s += std::string(" ") + BiomeName((Biome)t) + " " + std::to_string(n[t]);
            LOG_INFO("Erosion", "bake ponds by biome (#1990):%s\n", s.c_str());
        }
        erosionState->grade = CanyonGrade(); // only the bake's input needs it
        const auto ts0 = std::chrono::steady_clock::now();
        if (!cachePath.empty()) {
            // The save's folder may not exist yet (a first bench run): the cache silently went unwritten and every run baked again.
            std::error_code ec;
            const std::filesystem::path dirPath = std::filesystem::path(cachePath).parent_path();
            if (!dirPath.empty()) std::filesystem::create_directories(dirPath, ec);
            if (!b.save(cachePath)) LOG_WARN("Erosion", "could not write the bake cache %s\n", cachePath.c_str());
        }
        LOG_INFO("Erosion", "cache saved in %.1f s\n", std::chrono::duration<float>(std::chrono::steady_clock::now() - ts0).count());
        LOG_INFO("Erosion", "baked the planet, %d cells at %.0f m + %d at %.0f m, in %.1f s (coarse %.1f s, faces %.1f s): cut up to %.0f m, raised up to %.0f m, hash %016llx\n",
               b.cells(), p.cell, b.fineCells(), b.fineCell(), b.buildSeconds, b.coarseSeconds, b.refineSeconds, b.maxCut, b.maxRaise, (unsigned long long)b.hash());
        LOG_INFO("Erosion", "bake profile (#605): %s\n", b.profile.c_str());
        StartPhases::Add("bake", std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tBake0).count(),
                         std::string("MISS: ") + (cachePath.empty() ? "no cache path" : ErosionCacheRejectReason())); // (#2433)
    } else {
        StartPhases::Add("bake", loadMs, "hit"); // (#2433)
        LOG_INFO("Erosion", "loaded %s (%d cells, hash %016llx) in %.0f ms\n", cachePath.c_str(), b.cells(), (unsigned long long)b.hash(), loadMs);
    }
    LOG_INFO("Erosion", "%zu ponds from the bake (#360)\n", b.ponds().size());
    erosionState->active.store(true, std::memory_order_release);
    riverState = std::make_shared<RiverState>();
    if (!cachePath.empty()) riverState->cachePath = cachePath + ".rivers"; // (#2523) the network beside its bake
}
float PlanetField::profileLandHeight(Vector3 dir, float fp) const { return land(dir, fp).h; }
Vector3 PlanetField::uphillAt(Vector3 dir) const {
    const PlanetErosion* eroded = erosion();
    return eroded ? eroded->slopeAt(dir, 1.0f).grad : Vector3{ 0, 0, 0 };
}
PlanetField::Land PlanetField::land(Vector3 dir, float fp) const {
    const float sx = dir.x * radius, sy = dir.y * radius, sz = dir.z * radius; // the surface point (m)
    Land l{ 0, 0, 0, 1, 0, 0, 1, 0 };
    if (moon) {
        // Grey highlands and lowland plains, rough ridged uplands, no oceans.
        const float base = continents.fractalLimited(4, fp, sx, sy, sz) * 60.0f;
        const float r = 1.0f - fabsf(ridges.fractalLimited(4, fp, sx, sy, sz));
        l.h = base + r * r * 250.0f + hills.fractalLimited(3, fp, sx, sy, sz) * 25.0f + detail.fractalLimited(2, fp, sx, sy, sz) * 2.5f;
        return l;
    }
    const float c = continents.fractalLimited(4, fp, sx, sy, sz) - 0.15f * gen.ocean; // < 0: ocean, > 0: land (#504: ocean shifts it)
    const float base = c < 0.0f ? c * 650.0f : c * 200.0f;        // ocean floor down to -650 m, gentle land
    const float landMask = Smoothstep(-0.02f, 0.06f, c);
    const float mountainMask = Smoothstep(0.08f, 0.35f, c);      // ranges only well inland
    // With the erosion bake (Plan 7, #356) the baked height replaces the noise relief (base, ranges, hills), and gullies
    // steered by its slope add the 5-100 m detail (#357). l.ridge then comes from the height (the rivers' and ponds'
    // mountain mask, until terrain-first water replaces them).
    const PlanetErosion* eroded = erosion();
    float h;
    if (eroded) {
        const PlanetErosion::Slope s = eroded->slopeAt(dir, fp);
        h = s.h;
        if (gGullies && fp < 450.0f) {
            // #1988: option B on its face, the 50 m detail made here (the bake's routed drainage keeps valley floors smooth),
            // blended with the A gullies across the face edge.
            const float wb = eroded->bWeight(dir);
            const Vector3 sp = { sx, sy, sz };
            const float a = wb < 1.0f ? ErosionGullies(sp, dir, s.grad, fp, fieldSeed, Smoothstep(2.0f, 15.0f, s.h)) : 0.0f;
            const float b = wb > 0.0f ? TerrainBDetail(sp, dir, s.grad, fp, fieldSeed, s.h, eroded->drainageAt(dir)) : 0.0f;
            h += (l.relief = a + wb * (b - a));
        }
        { const float cf = cliffFace({ sx, sy, sz }, h, s.grad, fp); h += cf; l.relief += cf; } // one face per steep resistant layer (#588)
        { // inside the elevation bound (less its 65 m allowance): the bake and the faces can lift formations (#593)
            h = squeezeHeight(h);
        }
        l.ridge = std::max(0.0f, h - 150.0f);
    } else {
        h = base;
        if (mountainMask > 0.0f) {
            const float r = 1.0f - fabsf(ridges.fractalLimited(5, fp, sx, sy, sz)); // ridged: sharp crests
            l.ridge = r * r * r * 1400.0f * mountainMask * gen.mountains; // the height the ranges add here
            h += l.ridge;
        }
        h += hills.fractalLimited(3, fp, sx, sy, sz) * (25.0f + 60.0f * mountainMask) * gen.roughness;
    }
    // (River valleys are carved by the drainage network's rivers in elevation(); the old valley-noise
    // valleys and streams are gone, so l.valley and l.stream stay at 1: none.)
    const float valleyWeight = landMask * std::clamp(2.0f - fp / 64.0f, 0.0f, 1.0f);
    l.valley = 1.0f;
    // Ravines: rare narrow canyons (~60 m wide, up to ~90 m deep, steep sqrt-profile walls) in some
    // land regions, faded out where samples are too far apart to resolve them.
    // With the bake (#544, Plan 9) they are canyons in its input instead: a ~200 m notch along the same lines (wide enough
    // for the 50 m grid) on soft rock (strataColumn), which the rivers find and cut, so they come out eroded and wet.
    // The baked terrain gets no post-bake cut.
    if (tBakeInput) {
        const float notch = canyonFault(sx, sy, sz);
        if (notch > 0.0f) h -= notch * 60.0f * landMask;
        // Fault scarps (#590): a few long faults lift one side 50-300 m (scaled by "Cliffs and canyons"); the bake wears
        // the step into an escarpment with spurs and gullies (hard rock on the raised side: Strata_Column).
        h += Strata_FaultUplift({ sx, sy, sz }, fieldSeed) * landMask * std::min(gen.cliffs, 1.5f);
        // Cuestas and hogbacks (#591): in fold regions the resistant layers stand up to 80 m proud where they crop out
        // (the differential erosion the bake's short run can't do alone; it rounds and gullies them).
        // Karst (#592): limestone towers and dolines in karst regions (New World "Karst"); the bake rounds them and the
        // cliff profile (#588) gives the hard limestone its faces.
        // Volcanoes (#593): cones 1-3 km high with craters or calderas, on land or rising from the sea as islands; their
        // basalt flows over soft ash (strataColumn) erode into radial gullies and lava-capped mesas.
        if (gen.volcanoes) h += Strata_Volcano({ sx, sy, sz }, radius, fieldSeed);
        if (gen.karst && h > 0.0f)
            if (const float kw = Strata_KarstWeight({ sx, sy, sz }, fieldSeed); kw > 0.0f)
                h += kw * landMask * Strata_KarstRelief({ sx, sy, sz }, fieldSeed);
        if (const float fw = Strata_FoldWeight({ sx, sy, sz }, fieldSeed); fw > 0.0f && h > 0.0f)
            h += 80.0f * fw * landMask * std::min(gen.cliffs, 1.5f) * Strata_OutcropBump(strataColumn(dir), h, fieldSeed);
        // Graded canyon floors (#544, #547; canyons.h): along each canyon line the floor falls toward its outlet, cutting
        // through the ridges it crosses and filling its dips, so the bake's rivers run along it end to end. The walls
        // widen with the depth of the cut (soft rock holds ~35 deg), and past the corridors the plain notch stays.
        if (erosionState && erosionState->gradeOn && landMask > 0.0f) {
            float cov = 0.0f;
            const float floorH = erosionState->grade.floorAt(dir, cov);
            if (cov > 0.0f) {
                const float hl = h + notch * 60.0f * landMask; // the land without the notch
                const float D = std::max(0.0f, hl - floorH);
                const float r0 = 0.02f * std::max(1.0f, D / 75.0f);
                const float t = std::clamp(1.0f - canyonLine(sx, sy, sz) / r0, 0.0f, 1.0f);
                const float hg = hl - D * t * t * (3.0f - 2.0f * t);
                h += (hg - h) * cov * landMask;
            }
        }
        // (#2524) The swamps' floor (biomeShape's regional part: no dunes at this footprint).
        if (SwampInBake()) h += biomeShape(dir, h, 1.0e9f);
        // Keep the formations inside the field's elevation bound (maxElevation less its 65 m for detail and landforms):
        // a volcano or a fault on high ground compresses smoothly into the top 200 m instead of poking above the band
        // the chunk selection trusts (#593: seed 42 reached 1759 m against 1755).
        h = squeezeHeight(h);
    }
    const float ravineWeight = eroded || tBakeInput ? 0.0f : landMask * std::clamp(2.0f - fp / 24.0f, 0.0f, 1.0f);
    if (ravineWeight > 0.0f) {
        const float region = Smoothstep(0.25f, 0.4f, ravineMask.fractal(2, sx, sy, sz));
        if (region > 0.0f) {
            const float r = fabsf(ravines.fractal(2, sx, sy, sz));
            if (r < 0.006f) h -= sqrtf(1.0f - r / 0.006f) * 90.0f * region * ravineWeight;
        }
    }
    l.detail = detail.fractalLimited(2, fp, sx, sy, sz) * 2.5f * gen.roughness;
    // Polar ice shelves: near the poles the sea is frozen, so low ground is raised to an ice sheet a
    // couple of metres above sea level (the material rules make it ice).
    const float iceCap = Smoothstep(0.86f, 0.92f, fabsf(dir.y) + 0.03f * climate.fractalLimited(2, fp, sx, sy, sz));
    float hd = h + l.detail;
    if (iceCap > 0.0f && hd < 2.0f) { hd += (2.0f - hd) * iceCap; h = hd - l.detail; }
    l.h = h; // without the fine detail (elevation() adds it)
    l.c = c;
    l.mountain = mountainMask;
    l.valleyWeight = valleyWeight * (1.0f - iceCap);
    return l;
}

namespace {
    constexpr float kRiverHalf = 0.011f;   // channel half-width in valley-noise units (~15 m)
    constexpr float kRiverZone = 0.022f;   // where the banks are smoothed (detail damped)
    constexpr float kRiverDepth = 3.2f;    // channel depth at its centre (m)
    constexpr float kRiverDrop = 0.9f;     // water surface below the banks (m)
    constexpr float kPondCell = 260.0f;    // m
    constexpr float kStreamHalf = 0.029f;  // stream half-width in stream-noise units (~4 m)
    constexpr float kStreamZone = 0.06f;
    constexpr float kStreamDepth = 1.6f;
    constexpr float kStreamDrop = 0.5f;
    uint32_t PondHash(int x, int y, int z, uint32_t seed) {
        uint32_t h = (uint32_t)x * 73856093u ^ (uint32_t)y * 19349663u ^ (uint32_t)z * 83492791u ^ seed * 2654435761u;
        h ^= h >> 16; h *= 0x7feb352du; h ^= h >> 15; h *= 0x846ca68bu; h ^= h >> 16;
        return h;
    }
    float PondUnit(uint32_t& h) { h = h * 1664525u + 1013904223u; return (h >> 8) * (1.0f / 16777216.0f); }
    uint64_t PondId(int x, int y, int z) { return ((uint64_t)(x & 0x1FFFFF) << 42) | ((uint64_t)(y & 0x1FFFFF) << 21) | (uint64_t)(z & 0x1FFFFF); }
    constexpr float kPondReach = 70.0f;    // a pond's effect (embankment) ends within this of its centre
    // The pond cells whose pond could reach within `reach` of surface point s (usually just one).
    template <class F> void ForPondCellsNear(Vector3 s, float reach, F&& f) {
        const int x0 = (int)floorf((s.x - reach) / kPondCell), x1 = (int)floorf((s.x + reach) / kPondCell);
        const int y0 = (int)floorf((s.y - reach) / kPondCell), y1 = (int)floorf((s.y + reach) / kPondCell);
        const int z0 = (int)floorf((s.z - reach) / kPondCell), z1 = (int)floorf((s.z + reach) / kPondCell);
        for (int z = z0; z <= z1; ++z)
            for (int y = y0; y <= y1; ++y)
                for (int x = x0; x <= x1; ++x) f(x, y, z);
    }
    // #2526: diamond angle in [0,4): 0 at (+x,0), 1 at (0,+y), 2 at (-x,0), 3 at (0,-y); no trig.
    float PondDiamond(float x, float y) {
        const float s = fabsf(x) + fabsf(y);
        if (!(s > 0.0f)) return 0.0f;
        const float t = fabsf(y) / s;
        return y >= 0.0f ? (x >= 0.0f ? t : 2.0f - t) : (x < 0.0f ? 2.0f + t : 4.0f - t);
    }
    // The unit direction of shore index k (0..15), the inverse of PondDiamond(...) * 4.
    void PondShoreDir(int k, float& x, float& y) {
        const float d = k * 0.25f; const int q = (int)d; const float t = d - q;
        if (q == 0) { x = 1.0f - t; y = t; }
        else if (q == 1) { x = -t; y = 1.0f - t; }
        else if (q == 2) { x = -(1.0f - t); y = -t; }
        else { x = t; y = -(1.0f - t); }
        const float n = sqrtf(x * x + y * y);
        x /= n; y /= n;
    }
    // The shore radius toward (x, y): linear between the two nearest of 16 radii.
    float PondShoreAt(const float* shore, float x, float y) {
        const float a = PondDiamond(x, y) * 4.0f;
        const int k = std::min((int)a, 15);
        const float f = a - (float)k;
        return shore[k] + (shore[(k + 1) & 15] - shore[k]) * f;
    }
    constexpr int kPondShoreN = 16;        // GUESS (#2526) shore radii per pond
    constexpr float kStillMargin = 12.0f;  // GUESS (#2526) m
    constexpr float kStillFreeboard = 0.3f;// GUESS (#2526) m
    constexpr float kStillRaise = 1.0f;    // GUESS (#2526) m
    constexpr float kStillShoreMin = 4.0f; // GUESS (#2526) m
    constexpr float kStillShoreMax = 58.0f;// GUESS (#2526) m
    constexpr float kStillStep = 2.0f;     // GUESS (#2526) m
    // #2526: a pond's shore fitted once on the bake's ground. ground(dir) = m above sea level. shore[16] gets the radius (m)
    // in each of 16 directions where the ground first reaches `level`; level = min(bakeLevel, lowest ground on the ring at the cap + kStillRaise).
    template <class G> void FitPondShore(G&& ground, Vector3 centre, float planetRadius, float r, float bakeLevel, float* shore, float& level) {
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(centre, fabsf(centre.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const Vector3 t2 = Vector3CrossProduct(t1, centre);
        auto pt = [&](int k, float d) { float x, y; PondShoreDir(k, x, y);
            return Vector3Normalize(Vector3Add(centre, Vector3Scale(Vector3Add(Vector3Scale(t1, x), Vector3Scale(t2, y)), d / planetRadius))); };
        const float cap = std::min(1.5f * r, kStillShoreMax);
        float ringMin = 1e30f;
        for (int k = 0; k < 16; ++k) ringMin = std::min(ringMin, ground(pt(k, cap)));
        level = std::min(bakeLevel, ringMin + kStillRaise);
        for (int k = 0; k < 16; ++k) {
            float gp = ground(centre); shore[k] = cap;
            for (int i = 1; i <= (int)(cap / kStillStep); ++i) {
                const float d = kStillStep * i, g = ground(pt(k, d));
                if (g >= level) { const float f = gp < level ? (level - gp) / (g - gp) : 0.0f; shore[k] = d - kStillStep + kStillStep * f; break; }
                gp = g;
            }
            shore[k] = std::max(shore[k], kStillShoreMin);
        }
    }
}

float PlanetField::riverWeight(const Land& l) const {
    // Rivers on land valleys, not in the mountains, above the sea (they meet it at the coast). With the bake the
    // network follows its drainage, which starts high in the ranges (#359): no mountain or altitude cut.
    if (erosion()) return l.valleyWeight * Smoothstep(1.0f, 6.0f, l.h);
    return l.valleyWeight * (1.0f - Smoothstep(80.0f, 250.0f, l.ridge)) * Smoothstep(1.0f, 6.0f, l.h) * (1.0f - Smoothstep(700.0f, 900.0f, l.h));
}

float PlanetField::squeezeHeight(float h) const {
    const float top = maxElevation - 65.0f, knee = top - 200.0f;
    return h > knee ? knee + 200.0f * (1.0f - det::Expf(-(h - knee) / 200.0f)) : h;
}

// (#6436) Every reader of a bake pond's level takes it from here.
float PlanetField::pondLevel(int index) const { return squeezeHeight(erosion()->ponds()[index].level); }

float PlanetField::broadLand(const Land& l, Vector3 dir, float smoothFp) const {
    if (const PlanetErosion* e = erosion()) return e->heightAt(dir, smoothFp);
    const float sx = dir.x * radius, sy = dir.y * radius, sz = dir.z * radius;
    const float base = l.c < 0.0f ? l.c * 650.0f : l.c * 200.0f;
    return base + l.ridge + hills.fractalLimited(3, smoothFp, sx, sy, sz) * (25.0f + 60.0f * l.mountain) * gen.roughness - ValleyCarve(l.valley) * l.valleyWeight; // (#1856 M11) scaled as land()'s hills: rivers off the land with roughness != 1
}

PlanetField::River PlanetField::stream(const Land& l, Vector3 dir, float fp) const {
    River r{ riverWeight(l) * std::clamp(2.0f - fp / 12.0f, 0.0f, 1.0f), kNoWater, 1.0f };
    if (r.w <= 0.0f || l.stream >= kStreamZone) { r.w = 0.0f; return r; }
    // Smoothed like rivers, less so (streams follow the land more closely): without the hills'
    // finest octave; faded out where it would need a levee or a deep cut.
    r.level = std::max(broadLand(l, dir, std::max(fp, 32.0f)) - kStreamDrop, 0.3f);
    const float m = r.level - l.h;
    r.w *= (1.0f - Smoothstep(2.5f, 4.0f, m)) * (1.0f - Smoothstep(5.0f, 8.0f, -m));
    return r;
}

PlanetField::River PlanetField::river(const Land& l, Vector3 dir, float fp) const {
    River r{ riverWeight(l), kNoWater, 1.0f };
    if (r.w <= 0.0f) return r;
    // Wider toward the sea: lowland rivers have gathered their tributaries.
    r.wf = 1.0f + 1.5f * (1.0f - Smoothstep(5.0f, 250.0f, l.h));
    if (l.valley >= kRiverZone * r.wf) { r.w = 0.0f; return r; }
    // The water level from the land with only its broad hills (no finer octaves, no detail) and the
    // valley: smooth along the river instead of following every bump of the valley floor.
    r.level = std::max(broadLand(l, dir, std::max(fp, 96.0f)) - kRiverDrop, 0.3f);
    // Where that would stand well above the valley floor (a tall levee) or deep below it (a gorge),
    // the river fades out rather than build walls.
    const float m = r.level - l.h;
    r.w *= (1.0f - Smoothstep(4.0f, 8.0f, m)) * (1.0f - Smoothstep(14.0f, 22.0f, -m));
    return r;
}

PlanetField::Pond PlanetField::bakePond(int index, int& reason) const {
    Pond p{ false, { 0, 0, 0 }, 0, 0, 0 };
    const PlanetErosion* ero = erosion();
    if (!ero || index < 0 || index >= (int)ero->ponds().size()) { reason = 3; return p; }
    if (StillWater()) return stillPond(index, reason);
    const PlanetErosion::Pond& bp = ero->ponds()[index];
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(bp.dir, fabsf(bp.dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, bp.dir);
    float rim = 1e30f;
    for (int k = 0; k < 8; ++k) {
        const float a = k * (PI / 4.0f), s = bp.r * 1.15f / radius;
        rim = std::min(rim, elevationBase(Vector3Normalize(Vector3Add(bp.dir, Vector3Add(Vector3Scale(t1, det::Cosf(a) * s), Vector3Scale(t2, det::Sinf(a) * s)))), 8.0f));
    }
    const float level = std::min(pondLevel(index), rim - 0.3f);
    const float bottom = elevationBase(bp.dir, 8.0f);
    // The bowl cuts down to the level where the middle stands higher; a middle far below it is a ravine or a
    // gully the bake has not (one pond's middle lay 129 m under its level): no pond there.
    // Ponds stand apart from the network's water: none in a lake's region or by a river (one 16 m from a river
    // inside a lake's region never settled once drained).
    int water = 0; // 0 apart, 1 in a lake's water, 4 on a lake's bank, 5 by a river
    if (const RiverNetwork* net = rivers()) {
        float lv, lo;
        const RiverNetwork::Hit rh = net->nearest(bp.dir, bp.r + 40.0f);
        water = net->lakeAt(bp.dir, lv, lo) ? (lo < RiverNetwork::kLakeMargin ? 1 : 4)
              : (rh.found && rh.dist < bp.r + rh.halfWidth + 20.0f) ? 5 : 0;
    }
    reason = water ? water : !(level > 1.0f) ? 2 : !(level - bottom > -1.0f && level - bottom < 6.0f) ? 3 : 0;
    if (reason == 0) {
        p.exists = true; p.dir = bp.dir; p.r = bp.r; p.level = level;
        p.depth = std::clamp(bp.depth, 1.2f, 4.0f);
        for (float& v : p.shore) v = p.r; p.reach = p.r;
    }
    return p;
}

// #2526: the pond the bake's ground already carries - its shore is fitted once here, on the bake's own heights, and
// nothing re-fits it at runtime (the level stands where the ring says it can).
PlanetField::Pond PlanetField::stillPond(int index, int& reason) const {
    return stillPondOn(rivers(), index, reason);
}

PlanetField::Pond PlanetField::stillPondOn(const RiverNetwork* net, int index, int& reason) const {
    Pond p{ false, { 0, 0, 0 }, 0, 0, 0 };
    const PlanetErosion* ero = erosion();
    if (!ero || index < 0 || index >= (int)ero->ponds().size()) { reason = 3; return p; }
    const PlanetErosion::Pond& bp = ero->ponds()[index];
    // Ponds stand apart from the network's water: none in a lake's region or by a river.
    int water = 0; // 0 apart, 1 in a lake's water, 4 on a lake's bank, 5 by a river
    if (net) {
        float lv, lo;
        const RiverNetwork::Hit rh = net->nearest(bp.dir, bp.r + 40.0f);
        water = net->lakeAt(bp.dir, lv, lo) ? (lo < RiverNetwork::kLakeMargin ? 1 : 4)
              : (rh.found && rh.dist < bp.r + rh.halfWidth + 20.0f) ? 5 : 0;
    }
    float cap = 0.0f; // (#6398) an open pond's level comes down to its rim, or it goes
    const bool capped = net && net->pondCap(index, cap);
    float level = pondLevel(index);
    FitPondShore([this, ero](Vector3 d) { return squeezeHeight(ero->heightAt(d, 0.0f)); }, bp.dir, radius, bp.r, capped ? std::min(level, cap) : level, p.shore, level);
    reason = water ? water : !(level > 1.0f) || (capped && cap == RiverNetwork::kPondGone) ? 2 : 0;
    if (reason == 0) {
        p.exists = true; p.dir = bp.dir; p.r = bp.r; p.level = level;
        p.depth = std::clamp(bp.depth, 1.2f, 4.0f);
        p.reach = 0.0f; for (float v : p.shore) p.reach = std::max(p.reach, v);
    }
    return p;
}

float PlanetField::pondShore(const Pond& p, Vector3 dir) const {
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(p.dir, fabsf(p.dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, p.dir);
    const Vector3 dv = Vector3Subtract(dir, p.dir);
    return PondShoreAt(p.shore, Vector3DotProduct(dv, t1), Vector3DotProduct(dv, t2));
}

PlanetField::PondCensus PlanetField::pondCensus(Vector3 dir, float within) const {
    PondCensus c;
    const PlanetErosion* ero = moon ? nullptr : erosion();
    if (!ero) return c;
    const auto& ponds = ero->ponds();
    c.bake = (int)ponds.size();
    // Two ponds in one 260 m cell: the terrain keeps the larger (pondOfCell's index), the other is shadowed.
    std::unordered_map<uint64_t, int> best;
    for (int i = 0; i < (int)ponds.size(); ++i) {
        const Vector3 s = Vector3Scale(ponds[i].dir, radius);
        const uint64_t key = PondId((int)floorf(s.x / kPondCell), (int)floorf(s.y / kPondCell), (int)floorf(s.z / kPondCell));
        auto it = best.find(key);
        if (it == best.end() || ponds[it->second].r < ponds[i].r) best[key] = i;
    }
    const Vector3 d = Vector3Normalize(dir);
    for (int i = 0; i < (int)ponds.size(); ++i) {
        const Vector3 s = Vector3Scale(ponds[i].dir, radius);
        // Water shows at the hollow's middle, by whatever rule (pond, lake or river): the ground stands under the water.
        if (elevation(ponds[i].dir, 0.0f) < waterElevation(ponds[i].dir, 0.0f) - 0.1f) {
            ++c.wet;
            const float arc = (float)(ArcAngle(Vector3Normalize(dir), ponds[i].dir) * radius);
            if (c.nearestWet < 0.0f || arc < c.nearestWet) { c.nearestWet = arc; c.nearestWetDir = ponds[i].dir; }
        }
        if (best[PondId((int)floorf(s.x / kPondCell), (int)floorf(s.y / kPondCell), (int)floorf(s.z / kPondCell))] != i) { ++c.shadowed; continue; }
        int reason = 0;
        const Pond p = bakePond(i, reason);
        if (reason == 1 || reason == 4 || reason == 5) ++c.nearWater;
        if (reason == 1) {
            ++c.inLake;
            float lv, lo; int id = -1;
            if (const RiverNetwork* net = rivers(); net && net->lakeAt(ponds[i].dir, lv, lo, id) && id >= 0) {
                if (fabsf(lv - pondLevel(i)) < 1.5f) { // the network's lake is this very hollow
                    ++c.lakeIsPond;
                    c.lakeCellsMax = std::max(c.lakeCellsMax, net->lakeInfo(id).cells);
                }
            }
        } else if (reason == 4) ++c.lakeBank; else if (reason == 5) ++c.river;
        else if (reason == 2) ++c.low; else if (reason == 3) ++c.depth;
        if (!p.exists) continue;
        ++c.kept;
        { // #2526: each kept pond's shore, measured on the terrain itself (16 directions): dry inside, open or too-high bank
            const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(p.dir, fabsf(p.dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
            const Vector3 t2 = Vector3CrossProduct(t1, p.dir);
            auto at = [&](int k, float dd) { float x, y; PondShoreDir(k, x, y);
                return Vector3Normalize(Vector3Add(p.dir, Vector3Scale(Vector3Add(Vector3Scale(t1, x), Vector3Scale(t2, y)), dd / radius))); };
            for (int k = 0; k < 16; ++k) {
                const float s = p.shore[k];
                if (elevation(at(k, 0.5f * s), 0.0f) >= p.level) ++c.dryInside;
                const Vector3 bp = at(k, s + 3.0f);
                const float e = elevation(bp, 0.0f);
                if (e < p.level) ++c.openBank;
                c.maxBank = std::max(c.maxBank, e - squeezeHeight(ero->heightAt(bp, 0.0f)));
                c.shoreSamples += 2;
            }
        }
        const float arc = (float)(ArcAngle(d, p.dir) * radius);
        if (arc <= within) ++c.within;
        if (c.nearest < 0.0f || arc < c.nearest) c.nearest = arc;
        if (c.smallest < 0.0f || p.r < c.smallest) c.smallest = p.r;
    }
    return c;
}

const std::unordered_map<uint64_t, int>& PlanetField::pondCells() const {
    const PlanetErosion* ero = erosion();
    std::call_once(erosionState->pondOnce, [this, ero] {
        auto& idx = erosionState->pondByCell;
        const auto& ponds = ero->ponds();
        for (int i = 0; i < (int)ponds.size(); ++i) {
            const Vector3 s = Vector3Scale(ponds[i].dir, radius);
            const uint64_t key = PondId((int)floorf(s.x / kPondCell), (int)floorf(s.y / kPondCell), (int)floorf(s.z / kPondCell));
            auto it = idx.find(key);
            if (it == idx.end() || ponds[it->second].r < ponds[i].r) idx[key] = i;
        }
    });
    return erosionState->pondByCell;
}

PlanetField::Pond PlanetField::pondOfCell(int cx, int cy, int cz) const {
    struct Entry { int x, y, z; uint64_t ver; Pond p; };
    thread_local Entry cache[512];
    const uint32_t slot = PondHash(cx, cy, cz, 77u) & 511u;
    Entry& e = cache[slot];
    const uint64_t ver = cacheVer();
    if (e.ver == ver && e.x == cx && e.y == cy && e.z == cz) return e.p;
    Pond p{ false, { 0, 0, 0 }, 0, 0, 0 };
    uint32_t h = PondHash(cx, cy, cz, (uint32_t)(radius * 7.0f) ^ 0x9e37u);
    if (const PlanetErosion* ero = moon ? nullptr : erosion()) {
        // Ponds from the bake (#360): the small closed depressions its 50 m refinement left, by the 260 m cell their
        // centre lies in (the largest when two share one). The level is held 0.3 m under the ground sampled around the
        // rim (the runtime ground has detail and gullies the bake has not); the bowl only cuts (elevation()).
        const auto& byCell = pondCells();
        const auto it = byCell.find(PondId(cx, cy, cz));
        if (it != byCell.end()) { int reason = 0; p = bakePond(it->second, reason); }
        e = { cx, cy, cz, ver, p };
        return p;
    }
    if (!moon && !StillWater() && PondUnit(h) < 0.4f) { // (#2526 5c): noise ponds retired under the still-water rule; =0 (A/B) keeps them
        const Vector3 c = { (cx + 0.2f + 0.6f * PondUnit(h)) * kPondCell, (cy + 0.2f + 0.6f * PondUnit(h)) * kPondCell, (cz + 0.2f + 0.6f * PondUnit(h)) * kPondCell };
        const float len = Vector3Length(c);
        if (len > 1.0f) {
            p.dir = Vector3Scale(c, 1.0f / len);
            p.r = 12.0f + 26.0f * PondUnit(h);
            p.depth = 1.5f + 2.5f * PondUnit(h);
            // The cell's point projects to the sphere: only the cell the projected point lies in
            // owns the pond (each sphere point has one owner cell, so ponds are not duplicated).
            const Vector3 s = Vector3Scale(p.dir, radius);
            const bool owned = (int)floorf(s.x / kPondCell) == cx && (int)floorf(s.y / kPondCell) == cy && (int)floorf(s.z / kPondCell) == cz;
            if (owned) {
                const Land l = land(p.dir, 32.0f);
                if (l.c > 0.06f && l.ridge < 60.0f && l.h > 6.0f && l.h < 700.0f && l.valley > 0.06f && fabsf(p.dir.y) < 0.8f) {
                    // Gentle ground only: the height a radius away on two sides.
                    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(p.dir, fabsf(p.dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
                    const Vector3 t2 = Vector3CrossProduct(t1, p.dir);
                    const float a = p.r / radius;
                    const float h1 = land(Vector3Normalize(Vector3Add(p.dir, Vector3Scale(t1, a))), 32.0f).h;
                    const float h2 = land(Vector3Normalize(Vector3Add(p.dir, Vector3Scale(t2, a))), 32.0f).h;
                    if (fabsf(h1 - l.h) < 0.22f * p.r && fabsf(h2 - l.h) < 0.22f * p.r) {
                        p.exists = true;
                        p.level = l.h - 0.3f;
                        for (float& v : p.shore) v = p.r; p.reach = p.r;
                    }
                }
            }
        }
    }
    e = { cx, cy, cz, ver, p };
    return p;
}

float PlanetField::riverBankHeight(Vector3 dir) const {
    if (sandbox) return kSandboxHeight;
    constexpr float fp = 2.0f; // the banks at the detail a player sees
    const Land l = land(dir, fp);
    if (moon) return l.h;
    const float h = l.h - l.relief + l.detail;
    return h + biomeShape(dir, h, fp);
}

// (#2524) RAYLIBGAME_RIVER_LEVELS_BAKE=0: the rivers' levels from riverBankHeight, and the fine detail kept on valley
// floors (A/B; part of the river cache key).
static bool RiverLevelsFromBake() {
    static const bool on = !(getenv("RAYLIBGAME_RIVER_LEVELS_BAKE") && getenv("RAYLIBGAME_RIVER_LEVELS_BAKE")[0] == '0');
    return on;
}

float PlanetField::riverBakeGround(Vector3 dir) const {
    if (sandbox) return kSandboxHeight;
    const Land l = land(dir, 2.0f);
    if (moon) return l.h;
    const float h = l.h - l.relief;
    return h + biomeShape(dir, h, 512.0f); // the regional part only (a swamp's floor), as the nodes' own heights take it
}

float PlanetField::elevationBase(Vector3 dir, float fp) const {
    if (sandbox) return kSandboxHeight;
    const Land l = land(dir, fp);
    if (moon) return l.h;
    const float h = l.h + l.detail;
    return h + biomeShape(dir, h, fp);
}

void PlanetField::gpuNoiseParams(std::vector<float>& out) const {
    // Order = the N_* indices in resources/compute/terrain.glsl.
    const SimplexNoise* fields[] = { &continents, &ridges, &hills, &valleys, &detail, &cavesA, &cavesB, &veins, &climate,
                                     &caverns, &ravines, &ravineMask, &streams, &rocks, &rockMask, &rugged, &cliffs, &warp3,
                                     &tempNoise, &moistNoise, &biomeJitter, &caveMouths };
    out.clear();
    for (const SimplexNoise* f : fields) { float p[4]; f->gpuParams(p); out.insert(out.end(), p, p + 4); }
}

float PlanetField::elevation(Vector3 dir, float fp, bool coarseRivers) const {
    if (sandbox) return kSandboxHeight; // #662: a flat plane
    const RiverNetwork* netAll = moon ? nullptr : rivers();
    const DevRiver* dev = netAll ? devRiver() : nullptr; // dev river patch: null without its switch; its ground at every
    // footprint (far chunks on the unlowered ground left walls, holes and trees in the air beside the lowered near ones)
    return elevationOn(netAll, dev, dir, fp, coarseRivers, true, nullptr);
}

float PlanetField::elevationOn(const RiverNetwork* netAll, const DevRiver* dev, Vector3 dir, float fp, bool coarseRivers, bool allPonds, const Pond* onlyPond) const {
    // (#6166) The planet's centre has no direction (Vector3Normalize leaves it zero) and the bake's cell lookups index far
    // outside their grids on it (or on NaN): answer for the north pole.
    if (!(Vector3LengthSqr(dir) > 0.0f)) dir = { 0, 1, 0 };
    const Land l = land(dir, fp);
    if (moon) return l.h;
    float h = l.h + l.detail;
    h += biomeShape(dir, h, fp);
    float keepR = 1.0f, keepD = 1.0f; // the share of l.relief / l.detail still in h (#2526)
    // Rivers of the drainage network: a valley (a floodplain 2.5 channel half-widths across at the
    // water, then sides rising 0.3 m per m) cut into higher ground, low banks where the ground dips
    // below the water, and the channel bed. The valley stays resolved further out than the channel.
    // With the bake, water only cuts (#359): no lake bank, river bank or raised bed (they made pedestals and levees).
    const bool carveOnly = erosion() != nullptr;
    float devNatural = 0.0f, devCutOff = 0.0f;
    if (dev) { dev->ground(dir, h, devCutOff); devNatural = h; }
    if (netAll && netAll->bakeNative()) {
        // Bake-native rivers (#547, #608): the bake already wore the valleys and channels; only the channel itself is
        // shaped under the water (the lowest of every piece's bed and bank near, faded out where samples are too far
        // apart to resolve it). No valley carve, no banks, nothing raised.
        // The gullies and cliff faces are detail drawn from the bake's slope, not its drainage: by a river they fade out,
        // so the valley floor it runs on is the bake's own (they stood the water as walls over their troughs).
        // #2524: the fade follows each river's own corridor (valleyDetail: none on its valley floor, all from its rim), so a
        // small stream keeps the gullied slopes 45 m off that the fixed 20-140 m fade beside the nearest river flattened.
        // RAYLIBGAME_RIVER_DETAIL_MASK=0: that fixed fade (A/B; also what an A-only bake keeps).
        static const bool fixedFade = getenv("RAYLIBGAME_RIVER_DETAIL_MASK") && getenv("RAYLIBGAME_RIVER_DETAIL_MASK")[0] == '0';
        const bool valleys = fp < 512.0f && erosion()->bFace >= 0;
        // The fine detail (2.5 m noise) goes the same way where the levels come from the bake's ground (riverBakeGround):
        // the floor a river runs on is then the ground its level was held under.
        const bool flatFloor = RiverLevelsFromBake() && fp < 512.0f;
        const bool mask = (l.relief != 0.0f || flatFloor) && erosion()->bFace >= 0 && !fixedFade;
        if (l.relief != 0.0f && !mask) {
            const RiverNetwork::Hit rh = netAll->nearest(dir, 160.0f);
            if (rh.found) { const float k = Smoothstep(rh.halfWidth + 20.0f, rh.halfWidth + 140.0f, rh.dist); h -= l.relief * (1.0f - k); keepR = k; }
        }
        const float cw = std::clamp(2.0f - fp / 16.0f, 0.0f, 1.0f) * Smoothstep(-2.0f, 0.5f, l.h);
        // #1988 (option B): each river's valley along its (meandering) line, down to just above the water.
        if (valleys || mask) {
            // The pieces near, gathered once for the mask and the valleys (the valleys cut the masked ground). Over the cap
            // the farthest gives way, whatever the cell's order (a confluence of cascades has about two dozen within reach).
            using Near = RiverNetwork::Near;
            struct NearList { Near v[48]; int n = 0; } nl;
            // #641: the gorge walls round and below the falls climb the beds here, each as steep as its rock holds (Strata_Hardness
            // 0 soft .. 1 hardest -> 0.5 .. 6 m/m, GUESS).
            // The strata column is fetched once per sample, only when a wall is climbed. The callback captures one pointer (it
            // stays in std::function's own buffer: no allocation per elevation() call).
            struct RockCtx { const PlanetField* f; Vector3 dir; RockColumn col; bool have; } rc{ this, dir, {}, false };
            const RiverNetwork::RockSlope rockSlope = [c = &rc](float hh, float& span) {
                if (!c->have) { c->col = c->f->rockColumn(c->dir); c->have = true; } // (#6263) this point's own column
                const float scl = c->f->erosion()->heightScale > 0.0f ? c->f->erosion()->heightScale : 1.0f;
                const StrataBed b = Strata_BedAt(c->col, hh / scl, c->f->fieldSeed);
                span = (1.0f - b.frac) * b.thick * scl; // m up to this bed's top
                const float k = Strata_HardnessAt(c->col, hh / scl, c->f->fieldSeed);
                return 0.5f + 5.5f * k * k;
            };
            netAll->forEachPieceNear(dir, 175.0f, [l = &nl](const Near& nr) {
                Near* slot = l->n < 48 ? &l->v[l->n++] : nullptr;
                if (!slot) { slot = &l->v[0]; for (Near& o : l->v) if (o.dist > slot->dist) slot = &o; if (slot->dist <= nr.dist) return; }
                *slot = nr;
            }, valleys ? &rockSlope : nullptr); // (the rock only shapes the valleys' levels)
            if (nl.n > 0) {
                if (mask) {
                    float keep = 1.0f;
                    for (int i = 0; i < nl.n; i++) keep = std::min(keep, PlanetErosion::valleyDetail(nl.v[i].dist, nl.v[i].wet, nl.v[i].shape));
                    h -= (l.relief + (flatFloor ? l.detail : 0.0f)) * (1.0f - keep);
                    keepR = keep; if (flatFloor) keepD = keep;
                }
                if (valleys) {
                    float cut = 0.0f; // the deepest of every piece's valley (the nearest piece switches between rivers at other levels)
                    for (int i = 0; i < nl.n; i++) cut = std::max(cut, erosion()->valleyCut(dir, h, nl.v[i].dist, nl.v[i].level, nl.v[i].shape));
                    if (dev) cut *= 1.0f - devCutOff;
                    h -= cut * std::clamp(2.0f - fp / 256.0f, 0.0f, 1.0f);
                }
            }
        }
        const float uncarved = h, cfp = coarseRivers ? RiverCoarseFp(fp) : 0.0f; // (#5817)
        if (cw > 0.0f) { const float c = netAll->carve(dir, h, cfp); h += (c - h) * cw; }
        // #2524: the one place water raises ground with the bake (#359 kept banks out: pedestals and levees under levels
        // metres over the ground; the levels now lie within the ground, #2524's first part, and the bank only closes gaps
        // of up to 5 m in the ground before the channel's carve). RAYLIBGAME_RIVER_FREEBOARD=0: off (A/B).
        static const bool noFreeboard = getenv("RAYLIBGAME_RIVER_FREEBOARD") && getenv("RAYLIBGAME_RIVER_FREEBOARD")[0] == '0';
        if (cw > 0.0f && !noFreeboard) { const float b = netAll->freeboard(dir, h, uncarved, cfp); h += (b - h) * cw; }
        // (#2526 5c) One rule for every lake's shore, the pond rule's shape: relief/detail cleared inside the water's
        // cells, the bank closed to kStillFreeboard over the level just outside, faded out by kStillMargin. The level is
        // the network's and is never changed here (rivers.cpp holds it). RAYLIBGAME_STILL_WATER=0: off (A/B).
        if (StillWater()) {
            float lv = 0.0f, lout = 0.0f;
            if (netAll->lakeAt(dir, lv, lout)) {
                const float lw = std::clamp(2.0f - fp / 48.0f, 0.0f, 1.0f);
                const float m = (lout <= 0.0f ? 1.0f : 1.0f - Smoothstep(0.0f, kStillMargin, lout)) * lw;
                if (m > 0.0f) h -= (l.relief * keepR + l.detail * keepD) * m;
                // The baked ground can stand over the level inside the water's cells (up to 16 m, seed 42): the floor goes down
                // to just under the level there (a bowl), and the outer margin eases the ground down to the bank.
                if (lout <= 0.0f) { const float fl = lv - kStillFreeboard; if (h > fl) h += (fl - h) * lw; }
                else if (lout < kStillMargin) {
                    const float lo = lv + kStillFreeboard;
                    if (h < lo) {
                        float share = 1.0f; // (#5828) of the raise: none in a river's carved channel, which it would fill
                        if (LakeRiver()) {
                            const RiverNetwork::NaturalScope natural; // a dammed river keeps its bed (#656)
                            const RiverNetwork::Hit rh = netAll->nearest(dir, 60.0f);
                            if (rh.found) share = 1.0f - (1.0f - Smoothstep(rh.halfWidth, rh.halfWidth + kLakeRiverFade, rh.dist))
                                * Smoothstep(lv - kLakeRiverStep - 0.5f, lv - kLakeRiverStep, rh.level); // (lower rivers stay dammed)
                        }
                        h += (lo - h) * (1.0f - Smoothstep(0.4f * kStillMargin, kStillMargin, lout)) * lw * share;
                    }
                    else h += (lo - h) * (1.0f - Smoothstep(0.0f, kStillMargin, lout)) * lw;
                }
            }
        }
        // (#5655) The S0 test spot's lake basin, last, so the rivers' own shaping is under it. Off: nothing.
        if (s0terrain::Enabled() && fieldSeed == s0terrain::kFieldSeed) h = s0terrain::Ground(dir, radius, h);
    }
    else if (const RiverNetwork* net = netAll) {
        // Lakes (rivers.h): the level is held under the land around the basin, so the shore is the
        // terrain's own. Between the samples that checked it the ground may still dip lower; a low
        // bank in the outer part of the water region (at most 4 m of fill, 0.3 m above the water)
        // keeps the water in there, and fades out beyond the region.
        float lv = 0.0f, lout = 0.0f;
        const bool nearLake = net->lakeAt(dir, lv, lout);
        const bool inLake = nearLake && lout < RiverNetwork::kLakeMargin;
        if (!carveOnly && nearLake && lout > 0.0f && h < lv + 0.3f) {
            const float M = RiverNetwork::kLakeMargin;
            const float k = Smoothstep(0.3f * M, 0.8f * M, lout) * (1.0f - Smoothstep(1.2f * M, 2.0f * M, lout));
            h += std::min(lv + 0.3f - h, 4.0f) * k;
        }
        const RiverNetwork::Hit rh = net->nearest(dir, net->reach());
        // In a lake, only a river arriving at the lake's level shapes the ground (its valley and bed
        // lead into the lake; no banks, which stood up out of the water as sand ridges); the outflow
        // and any other river leave the lake alone.
        if (rh.found && (!inLake || fabsf(rh.level - lv) < 1.0f)) {
            const float d = rh.dist, half = rh.halfWidth;
            // With the bake the valleys are the terrain's own: only the channel and its near banks are cut (#359).
            const float flat = 2.5f * half, reach = std::min(flat + (carveOnly ? 60.0f : 200.0f), net->reach());
            const float allowed = rh.level + 0.5f + std::max(0.0f, d - flat) * 0.3f;
            const float vw = (1.0f - Smoothstep(reach * 0.7f, reach, d)) * std::clamp(2.0f - fp / 512.0f, 0.0f, 1.0f);
            if (h > allowed) h += (allowed - h) * vw;
            const float cw = std::clamp(2.0f - fp / (4.0f * half), 0.0f, 1.0f) * Smoothstep(-2.0f, 0.5f, l.h); // not out at sea
            const float bank = rh.level + 0.4f;
            if (!carveOnly && !inLake && h < bank && d < half + 12.0f) h += (bank - h) * (1.0f - Smoothstep(half, half + 12.0f, d)) * cw;
            if (d < half) {
                const float t = 1.0f - (d / half) * (d / half);
                const float bed = rh.level + 0.3f - (rh.depth + 0.3f) * t;
                if (!carveOnly || bed < h) h += (bed - h) * cw;
            }
        }
    }
    if (dev && fp < 32.0f) h = dev->shape(dir, h, devNatural);
    // Ponds: a bowl to the pond's level inside its radius, an embankment just outside it where the
    // ground falls away. Faded out where samples are too far apart to resolve them.
    const float pw = std::clamp(2.0f - fp / 48.0f, 0.0f, 1.0f);
    if (pw > 0.0f) {
        const PlanetErosion* ero = erosion();
        auto shapePond = [&](const Pond& p) {
            if (!p.exists) return;
            if (ero && StillWater()) { // #2526: no detail inside the shore, a bowl under the level, a bank just over it
                const float dist = Vector3Distance(dir, p.dir) * radius;
                if (dist >= p.reach + kStillMargin) return;
                const float s = pondShore(p, dir);
                const float m = (1.0f - Smoothstep(s, s + kStillMargin, dist)) * pw;
                h -= (l.relief * keepR + l.detail * keepD) * m; keepR *= 1.0f - m; keepD *= 1.0f - m;
                if (dist < s) { const float q = dist / s; const float target = p.level + kStillFreeboard - (p.depth + kStillFreeboard) * (1.0f - q * q); if (target < h) h += (target - h) * pw; }
                else { const float lo = p.level + kStillFreeboard; if (h < lo) h += (lo - h) * (1.0f - Smoothstep(s + 0.4f * kStillMargin, s + kStillMargin, dist)) * pw; }
                return;
            }
            const float dist = Vector3Distance(dir, p.dir) * radius;
            // #2039: on option B the ground around a pond is the chunk-time detail over the smooth bake, metres above the
            // routing's level, and the bowl alone left a sheer ring wall: a bank slopes from the water out to kPondBank.
            const float wb = ero ? ero->bWeight(p.dir) : 0.0f;
            constexpr float kPondBank = 30.0f; // m past the pond's radius
            if (wb > 0.0f && dist >= p.r && dist < p.r + kPondBank && h > p.level + 0.4f) {
                const float bank = p.level + 0.4f + (h - p.level - 0.4f) * Smoothstep(p.r, p.r + kPondBank, dist);
                h += (bank - h) * wb * pw;
                return;
            }
            if (dist >= 1.8f * p.r) return;
            float target;
            if (dist < p.r) {
                const float q = dist / p.r;
                target = p.level + 0.4f - (p.depth + 0.4f) * (1.0f - q * q);
            } else {
                target = std::max(h, p.level + 0.4f);                               // an embankment 0.4 m above the water...
                target = target + (h - target) * Smoothstep(p.r, 1.8f * p.r, dist); // ...blending out to the ground
            }
            if (!carveOnly || target < h) h += (target - h) * pw; // with the bake: the bowl only cuts, no embankment (#360)
        };
        if (onlyPond) shapePond(*onlyPond);
        else if (allPonds) ForPondCellsNear(Vector3Scale(dir, radius), kPondReach, [&](int x, int y, int z) { shapePond(pondOfCell(x, y, z)); });
    }
    return h;
}

float PlanetField::biomeShape(Vector3 dir, float h, float fp) const {
    if (moon || h < 2.0f) return 0.0f;
    const Climate c = climateAt(dir, h);
    auto smooth = [](float a, float b, float x) { const float t = std::clamp((x - a) / (b - a), 0.0f, 1.0f); return t * t * (3.0f - 2.0f * t); };
    const float hot = smooth(16.0f, 20.0f, c.temp);
    const float desert = hot * smooth(0.27f, 0.2f, c.moist);
    const float badlands = hot * smooth(0.2f, 0.27f, c.moist) * (1.0f - smooth(0.36f, 0.42f, c.moist));
    const float swamp = swampWeight(c.temp, c.moist, h);
    if (desert + badlands + swamp < 1e-3f) return 0.0f;
    const float x = dir.x * radius, y = dir.y * radius, z = dir.z * radius;
    float dh = 0.0f;
    if (desert > 0.0f && fp < 48.0f) {
        // Dunes: ~55 m crests across the prevailing wind, wandering, their height swelling and fading
        // (up to ~9 m); gone where samples are too far apart to show them. Fade near the coast.
        const float warp = 2.2f * biomeJitter.fractal(2, x * 0.25f, y * 0.25f, z * 0.25f);
        const float u = (x * 0.8f + z * 0.6f) / 55.0f + warp;
        // Crest profile: a smoothed triangle wave, squared (close to (0.5 + 0.5 sin)^2.2, which it replaced:
        // only floor and arithmetic, so the GPU port (terrain.glsl) computes exactly the same).
        const float fu = u - floorf(u), tri = 1.0f - fabsf(2.0f * fu - 1.0f), sm = tri * tri * (3.0f - 2.0f * tri);
        const float crest = sm * sm;
        const float swell = 0.55f + 0.45f * moistNoise.fractal(1, x * 6.0f, y * 6.0f, z * 6.0f);
        dh += desert * crest * 9.0f * swell * smooth(4.0f, 20.0f, h) * std::clamp(2.0f - fp / 24.0f, 0.0f, 1.0f);
    }
    // (The badlands' 14 m mesa steps went with the cliff terraces, #543: mesas come from caprock strata in the bake, #587.)
    if (swamp > 0.0f && (tBakeInput || !SwampInBake() || !erosion())) { // (with a bake the floor is in its input, #2524)
        // Swamps: pulled down toward a low, gently rolling floor 2-5 m above the sea.
        const float floorH = 3.5f + 1.5f * biomeJitter.fractal(1, x, y, z);
        if (h > floorH) dh += (floorH - h) * 0.85f * swamp;
    }
    return dh;
}

float PlanetField::waterElevation(Vector3 dir, float fp) const {
    if (moon || sandbox) return kNoWater;
    float w = kNoWater;
    if (const RiverNetwork* net = rivers()) {
        if (const DevRiver* dev = fp < 32.0f ? devRiver() : nullptr) { float lv = 0.0f; if (dev->water(dir, lv)) return lv; }
        // A lake's water is its level over its whole region (the terrain decides the shore); rivers
        // in it take its level. Lakes are big: kept out to coarse levels of detail.
        float lake;
        int lid = -1; float lo = 0.0f;
        const bool inLake = fp < 1024.0f && net->lakeAt(dir, lake, lo, lid) && lo < RiverNetwork::kLakeMargin;
        if (inLake) w = lake;
        if ((!inLake || lo > 0.0f) && fp < 128.0f) {
            // (#2605) In the margin round a lake's cells, a river lower than the lake keeps its own level: the river's valley
            // cut can take the ground there under the lake's level, and the lake's water then stood over the river as a step
            // (0.7 m on seed 42's longest river, 58 m out from a lake).
            const RiverNetwork::Hit rh = net->nearest(dir, 60.0f);
            if (rh.found && rh.dist < rh.halfWidth * 1.05f) {
                if (!inLake || rh.level < w) w = rh.level;
                // (#5828) A higher river too, up to kLakeRiverStep over the lake (bake only: its margin ground is carved).
                else if (LakeRiver() && net->bakeNative()) w = std::min(rh.level, w + kLakeRiverStep);
            }
        }
    }
    if (fp >= 96.0f) return w; // ponds are not resolved (their bowls fade out by here)
    ForPondCellsNear(Vector3Scale(dir, radius), kPondReach, [&](int x, int y, int z) {
        const Pond p = pondOfCell(x, y, z);
        if (p.exists && Vector3Distance(dir, p.dir) * radius < pondShore(p, dir) * 1.05f) w = std::max(w, p.level);
    });
    return w;
}

float PlanetField::waterElevationMesh(Vector3 dir, float fp) const {
    const float w = waterElevation(dir, fp);
    if (w != kNoWater || fp < 0.2f || fp > 8.0f) return w;
    const RiverNetwork* net = rivers();
    if (!net || !net->bakeNative()) return w;
    // The lattice puts a node every 4 samples: a stream narrower than that falls between them (the water at a river's head
    // was never drawn, #609). Out to half a step from the centreline, a sample whose ground stands over the water takes it.
    const float ext = 2.0f * fp + 0.5f;
    const RiverNetwork::Hit rh = net->nearest(dir, ext + 1.0f);
    if (!rh.found || rh.dist >= ext || rh.dist < rh.halfWidth * 1.05f) return w;
    float lv, lo;
    if (net->lakeAt(dir, lv, lo) &&lo < 2.0f * RiverNetwork::kLakeMargin) return w; // lakes keep their own shore
    // (#5817) asked of the ground without the coarse channel rule: naturally low ground takes no water because of it
    return elevation(dir, fp, false) > rh.level - 0.1f ? rh.level : w;
}

bool PlanetField::inlandWaterNear(Vector3 dir, float extent, float fp) const {
    if (moon || sandbox) return false;
    const float sx = dir.x * radius, sy = dir.y * radius, sz = dir.z * radius;
    // Each kind only where samples resolve it (as in elevation() and waterElevation()).
    if (const RiverNetwork* net = rivers()) {
        if (fp < 1024.0f && net->lakeNear(dir, extent)) return true;
        if (fp < 256.0f && net->riverNear(dir, extent)) return true;
    }
    if (fp >= 96.0f) return false;
    bool near = false;
    ForPondCellsNear({ sx, sy, sz }, kPondReach + extent, [&](int x, int y, int z) {
        if (near) return;
        const Pond p = pondOfCell(x, y, z);
        if (p.exists && Vector3Distance(dir, p.dir) * radius < pondShore(p, dir) * 1.05f + extent) near = true;
    });
    return near;
}

PlanetField::WaterSource PlanetField::waterSourceAt(Vector3 dir) const {
    WaterSource s;
    if (moon || sandbox) return s;
    if (const RiverNetwork* net = rivers()) {
        float lake;
        int lid = -1; float lo = 0.0f;
        if (net->lakeAt(dir, lake, lo, lid) && lo < RiverNetwork::kLakeMargin) {
            if (const uint64_t cid = drainableLake(lid)) {
                // A small lake (#360): finite water (the simulation drains it like a pond once a region of it is simulated).
                {
                    const RiverNetwork::LakeInfo& li = net->lakeInfo(lid);
                    s.kind = 3; s.level = lake; s.pond = cid; s.pondDir = li.dir; s.pondR = li.r; s.pondDepth = li.depth + 1.0f;
                }
            } else { s.kind = 2; s.level = lake; }
        }
        else {
            const RiverNetwork::Hit rh = net->nearest(dir, 60.0f);
            if (rh.found && rh.dist < rh.halfWidth * 1.05f) { s.kind = 1; s.level = rh.level; }
        }
    }
    ForPondCellsNear(Vector3Scale(dir, radius), kPondReach, [&](int x, int y, int z) {
        const Pond p = pondOfCell(x, y, z);
        if (!p.exists || p.level <= s.level || Vector3Distance(dir, p.dir) * radius >= pondShore(p, dir) * 1.05f) return;
        const uint64_t id = PondId(x, y, z);
        s.kind = 3; s.level = p.level; s.pond = id; s.pondDir = p.dir; s.pondR = p.r;
    });
    return s;
}

uint64_t PlanetField::drainableLake(int lakeId) const {
    // Small lakes are finite (user, 2026-11-13: large lakes cannot be drained): at most 2 of the bake's 200 m cells
    // (~8 ha). Only with the bake: there the random ponds are gone and these replace them.
    constexpr int kDrainableCells = 0; // off: a 2-cell lake held ~486,000 m^3 and did not settle (#360); ponds come from the bake instead
    const RiverNetwork* net = erosion() ? rivers() : nullptr;
    if (!net || lakeId < 0 || net->lakeInfo(lakeId).cells > kDrainableCells) return 0;
    return (1ull << 63) | (uint64_t)lakeId;
}


PlanetField::RiverState::~RiverState() = default;

// (#2523) The stored network's key: the bake, the build's settings, and a fingerprint of every runtime function the build
// samples (the ground beside the rivers, the regional shift, the runoff, the bake's meander and valley shapes) at 256 fixed
// places. A change to any of them - code, tuning env or world settings - builds the network again instead of loading water
// placed on ground that has since moved. rivers.cpp's own changes are caught by its build stamp (RiverNetwork::save).
static uint64_t RiverCacheKey(const RiverNetwork::Params& rp, const PlanetErosion& ero, float radius, const std::function<float(Vector3)>& ground = {}) {
    uint64_t h = 1469598103934665603ull;
    auto mix = [&h](const void* p, size_t n) { for (size_t i = 0; i < n; ++i) { h ^= ((const unsigned char*)p)[i]; h *= 1099511628211ull; } };
    auto mixF = [&](float v) { mix(&v, sizeof v); };
    const uint64_t bakeHash = ero.hash(); mix(&bakeHash, sizeof bakeHash);
    for (float v : { radius, rp.cell, rp.riverArea, rp.meander, rp.maxReach, rp.lakeDepth, rp.valleyFill }) mixF(v);
    const unsigned char has[5] = { (unsigned char)!!rp.fineHeight, (unsigned char)!!rp.bankHeight, (unsigned char)!!rp.meanderShift, (unsigned char)!!rp.runoff, (unsigned char)!!rp.regionalShift };
    mix(has, sizeof has);
    // (#6398) The open-water pass reads elevation() itself: bump this when the ground near a lake or pond shore changes
    // without rivers.cpp changing. Bump the number on any behaviour change of the pass: the build stamp covers rivers.cpp only.
    if (rp.openGround) mix("OPEN_WATER 2", 12);
    for (const char* env : { "RAYLIBGAME_RIVER_FALL_CUT", "RAYLIBGAME_RIVER_PERCHED_OLD", "RAYLIBGAME_RIVER_STEPS", "RAYLIBGAME_FALL_POOL", "RAYLIBGAME_RIVER_CORRIDOR_STORED", "RAYLIBGAME_RIVER_LEVELS_BAKE", "RAYLIBGAME_RIVER_PROFILE", "RAYLIBGAME_LAKE_SPILL", "RAYLIBGAME_STILL_WATER" }) { const char* e = getenv(env); const std::string s = e ? e : "-"; mix(s.data(), s.size() + 1); }
    if (rp.groundHeight) mixF(rp.groundHeight(1.0e6f)); // (#6436) the squeeze's top
    if (RiverReachesOn()) mix("RIVER_REACHES", 13); // (#3678 step 1) mixed only when on: stored networks keep their key with it off
    for (uint32_t i = 0; i < 256; ++i) {
        // A fixed spread of directions (a hash of i): the samples need not hit rivers, only run the functions' code. Integer
        // lattice points normalised with sqrtf (exact in IEEE, as WorldFingerprint's, #1905), no cosf/sinf.
        uint32_t a = i * 2654435761u + 0x2523u; a ^= a >> 15; a *= 0x2c1b3c6du; a ^= a >> 12;
        const Vector3 d = Vector3Normalize({ (float)(int)(a & 1023) - 511.5f, (float)(int)((a >> 10) & 1023) - 511.5f, (float)(int)((a >> 20) & 1023) - 511.5f });
        const float base = rp.fineHeight ? rp.fineHeight(d) : 0.0f;
        mixF(base);
        if (rp.openGround && ground) mixF(ground(d));
        if (rp.bankHeight) mixF(rp.bankHeight(d));
        if (rp.regionalShift) mixF(rp.regionalShift(d, base));
        if (rp.runoff) mixF(rp.runoff(d));
        if (rp.bedRock) { const RiverNetwork::BedRock b = rp.bedRock(d, base); mixF(b.erodibility); mixF(b.hardness); }
        if (rp.meanderShift) { const Vector3 m = rp.meanderShift(d, 4.0e6f); mixF(m.x); mixF(m.y); mixF(m.z); }
        if (ero.bFace >= 0) mixF(ero.valleyCut(d, base, 40.0f, base - 12.0f, 10.0f));
    }
    return h ? h : 1;
}

RiverNetwork::Params PlanetField::riverParams() const {
    RiverNetwork::Params rp;
    if (erosion()) {
        // Terrain-first rivers (Plan 7 step 5, #359): on the bake's own 200 m grid, from ~2 km^2 of drainage (upland
        // streams), barely meandering (the baked valleys already wind), each level held under the full ground
        // along its curve (rivers only cut now).
        rp.cell = 200.0f; rp.riverArea = 2.0e6f; rp.meander = 0.05f; rp.maxReach = 180.0f; rp.lakeDepth = 2.5f;
        rp.fineHeight = [this](Vector3 d) { return elevationBase(d, 8.0f); };
    }
    rp.rockCut = RiverRockCut(); // (#3678 step 1)
    const PlanetErosion* ero = erosion();
    if (ero && ero->hasFlow()) {
        // Bake-native rivers (#547): the bake's own final drainage on its 50 m grid; streams from 1 km^2.
        rp.riverArea = 1.0e6f; rp.lakeDepth = 1.5f;
        if (ero->bFace >= 0) rp.meanderShift = [ero](Vector3 d, float a) { return ero->meanderShift(d, a); }; // #1988 (option B)
        // Runoff (#637): moister climates and a busier water cycle put more water into every km^2 drained (wider, deeper rivers).
        rp.runoff = [this](Vector3 d) { return (0.5f + climateAt(d, 100.0f).moist) * gen.waterCycle; };
        // (#637) Rivers fill their worn valley floors from a water cycle of 1 up; at 0.5 only the discharge width (narrow streams).
        // RAYLIBGAME_RIVER_VALLEY=0: off (A/B).
        rp.valleyFill = !(getenv("RAYLIBGAME_RIVER_VALLEY") && getenv("RAYLIBGAME_RIVER_VALLEY")[0] == '0') ? std::clamp((gen.waterCycle - 0.5f) / 0.5f, 0.0f, 1.0f) : 0.0f;
        if (!EnvFlag("RAYLIBGAME_RIVER_BANKS_OLD")) rp.bankHeight = [this](Vector3 d) { return riverBankHeight(d); }; // #640 (A/B: =1 off)
        // (#6398) Open lakes and ponds come down to the rim their water gets out over, on the ground as elevation() gives it.
        // RAYLIBGAME_OPEN_WATER=0: off (A/B; part of the river cache key).
        if (StillWater() && !(getenv("RAYLIBGAME_OPEN_WATER") && getenv("RAYLIBGAME_OPEN_WATER")[0] == '0')) {
            auto asPond = [](const OpenPond& o) {
                Pond p{ true, o.dir, o.r, o.level, o.depth };
                std::copy(o.shore, o.shore + 16, p.shore);
                p.reach = o.reach;
                return p;
            };
            rp.openGround = [this, asPond](const RiverNetwork& net, Vector3 d, const OpenPond* o) {
                if (!o) return elevationOn(&net, nullptr, d, 0.0f, true, false, nullptr);
                const Pond p = asPond(*o);
                return elevationOn(&net, nullptr, d, 0.0f, true, false, &p);
            };
            rp.openPondSites = [this] {
                std::vector<int> index;
                for (const auto& [cell, i] : pondCells()) index.push_back(i);
                std::sort(index.begin(), index.end());
                std::vector<std::pair<int, Vector3>> out;
                for (int i : index) out.push_back({ i, erosion()->ponds()[i].dir });
                return out;
            };
            rp.openPond = [this](const RiverNetwork& net, int i, OpenPond& o) {
                int reason = 0;
                const Pond p = stillPondOn(&net, i, reason);
                if (!p.exists) return false;
                o = { i, p.dir, p.r, p.level, p.depth, p.reach };
                std::copy(p.shore, p.shore + 16, o.shore);
                return true;
            };
            rp.openPondShore = [this, asPond](const OpenPond& o, Vector3 d) { return pondShore(asPond(o), d); };
        }
        // #631: the falls' lips on the ground a river runs on: elevation() takes the gullies' relief out along every river,
        // so lips placed on the ground with it stood up to 9 m over the water's real ground (a fall hanging in the air).
        if (!(getenv("RAYLIBGAME_RIVER_FALL_CUT") && getenv("RAYLIBGAME_RIVER_FALL_CUT")[0] == '0'))
            rp.fineHeight = [this](Vector3 d) { return riverBankHeight(d); };
        // #903: the biomes' regional reshaping (swamps pulled ~24 m down) moves the water with the ground; at a coarse
        // footprint only the regional part counts (dunes are bumps the channel cuts through). A/B: =1 the old levels.
        // (#2524) The levels from the bake's own ground: what the bank hold, the valley floor's width, the falls' lips and
        // the node pass read is the baked height with the regional shift, without the 2.5 m detail noise and the dunes
        // (elevation() takes that detail off the valley floors, so the ground there is this ground).
        if (RiverLevelsFromBake() && ero->bFace >= 0) {
            if (rp.bankHeight) rp.bankHeight = [this](Vector3 d) { return riverBakeGround(d); };
            if (rp.fineHeight) rp.fineHeight = [this](Vector3 d) { return riverBakeGround(d); };
        }
        rp.groundHeight = [this](float h) { return squeezeHeight(h); }; // (#6436) levels in the ground's heights
        // (#2524) With the swamp floor in the bake's input nothing shifts the baked ground: no shift.
        if (!EnvFlag("RAYLIBGAME_RIVER_SHIFT_OLD") && !SwampInBake()) rp.regionalShift = [this](Vector3 d, float h) { return biomeShape(d, h, 512.0f); };
        // (#2525) The rock under a river's bed, for the long profile: the strata column's bed at that height (as the gorge
        // walls' rockSlope reads it, #641). The column is the node's own point's, never one shared
        // by neighbours: the network must come out the same on every machine (its content hash, test_join).
        if (ero->bFace >= 0)
            rp.bedRock = [this, ero](Vector3 d, float h) {
                const RockColumn col = rockColumn(d);
                const float hs = h / (ero->heightScale > 0.0f ? ero->heightScale : 1.0f);
                const float k = Strata_HardnessAt(col, hs, fieldSeed); // (#3678: off, the rock type's)
                return RiverNetwork::BedRock{ 1.6f - 1.45f * k, k };    // (Strata_Erodibility's line)
            };
    }
    return rp;
}

std::unique_ptr<RiverNetwork> PlanetField::buildRivers() const {
    const RiverNetwork::Params rp = riverParams();
    const PlanetErosion* ero = erosion();
    if (ero && ero->hasFlow()) return std::make_unique<RiverNetwork>(*ero, radius, rp);
    // With the bake, the network sees the baked surface itself: land() adds the gullies (+-75 m at this footprint),
    // whose troughs read as closed basins: phantom lakes 130 m under the ground and canyons cut to them (#360).
    return std::make_unique<RiverNetwork>(radius, riverSeed, [this, ero](Vector3 d) {
        return ero ? squeezeHeight(ero->heightAt(d, 256.0f)) : land(d, 256.0f).h; // (ice shelves: the network's own rule)
    }, rp);
}

uint64_t PlanetField::riverCacheKey() const {
    const PlanetErosion* ero = erosion();
    return ero && ero->hasFlow() ? RiverCacheKey(riverParams(), *ero, radius, [this](Vector3 d) { return elevationBase(d); }) : 0;
}

std::unique_ptr<RiverNetwork> PlanetField::loadRivers(const std::string& path, uint64_t key) const {
    const PlanetErosion* ero = erosion();
    return ero ? RiverNetwork::Load(path, key, *ero) : nullptr;
}

const RiverNetwork* PlanetField::rivers() const {
    static const bool noRivers = EnvFlag("RAYLIBGAME_NO_RIVERS"); // profiling (#365): no river or lake overlay
    if (moon || sandbox || !riverState || noRivers) return nullptr;
    std::call_once(riverState->once, [this] {
        const auto t0 = std::chrono::steady_clock::now();
        // (#2523) A bake-native network is built once and stored beside the bake: later starts (and a client's own cache) load
        // it. RAYLIBGAME_RIVERS_BAKED=0: always build (A/B).
        static const bool storeOn = !(getenv("RAYLIBGAME_RIVERS_BAKED") && getenv("RAYLIBGAME_RIVERS_BAKED")[0] == '0');
        const std::string& path = riverState->cachePath;
        const uint64_t key = storeOn && !path.empty() ? riverCacheKey() : 0;
        if (key) riverState->net = loadRivers(path, key);
        riverState->stored = riverState->net != nullptr;
        const float loadS = std::chrono::duration<float>(std::chrono::steady_clock::now() - t0).count();
        if (!riverState->stored) {
            riverState->net = buildRivers();
            if (key && !riverState->net->save(path, key)) LOG_WARN("Rivers", "could not write the river network cache %s\n", path.c_str());
        }
        const float totalS = std::chrono::duration<float>(std::chrono::steady_clock::now() - t0).count();
        const RiverNetwork::Stats st = riverState->net->stats();
        const uint64_t content = riverState->net->contentHash();
        const char* how = riverState->stored ? "loaded" : key ? "built and stored" : "built";
        LOG_INFO("Rivers", "network %s in %.2f s (key and load %.2f s; %d cells of %.0f m; %d nodes lowered onto and %d falls' lips moved up to another river's valley; content %016llx)\n",
                 how, totalS, loadS, st.cells, st.cellSize, st.nodesLowered, st.valleyLipsMoved, (unsigned long long)content);
        // (#2523) On stdout too, for tools/test_join.sh (log.txt is shared by the clients): host and clients must hold the same network.
        printf("rivers: network %s, content %016llx\n", how, (unsigned long long)content);
        StartPhases::Add("river-network", 1000.0 * totalS, std::to_string(st.cells) + " cells" + (riverState->stored ? " (stored)" : "")); // (#2433)
        // Dev river patch (devriver.h), off by default; applied after the store so the cache never holds it.
        if (const char* patch = getenv("RAYLIBGAME_RIVER_SOLVE"); patch && patch[0] && riverState->net->bakeNative()) {
            riverState->dev = DevRiver::Load(patch, radius);
            if (riverState->dev) riverState->net->devReplace(*riverState->dev);
        }
    });
    return riverState->net.get();
}

bool PlanetField::wetBed(Vector3 local) const {
    const float d = Vector3Length(local);
    if (moon || d < 1.0f) return false;
    const Vector3 dir = Vector3Scale(local, 1.0f / d);
    const float w = waterElevation(dir);
    if (w == kNoWater) return false;
    const float e = elevation(dir);
    return e < w + 0.6f && d > radius + e - 4.0f;
}

// (#2744) RAYLIBGAME_DEEP_GRID=0: blocks wholly under the lowest ground take the per-sample CPU path, as before (A/B).
static bool DeepGridOn() {
    static const bool on = !(getenv("RAYLIBGAME_DEEP_GRID") && getenv("RAYLIBGAME_DEEP_GRID")[0] == '0');
    return on;
}

float PlanetField::baseDensityLod(Vector3 p, float fp) const {
    const float d = sqrtf(p.x * p.x + p.y * p.y + p.z * p.z);
    if (sandbox) return ISO_LEVEL + DENSITY_GRADIENT * (radius + kSandboxHeight - d); // #662: a flat plane, nothing in it
    // Far above or far below the surface band only the sign matters (no surface to mesh), so skip
    // the height map: most samples of a chunk that does not touch the surface take these paths.
    const float outer = radius + maxElevation, inner = radius + minElevation;
    if (d > outer + 4.0f) return ISO_LEVEL + DENSITY_GRADIENT * (outer - d);
    const bool under = d < inner - 4.0f || d < 1e-3f;
    // (#5412) Up to the mesh's finest footprint, the ground is the mesh's: the level-0 chunk's lattice, height and columns.
    if (!under && fp <= 1.0f) {
        float surface; Column3D col;
        const float meshFp = pointSurface(p, surface, col);
        return densityNear(p, d, surface, meshFp, &col);
    }
    const float surface = under ? inner : radius + elevation({ p.x / d, p.y / d, p.z / d }, fp);
    // (#2744) Under the band the column is none, as a block's samples there have it (sampleBlock, terrain_density.comp): a
    // single sample looked its own up (a river channel, the 3D band's strength at the band's floor) and so differed from
    // the meshed block in the few metres under the band's floor (always solid: values only).
    static const Column3D kNoColumn{};
    return densityNear(p, d, surface, fp <= 1.0f ? 1.0f : fp, under && DeepGridOn() ? &kNoColumn : nullptr); // (#5412) 1: the mesh's finest footprint
}

namespace {
    constexpr float kBoulderCell = 24.0f;  // m: at most one boulder per cell
    constexpr float kBoulderMax = 5.0f;    // m: largest boulder radius
    constexpr float kStoneCell[4] = { 8.0f, 16.0f, 32.0f, 64.0f };
    constexpr float kStoneRMin[4] = { 0.3f, 0.8f, 1.8f, 3.2f };
    constexpr float kStoneRMax[4] = { 0.8f, 1.8f, 3.2f, 5.0f };
    constexpr float kStoneOcc[4] = { 0.22f, 0.14f, 0.09f, 0.05f };  // share of the class's cells owning a stone
    constexpr uint32_t kStoneSeed[4] = { 0x510e01u, 0x9a3c27u, 0x2f7b13u, 0x6d48a9u };
    struct Boulder { bool exists; Vector3 dir; float r, lift; };
}

// Rock outcrops and boulders (playtest 4: "all terrain is round"). Both are unions with the ground,
// so they mine and collide like any rock, and both fade out where samples are too coarse to show them.
// - Outcrops: tors in rocky patches (a 340 m mask, more on high ground): columns with vertical cliff
//   sides, 3-12 m tall, their tops flaring into a lip (small overhangs), strata on the walls.
// - Boulders: at most one per 24 m cell (owned by the cell its sea-level point lies in, like ponds),
//   1.2-5 m across, sunk 10-40% into the ground, lumpy; none under water or on beaches.
// Returns metres inside the nearest feature (< 0 outside it).
float PlanetField::rockFeature(Vector3 p, float d, float surface, float fp) const {
    if (moon || d < 1e-3f) return -1e9f;
    const float w = std::clamp(2.0f - fp / 4.0f, 0.0f, 1.0f);
    const float h = d - surface;                      // metres above the height-map ground
    if (w <= 0.0f || h > 14.0f || h < -3.0f) return -1e9f; // tops reach 12 m: a lower cap cut crowns flat with a density jump (#242)
    const float elev = surface - radius;
    if (elev < 4.0f) return -1e9f;                    // sea, beaches, shallows
    float best = -1e9f;
    // Outcrops.
    const float mask = Smoothstep(0.5f, 0.75f, rockMask.fractal(2, p.x, p.y, p.z) + 0.2f * Smoothstep(150.0f, 600.0f, elev));
    const Vector3 dir = { p.x / d, p.y / d, p.z / d };
    const Vector3 s = Vector3Scale(dir, radius);
    if (mask > 0.0f) {
        // Tors: the footprint is noise at the sea-level point, the same all the way up a column, so
        // the sides are vertical cliffs; each tor's top height varies, its top flares a little
        // (an overhang lip) and rough strata break the lower walls.
        const float n = rocks.fractal(2, s.x, s.y, s.z);
        const float top = (3.0f + 9.0f * mask) * (0.6f + 0.4f * rocks.noise(s.x * 0.01f, s.y * 0.01f, s.z * 0.01f));
        const float f = std::clamp(h / std::max(top, 0.5f), 0.0f, 1.0f);
        const float thr = 0.3f - 0.06f * f * f + 0.04f * WaveSin(h * 2.1f + n * 9.0f) * (1.0f - Smoothstep(0.35f, 0.7f, f));  // flared top; strata on the walls only (on the crown they made ridges)
        const float side = (n - thr) * 14.0f;                   // ~metres in from the wall
        float m = std::min(side, top - h);
        if (m > -4.0f) m = std::min(m, rockClearance(dir)); // (#5829) a tor stops at a footprint's edge
        best = std::max(best, m * w);
    }
    // Boulders.
    const float reach = kBoulderMax * 1.3f;
    const int x0 = (int)floorf((s.x - reach) / kBoulderCell), x1 = (int)floorf((s.x + reach) / kBoulderCell);
    const int y0 = (int)floorf((s.y - reach) / kBoulderCell), y1 = (int)floorf((s.y + reach) / kBoulderCell);
    const int z0 = (int)floorf((s.z - reach) / kBoulderCell), z1 = (int)floorf((s.z + reach) / kBoulderCell);
    for (int cz = z0; cz <= z1; ++cz)
        for (int cy = y0; cy <= y1; ++cy)
            for (int cx = x0; cx <= x1; ++cx) {
                struct Entry { int x, y, z; uint64_t ver; Boulder b; };
                thread_local Entry cache[1024];
                Entry& e = cache[PondHash(cx, cy, cz, 91u) & 1023u];
                const uint64_t ver = cacheVer();
                if (!(e.ver == ver && e.x == cx && e.y == cy && e.z == cz)) {
                    Boulder b{ false, { 0, 0, 0 }, 0, 0 };
                    uint32_t hh = PondHash(cx, cy, cz, (uint32_t)(radius * 3.0f) ^ 0xb01du);
                    if (PondUnit(hh) < 0.16f) {
                        const Vector3 c = { (cx + PondUnit(hh)) * kBoulderCell, (cy + PondUnit(hh)) * kBoulderCell, (cz + PondUnit(hh)) * kBoulderCell };
                        const float len = Vector3Length(c);
                        if (len > 1.0f) {
                            b.dir = Vector3Scale(c, 1.0f / len);
                            const Vector3 q = Vector3Scale(b.dir, radius);
                            if ((int)floorf(q.x / kBoulderCell) == cx && (int)floorf(q.y / kBoulderCell) == cy && (int)floorf(q.z / kBoulderCell) == cz) {
                                const float u = PondUnit(hh);
                                b.r = 1.2f + (kBoulderMax - 1.2f) * u * u;  // mostly small
                                b.lift = b.r * (0.1f + 0.3f * PondUnit(hh));
                                b.exists = true;
                            }
                        }
                    }
                    e = { cx, cy, cz, ver, b };
                }
                const Boulder& b = e.b;
                if (!b.exists) continue;
                const float horiz = Vector3Distance(dir, b.dir) * radius;
                if (horiz > b.r * 1.3f) continue;
                if (rockClearance(b.dir) < b.r * 1.3f) continue; // (#5829) a boulder that reaches a footprint is left out whole
                const float vert = (h - b.lift) / 0.75f;      // a little squat
                const float lump = 0.25f * b.r * rocks.fractal(2, p.x * 1.7f, p.y * 1.7f, p.z * 1.7f);
                best = std::max(best, (b.r + lump - sqrtf(horiz * horiz + vert * vert)) * w);
            }
    return best;
}

bool PlanetField::blockRocksCleared(Vector3 origin, float stride, int S, float fp, const std::vector<float>& heights) const {
    if (!clearHook || moon || fp >= 8.0f || heights.empty()) return false; // no rock at footprint 8 m and up
    const float half = 0.5f * stride * (float)(S - 1), span = half * 1.7321f;
    const Vector3 c = Vector3AddValue(origin, half);
    const float d = Vector3Length(c);
    if (d < 1.0f) return false;
    const auto [lo, hi] = std::minmax_element(heights.begin(), heights.end());
    if (d + span < radius + *lo - 3.0f || d - span > radius + *hi + 14.0f) return false; // rockFeature's height band
    const float reach = span + 2.0f * kBoulderMax * 1.3f; // a left-out boulder reaches this far past a footprint
    return rockClearance(Vector3Scale(c, 1.0f / d), reach) < reach;
}

// (#4835) Four stone size classes; cell ownership as the boulders; superellipsoid from multiplications only; no Newton drop.
float PlanetField::stoneField(Vector3 p, float d, float surface, float fp) const {
    if (moon || d < 1e-3f) return -1e9f;
    const float w = std::clamp(2.0f - fp / 4.0f, 0.0f, 1.0f);
    const float h = d - surface;                      // metres above the height-map ground
    if (w <= 0.0f || h > 6.0f || h < -3.0f) return -1e9f;
    const float elev = surface - radius;
    if (elev < 4.0f) return -1e9f;                    // sea, beaches, shallows
    float best = -1e9f;
    const Vector3 dir = { p.x / d, p.y / d, p.z / d };
    const Vector3 s = Vector3Scale(dir, radius);
    for (int cls = 0; cls < 4; ++cls) {
        const float cell = kStoneCell[cls], reach = kStoneRMax[cls] * 1.3f;
        const int x0 = (int)floorf((s.x - reach) / cell), x1 = (int)floorf((s.x + reach) / cell);
        const int y0 = (int)floorf((s.y - reach) / cell), y1 = (int)floorf((s.y + reach) / cell);
        const int z0 = (int)floorf((s.z - reach) / cell), z1 = (int)floorf((s.z + reach) / cell);
        for (int cz = z0; cz <= z1; ++cz)
            for (int cy = y0; cy <= y1; ++cy)
                for (int cx = x0; cx <= x1; ++cx) {
                    uint32_t hh = PondHash(cx, cy, cz, (uint32_t)(radius * 3.0f) ^ kStoneSeed[cls]);
                    if (PondUnit(hh) >= kStoneOcc[cls]) continue;
                    const Vector3 c = { (cx + PondUnit(hh)) * cell, (cy + PondUnit(hh)) * cell, (cz + PondUnit(hh)) * cell };
                    const float len = Vector3Length(c); if (len < 1.0f) continue;
                    const Vector3 bdir = Vector3Scale(c, 1.0f / len);
                    const Vector3 q = Vector3Scale(bdir, radius);
                    if ((int)floorf(q.x / cell) != cx || (int)floorf(q.y / cell) != cy || (int)floorf(q.z / cell) != cz) continue;
                    const float u = PondUnit(hh);
                    const float r = kStoneRMin[cls] + (kStoneRMax[cls] - kStoneRMin[cls]) * u * u;
                    const float lift = r * (0.1f + 0.3f * PondUnit(hh));   // h-space anchor as 1422; no Newton drop
                    const float horiz = Vector3Distance(dir, bdir) * radius;
                    if (horiz > r * 1.3f) continue;
                    if (rockClearance(bdir) < r * 1.3f) continue; // (#5829)
                    const float a = horiz / r, b = (h - lift) / (0.8f * r);
                    const float a2 = a * a, b2 = b * b;
                    best = std::max(best, (1.0f - a2 * a2 - b2 * b2) * r * w);   // a^4 + b^4; never powf/expf
                }
    }
    return best;
}

// 3D terrain (plan item 6): a band of full 3D noise from 16 m under the height map to 26 m over it.
// Where a regional mask (~1.6 km patches, more of it the higher the land) makes the land rugged,
// smooth noise stretched upward (features ~2.5x taller than wide: cliff faces), edged with its ridged
// form, and domain-warped
// (crests lean: overhangs, undercuts) raises ridges and carves alcoves, up to 12 m either way.
// The beaches and the low land by the sea stay smooth. Coarse levels of detail keep its low octaves,
// so far silhouettes match near ones. Returns metres added to the surface here (+ solid, - carved).
// How dramatic the 3D terrain is here (Plan 5 C), 0..1, from a cheap one-octave climate (the 3D term runs per
// density sample) blended smoothly so biome borders don't step: badlands and the high mountains most, taiga and
// jungle (karst) a fair amount, forests some, savanna and deserts a little, meadows and swamps not at all (the
// flat building land).
float PlanetField::ruggedness(Vector3 dir, float elev) const {
    const float x = dir.x * radius, y = dir.y * radius, z = dir.z * radius;
    const float t = 30.0f - 44.0f * (fabsf(dir.y) * sqrtf(fabsf(dir.y))) - 6.5f * std::max(elev, 0.0f) / 1000.0f + 7.0f * tempNoise.fractal(1, x, y, z);
    const float m = std::clamp(0.5f + 0.85f * moistNoise.fractal(1, x, y, z) + 0.08f * (1.0f - Smoothstep(10.0f, 150.0f, elev)), 0.0f, 1.0f);
    const float hot = Smoothstep(16.0f, 20.0f, t), cold = 1.0f - Smoothstep(5.0f, 9.0f, t), temperate = (1.0f - hot) * (1.0f - cold);
    float f = 0.35f;  // forests and other temperate land: some
    f += (0.15f - f) * hot * Smoothstep(0.26f, 0.2f, m);                                        // desert
    f += (1.0f - f) * hot * Smoothstep(0.18f, 0.25f, m) * (1.0f - Smoothstep(0.38f, 0.45f, m)); // badlands
    f += (0.25f - f) * hot * Smoothstep(0.38f, 0.45f, m) * (1.0f - Smoothstep(0.55f, 0.62f, m)); // savanna
    f += (0.55f - f) * hot * Smoothstep(0.55f, 0.62f, m);                                        // jungle
    f += (0.0f - f) * temperate * Smoothstep(0.37f, 0.29f, m);                                   // meadow
    f += (0.6f - f) * cold * Smoothstep(0.25f, 0.35f, m);                                        // taiga
    f += (0.0f - f) * Smoothstep(0.68f, 0.78f, m) * (1.0f - Smoothstep(60.0f, 110.0f, elev));    // swamp
    f += (0.9f - f) * Smoothstep(600.0f, 850.0f, elev);                                          // alpine
    return std::clamp(f, 0.0f, 1.0f);
}

// The column part of the 3D band (Plan 5 C): where and how strongly, from the surface point of a column -
// regional rugged patches, wider and stronger in dramatic biomes, none in meadows and swamps. Depends only on
// the column, so blocks compute it once per height-grid node (baseDensityBlock) instead of per sample.
PlanetField::Column3D PlanetField::terrain3DColumn(Vector3 dir, float elev) const {
    Column3D c;
    if (moon || elev < 6.0f || !gTerrain3D) return c;
    const Vector3 s = Vector3Scale(dir, radius + elev);
    const float rn = rugged.fractal(2, s.x, s.y, s.z);
    if (rn < -0.25f) return c;
    const float f = ruggedness(dir, elev);
    c.mask = Smoothstep(-0.25f * f, 0.4f - 0.15f * f, rn) * Smoothstep(6.0f, 60.0f, elev) * Smoothstep(0.0f, 0.2f, f);
    c.f = f;
    return c;
}

// (#971, user 2026-11-19) Wet lowlands keep their cave roofs: in swamps (the climate's swamp rule, smoothed: moist > ~0.74
// under ~90 m) and on rivers' floodplains (within ~120 m of a real river's edge, under ~8 m over its level) a tunnel just
// under the ground stays closed instead of collapsing into a trench (#549). RAYLIBGAME_WET_CAVE_ROOF=0: off.
float PlanetField::riverChannel(Vector3 dir) const {
    const RiverNetwork* net = rivers();
    if (!net) return 0.0f;
    // (#5655) The S0 test spot's ground is prepared: no crags, boulders or stones in its box.
    const float spot = s0terrain::Enabled() && fieldSeed == s0terrain::kFieldSeed ? s0terrain::Prepared(dir, radius) : 0.0f;
    const RiverNetwork::Hit rh = net->nearest(dir, 60.0f);
    if (!rh.found) return spot;
    return std::max(spot, 1.0f - Smoothstep(rh.halfWidth + 3.0f, rh.halfWidth + 15.0f, rh.dist));
}

float PlanetField::caveWetColumn(Vector3 dir, float elev) const {
    static const bool on = !(getenv("RAYLIBGAME_WET_CAVE_ROOF") && getenv("RAYLIBGAME_WET_CAVE_ROOF")[0] == '0');
    if (!on || moon || elev <= 0.0f) return 0.0f;
    const Climate cl = climateAt(dir, elev);
    const float swamp = Smoothstep(0.70f, 0.78f, cl.moist) * (1.0f - Smoothstep(75.0f, 95.0f, elev));
    float flood = 0.0f;
    if (const RiverNetwork* net = rivers()) {
        const RiverNetwork::Hit rh = net->nearest(dir, 160.0f);
        if (rh.found) {
            const float edge = std::max(0.0f, rh.dist - rh.halfWidth), over = elev - rh.level;
            flood = (1.0f - Smoothstep(60.0f, 120.0f, edge)) * (1.0f - Smoothstep(4.0f, 8.0f, over));
        }
    }
    return std::max(swamp, flood);
}

float PlanetField::terrain3D(Vector3 p, float d, float surface, float fp, const Column3D* col) const {
    if (moon || d < 1e-3f) return 0.0f;
    const float h = d - surface;
    if (h < -kBand3DBelow || h > kBand3DAbove) return 0.0f;
    const Vector3 dir = { p.x / d, p.y / d, p.z / d };
    const Column3D c = col ? *col : terrain3DColumn(dir, surface - radius);
    if (c.mask <= 0.0f) return 0.0f;
    const float amp = 16.0f * (0.5f + 1.5f * c.f), top = 20.0f + 26.0f * c.f; // up to ~32 m of rise, shelves up to ~46 m
    Vector3 q = Vector3Subtract(p, Vector3Scale(dir, h * 0.6f)); // vertical stretch
    const float w = 9.0f * warp3.fractalLimited(2, fp, q.x, q.y, q.z);
    q = { q.x + w, q.y - 0.7f * w, q.z + 0.4f * w };
    const float n = cliffs.fractalLimited(3, fp, q.x, q.y, q.z);
    // Smooth warped noise gives the body (overhangs as thick as they are wide); a little of its ridged
    // form sharpens the rock edges. (All-ridged made paper-thin shelves high up.)
    const float shape = n + 0.3f * (1.0f - 2.0f * fabsf(n)) + 0.15f;
    const float fade = (1.0f - Smoothstep(3.0f, top, h)) * Smoothstep(-16.0f, -8.0f, h); // shelves up the band, not floating sheets
    // Raised more than carved: hills and cliffs rise, alcoves are their undercuts (deep carving read as
    // pits in the plains), so dips stop at 3 m.
    return std::max(amp * c.mask * shape * fade, -3.0f);
}

// Floating islands (Plan 5 C, user: big enough for a small/medium factory): one in ~8% of the 4 km cells on
// the sea-level sphere, kept inside its cell. 100-250 m across with a lobed outline; a grassy top with hills
// (~50 m features, up to ~14 m high) terraced into small cliffs in places; a stone underside 40-80 m deep,
// lumpy and tapering; hung 30-60 m above the ground (land below 700 m) or the sea. Trees grow on the tops
// (trees.cpp asks islandTopAt). The ground height under each island is cached per thread.
namespace {
    constexpr float kIslandCell = 4000.0f;
    struct IslandInfo { Vector3 dir; float waist, r, depth; bool ok; };
}
static bool IslandInCell(const PlanetField& pf, int cx, int cy, int cz, IslandInfo& out) {
    uint32_t h = (uint32_t)cx * 73856093u ^ (uint32_t)cy * 19349663u ^ (uint32_t)cz * 83492791u ^ (pf.oreSeed + 0x15a7du) * 2654435761u;
    h ^= h >> 15; h *= 2246822519u; h ^= h >> 13;
    if ((h & 1023) > 82) return false;
    // A direct-mapped cache of plain data: nothing to destroy when a worker thread ends (#485: a thread_local
    // unordered_map here crashed in its destructor at thread exit under MinGW).
    struct Slot { int64_t key; IslandInfo info; };
    constexpr int kSlots = 4096;
    thread_local Slot cache[kSlots];
    thread_local uint64_t cacheOwner = 0;
    if (const uint64_t ver = pf.cacheVer(); cacheOwner != ver) { for (Slot& s : cache) s.key = -1; cacheOwner = ver; } // one field's cells (#180: the seed was XORed into the cell bits; #5842)
    const int64_t key = ((int64_t)(cx + 32768) << 32) | ((int64_t)(uint16_t)(cy + 32768) << 16) | (int64_t)(uint16_t)(cz + 32768);
    Slot& slot = cache[(uint32_t)((uint64_t)key * 0x9e3779b97f4a7c15ull >> 52) & (kSlots - 1)];
    if (slot.key != key) {
        IslandInfo is{};
        auto u = [&](int shift) { return ((h >> shift) & 255) / 255.0f; };
        const Vector3 c = { (cx + 0.15f + 0.7f * u(10)) * kIslandCell, (cy + 0.15f + 0.7f * u(18)) * kIslandCell, (cz + 0.15f + 0.7f * u(24)) * kIslandCell };
        is.dir = Vector3Normalize(c);
        const Vector3 own = Vector3Scale(is.dir, pf.radius);
        is.ok = (int)floorf(own.x / kIslandCell) == cx && (int)floorf(own.y / kIslandCell) == cy && (int)floorf(own.z / kIslandCell) == cz;
        const float e = is.ok ? pf.elevation(is.dir, 64.0f) : 0.0f;
        is.ok = is.ok && e < 700.0f && fabsf(is.dir.y) < 0.85f;
        is.r = 50.0f + 75.0f * u(5);                          // 100-250 m across
        is.depth = 40.0f + 40.0f * u(2);                       // stone underside 40-80 m deep
        is.waist = pf.radius + std::max(e, 0.0f) + is.depth + 30.0f + 30.0f * u(14); // its lowest point 30-60 m up
        slot.key = key; slot.info = is;
    }
    out = slot.info;
    return out.ok;
}

// The top surface over an island point (metres above the waist), q = 0 centre .. 1 rim, p for the noise.
static float IslandTop(const PlanetField& pf, Vector3 p, float q) {
    const float hills = pf.detail.fractal(2, p.x * 1.4f, p.y * 1.4f, p.z * 1.4f);         // ~50 m hills
    float t = 4.0f + 10.0f * std::max(hills, -0.2f) * (1.0f - q * q);                     // fall away toward the rim
    const float step = 5.0f, terr = t / step, fr = terr - floorf(terr);
    const float terraced = (floorf(terr) + Smoothstep(0.65f, 0.9f, fr)) * step;          // small cliffs
    const float cliffMask = Smoothstep(0.0f, 0.3f, pf.rugged.fractal(1, p.x * 8.0f, p.y * 8.0f, p.z * 8.0f));
    t += (terraced - t) * cliffMask;
    return t + 2.0f * (1.0f - q);                                                         // a dome overall
}

float PlanetField::floatingIsland(Vector3 p, float d) const {
    const Vector3 s = Vector3Scale(p, radius / d);
    IslandInfo is;
    if (!IslandInCell(*this, (int)floorf(s.x / kIslandCell), (int)floorf(s.y / kIslandCell), (int)floorf(s.z / kIslandCell), is)) return -1e9f;
    const float along = Vector3DotProduct(p, is.dir) - is.waist;           // up from the island's waist
    if (along > 30.0f || along < -is.depth - 6.0f) return -1e9f;
    const float lateral = Vector3Length(Vector3Subtract(p, Vector3Scale(is.dir, Vector3DotProduct(p, is.dir))));
    if (lateral > is.r * 1.5f) return -1e9f;
    // Irregular: a lobed outline (~100 m and ~30 m lobes), a lumpy underside of uneven depth.
    const float wobble = 0.35f * detail.fractal(2, p.x * 0.8f, p.y * 0.8f, p.z * 0.8f) + 0.1f * detail.fractal(2, p.x * 2.5f, p.y * 2.5f, p.z * 2.5f);
    const float lump = detail.fractal(2, p.x * 2.0f + 31.0f, p.y * 2.0f, p.z * 2.0f);
    const float rr = is.r * (1.0f + wobble), q = std::clamp(lateral / rr, 0.0f, 1.0f);
    const float top = IslandTop(*this, p, q);
    const float bottom = -is.depth * (0.75f + 0.25f * lump) * ((1.0f - q) * sqrtf(sqrtf(1.0f - q))) - 2.0f;
    return std::min({ top - along, along - bottom, rr - lateral });
}

bool PlanetField::islandTopAt(Vector3 dir, float& topRadius) const {
    if (moon) return false;
    const Vector3 s = Vector3Scale(dir, radius);
    IslandInfo is;
    if (!IslandInCell(*this, (int)floorf(s.x / kIslandCell), (int)floorf(s.y / kIslandCell), (int)floorf(s.z / kIslandCell), is)) return false;
    const Vector3 p = Vector3Scale(dir, is.waist);
    const float lateral = Vector3Length(Vector3Subtract(p, Vector3Scale(is.dir, Vector3DotProduct(p, is.dir))));
    const float wobble = 0.35f * detail.fractal(2, p.x * 0.8f, p.y * 0.8f, p.z * 0.8f) + 0.1f * detail.fractal(2, p.x * 2.5f, p.y * 2.5f, p.z * 2.5f);
    const float q = lateral / (is.r * (1.0f + wobble));
    if (q > 0.92f) return false;
    topRadius = is.waist + IslandTop(*this, p, q);
    return true;
}

// Floating islands within range of a direction (tests, maps): their centres (body-local, at the waist).
int PlanetField::floatingIslandsNear(Vector3 dir, float range, std::vector<Vector3>& out) const {
    out.clear();
    if (moon) return 0;
    const Vector3 s = Vector3Scale(Vector3Normalize(dir), radius);
    const int R = (int)ceilf(range / kIslandCell) + 1;
    const int cx0 = (int)floorf(s.x / kIslandCell), cy0 = (int)floorf(s.y / kIslandCell), cz0 = (int)floorf(s.z / kIslandCell);
    for (int dz = -R; dz <= R; ++dz)
        for (int dy = -R; dy <= R; ++dy)
            for (int dx = -R; dx <= R; ++dx) {
                IslandInfo is;
                if (!IslandInCell(*this, cx0 + dx, cy0 + dy, cz0 + dz, is)) continue;
                if (Vector3Distance(Vector3Scale(is.dir, radius), s) <= range) out.push_back(Vector3Scale(is.dir, is.waist));
            }
    return (int)out.size();
}

// ---- (#615 step 2) The cave graph ----
// Passages are capsule chains generated per 256 m cell of the sea-level projection (as floating islands, in 3D cells of
// the projected point), from the field's seed only: the GPU never repeats the random choices, it gets the segments.
bool PlanetField::CavesGraph() {
    static const bool on = !(getenv("RAYLIBGAME_CAVES") && getenv("RAYLIBGAME_CAVES")[0] == '0'); // on by default since step 3 (#1022)
    return on;
}
namespace {
constexpr float kCaveCell = 256.0f;
constexpr int kCaveCellReach = 3;      // a passage and its branches run at most ~700 m: cells within 3 of a point can reach it
constexpr float kCavernShare = 0.006f;  // (#1465) the share of deep (100 m+) main-passage vertices with a large cavern (GUESS)
constexpr float kSheetShare = 0.03f;    // (#1465) the share of main-passage vertices 30-120 m down (in layered rock) with a sheet cave (GUESS)
constexpr float kFissureShare = 0.6f;   // (#1076) the share of cells on a fault line that start a fissure (GUESS)
struct CaveSeg { Vector3 a, b, up; float ra, rb, flat; int kind = 0; bool link = false; bool reach = false; int walk = -1; }; // kind: 0 passage, 1 mouth (rougher, rubble floor), 2 rubble apron (solid); link: a connector between bands (#2070 step 4, CPU only)
struct CaveMouth { Vector3 at, out; int kind = 0; float radius = 0.0f, depth = 0.0f; }; // radius, depth: shafts (kind 1, #1067) // (#615 step 3) an entrance: its axis point at the face, outward; kind 0 hillside, 1 karst sink (#1052: at the doline floor, out = up), 2 resurgence; 3 a chamber's centre (#1058: not an entrance)
// (#1474) A crystal cave: a chamber in the crystal region (underground.h). a, b: the chamber segment's ends; r, flat: its
// radius and height ratio; up: the local vertical. spikes: its giant crystals (also solid segments in segs), a, b, radius.
struct CrystalSpike { Vector3 a, b; float r; };
struct CrystalCave { Vector3 a, b, up; float r = 0.0f, flat = 1.0f; std::vector<CrystalSpike> spikes; };
// (#2070 step 4) A connector: a walkable passage from a vertex of the band above (top) down to one of its own band (bottom);
// its segments are segs[first, first + count).
struct CaveLink { Vector3 top, bottom; int first = 0, count = 0; bool spiral = false; };
// (#1471) An ice formation of a frozen passage (an icicle or an ice column; also a solid segment in segs): from its root
// in the rock over the roof (a, radius ra) to its tip (b, radius rb).
struct IceForm { Vector3 a, b; float ra, rb; };
struct CaveCellData { std::vector<CaveSeg> segs; std::vector<CaveMouth> mouths; std::vector<CrystalCave> crystals; std::vector<CaveLink> links; std::vector<IceForm> ice; };
// (#1055) A cell depends on more than (seed, cell): on the field's land (its gen params: caveEpoch, renewed by setGenParams /
// setSandbox and unique per field) and on whether the erosion bake was visible when it was built. Both are in the key
// (equality only: the hash and so the cell's random numbers stay (seed, cell)), so a read before the bake is attached, or
// an earlier world with the same seed in this process, can no longer leave cells that later reads reuse.
// (#2070 step 2) Depth bands: each band's cells are their own graph, keyed by the band and laid out on their own sphere
// (the cell of a point is the cell of its projection onto kCaveBandSphere[band] m under the sea-level radius). Band 0 is
// today's graph on the sea-level sphere (its key hashes as before, so its random numbers and caves don't move); 1 is the
// middle band (kDepth.middle-deep), 2 the deep band (kDepth.deep to the mantle). A box gathers bands 1 and 2 only where its
// depth range comes within kCaveBandReach of them (CaveBandMask), so the shallow gather stays as it was.
// RAYLIBGAME_CAVE_BANDS=0: band 0 only (A/B).
constexpr int kCaveBands = 3;
constexpr float kCaveBandSphere[kCaveBands] = { 0.0f, 375.0f, 700.0f }; // m under the sea-level radius (band middles, GUESS)
constexpr float kCaveBandReach = 200.0f; // m: a band's segments' reach (radius, swell, wander) + the ground's relief across a box (GUESS)
struct CaveCellKey { unsigned seed; int x, y, z; uint32_t epoch = 0; bool baked = false; int band = 0;
    bool operator==(const CaveCellKey& o) const { return seed == o.seed && x == o.x && y == o.y && z == o.z && epoch == o.epoch && baked == o.baked && band == o.band; } };
struct CaveCellHash { size_t operator()(const CaveCellKey& k) const { return ((size_t)k.seed * 2654435761u) ^ ((size_t)k.x * 73856093u) ^ ((size_t)k.y * 19349663u) ^ ((size_t)k.z * 83492791u) ^ ((size_t)k.band * 0x632BE5ABu); } };
struct CaveCache {
    struct Shard { std::mutex m; std::unordered_map<CaveCellKey, std::shared_ptr<const CaveCellData>, CaveCellHash> map; };
    Shard shards[32];
};
CaveCache& Caves() { static CaveCache c; return c; }
// The cave field's own per-point list (single samples: collision, tests); blocks set theirs (sampleBlock).
thread_local const std::vector<float>* tlCaveSegs = nullptr;
struct CaveSegScope {
    const std::vector<float>* prev;
    explicit CaveSegScope(const std::vector<float>* s) : prev(tlCaveSegs) { tlCaveSegs = s; }
    ~CaveSegScope() { tlCaveSegs = prev; }
};
} // namespace

// One cell's passages: background tunnels (step 2), 0-2 per land cell, each a gently turning random walk of 6-16 segments
// 15-30 m long, 30-150 m deep and never shallower than 25 m + its radius (so they never reach the surface), the radius
// wandering between 2 and 8 m, flattened along the local vertical (height = flat x width).
// (#1058) RAYLIBGAME_CAVE_CHAMBERS=0: no chambers (cost A/B; a skipped chamber draws no numbers, so the passages walked after
// it in that cell come out differently: compare volumes and costs, not hashes).
static bool CaveChambersOn() { static const bool on = !(getenv("RAYLIBGAME_CAVE_CHAMBERS") && getenv("RAYLIBGAME_CAVE_CHAMBERS")[0] == '0'); return on; }
static bool CaveBandsOn() { static const bool on = !(getenv("RAYLIBGAME_CAVE_BANDS") && getenv("RAYLIBGAME_CAVE_BANDS")[0] == '0'); return on; }
static bool CaveConnectOn() { static const bool on = !(getenv("RAYLIBGAME_CAVE_CONNECT") && getenv("RAYLIBGAME_CAVE_CONNECT")[0] == '0'); return on; }
// (#2070 step 4) Connectors between the bands (GUESSES): one tried per middle or deep cell at this share; it starts at the
// deepest wide vertex of the band above within kLinkTopReach of the try and ends at the nearest wide vertex of its own band
// within kLinkBottomReach; it falls at most kLinkSlope (tan 30 degrees: under the 35 the issue allows, so the walls' wander
// keeps it walkable), coiling into a spiral ramp where the straight run is too short for that.
constexpr float kLinkShare = 0.6f, kLinkTopReach = 150.0f, kLinkBottomReach = 300.0f, kLinkSlope = 0.57735f, kLinkMinR = 2.5f;
// (#2070) A connector's path must miss the rooms on its way (a chamber's or cavern's boulders and columns plug it): up to
// kLinkTries bottoms are tried in turn. kDeepDrift: the deep band's walks fall this share of each segment's length (about
// 17 degrees; with the wander's +-0.2 at most 0.5, under the walkable 0.7). GUESSES.
constexpr int kLinkTries = 6;
constexpr float kDeepDrift = 0.3f;
// (#2070) The last descent, from where a way in from the ground lands in the deep band to the bottom of the caves: its end
// kLinkSumpRun m along the ground from the landing; none where the landing is within kLinkSumpMinFall m of the bottom. GUESSES.
constexpr float kLinkSumpRun = 60.0f, kLinkSumpMinFall = 15.0f;
// (#2070 step 6) A karst sink's descent toward the middle band: rise over run (27 degrees, under the connectors' 30) and its
// radius (wide enough to be a connector's top). GUESS.
constexpr float kStubSlope = 0.5f, kStubR = 3.0f;
// (#2070 step 3) A band's network: the walk's radii (main passages, side passages), segment length, side-passage share and
// size, the share of main vertices with a chamber or a cavern, and the starts per cell, its first radius and its length.
// Band 0's values are the walk's as tuned before the bands (its numbers and caves stay as they were); the middle and deep
// values are GUESSES: wider, longer passages deeper down, chambers in the middle band, the large caverns (#1553) deep.
struct CaveBandWalk {
    float rmin[2], rmax[2], seg0, segSpan, branch, branchR0, branchRSpan, chamber, cavern;
    float starts, r0, rSpan; int n0, nSpan;
};
constexpr CaveBandWalk kCaveBandWalk[kCaveBands] = {
    { { 2.0f, 1.2f }, { 8.0f, 4.0f }, 15.0f, 15.0f, 0.35f, 1.5f, 2.5f, 0.02f, kCavernShare, 4.0f, 2.0f, 6.0f, 6, 11 },
    { { 3.0f, 1.5f }, { 10.0f, 5.0f }, 20.0f, 20.0f, 0.30f, 2.0f, 3.0f, 0.02f, 0.0f, 3.0f, 3.0f, 6.0f, 8, 8 },
    { { 4.0f, 2.0f }, { 12.0f, 6.0f }, 20.0f, 20.0f, 0.20f, 2.5f, 3.5f, 0.0f, kCavernShare, 2.0f, 4.0f, 8.0f, 6, 9 },
};
// (Chambers and caverns at band 0's shares, GUESS: a deep cavern 0.6% of deep main vertices is still a few within a km,
// about the 2 seed 42 had near the start; #1553 wants them rare.)
// (A walk's worst straight reach, main plus a last side passage, stays about band 0's ~750 m: inside the gather's
// kCaveCellReach cells from its start cell.)
static std::shared_ptr<const CaveCellData> CaveCell(const PlanetField& f, unsigned seed, int cx, int cy, int cz, int band = 0) {
    const CaveCellKey key{ seed, cx, cy, cz, f.caveEpoch, f.caveBaked(), band };
    CaveCache::Shard& sh = Caves().shards[CaveCellHash{}(key) % 32];
    {
        std::lock_guard<std::mutex> lock(sh.m);
        if (auto it = sh.map.find(key); it != sh.map.end()) return it->second;
    }
    auto data = std::make_shared<CaveCellData>();
    std::vector<CaveSeg>* segs = &data->segs;
    std::mt19937 rng((unsigned)(CaveCellHash{}(key) ^ 0x9E3779B9u));
    std::uniform_real_distribution<float> U(0.0f, 1.0f);
    const float R = f.radius;
    const float Rs = R - kCaveBandSphere[band]; // (#2070) the sphere this band's cells lie on
    const CaveBandWalk& bw = kCaveBandWalk[band];
    // (#2070) A passage's depth range in its band: band 0 from passageMin + its radius x passagePerRadius down to passageMax;
    // the middle band from its top (with the same roof) to its bottom less the radius; the deep band down to the mantle's
    // clearance less the radius (e: the ground's elevation over the point).
    auto depthLo = [&](float rad) {
        return band == 0 ? kDepth.passageMin + kDepth.passagePerRadius * rad : (band == 1 ? kDepth.middle : kDepth.deep) + kDepth.passagePerRadius * rad;
    };
    auto depthHi = [&](float rad, float e) {
        return band == 0 ? kDepth.passageMax : band == 1 ? kDepth.deep - rad : R + e - f.mantleRadius - kDepth.mantleClearance - rad;
    };
    // A passage: a gently turning random walk of segments 15-30 m long, kept 25 m + its radius deep (never at the surface),
    // the radius wandering in [rmin, 8] m. Main passages branch (25% of their vertices) into shorter, narrower side passages,
    // so the tunnels form networks (#615, #999: spaghetti and noodle caves). Branches at 35% of main vertices.
    auto minDepth = [](float rad) { return kDepth.passageMin + kDepth.passagePerRadius * rad; };
    // (#1058, Plan 10 step 5) A chamber at a deep passage vertex c (depth m under the ground; 2% of deep background vertices,
    // 10% of karst ones): an ellipsoid flattened
    // along the local vertical (half-width 15-45 m, mostly the smaller, height x0.3-0.45: wide and low, its roof domed),
    // a level floor 0.4 r below its axis (kind 3), a breakdown floor of 3-8 sunk boulders (solid, r 2-6 m) and 0-2
    // columns floor to roof (solid, r 1.5-4 m). Skipped where its dome would come within 10 m of the surface.
    auto chamber = [&](Vector3 c, Vector3 head, float depth, std::mt19937& g) {
        std::uniform_real_distribution<float> Ug(0.0f, 1.0f);
        const float u0 = Ug(g), u1 = Ug(g), u2 = Ug(g), u3 = Ug(g);
        const float r = 15.0f + 30.0f * u0 * u0, flat = 0.3f + 0.15f * u1;
        if (depth - r * flat * 2.3f < kDepth.roomRoofClear) return;
        const Vector3 up = Vector3Normalize(c);
        const Vector3 hd = Vector3Normalize(Vector3Subtract(head, Vector3Scale(up, Vector3DotProduct(head, up))));
        const Vector3 sd = Vector3CrossProduct(up, hd);
        auto add = [&](Vector3 a, Vector3 b, float ra, float rb, float fl, int kind) {
            CaveSeg sg; sg.a = a; sg.b = b; sg.ra = ra; sg.rb = rb; sg.flat = fl; sg.up = up; sg.kind = kind; segs->push_back(sg);
        };
        const Vector3 chA = Vector3Subtract(c, Vector3Scale(hd, 0.2f * r)), chB = Vector3Add(c, Vector3Scale(hd, 0.2f * r));
        add(chA, chB, r, r, flat, 3);
        data->mouths.push_back({ c, up, 3 });                          // (for tests: --test-caves RAYLIBGAME_CAVES_CHAMBER=1)
        const float floorH = -0.4f * r * flat;
        auto onFloor = [&](float dist, float ang, float h) {
            return Vector3Add(c, Vector3Add(Vector3Add(Vector3Scale(hd, dist * det::Cosf(ang)), Vector3Scale(sd, dist * det::Sinf(ang))), Vector3Scale(up, h)));
        };
        static const bool solidsTest = !(getenv("RAYLIBGAME_CAVE_CHAMBER_SOLIDS") && getenv("RAYLIBGAME_CAVE_CHAMBER_SOLIDS")[0] == '0'); // (#1116 isolation)
        const int boulders = 3 + (int)(6.0f * u2);
        for (int i = 0; i < boulders; ++i) {
            const float ang = 2.0f * PI * Ug(g), dist = 0.75f * r * sqrtf(Ug(g)), br = 2.0f + 4.0f * Ug(g);
            const Vector3 bc = onFloor(dist, ang, floorH - 0.35f * br);
            if (solidsTest) add(Vector3Subtract(bc, Vector3Scale(sd, 0.3f)), Vector3Add(bc, Vector3Scale(sd, 0.3f)), br, br, 0.6f, 2);
        }
        const int columns = (int)(3.0f * u3);
        for (int i = 0; i < columns; ++i) {
            const float ang = 2.0f * PI * Ug(g), dist = 0.6f * r * sqrtf(Ug(g)), cr = 1.5f + 2.5f * Ug(g);
            if (solidsTest) add(onFloor(dist, ang, floorH - 1.0f), onFloor(dist, ang, 1.4f * r * flat), cr, cr, 1.0f, 2);
        }
        // (#1474) A crystal cave: a chamber in the crystal region gets 8-16 giant crystals (solid segments, so the CPU and
        // the GPU carve them alike) growing from the walls, roof and floor toward the middle, each set 1 m into the rock so
        // nothing floats; the walls are lined with quartz and amethyst (oreKind). Its own numbers (a hash of the centre),
        // so the cell's walk and every other cave come out as before. RAYLIBGAME_CRYSTAL_CAVES=0: none (A/B).
        static const bool crystalsOn = !(getenv("RAYLIBGAME_CRYSTAL_CAVES") && getenv("RAYLIBGAME_CRYSTAL_CAVES")[0] == '0');
        if (!crystalsOn || Underground_RegionAt(f, c) != UndergroundRegion::Crystal) return;
        CrystalCave cc; cc.a = chA; cc.b = chB; cc.up = up; cc.r = r; cc.flat = flat;
        std::mt19937 gc(OreVeins_Hash((int)floorf(c.x), (int)floorf(c.y), (int)floorf(c.z), 0xc7157a1u));
        std::uniform_real_distribution<float> Uc(0.0f, 1.0f);
        const int spikes = 8 + (int)(9.0f * Uc(gc));
        for (int i = 0; i < spikes; ++i) {
            const float ang = 2.0f * PI * Uc(gc), el = asinf(2.0f * Uc(gc) - 1.0f); // a direction from the centre, uniform
            const float len = 4.0f + 8.0f * Uc(gc) * Uc(gc), sr = 0.4f + 0.8f * Uc(gc);        // m (GUESS)
            const float tx = Uc(gc) - 0.5f, ty = Uc(gc) - 0.5f;                                 // the tilt off the inward axis
            const Vector3 horiz = Vector3Add(Vector3Scale(hd, cosf(ang)), Vector3Scale(sd, sinf(ang)));
            Vector3 base, axis;
            const float h = sinf(el) * r * flat;
            if (h < floorH) { // on the floor: standing up, leaning a little
                base = onFloor(r * 0.85f * sqrtf(Uc(gc)), ang, floorH - 1.0f);
                axis = Vector3Normalize(Vector3Add(up, Vector3Add(Vector3Scale(hd, 0.8f * tx), Vector3Scale(sd, 0.8f * ty))));
            } else {          // on the wall or roof (1 m into the rock): toward the middle
                base = Vector3Add(c, Vector3Add(Vector3Scale(horiz, cosf(el) * (r + 1.0f)), Vector3Scale(up, h + (h > 0.0f ? 1.0f : 0.0f))));
                axis = Vector3Normalize(Vector3Add(Vector3Normalize(Vector3Subtract(c, base)), Vector3Add(Vector3Scale(hd, 0.6f * tx), Vector3Scale(sd, 0.6f * ty))));
            }
            const float reachIn = 0.6f * Vector3Distance(base, c); // never across the room
            const Vector3 tip = Vector3Add(base, Vector3Scale(axis, std::min(len + 1.0f, reachIn)));
            add(base, tip, sr, 0.2f * sr, 1.0f, 2); // tapering to a point (round capsules read as blobs)
            cc.spikes.push_back({ base, tip, sr });
        }
        data->crystals.push_back(std::move(cc));
    };
    // (#1465 cave variety) A large cavern at a rare deep main-passage vertex: the chamber's shape scaled up (half-width
    // 50-150 m, mostly the smaller; height x0.3-0.4), kind 4 (cavekinds.h: the chamber's rules, so the same walls and the
    // 4 m outcrop cap), a breakdown floor of 8-19 boulders (r 3-10 m) and 3-11 pillars floor to roof (r 3-8 m, solids that
    // hold to both, so nothing floats). Its own numbers: the decision is a hash of the cell and the vertex, and the shape
    // its own generator, so every passage and chamber elsewhere comes out as before. Only where its whole reach (2.6 r:
    // swell, outline, wander) stays inside the cells' gather reach (kCaveCellReach), and its dome 10 m+ under the ground.
    // RAYLIBGAME_CAVE_CAVERNS=0: none.
    static const bool cavernsOn = !(getenv("RAYLIBGAME_CAVE_CAVERNS") && getenv("RAYLIBGAME_CAVE_CAVERNS")[0] == '0');
    const uint32_t cellBits = (uint32_t)CaveCellHash{}(key);
    int vertexNo = 0;
    const Vector3 cellLo = { key.x * kCaveCell, key.y * kCaveCell, key.z * kCaveCell };
    auto cavern = [&](Vector3 c, Vector3 head, float depth, uint32_t bits) {
        std::mt19937 g(bits);
        std::uniform_real_distribution<float> Ug(0.0f, 1.0f);
        const float u0 = Ug(g), u1 = Ug(g);
        const float r = 50.0f + 100.0f * u0 * u0, flat = 0.3f + 0.1f * u1;
        if (depth - r * flat * 2.3f < kDepth.roomRoofClear) return;
        if (Vector3Length(c) - r * flat * 2.3f < f.mantleRadius + kDepth.mantleClearance) return; // (#2070) its floor over the mantle
        const Vector3 sp = Vector3Scale(Vector3Normalize(c), Rs); // (the gather finds cells by projections onto the band's sphere)
        for (int a = 0; a < 3; ++a) {
            const float p = a == 0 ? sp.x : a == 1 ? sp.y : sp.z, lo = a == 0 ? cellLo.x : a == 1 ? cellLo.y : cellLo.z;
            const float outside = std::max(0.0f, std::max(lo - p, p - (lo + kCaveCell)));
            if (outside + 2.6f * r > kCaveCellReach * kCaveCell - 64.0f) return;
        }
        const Vector3 up = Vector3Normalize(c);
        const Vector3 hd = Vector3Normalize(Vector3Subtract(head, Vector3Scale(up, Vector3DotProduct(head, up))));
        const Vector3 sd = Vector3CrossProduct(up, hd);
        auto add = [&](Vector3 a, Vector3 b, float ra, float rb, float fl, int kind) {
            CaveSeg sg; sg.a = a; sg.b = b; sg.ra = ra; sg.rb = rb; sg.flat = fl; sg.up = up; sg.kind = kind; segs->push_back(sg);
        };
        add(Vector3Subtract(c, Vector3Scale(hd, 0.2f * r)), Vector3Add(c, Vector3Scale(hd, 0.2f * r)), r, r, flat, (int)CaveKind::Cavern);
        CaveMouth cm; cm.at = c; cm.out = up; cm.kind = 4; cm.radius = r; cm.depth = depth; // (kind 4: a cavern centre, for the tests and the islands gate)
        data->mouths.push_back(cm);
        const float floorH = -0.4f * r * flat;
        auto onFloor = [&](float dist, float ang, float h) {
            return Vector3Add(c, Vector3Add(Vector3Add(Vector3Scale(hd, dist * cosf(ang)), Vector3Scale(sd, dist * sinf(ang))), Vector3Scale(up, h)));
        };
        static const bool cavernSolids = !(getenv("RAYLIBGAME_CAVE_CHAMBER_SOLIDS") && getenv("RAYLIBGAME_CAVE_CHAMBER_SOLIDS")[0] == '0'); // (isolation, as chambers)
        const int boulders = 8 + (int)(12.0f * Ug(g));
        for (int i = 0; i < boulders; ++i) {
            const float ang = 2.0f * PI * Ug(g), dist = 0.75f * r * sqrtf(Ug(g)), br = 3.0f + 7.0f * Ug(g);
            const Vector3 bc = onFloor(dist, ang, floorH - 0.35f * br);
            if (cavernSolids) add(Vector3Subtract(bc, Vector3Scale(sd, 0.3f)), Vector3Add(bc, Vector3Scale(sd, 0.3f)), br, br, 0.6f, (int)CaveKind::Solid);
        }
        const int pillars = 3 + (int)(9.0f * Ug(g));
        for (int i = 0; i < pillars; ++i) {
            const float ang = 2.0f * PI * Ug(g), dist = 0.6f * r * sqrtf(Ug(g)), pr = 3.0f + 5.0f * Ug(g);
            if (cavernSolids) add(onFloor(dist, ang, floorH - 1.0f), onFloor(dist, ang, 1.4f * r * flat), pr, pr, 1.0f, (int)CaveKind::Solid);
        }
    };
    // (#1465 cave variety) A sheet cave at a main-passage vertex 30-120 m down in layered rock (sedimentary strata, or a
    // karst region on the underground map): a wide, low bedding-plane passage, kind 5 (cavekinds.h: a level floor, pockets
    // and wander at a passage's size, outcrops capped at 3 m), half-width 12-25 m, height x0.12-0.2, running 40-100 m level
    // (the same depth under the ground at both ends) from the vertex at a random heading. Its own numbers, as caverns; only
    // where its reach stays inside the cells' gather reach, and its roof 10 m+ under the ground. RAYLIBGAME_CAVE_SHEETS=0: none.
    static const bool sheetsOn = !(getenv("RAYLIBGAME_CAVE_SHEETS") && getenv("RAYLIBGAME_CAVE_SHEETS")[0] == '0');
    auto sheet = [&](Vector3 c, Vector3 head, float depth, uint32_t bits) {
        const Vector3 up = Vector3Normalize(c);
        const int province = f.strataColumn(up).province;
        if (province != 0 && province != 3 && Underground_RegionAt(f, c) != UndergroundRegion::Karst) return; // layered rock only
        std::mt19937 g(bits);
        std::uniform_real_distribution<float> Ug(0.0f, 1.0f);
        const float r = 12.0f + 13.0f * Ug(g), flat = 0.12f + 0.08f * Ug(g), L = 40.0f + 60.0f * Ug(g), turn = 2.0f * PI * Ug(g);
        if (depth - r * flat * 2.3f < kDepth.roomRoofClear) return;
        const Vector3 hd0 = Vector3Normalize(Vector3Subtract(head, Vector3Scale(up, Vector3DotProduct(head, up))));
        const Vector3 sd0 = Vector3CrossProduct(up, hd0);
        const Vector3 hd = Vector3Add(Vector3Scale(hd0, cosf(turn)), Vector3Scale(sd0, sinf(turn)));
        const Vector3 dir2 = Vector3Normalize(Vector3Add(Vector3Scale(up, R), Vector3Scale(hd, L)));
        const float e2 = f.elevation(dir2);
        if (e2 < 0.0f) return;                                             // not under the sea
        const Vector3 end = Vector3Scale(dir2, R + e2 - depth);           // level: the same depth under the ground
        const Vector3 mid = Vector3Scale(Vector3Add(c, end), 0.5f);
        const float ml = Vector3Length(mid);
        if (R + f.elevation(Vector3Scale(mid, 1.0f / ml)) - ml - r * flat * 2.3f < kDepth.roomRoofClear) return; // (the ground between may dip)
        const Vector3 sp = Vector3Scale(Vector3Normalize(mid), R);
        for (int a = 0; a < 3; ++a) {
            const float p = a == 0 ? sp.x : a == 1 ? sp.y : sp.z, lo = a == 0 ? cellLo.x : a == 1 ? cellLo.y : cellLo.z;
            const float outside = std::max(0.0f, std::max(lo - p, p - (lo + kCaveCell)));
            if (outside + 0.5f * L + 2.6f * r > kCaveCellReach * kCaveCell - 64.0f) return;
        }
        CaveSeg sg; sg.a = c; sg.b = end; sg.ra = r; sg.rb = r; sg.flat = flat; sg.up = Vector3Normalize(Vector3Add(c, end)); sg.kind = (int)CaveKind::Sheet;
        segs->push_back(sg);
        CaveMouth cm; cm.at = mid; cm.out = sg.up; cm.kind = 5; cm.radius = 0.5f * L + r; cm.depth = depth; // (kind 5: a sheet cave's middle; radius: its half-extent, for the islands gate)
        data->mouths.push_back(cm);
    };
    // (#1471) Ice formations: in the Frozen region (underground.h) half of a shallow passage's vertices carry one to three
    // icicles hanging from the roof or ice columns from roof to floor (solid segments, as a crystal cave's spikes: the CPU
    // and the GPU carve them alike), each rooted in the rock over the roof (a column under the floor too), so nothing
    // floats. Their own numbers (a hash of the vertex): the cell's walk and every other cave come out as before. Listed in
    // data->ice, so their material is ice (IceFormAt). RAYLIBGAME_ICE_FORMS=0: none (A/B). GUESSES.
    static const bool iceFormsOn = !(getenv("RAYLIBGAME_ICE_FORMS") && getenv("RAYLIBGAME_ICE_FORMS")[0] == '0');
    auto iceForms = [&](Vector3 v, Vector3 head, float r, float flat) {
        const uint32_t h = OreVeins_Hash((int)floorf(v.x), (int)floorf(v.y), (int)floorf(v.z), 0x1ce1c1e5u);
        if ((h & 0xffu) >= 128u || Underground_RegionAt(f, v) != UndergroundRegion::Frozen) return;
        std::mt19937 g(h);
        std::uniform_real_distribution<float> Ug(0.0f, 1.0f);
        const Vector3 up = Vector3Normalize(v);
        const Vector3 hd = Vector3Normalize(Vector3Subtract(head, Vector3Scale(up, Vector3DotProduct(head, up))));
        const Vector3 sd = Vector3CrossProduct(up, hd);
        const int count = 1 + (int)(3.0f * Ug(g));
        for (int i = 0; i < count; ++i) {
            const float along = (Ug(g) - 0.5f) * 10.0f, across = (Ug(g) - 0.5f) * 1.2f * r; // m off the vertex
            const Vector3 c = Vector3Add(v, Vector3Add(Vector3Scale(hd, along), Vector3Scale(sd, across)));
            const float roof = flat * sqrtf(std::max(0.0f, r * r - across * across));     // the bore's roof over c (m above the axis)
            const Vector3 root = Vector3Add(c, Vector3Scale(up, 2.0f * roof + 1.0f));     // (over any swell or roof pocket)
            const float ra = 0.45f + 0.4f * Ug(g), u = Ug(g);
            const bool column = Ug(g) < 0.3f;
            // A column ends under the floor (at its lowest ~0.9 r x flat under the axis); an icicle 55-90% of the way down the bore (the wall noise buries the top third or so).
            const float tipH = column ? -(0.9f * r * flat + 1.0f) : roof - (0.55f + 0.35f * u) * (roof + 0.45f * r * flat);
            CaveSeg sg; sg.a = root; sg.b = Vector3Add(c, Vector3Scale(up, tipH)); sg.ra = ra; sg.rb = (column ? 0.8f : 0.35f) * ra;
            sg.flat = 1.0f; sg.up = up; sg.kind = (int)CaveKind::Solid;
            segs->push_back(sg);
            data->ice.push_back({ sg.a, sg.b, sg.ra, sg.rb });
        }
    };
    std::function<void(Vector3, Vector3, float, float, float, int, int)> walk = [&](Vector3 pos, Vector3 head, float depth, float r, float flat, int n, int level) {
        Vector3 dir = Vector3Normalize(pos);
        const float rmin = bw.rmin[level], rmax = bw.rmax[level];
        for (int k = 0; k < n; ++k) {
            const float L = bw.seg0 + bw.segSpan * U(rng);
            const float turn = (U(rng) - 0.5f) * 1.2f;                      // up to ~35 degrees a segment
            const Vector3 side = Vector3CrossProduct(dir, head);
            head = Vector3Normalize(Vector3Add(Vector3Scale(head, det::Cosf(turn)), Vector3Scale(side, det::Sinf(turn))));
            const float r2 = std::clamp(r + (U(rng) - 0.5f) * 3.0f, rmin, rmax);
            const float wander = (U(rng) - 0.5f) * 0.4f * L;
            const Vector3 dir2 = Vector3Normalize(Vector3Add(Vector3Scale(dir, R), Vector3Scale(head, L)));
            const float e2 = f.elevation(dir2);
            if (e2 < 0.0f && band == 0) break;                             // not under the sea (the bands under it run on: 250 m+ of rock)
            const float lo2 = depthLo(r2), hi2 = depthHi(r2, e2);
            if (hi2 < lo2) break;                                          // (#2070) the crust is too thin here for the band
            // (#2070) The deep band's walks drift down (kDeepDrift x the segment's length, on top of the wander; no number
            // drawn for it), so a walk a connector lands on leads on toward the mantle instead of keeping its start depth.
            const float drift = band == 2 ? kDeepDrift * L : 0.0f;
            const float depth2 = std::clamp(depth + wander + drift, lo2, hi2);
            const Vector3 pos2 = Vector3Scale(dir2, R + e2 - depth2);
            // The middle must stay deep too (the ground between may dip): else the passage ends here.
            const Vector3 mid = Vector3Scale(Vector3Add(pos, pos2), 0.5f);
            const float ml = Vector3Length(mid);
            if (R + f.elevation(Vector3Scale(mid, 1.0f / ml)) - ml < depthLo(std::max(r, r2))) break;
            CaveSeg sg;
            sg.a = pos; sg.b = pos2; sg.ra = r; sg.rb = r2; sg.flat = flat;
            sg.up = Vector3Normalize(Vector3Add(pos, pos2));
            segs->push_back(sg);
            pos = pos2; dir = dir2; r = r2; depth = depth2;
            bool room = false; // a chamber, cavern or sheet cave opens at this vertex: no ice formation here (its root would hang in the room)
            if (level == 0 && depth2 >= kDepth.chamberMin && U(rng) < bw.chamber && CaveChambersOn()) { chamber(pos2, head, depth2, rng); room = true; } // (#1058) a chamber at a deep vertex
            if (level == 0) { // (#1465) large caverns and sheet caves: their own numbers (no draw from rng: the rest stays as before)
                uint32_t h = cellBits ^ (uint32_t)(++vertexNo) * 0x9E3779B1u;
                h ^= h >> 16; h *= 0x7feb352du; h ^= h >> 15; h *= 0x846ca68bu; h ^= h >> 16;
                // (#2070) The caverns live in the deep band; band 0 keeps them only with the bands off (A/B).
                const float cavernShare = band == 0 && CaveBandsOn() ? 0.0f : bw.cavern;
                if (cavernsOn && depth2 >= kDepth.cavernMin && (h >> 8) * (1.0f / 16777216.0f) < cavernShare) { cavern(pos2, head, depth2, h); room = true; }
                const uint32_t hs = h * 0x85ebca6bu ^ 0x5bd1e995u; // a second draw from the same hash
                if (sheetsOn && band == 0 && depth2 >= kDepth.sheetMin && depth2 <= kDepth.sheetMax && ((hs ^ (hs >> 13)) >> 8) * (1.0f / 16777216.0f) < kSheetShare) { sheet(pos2, head, depth2, hs); room = true; }
            }
            if (iceFormsOn && band == 0 && !room && depth2 < kDepth.frozenMax) iceForms(pos2, head, r2, flat); // (#1471)
            head = Vector3Normalize(Vector3Subtract(head, Vector3Scale(dir, Vector3DotProduct(head, dir)))); // back into the new tangent plane
            if (level == 0 && k + 1 < n && U(rng) < bw.branch) {           // a side passage
                const float bt = (U(rng) < 0.5f ? -1.0f : 1.0f) * (1.0f + 0.7f * U(rng)); // 57-97 degrees off
                const Vector3 s2 = Vector3CrossProduct(dir, head);
                const Vector3 bh = Vector3Normalize(Vector3Add(Vector3Scale(head, det::Cosf(bt)), Vector3Scale(s2, det::Sinf(bt))));
                walk(pos, bh, depth, std::min(r, bw.branchR0 + bw.branchRSpan * U(rng)), std::clamp(flat + (U(rng) - 0.5f) * 0.2f, 0.45f, 0.95f), 3 + (int)(U(rng) * 5.0f), 1);
            }
        }
    };
    // (#615) Abundance (the New World "Caves" slider, step 11; RAYLIBGAME_CAVE_ABUNDANCE for now): 0 none, 1 as tuned, 2 ~3x.
    // The first starts draw the same numbers at any abundance, so more caves add passages and keep the others.
    static const float abundance = getenv("RAYLIBGAME_CAVE_ABUNDANCE") ? std::clamp((float)atof(getenv("RAYLIBGAME_CAVE_ABUNDANCE")), 0.0f, 2.0f) : 1.0f;
    const int starts = (int)lroundf(bw.starts * (abundance <= 1.0f ? abundance : 1.0f + 2.0f * (abundance - 1.0f)));
    for (int tries = 0; tries < starts; ++tries) {
        const Vector3 s = { (cx + U(rng)) * kCaveCell, (cy + U(rng)) * kCaveCell, (cz + U(rng)) * kCaveCell };
        const float sl = Vector3Length(s);
        if (sl < 1.0f) continue;
        const Vector3 dir = Vector3Scale(s, 1.0f / sl);
        const Vector3 onR = Vector3Scale(dir, Rs); // the start must project into this cell (on the band's sphere)
        if ((int)floorf(onR.x / kCaveCell) != cx || (int)floorf(onR.y / kCaveCell) != cy || (int)floorf(onR.z / kCaveCell) != cz) continue;
        const float e0 = f.elevation(dir);
        if (e0 < 5.0f && band == 0) continue;      // land only (the deeper bands run under the sea too)
        if (U(rng) < 0.1f) continue;               // not every start
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(dir, fabsf(dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const float ang = U(rng) * 2.0f * PI;
        const Vector3 head = Vector3Normalize(Vector3Add(Vector3Scale(t1, det::Cosf(ang)), Vector3Scale(Vector3CrossProduct(dir, t1), det::Sinf(ang))));
        const float r = bw.r0 + bw.rSpan * U(rng);
        const float u = U(rng);
        float depth;
        if (band == 0) depth = std::max(kDepth.passageMin + kDepth.passageStartSpan * u, minDepth(r));
        else {                                     // anywhere in the band's range at the start
            const float lo = depthLo(r), hi = depthHi(r, e0);
            if (hi < lo) continue;
            depth = lo + (hi - lo) * u;
        }
        const size_t w0 = segs->size();
        walk(Vector3Scale(dir, R + e0 - depth), head, depth, r, 0.5f + 0.4f * U(rng), bw.n0 + (int)(U(rng) * (float)bw.nSpan), 0);
        for (size_t k = w0; k < segs->size(); ++k) (*segs)[k].walk = tries; // (#2070 step 6: a connector marks the walk it lands on)
    }
    // (#2070 step 4) A connector down from the band above, so no band is an island: from the band above's cell under the try
    // (that band never reads this one: no cycle), its deepest wide vertex near the try, down to this band's nearest wide
    // vertex. The fall is spread evenly along the path (the slope at most kLinkSlope); a short run gets whole turns of a
    // spiral ramp (radius 20-35 m) first. Its own numbers, after the walks: the networks stay as they were. In this band's
    // cell, it is gathered at both ends (the band's mask reaches kCaveBandReach above the band's top, past the band above's
    // floor). RAYLIBGAME_CAVE_CONNECT=0: none (A/B).
    if (band > 0 && CaveConnectOn()) {
        std::mt19937 g((unsigned)(CaveCellHash{}(key) ^ 0xC0AEC7u));
        std::uniform_real_distribution<float> Ug(0.0f, 1.0f);
        const Vector3 s = { (cx + Ug(g)) * kCaveCell, (cy + Ug(g)) * kCaveCell, (cz + Ug(g)) * kCaveCell };
        const float sl = Vector3Length(s);
        const Vector3 adir = sl > 1.0f ? Vector3Scale(s, 1.0f / sl) : Vector3{ 0, 1, 0 };
        const Vector3 onR = Vector3Scale(adir, Rs);
        const bool inCell = sl > 1.0f && (int)floorf(onR.x / kCaveCell) == cx && (int)floorf(onR.y / kCaveCell) == cy && (int)floorf(onR.z / kCaveCell) == cz;
        const float rLink = kLinkMinR + 1.0f + 1.0f * Ug(g), flatLink = 0.75f, rho = 20.0f + 15.0f * Ug(g);
        auto across = [&](Vector3 p, Vector3 q) { return R * Vector3Length(Vector3Subtract(Vector3Normalize(p), Vector3Normalize(q))); }; // m along the ground (chord)
        // Not from a vertex inside a chamber or cavern: their boulders and columns are solid and would plug the way
        // (a chamber's centre carries no radius: its half-width is at most 45 m).
        auto inRoom = [](const CaveCellData& c, Vector3 p) {
            for (const CaveMouth& m : c.mouths)
                if ((m.kind == 3 || m.kind == 4) && Vector3Distance(m.at, p) < (m.kind == 3 ? 50.0f : m.radius + 10.0f)) return true;
            return false;
        };
        // The top deep enough that every box its carve reaches gathers this band (CaveBandMask: kCaveBandReach above the
        // band's top, less the segment's reach 3 r + 2 and a margin).
        const float topMin = (band == 1 ? kDepth.middle : kDepth.deep) - kCaveBandReach + 3.0f * rLink + 10.0f;
        auto deepEnough = [&](Vector3 p) { const float l = Vector3Length(p); return R + f.elevation(Vector3Scale(p, 1.0f / l)) - l >= topMin; };
        // (#2070) The rooms a connector's path could meet: this cell's own and those of the band above whose walks start
        // within kCaveCellReach cells (the gather's reach; found once a cell, on its first connector). A connector that
        // crossed a middle-band chamber came out plugged by its boulders (caves/connector-view, seed 42, 436 m down).
        // (This band's rooms in the cells next door are not seen: a cell never reads its own band.)
        std::vector<std::pair<Vector3, float>> rooms; // centre, radius
        bool roomsFound = false;
        auto crossesRoom = [&](Vector3 p) {
            if (!roomsFound) {
                roomsFound = true;
                auto take = [&](const CaveCellData& c) {
                    for (const CaveMouth& m : c.mouths)
                        if (m.kind == 3 || m.kind == 4) rooms.push_back({ m.at, m.kind == 3 ? 50.0f : m.radius + 10.0f });
                };
                take(*data);
                const float upperR = R - kCaveBandSphere[band - 1];
                const Vector3 uq = Vector3Scale(Vector3Normalize({ (cx + 0.5f) * kCaveCell, (cy + 0.5f) * kCaveCell, (cz + 0.5f) * kCaveCell }), upperR);
                const int ux = (int)floorf(uq.x / kCaveCell), uy = (int)floorf(uq.y / kCaveCell), uz = (int)floorf(uq.z / kCaveCell);
                for (int dz = -kCaveCellReach; dz <= kCaveCellReach; ++dz)
                    for (int dy = -kCaveCellReach; dy <= kCaveCellReach; ++dy)
                        for (int dx = -kCaveCellReach; dx <= kCaveCellReach; ++dx) {
                            const Vector3 mid = { (ux + dx + 0.5f) * kCaveCell, (uy + dy + 0.5f) * kCaveCell, (uz + dz + 0.5f) * kCaveCell };
                            if (fabsf(Vector3Length(mid) - upperR) > 2.0f * kCaveCell) continue; // (far off the band's sphere: no start projects into it)
                            take(*CaveCell(f, seed, ux + dx, uy + dy, uz + dz, band - 1));
                        }
            }
            for (const auto& [at, rad] : rooms)
                if (Vector3Distance(at, p) < rad) return true;
            return false;
        };
        // One descending passage from top (topR from the centre) to bot: built, and true, where it stays under its roof and
        // misses the rooms. bendU: the run's sideways bend (a number in 0-1).
        auto descend = [&](Vector3 top, float topR, Vector3 bot, float bendU, bool reach) {
            // The path in the tangent plane at the top: e1 toward the bottom, e2 level across it.
            const Vector3 upv = Vector3Normalize(top);
            Vector3 e1 = Vector3Subtract(Vector3Scale(Vector3Normalize(bot), topR), top);
            e1 = Vector3Subtract(e1, Vector3Scale(upv, Vector3DotProduct(e1, upv)));
            if (Vector3Length(e1) < 1.0f) e1 = Vector3CrossProduct(upv, fabsf(upv.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 });
            e1 = Vector3Normalize(e1);
            const Vector3 e2 = Vector3CrossProduct(upv, e1);
            // Points along the ground's tangent plane at the top (offsets from it), then each one's radius from the length
            // run: whole turns of the coil (a 10-gon, ~12-22 m sides) where the run alone is too short for the fall.
            constexpr int kPerTurn = 10;
            const Vector3 runEnd = Vector3Subtract(Vector3Scale(Vector3Normalize(bot), topR), top);
                    // (need: for 97% of the slope; deeper down the same angle covers ~1% less ground than in the top's plane)
            const float runLen = Vector3Length(runEnd), fall = topR - Vector3Length(bot), need = fall / (0.97f * kLinkSlope);
            const float perim = (float)kPerTurn * 2.0f * rho * det::Sinf(PI / (float)kPerTurn);
            const int turns = runLen >= need ? 0 : (int)ceilf((need - runLen) / perim);
            std::vector<Vector3> pts{ Vector3Zero() };
            for (int k = 1; k <= turns * kPerTurn; ++k) {
                const float a = 2.0f * PI * (float)k / (float)kPerTurn;
                pts.push_back(Vector3Add(Vector3Scale(e1, rho * det::Sinf(a)), Vector3Scale(e2, rho * (1.0f - det::Cosf(a)))));
            }
            const int runSegs = std::max(1, (int)ceilf(runLen / 18.0f));
            const Vector3 runStart = pts.back();
            // The run bends to one side and back (up to 15% of its length): not a ruled line.
            const float bend = (bendU - 0.5f) * 0.3f * runLen;
            const Vector3 runSide = runLen > 1.0f ? Vector3Normalize(Vector3CrossProduct(upv, runEnd)) : e2;
            for (int k = 1; k <= runSegs; ++k) {
                const float t = (float)k / (float)runSegs;
                pts.push_back(Vector3Add(Vector3Lerp(runStart, runEnd, t), Vector3Scale(runSide, bend * det::Sinf(PI * t))));
            }
            std::vector<float> len(pts.size(), 0.0f);
            for (size_t k = 1; k < pts.size(); ++k) len[k] = len[k - 1] + Vector3Distance(pts[k - 1], pts[k]);
            std::vector<Vector3> path(pts.size());
            bool ok = len.back() > 1.0f;
            for (size_t k = 0; k < pts.size() && ok; ++k) {
                const float rad = topR - fall * len[k] / len.back();
                const Vector3 d = Vector3Normalize(Vector3Add(top, pts[k]));
                path[k] = k == 0 ? top : k + 1 == pts.size() ? bot : Vector3Scale(d, rad); // (the ends exactly the two bands' vertices)
                // Kept under its roof (the ground may dip on the way), here and halfway from the last point.
                if (k == 0) continue;                                     // (the top: the band above's own vertex)
                ok = R + f.elevation(d) - rad >= minDepth(rLink);
                if (ok) {
                    const Vector3 mid = Vector3Scale(Vector3Add(path[k - 1], path[k]), 0.5f);
                    const float ml = Vector3Length(mid);
                    ok = R + f.elevation(Vector3Scale(mid, 1.0f / ml)) - ml >= minDepth(rLink) && !crossesRoom(mid) && !crossesRoom(path[k]);
                }
            }
            if (!ok) return false;
            CaveLink lk; lk.top = top; lk.bottom = bot; lk.first = (int)segs->size(); lk.count = (int)path.size() - 1; lk.spiral = turns > 0;
            for (size_t k = 1; k < path.size(); ++k) {
                CaveSeg sg; sg.a = path[k - 1]; sg.b = path[k]; sg.ra = rLink; sg.rb = rLink; sg.flat = flatLink;
                sg.up = Vector3Normalize(Vector3Add(sg.a, sg.b)); sg.link = true; sg.reach = reach;
                segs->push_back(sg);
            }
            data->links.push_back(lk);
            return true;
        };
        // A connector from top (a vertex of the band above, topR from the centre) down to this band. reach (#2070 step 6): the
        // top is on a way in from the ground, so the walk it lands on is too (the next band's connectors look for it).
        auto link = [&](Vector3 top, float topR, bool reach) {
            // The bottom: the nearest vertex far enough for a plain descending passage at the slope (with 10% to spare), else
            // the nearest (a spiral ramp makes up the run).
            struct Cand { Vector3 b; int walk; float h, l; }; // a bottom: its walk, m along the ground from the top, radius from the centre
            std::vector<Cand> cands;
            int pick = -1, farPick = -1;
            for (const CaveSeg& sg : data->segs) {
                const float l = Vector3Length(sg.b);
                if (sg.kind != 0 || sg.link || sg.rb < kLinkMinR || l >= topR) continue;
                const float h = across(sg.b, top);
                if (h > kLinkBottomReach || inRoom(*data, sg.b)) continue;
                const int ci = (int)cands.size();
                cands.push_back({ sg.b, sg.walk, h, l });
                if (pick < 0 || h < cands[(size_t)pick].h) pick = ci;
                if (h >= 1.1f * (topR - l) / kLinkSlope && (farPick < 0 || h < cands[(size_t)farPick].h)) farPick = ci;
            }
            if (cands.empty()) return;
            if (farPick >= 0) pick = farPick;
            // (#2070) The bottoms to try, in turn, until a path misses every room. The deep band: the deepest wide vertices in
            // reach first (the spiral ramp makes up the run; landing on the nearest left the way down ending 200 m over the
            // mantle), then the nearest as above. The middle band: the nearest as above, then the next nearest.
            std::vector<int> byRank(cands.size());
            for (size_t k = 0; k < byRank.size(); ++k) byRank[k] = (int)k;
            std::stable_sort(byRank.begin(), byRank.end(), [&](int a, int b) {
                return band == 2 ? cands[(size_t)a].l < cands[(size_t)b].l : cands[(size_t)a].h < cands[(size_t)b].h;
            });
            std::vector<int> tries;
            if (band != 2) tries.push_back(pick);
            for (int ci : byRank) {
                if ((int)tries.size() >= kLinkTries) break;
                if (band == 2 || ci != pick) tries.push_back(ci);
            }
            if (std::find(tries.begin(), tries.end(), pick) == tries.end()) tries.push_back(pick);
            const float bendU = Ug(g); // (one draw a connector, whichever bottom it takes: the cell's later numbers stay)
            for (int ci : tries) {
                const Vector3 bot = cands[(size_t)ci].b;
                const int botWalk = cands[(size_t)ci].walk;
                if (!descend(top, topR, bot, bendU, reach)) continue;
                if (!reach) return;
                if (botWalk >= 0)
                    for (CaveSeg& s2 : *segs) if (s2.walk == botWalk) s2.reach = true;
                // (#2070) The deep band: a way in from the ground goes on to the bottom of the caves, a last descent from the
                // landing to the walks' own floor over the mantle (kLinkSumpRun m on along the connector's heading, else back).
                const float botL = Vector3Length(bot), floorL = f.mantleRadius + kDepth.mantleClearance + rLink;
                if (band != 2 || botL - floorL < kLinkSumpMinFall) return;
                const Vector3 upb = Vector3Scale(bot, 1.0f / botL);
                Vector3 on = Vector3Subtract(bot, top);
                on = Vector3Subtract(on, Vector3Scale(upb, Vector3DotProduct(on, upb)));
                if (Vector3Length(on) < 1.0f) on = Vector3CrossProduct(upb, fabsf(upb.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 });
                on = Vector3Scale(Vector3Normalize(on), kLinkSumpRun);
                for (float sign : { 1.0f, -1.0f })
                    if (descend(bot, botL, Vector3Scale(Vector3Normalize(Vector3Add(bot, Vector3Scale(on, sign))), floorL), bendU, true)) break;
                return;
            }
        };
        if (inCell && Ug(g) < kLinkShare) {
            const Vector3 uq = Vector3Scale(adir, R - kCaveBandSphere[band - 1]);
            const auto upper = CaveCell(f, seed, (int)floorf(uq.x / kCaveCell), (int)floorf(uq.y / kCaveCell), (int)floorf(uq.z / kCaveCell), band - 1);
            Vector3 top{}; float topR = 1e30f;
            for (const CaveSeg& sg : upper->segs) {
                if (sg.kind != 0 || sg.link || sg.rb < kLinkMinR || across(sg.b, adir) > kLinkTopReach) continue;
                const float l = Vector3Length(sg.b);
                if (l >= topR || !deepEnough(sg.b) || inRoom(*upper, sg.b)) continue;
                topR = l; top = sg.b;                                    // the deepest (nearest the centre)
            }
            if (topR < 1e29f) link(top, topR, false);
        }
        // (#2070 step 6) Every way in from the ground goes on down: the band above's reachable walks near this cell (a karst
        // sink's descent in the shallow band; a walk a reachable connector landed on in the middle band), each by its deepest
        // wide vertex, get a connector here when that vertex lies over this cell (on this band's sphere: one cell owns it).
        // The cells within kCaveCellReach of this one's, on the band above's sphere. At most 4 a cell.
        {
            const Vector3 cc = Vector3Normalize({ (cx + 0.5f) * kCaveCell, (cy + 0.5f) * kCaveCell, (cz + 0.5f) * kCaveCell });
            const Vector3 uq = Vector3Scale(cc, R - kCaveBandSphere[band - 1]);
            const int ux = (int)floorf(uq.x / kCaveCell), uy = (int)floorf(uq.y / kCaveCell), uz = (int)floorf(uq.z / kCaveCell);
            int made = 0;
            for (int dz = -1; dz <= 1 && made < 4; ++dz)
                for (int dy = -1; dy <= 1 && made < 4; ++dy)
                    for (int dx = -1; dx <= 1 && made < 4; ++dx) {
                        const auto upper = CaveCell(f, seed, ux + dx, uy + dy, uz + dz, band - 1);
                        // The deepest wide reachable vertex of each walk (walk ids are per cell).
                        std::vector<std::pair<int, size_t>> best; // walk, seg
                        for (size_t k = 0; k < upper->segs.size(); ++k) {
                            const CaveSeg& sg = upper->segs[k];
                            if (!sg.reach || sg.kind != 0 || sg.link || sg.rb < kLinkMinR || !deepEnough(sg.b) || inRoom(*upper, sg.b)) continue;
                            auto it = std::find_if(best.begin(), best.end(), [&](const auto& e) { return e.first == sg.walk; });
                            if (it == best.end()) best.push_back({ sg.walk, k });
                            else if (Vector3Length(sg.b) < Vector3Length(upper->segs[it->second].b)) it->second = k;
                        }
                        for (const auto& [w, k] : best) {
                            const Vector3 top = upper->segs[k].b;
                            const Vector3 onR = Vector3Scale(Vector3Normalize(top), Rs);
                            if ((int)floorf(onR.x / kCaveCell) != cx || (int)floorf(onR.y / kCaveCell) != cy || (int)floorf(onR.z / kCaveCell) != cz) continue;
                            if (made++ >= 4) break;
                            link(top, Vector3Length(top), true);
                        }
                    }
        }
    }
    if (band != 0) { // (#2070) the deeper bands hold networks only: the mouths, karst, lava tubes and sinkholes are near the surface
        std::lock_guard<std::mutex> lock(sh.m);
        if (sh.map.size() > 4096) sh.map.clear();
        return sh.map.emplace(key, data).first->second;
    }
    // (#615 step 3) Natural mouths: at most one per cell, on a slope of ~20 degrees or more. The entrance runs level into the
    // hill from the slope face (its axis set so the flat floor meets the ground there, its opening ~1.6x the passage, wider
    // than tall), then descends ~1 m every 8 m with the hill above as its roof (3 m+ thick, or there is no mouth here),
    // and once 25 m+ down it goes on as an ordinary branching passage. Caves reach the surface only here (#999: entrances,
    // not accidents). Its own random numbers: the same mouths at any abundance, more of them with more caves.
    {
        std::mt19937 rm((unsigned)(CaveCellHash{}(key) ^ 0x5BD1E995u));
        std::uniform_real_distribution<float> UM(0.0f, 1.0f);
        // (#1115 tuning) RAYLIBGAME_CAVE_MOUTH_ODDS: a cell's mouth roll at 1x (0.6; 0.18 before).
        static const float baseOdds = getenv("RAYLIBGAME_CAVE_MOUTH_ODDS") ? (float)atof(getenv("RAYLIBGAME_CAVE_MOUTH_ODDS")) : 0.6f; // (user 2026-11-20: 0.18 -> 0.6)
        const float odds = std::min(0.95f, baseOdds * (abundance <= 1.0f ? abundance : 1.0f + 2.0f * (abundance - 1.0f)));
        const bool cellHasMouth = UM(rm) < odds;                           // one roll a cell; the tries only look for a face
        // (#1115) The tries look where the cell's ground is steep: a 6 x 6 grid of heights over its surface patch (~43 m apart)
        // ranks the points by the largest drop to a grid neighbour, and the tries go to the steepest few, jittered by half a
        // spacing. Random points in the cell's volume (before) mostly missed the patch or fell on gentle ground, so a cell that
        // rolled a mouth rarely found its face and the user flew around without seeing one.
        constexpr int kG = 6;
        float gridStep = 0.0f;                                             // the grid's spacing (m)
        std::vector<Vector3> steep;                                        // candidate directions, steepest first
        Vector3 pu1{}, pu2{};
        static const bool mouthSearch = !(getenv("RAYLIBGAME_CAVE_MOUTH_SEARCH") && getenv("RAYLIBGAME_CAVE_MOUTH_SEARCH")[0] == '0'); // =0: random tries (A/B)
        if (cellHasMouth && mouthSearch) {
            const Vector3 cc = { (cx + 0.5f) * kCaveCell, (cy + 0.5f) * kCaveCell, (cz + 0.5f) * kCaveCell };
            const float cl = Vector3Length(cc);
            if (cl > 1.0f) {
                const Vector3 d0 = Vector3Scale(cc, 1.0f / cl);
                pu1 = Vector3Normalize(Vector3CrossProduct(d0, fabsf(d0.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
                pu2 = Vector3CrossProduct(d0, pu1);
                const float half = 0.75f * kCaveCell;                      // the patch may sit off the centre's direction
                float eg[kG + 2][kG + 2]; bool ing[kG + 2][kG + 2]; Vector3 dg[kG + 2][kG + 2];
                const int n = kG + 2;
                const float step = 2.0f * half / (n - 1);
                gridStep = step;
                for (int j = 0; j < n; ++j)
                    for (int i = 0; i < n; ++i) {
                        const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(d0, R), Vector3Add(Vector3Scale(pu1, -half + step * i), Vector3Scale(pu2, -half + step * j))));
                        const Vector3 onR = Vector3Scale(d, R);
                        dg[j][i] = d;
                        ing[j][i] = (int)floorf(onR.x / kCaveCell) == cx && (int)floorf(onR.y / kCaveCell) == cy && (int)floorf(onR.z / kCaveCell) == cz;
                        eg[j][i] = ing[j][i] ? f.elevation(d) : 0.0f;
                    }
                std::vector<std::pair<float, Vector3>> rank;
                for (int j = 0; j < n; ++j)
                    for (int i = 0; i < n; ++i) {
                        if (!ing[j][i] || eg[j][i] < 2.0f) continue;
                        float drop = 0.0f;
                        static const int nb[4][2] = { { 1, 0 }, { -1, 0 }, { 0, 1 }, { 0, -1 } };
                        for (const auto& o : nb) {
                            const int a = i + o[0], b = j + o[1];
                            if (a < 0 || b < 0 || a >= n || b >= n || !ing[b][a]) continue;
                            drop = std::max(drop, fabsf(eg[b][a] - eg[j][i]));
                        }
                        if (drop > 0.2f * step) rank.push_back({ drop, dg[j][i] }); // ~11 degrees or more over a spacing
                    }
                std::sort(rank.begin(), rank.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
                for (size_t k = 0; k < rank.size() && k < 5; ++k) steep.push_back(rank[k].second);
            }
        }
        // (#1856 M12) An entrance yet (a chamber's centre marker, kind 3, is none: cells with a chamber never got a mouth)
        auto noEntrance = [&] { for (const CaveMouth& m : data->mouths) if (m.kind != 3) return false; return true; };
        for (int tries = 0; cellHasMouth && tries < 10 && noEntrance(); ++tries) {
            const Vector3 s = { (cx + UM(rm)) * kCaveCell, (cy + UM(rm)) * kCaveCell, (cz + UM(rm)) * kCaveCell };
            const float coin = UM(rm), rr = UM(rm), rf = UM(rm), rd = UM(rm), rn = UM(rm);
            const float sl = Vector3Length(s);
            (void)coin;
            if (sl < 1.0f) continue;
            Vector3 dir = Vector3Scale(s, 1.0f / sl);
            if (!steep.empty()) {                                           // (#1115) near a steep grid point instead
                const float j1 = (UM(rm) - 0.5f) * gridStep, j2 = (UM(rm) - 0.5f) * gridStep; // within half a spacing
                dir = Vector3Normalize(Vector3Add(Vector3Scale(steep[(size_t)tries % steep.size()], R), Vector3Add(Vector3Scale(pu1, j1), Vector3Scale(pu2, j2))));
            }
            const Vector3 onR = Vector3Scale(dir, R);
            if ((int)floorf(onR.x / kCaveCell) != cx || (int)floorf(onR.y / kCaveCell) != cy || (int)floorf(onR.z / kCaveCell) != cz) continue;
            const float e0 = f.elevation(dir);
            if (e0 < 2.0f) continue;
            const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(dir, fabsf(dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
            const Vector3 t2 = Vector3CrossProduct(dir, t1);
            auto at = [&](Vector3 d0, Vector3 off) { return Vector3Normalize(Vector3Add(Vector3Scale(d0, R), off)); };
            const float g1 = (f.elevation(at(dir, Vector3Scale(t1, 4.0f))) - f.elevation(at(dir, Vector3Scale(t1, -4.0f)))) / 8.0f;
            const float g2 = (f.elevation(at(dir, Vector3Scale(t2, 4.0f))) - f.elevation(at(dir, Vector3Scale(t2, -4.0f)))) / 8.0f;
            const float slope = sqrtf(g1 * g1 + g2 * g2);
            if (slope < 0.36f || slope > 3.0f) continue;                  // ~20-72 degrees
            Vector3 uphill = Vector3Normalize(Vector3Add(Vector3Scale(t1, g1), Vector3Scale(t2, g2)));
            // A real face, not a dimple in a field: the ground rises 5 m+ within 10 m behind the mouth (2 m+ within 5 m),
            // and the opening is sized to fit under it (its roof 1.6 x rMouth x flat over the ground at the face, plus a
            // 1.5 m lip), so the passage enters a hillside and is seen from the front with rock overhead.
            const float rise5 = f.elevation(at(dir, Vector3Scale(uphill, 5.0f))) - e0;
            const float rise10 = f.elevation(at(dir, Vector3Scale(uphill, 10.0f))) - e0;
            const float fall4 = e0 - f.elevation(at(dir, Vector3Scale(uphill, -4.0f)));
            // (#1115 tuning) RAYLIBGAME_CAVE_MOUTH_RISE: the rise within 10 m a face needs (5 m; 2/5 of it within 5 m).
            static const float needRise = getenv("RAYLIBGAME_CAVE_MOUTH_RISE") ? (float)atof(getenv("RAYLIBGAME_CAVE_MOUTH_RISE")) : 5.0f;
            if (rise10 < needRise || rise5 < 0.4f * needRise || fall4 < 0.5f) continue;
            const float flat = 0.55f + 0.15f * rf;
            const float r = std::min(2.5f + 2.5f * rr, (rise10 - 1.5f) / (1.6f * 1.6f * flat));
            if (r < 2.0f) continue;                                         // the face is too low for a passable mouth
            const float rMouth = 1.6f * r;
            { // (#1022) no tors or boulders (rock over the height map) in or before the opening: they hid it from the front
                const Vector3 side = Vector3Normalize(Vector3CrossProduct(dir, uphill));
                const PlanetField::RawRocks raw; // (#5829) clearings don't move cave mouths
                bool blocked = false;
                for (int sx = -1; sx <= 1 && !blocked; ++sx)
                    for (float out = -1.0f; out <= 8.0f && !blocked; out += 3.0f) {
                        const Vector3 dq = at(dir, Vector3Add(Vector3Scale(side, 0.6f * rMouth * sx), Vector3Scale(uphill, -out)));
                        const float sq = R + f.elevation(dq);
                        for (float hq = 0.5f; hq <= 2.5f && !blocked; hq += 1.0f) {
                            const Vector3 pq = Vector3Scale(dq, sq + hq);
                            blocked = f.rockFeature(pq, sq + hq, sq, 0.0f) > -0.5f;
                        }
                    }
                if (blocked) continue;
            }
            const float axisH = e0 + 0.6f * rMouth * flat;                 // the flat floor at the ground at the face
            const float drop = 0.8f + 0.8f * rd;                           // m per 8 m segment
            std::vector<CaveSeg> ent;
            int kindNext = 1;                                              // the mouth's first two segments are rougher, with a rubble floor
            auto seg = [&](Vector3 a, Vector3 b, float ra, float rb) {
                CaveSeg sg; sg.a = a; sg.b = b; sg.ra = ra; sg.rb = rb; sg.flat = flat; sg.up = Vector3Normalize(Vector3Add(a, b)); sg.kind = kindNext; ent.push_back(sg);
            };
            const Vector3 outside = Vector3Scale(at(dir, Vector3Scale(uphill, -rMouth)), R + axisH);
            Vector3 pos = Vector3Scale(dir, R + axisH);
            seg(outside, pos, rMouth, rMouth);
            CaveSeg lip; // (#1022) the overhanging lip: a thin slab of rock following the hillside down to the top of the
            {            // opening and 2 m out past the face (its rounded end included), ragged-edged (solid, kind 2): its inner end
                         // lies 1.2 m under the slope 6 m+ in, its outer end at the roof, so it reads as the hill hanging over
                         // The hill meets roof height some metres in from the face (the face slopes): the lip hangs 2 m out
                         // from there, never in the open air in front of the slope.
                const float roofH = axisH + 0.8f * rMouth * flat;
                float dRoof = 0.0f;
                while (dRoof < 15.0f && f.elevation(at(dir, Vector3Scale(uphill, dRoof))) < roofH + 0.5f) dRoof += 0.5f;
                const float cap = 0.8f * rMouth;
                const float bOff = dRoof - 2.0f + cap;                       // the outer end, so the cap reaches 2 m out
                const float aOff = bOff + std::max(2.0f, cap);
                const Vector3 aDir = at(dir, Vector3Scale(uphill, aOff));
                lip.a = Vector3Scale(aDir, R + f.elevation(aDir) - 1.2f);
                lip.b = Vector3Scale(at(dir, Vector3Scale(uphill, bOff)), R + roofH);
                lip.ra = lip.rb = cap; lip.flat = 0.15f; lip.up = Vector3Normalize(Vector3Add(lip.a, lip.b)); lip.kind = 2;
            }
            float h = axisH, depth = 0.0f;
            bool ok = true;
            int k = 0;
            for (; k < 14; ++k) {
                const Vector3 dir2 = at(dir, Vector3Scale(uphill, 8.0f));
                h -= drop;
                const float e2 = f.elevation(dir2);
                depth = e2 - h;
                const float rb = k == 0 ? r + 0.4f * (rMouth - r) : r;
                const float roof = depth - rb * flat * 2.3f;                // rock over the passage's highest point (swell, bulges, roof pockets)
                if (roof < (k == 0 ? 1.0f : 3.0f)) { ok = false; break; }   // the hill is too thin over it: no mouth here
                const Vector3 pos2 = Vector3Scale(dir2, R + h);
                kindNext = k == 0 ? 1 : 0;
                seg(pos, pos2, k == 0 ? rMouth : (k == 1 ? r + 0.4f * (rMouth - r) : r), rb);
                pos = pos2; dir = dir2;
                uphill = Vector3Normalize(Vector3Subtract(uphill, Vector3Scale(dir, Vector3DotProduct(uphill, dir))));
                if (depth >= minDepth(r)) break;
            }
            if (!ok || k < 1) continue;
            segs->insert(segs->end(), ent.begin(), ent.end());
            { // a rubble apron: a low, lumpy mound of fallen blocks on the slope just outside and below the opening
                const Vector3 od = Vector3Normalize(ent.front().a);
                const Vector3 apDir = at(od, Vector3Scale(Vector3Normalize(Vector3Subtract(ent.front().a, ent.front().b)), 0.2f * rMouth)); // (#1022: low talus, walked over)
                const Vector3 c = Vector3Scale(apDir, R + f.elevation(apDir) - 0.26f * rMouth);
                const Vector3 across = Vector3Normalize(Vector3CrossProduct(apDir, Vector3Subtract(ent.front().a, ent.front().b))); // along the slope's contour
                CaveSeg ap; ap.a = Vector3Subtract(c, Vector3Scale(across, 0.5f * rMouth));
                ap.b = Vector3Add(c, Vector3Scale(across, 0.5f * rMouth));
                ap.ra = ap.rb = 0.65f * rMouth; ap.flat = 0.3f; ap.up = apDir; ap.kind = 2;
                segs->push_back(ap);
            }
            segs->push_back(lip);
            data->mouths.push_back({ Vector3Scale(dir, 0.0f), Vector3Negate(uphill) });
            data->mouths.back().at = ent.front().b;                        // the axis point at the slope face
            data->mouths.back().out = Vector3Normalize(Vector3Subtract(ent.front().a, ent.front().b));
            if (depth >= minDepth(r)) walk(pos, uphill, depth, r, flat, 4 + (int)(rn * 8.0f), 0); // on into the network
        }
    }
    // (#1052, Plan 10 step 4) Karst river caves: in karst country (#592, New World "Karst"; weight > 0.3) a doline whose
    // centre falls in this cell may be a sink: a round shaft from its floor down 10-30 m with a rubble cone at its foot, and
    // from there a river passage following the drainage (the 240 m-scale downhill, not the bowl's own), its axis falling
    // 1-5% of the way: keyhole sections first (a tube with a narrow slot above it, made of two stacked round tubes), then
    // round tubes; level side passages at 40% of its vertices make mazes. Where the roof thins out after 100 m+ it has met
    // a valley side: it opens there (a resurgence). At most ~640 m, inside the cells' reach (kCaveCellReach). Each doline
    // draws its own numbers (seeded by its id): the same sinks at any abundance, more of them with more.
    {
        const Vector3 clo = { cx * kCaveCell, cy * kCaveCell, cz * kCaveCell };
        std::vector<KarstDoline> dolines;
        Strata_KarstDolines(clo, Vector3AddValue(clo, kCaveCell), R, seed, dolines);
        const float sinkOdds = std::min(0.95f, 0.6f * (abundance <= 1.0f ? abundance : 1.0f + 2.0f * (abundance - 1.0f)));
        auto at = [&](Vector3 d0, Vector3 off) { return Vector3Normalize(Vector3Add(Vector3Scale(d0, R), off)); };
        auto frame = [](Vector3 d0, Vector3& a1, Vector3& a2) {
            a1 = Vector3Normalize(Vector3CrossProduct(d0, fabsf(d0.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
            a2 = Vector3CrossProduct(d0, a1);
        };
        auto downhill = [&](Vector3 d0, Vector3 fallback) {               // the drainage direction at the 240 m scale
            Vector3 a1, a2; frame(d0, a1, a2);
            const float g1 = f.elevation(at(d0, Vector3Scale(a1, 120.0f))) - f.elevation(at(d0, Vector3Scale(a1, -120.0f)));
            const float g2 = f.elevation(at(d0, Vector3Scale(a2, 120.0f))) - f.elevation(at(d0, Vector3Scale(a2, -120.0f)));
            const Vector3 g = Vector3Add(Vector3Scale(a1, -g1), Vector3Scale(a2, -g2));
            const float gl = Vector3Length(g);
            return gl > 1.0f ? Vector3Scale(g, 1.0f / gl) : fallback;
        };
        auto push = [&](Vector3 a, Vector3 b, float ra, float rb, float flat, int kind) {
            CaveSeg sg; sg.a = a; sg.b = b; sg.ra = ra; sg.rb = rb; sg.flat = flat; sg.up = Vector3Normalize(Vector3Add(a, b)); sg.kind = kind;
            segs->push_back(sg);
        };
        for (const KarstDoline& dl : dolines) {
            if (f.karstWeight(Vector3Scale(dl.dir, R)) < 0.3f) continue;
            const float e0 = f.elevation(dl.dir);
            if (e0 < 3.0f) continue;                                         // a flooded hollow
            std::mt19937 rk(dl.id ^ 0x6B4A57u);
            std::uniform_real_distribution<float> UK(0.0f, 1.0f);
            float rnd[8];
            for (float& v : rnd) v = UK(rk);
            if (rnd[0] >= sinkOdds) continue;
            const Vector3 up = dl.dir;
            Vector3 a1, a2; frame(up, a1, a2);
            // The shaft: round, its walls vertical, from 3 m over the bowl's floor down to the passage; the cone on its floor.
            const float sr = 3.0f + 3.0f * rnd[1], sdepth = 10.0f + 20.0f * rnd[2];
            const Vector3 bot = Vector3Scale(up, R + e0 - sdepth);
            push(Vector3Scale(up, R + e0 + 3.0f), bot, sr, 0.85f * sr, 1.0f, 0);
            const Vector3 coneC = Vector3Scale(up, R + e0 - sdepth - 0.45f * sr);
            push(Vector3Add(coneC, Vector3Scale(a1, 0.3f)), Vector3Subtract(coneC, Vector3Scale(a1, 0.3f)), 0.7f * sr, 0.7f * sr, 0.35f, 2);
            data->mouths.push_back({ Vector3Scale(up, R + e0), up, 1, sr, sdepth });
            // The river passage.
            const float slope = 0.01f + 0.04f * rnd[3];
            const int n = 20 + (int)(12.0f * rnd[4]);
            const float keyLen = (0.25f + 0.35f * rnd[5]) * n * 20.0f;
            const float ang = rnd[6] * 2.0f * PI;
            const Vector3 head0 = downhill(up, Vector3Add(Vector3Scale(a1, det::Cosf(ang)), Vector3Scale(a2, det::Sinf(ang))));
            std::function<void(Vector3, Vector3, Vector3, float, float, float, int, int, float)> kwalk =
                [&](Vector3 pos, Vector3 dir, Vector3 head, float h, float r, float fall, int steps, int level, float keyRun) {
                float run = 0.0f;
                for (int k = 0; k < steps; ++k) {
                    const float L = 15.0f + 10.0f * UK(rk);
                    const float turn = (UK(rk) - 0.5f) * 0.7f;
                    head = Vector3Normalize(Vector3Add(Vector3Scale(head, det::Cosf(turn)), Vector3Scale(Vector3CrossProduct(dir, head), det::Sinf(turn))));
                    if (level == 0) head = Vector3Normalize(Vector3Add(Vector3Scale(head, 0.7f), Vector3Scale(downhill(dir, head), 0.3f)));
                    const float r2 = std::clamp(r + (UK(rk) - 0.5f) * 1.5f, level ? 1.2f : 2.0f, level ? 3.0f : 5.0f);
                    const float h2 = h - fall * L;
                    const Vector3 dir2 = at(dir, Vector3Scale(head, L));
                    const float e2 = f.elevation(dir2);
                    if (e2 < 0.0f) break;                                    // not under the sea
                    const bool key = run < keyRun;
                    const float topR = key ? 2.25f * r2 : 0.95f * r2;        // the section's top over the axis
                    const Vector3 pos2 = Vector3Scale(dir2, R + h2);
                    if (e2 - h2 - 1.5f * topR < 3.0f) {                      // the roof is thinning out (pockets x1.5)
                        if (level == 0 && run > 100.0f) {                    // a valley side: a resurgence
                            const Vector3 fwd = Vector3Normalize(Vector3Subtract(pos2, pos));
                            push(pos, Vector3Add(pos2, Vector3Scale(fwd, 1.6f * r2)), r, 1.6f * r2, 0.8f, 1);
                            data->mouths.push_back({ pos2, fwd, 2 });
                        }
                        break;
                    }
                    push(pos, pos2, r, r2, key ? 0.95f : 0.9f, 0);
                    if (key) {                                               // the keyhole's slot: two stacked round tubes
                        const Vector3 u1 = Vector3Normalize(pos), u2 = Vector3Normalize(pos2);
                        push(Vector3Add(pos, Vector3Scale(u1, 1.0f * r)), Vector3Add(pos2, Vector3Scale(u2, 1.0f * r2)), 0.45f * r, 0.45f * r2, 1.0f, 0);
                        push(Vector3Add(pos, Vector3Scale(u1, 1.8f * r)), Vector3Add(pos2, Vector3Scale(u2, 1.8f * r2)), 0.45f * r, 0.45f * r2, 1.0f, 0);
                    }
                    pos = pos2; dir = dir2; r = r2; h = h2; run += L;
                    if (level == 0 && e2 - h2 >= 40.0f && UK(rk) < 0.10f && CaveChambersOn()) chamber(pos2, head, e2 - h2, rk); // (#1058) karst: more chambers
                    head = Vector3Normalize(Vector3Subtract(head, Vector3Scale(dir, Vector3DotProduct(head, dir))));
                    if (level == 0 && k + 1 < steps && UK(rk) < 0.4f) {     // a maze branch, level and narrower
                        const float bt = (UK(rk) < 0.5f ? -1.0f : 1.0f) * (1.0f + 0.6f * UK(rk));
                        const Vector3 bh = Vector3Normalize(Vector3Add(Vector3Scale(head, det::Cosf(bt)), Vector3Scale(Vector3CrossProduct(dir, head), det::Sinf(bt))));
                        kwalk(pos, dir, bh, h, std::min(r, 1.5f + 1.5f * UK(rk)), 0.0f, 3 + (int)(4.0f * UK(rk)), 1, 0.0f);
                    }
                }
            };
            kwalk(bot, up, head0, e0 - sdepth, 2.0f + 3.0f * rnd[7], slope, n, 0, keyLen);
        }
    }
    // (#1063, Plan 10 step 6) Lava tubes: a cell on a volcano's flank (weight 0.3-0.85: below the crater, above the toe;
    // New World "Volcanoes") starts one at 1% x abundance (its own numbers): a sinuous tube walking down the 120 m-scale
    // slope 5-25 m under the ground, radius 2.5-6.5 m and height x0.6-0.8 (5-13 m wide, 3-10 m high), with the level floor
    // and arched roof of kind 3, thin ledges along one wall (half its segments, solid), skylights (round shafts to the
    // surface at 12% of its segments under 15 m; entrances of kind 1), and an exit where its roof thins out (kind 2).
    // At most ~640 m (the cells' reach).
    if (f.gen.volcanoes) {
        std::mt19937 rt((unsigned)(CaveCellHash{}(key) ^ 0x1A7A70BEu));
        std::uniform_real_distribution<float> UT(0.0f, 1.0f);
        const float tubeOdds = std::min(0.95f, 0.01f * (abundance <= 1.0f ? abundance : 1.0f + 2.0f * (abundance - 1.0f)));
        const float coin = UT(rt), sx = UT(rt), sy = UT(rt), sz = UT(rt);
        const Vector3 s = { (cx + sx) * kCaveCell, (cy + sy) * kCaveCell, (cz + sz) * kCaveCell };
        const float sl = Vector3Length(s);
        float vw = 0.0f;
        if (coin < tubeOdds && sl > 1.0f) Strata_Volcano(Vector3Scale(s, R / sl), R, seed, &vw);
        Vector3 dir = sl > 1.0f ? Vector3Scale(s, 1.0f / sl) : Vector3{ 0, 1, 0 };
        const Vector3 onR = Vector3Scale(dir, R);
        const bool inCell = (int)floorf(onR.x / kCaveCell) == cx && (int)floorf(onR.y / kCaveCell) == cy && (int)floorf(onR.z / kCaveCell) == cz;
        if (coin < tubeOdds && inCell && vw > 0.3f && vw < 0.85f && f.elevation(dir) > 5.0f) {
            auto at = [&](Vector3 d0, Vector3 off) { return Vector3Normalize(Vector3Add(Vector3Scale(d0, R), off)); };
            auto push = [&](Vector3 a, Vector3 b, float ra, float rb, float flat, int kind) {
                CaveSeg sg; sg.a = a; sg.b = b; sg.ra = ra; sg.rb = rb; sg.flat = flat; sg.up = Vector3Normalize(Vector3Add(a, b)); sg.kind = kind;
                segs->push_back(sg);
            };
            auto downhill = [&](Vector3 d0, Vector3 fallback) {
                const Vector3 a1 = Vector3Normalize(Vector3CrossProduct(d0, fabsf(d0.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
                const Vector3 a2 = Vector3CrossProduct(d0, a1);
                const float g1 = f.elevation(at(d0, Vector3Scale(a1, 60.0f))) - f.elevation(at(d0, Vector3Scale(a1, -60.0f)));
                const float g2 = f.elevation(at(d0, Vector3Scale(a2, 60.0f))) - f.elevation(at(d0, Vector3Scale(a2, -60.0f)));
                const Vector3 g = Vector3Add(Vector3Scale(a1, -g1), Vector3Scale(a2, -g2));
                const float gl = Vector3Length(g);
                return gl > 1.0f ? Vector3Scale(g, 1.0f / gl) : fallback;
            };
            const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(dir, fabsf(dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
            const float ang = 2.0f * PI * UT(rt);
            Vector3 head = downhill(dir, Vector3Normalize(Vector3Add(Vector3Scale(t1, det::Cosf(ang)), Vector3Scale(Vector3CrossProduct(dir, t1), det::Sinf(ang)))));
            float r = 2.5f + 4.0f * UT(rt), depth = 6.0f + 10.0f * UT(rt);
            const float flat = 0.6f + 0.2f * UT(rt);
            const int n = 20 + (int)(12.0f * UT(rt));
            Vector3 pos = Vector3Scale(dir, R + f.elevation(dir) - depth);
            for (int k = 0; k < n; ++k) {
                const float L = 15.0f + 10.0f * UT(rt);
                const float turn = (UT(rt) - 0.5f) * 0.5f;                     // sinuous
                head = Vector3Normalize(Vector3Add(Vector3Scale(head, det::Cosf(turn)), Vector3Scale(Vector3CrossProduct(dir, head), det::Sinf(turn))));
                head = Vector3Normalize(Vector3Add(Vector3Scale(head, 0.6f), Vector3Scale(downhill(dir, head), 0.4f)));
                const float r2 = std::clamp(r + (UT(rt) - 0.5f) * 1.5f, 2.5f, 6.5f);
                const float d2 = std::clamp(depth + (UT(rt) - 0.5f) * 3.0f, 5.0f, 25.0f);
                const Vector3 dir2 = at(dir, Vector3Scale(head, L));
                const float e2 = f.elevation(dir2);
                if (e2 < 0.0f) break;
                const Vector3 pos2 = Vector3Scale(dir2, R + e2 - d2);
                const float ledgeU = UT(rt), skyU = UT(rt), sideU = UT(rt);
                // The roof must hold over the arch (pockets x1.5): on the lower flank where it thins out, the tube opens.
                if (d2 - 1.5f * r2 * flat < 3.0f) {
                    if (k > 3) {
                        const Vector3 fwd = Vector3Normalize(Vector3Subtract(pos2, pos));
                        push(pos, Vector3Add(pos2, Vector3Scale(fwd, 1.6f * r2)), r, 1.6f * r2, 0.8f, 1);
                        data->mouths.push_back({ pos2, fwd, 2 });
                    }
                    break;
                }
                push(pos, pos2, r, r2, flat, 3);
                if (ledgeU < 0.5f) {                                           // a thin shelf along one wall, mid-height
                    const Vector3 up = Vector3Normalize(Vector3Add(pos, pos2));
                    Vector3 side = Vector3CrossProduct(up, Vector3Subtract(pos2, pos));
                    side = Vector3Scale(Vector3Normalize(side), sideU < 0.5f ? -1.0f : 1.0f);
                    push(Vector3Add(pos, Vector3Scale(side, 0.85f * r)), Vector3Add(pos2, Vector3Scale(side, 0.85f * r2)), 0.22f * r, 0.22f * r2, 0.35f, 2);
                }
                if (skyU < 0.12f && d2 < 15.0f && k > 0) {                    // a skylight: a round shaft to the surface
                    const float sr = std::max(1.5f, 0.35f * r2);
                    push(Vector3Scale(dir2, R + e2 + 3.0f), pos2, sr, sr, 1.0f, 0);
                    data->mouths.push_back({ Vector3Scale(dir2, R + e2), dir2, 1, sr, d2 });
                }
                pos = pos2; dir = dir2; r = r2; depth = d2;
                head = Vector3Normalize(Vector3Subtract(head, Vector3Scale(dir, Vector3DotProduct(head, dir))));
            }
        }
    }
    // (#1181) Sinkholes: hillside mouths need a real face, so on flat or gently rolling ground (a swamp or meadow start)
    // there were none for kilometres. A collapse pit: a round shaft 2-4 m across at a gentle spot of the cell's ground,
    // flaring into a funnel at the top, 8-16 m down to a rubble cone, and a passage from its foot wandering level-ish
    // under the ground (it ends where its roof would thin under 4 m). ~1 in 16 surface cells at 1x (~1 per km^2), its own
    // random numbers (the same sinks at any abundance, more with more); none in karst (the dolines are its sinks), the sea
    // or water. Mouth kind 1 (a shaft), so #1067's light pool falls under it. Built from the same segment kinds as the
    // others: caveDistance and terrain.glsl are unchanged. RAYLIBGAME_CAVE_SINKHOLES=0: off.
    static const bool sinkholesOn = !(getenv("RAYLIBGAME_CAVE_SINKHOLES") && getenv("RAYLIBGAME_CAVE_SINKHOLES")[0] == '0');
    if (sinkholesOn) {
        std::mt19937 rs((unsigned)(CaveCellHash{}(key) ^ 0x51A4C0DEu));
        std::uniform_real_distribution<float> US(0.0f, 1.0f);
        const float sinkOdds = std::min(0.95f, 0.065f * (abundance <= 1.0f ? abundance : 1.0f + 2.0f * (abundance - 1.0f)));
        const float roll = US(rs);
        const Vector3 cc = { (cx + 0.5f) * kCaveCell, (cy + 0.5f) * kCaveCell, (cz + 0.5f) * kCaveCell };
        const float cl = Vector3Length(cc);
        if (roll < sinkOdds && cl > 1.0f) {
            const Vector3 d0 = Vector3Scale(cc, 1.0f / cl);
            const Vector3 a1 = Vector3Normalize(Vector3CrossProduct(d0, fabsf(d0.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
            const Vector3 a2 = Vector3CrossProduct(d0, a1);
            auto at = [&](Vector3 base, Vector3 off) { return Vector3Normalize(Vector3Add(Vector3Scale(base, R), off)); };
            auto push = [&](Vector3 a, Vector3 b, float ra, float rb, float flat, int kind) {
                CaveSeg sg; sg.a = a; sg.b = b; sg.ra = ra; sg.rb = rb; sg.flat = flat; sg.up = Vector3Normalize(Vector3Add(a, b)); sg.kind = kind;
                segs->push_back(sg);
            };
            for (int tries = 0; tries < 8; ++tries) {
                const float u = (US(rs) - 0.5f) * 1.4f * kCaveCell, v = (US(rs) - 0.5f) * 1.4f * kCaveCell;
                const Vector3 dir = at(d0, Vector3Add(Vector3Scale(a1, u), Vector3Scale(a2, v)));
                const Vector3 onR = Vector3Scale(dir, R);
                if ((int)floorf(onR.x / kCaveCell) != cx || (int)floorf(onR.y / kCaveCell) != cy || (int)floorf(onR.z / kCaveCell) != cz) continue;
                const float e0 = f.elevation(dir);
                if (e0 < 3.0f) continue;                                               // the sea, a shore, a flooded hollow
                if (f.karstWeight(onR) >= 0.3f) continue;                              // karst has its dolines
                if (f.inlandWaterNear(dir, 20.0f)) continue;                           // not into a river or a lake
                const float g1 = (f.elevation(at(dir, Vector3Scale(a1, 6.0f))) - f.elevation(at(dir, Vector3Scale(a1, -6.0f)))) / 12.0f;
                const float g2 = (f.elevation(at(dir, Vector3Scale(a2, 6.0f))) - f.elevation(at(dir, Vector3Scale(a2, -6.0f)))) / 12.0f;
                if (g1 * g1 + g2 * g2 > 0.18f * 0.18f) continue;                       // gentle ground (~10 degrees): hills have mouths
                const float sr = 1.0f + 1.0f * US(rs), sdepth = 8.0f + 8.0f * US(rs);
                const Vector3 top = Vector3Scale(dir, R + e0 + 2.0f), rim = Vector3Scale(dir, R + e0 - 1.5f);
                const Vector3 bot = Vector3Scale(dir, R + e0 - sdepth);
                push(top, rim, 2.2f * sr, 1.15f * sr, 1.0f, 0);                       // the funnel: a collapsed lip
                push(rim, bot, 1.15f * sr, sr, 1.0f, 0);                               // the shaft
                const Vector3 coneC = Vector3Scale(dir, R + e0 - sdepth - 0.45f * sr);
                push(Vector3Add(coneC, Vector3Scale(a1, 0.3f)), Vector3Subtract(coneC, Vector3Scale(a1, 0.3f)), 0.8f * sr, 0.8f * sr, 0.35f, 2);
                data->mouths.push_back({ Vector3Scale(dir, R + e0), dir, 1, sr, sdepth });
                // The passage from the foot: 6-12 segments, turning gently, falling ~1 m in 15, radius 1.8-3.2 m.
                const float ang = US(rs) * 2.0f * PI;
                Vector3 head = Vector3Normalize(Vector3Add(Vector3Scale(a1, det::Cosf(ang)), Vector3Scale(a2, det::Sinf(ang))));
                Vector3 pos = Vector3Scale(dir, R + e0 - sdepth + 0.6f * sr), pdir = dir;
                float r = 1.6f + 0.6f * US(rs), h = e0 - sdepth + 0.6f * sr;
                const int n = 6 + (int)(7.0f * US(rs));
                for (int k = 0; k < n; ++k) {
                    const float L = 12.0f + 8.0f * US(rs);
                    const float turn = (US(rs) - 0.5f) * 0.8f;
                    head = Vector3Normalize(Vector3Add(Vector3Scale(head, det::Cosf(turn)), Vector3Scale(Vector3CrossProduct(pdir, head), det::Sinf(turn))));
                    const float r2 = std::clamp(r + (US(rs) - 0.5f) * 1.2f, 1.8f, 3.2f);
                    const float h2 = h - L / 15.0f;
                    const Vector3 dir2 = at(pdir, Vector3Scale(head, L));
                    const float e2 = f.elevation(dir2);
                    if (e2 - h2 - 1.5f * r2 < 4.0f) break;                             // the roof would thin out: it ends here
                    const Vector3 pos2 = Vector3Scale(dir2, R + h2);
                    push(pos, pos2, r, r2, 0.9f, 0);
                    pos = pos2; pdir = dir2; r = r2; h = h2;
                    head = Vector3Normalize(Vector3Subtract(head, Vector3Scale(pdir, Vector3DotProduct(head, pdir))));
                }
                // (#2070 step 6) The sink's passage goes on down, so a way in from the ground reaches the deeper bands: a
                // descending passage (rise/run kStubSlope, widening to kStubR, bending gently) to where the middle band's
                // connectors may start (their tops must lie deep enough for every box their carve reaches to gather the
                // middle band: CaveBandMask). Marked reach: the middle band's cells give its end a connector. No random numbers
                // (the sinks' draws stay as they were).
                if (CaveConnectOn()) {
                    const float want = kDepth.middle - kCaveBandReach + 3.0f * (kLinkMinR + 2.0f) + 15.0f;
                    for (int k = 0; k < 24 && f.elevation(pdir) - h < want; ++k) {
                        const float L = 15.0f, turn = 0.25f * det::Sinf(1.7f * (float)k + (float)tries);
                        head = Vector3Normalize(Vector3Add(Vector3Scale(head, det::Cosf(turn)), Vector3Scale(Vector3CrossProduct(pdir, head), det::Sinf(turn))));
                        const float r2 = std::min(kStubR, r + 0.5f), h2 = h - L * kStubSlope;
                        const Vector3 dir2 = at(pdir, Vector3Scale(head, L));
                        if (f.elevation(dir2) - h2 - 1.5f * r2 < 4.0f) break;      // the ground falls away: no roof
                        const Vector3 pos2 = Vector3Scale(dir2, R + h2);
                        push(pos, pos2, r, r2, 0.75f, 0);
                        segs->back().reach = true; segs->back().walk = 100000 + tries;
                        pos = pos2; pdir = dir2; r = r2; h = h2;
                        head = Vector3Normalize(Vector3Subtract(head, Vector3Scale(pdir, Vector3DotProduct(head, pdir))));
                    }
                }
                break;
            }
        }
    }
    // (#1076, Plan 10 step 7) Fault fissures: a tall narrow slot along a fault line (#590: the zero crossing of the fault
    // field in a fault region). A cell whose random point lies within 200 m of a line, and whose point on the line is its
    // own, starts one at kFissureShare x the abundance: vertices every 20 m along the strike both ways, each stepped back
    // onto the line, 100-600 m in all (mostly the shorter); it ends early at the sea, at inland water or off the fault
    // region. Segments of kind fissure (cavekinds.h): `up` across the slot, the radius its half-height (8-22 m at the
    // middle, down to a third of that at the two ends, so it pinches shut), flat = width / height (2-5 m wide at the
    // middle), leaning up to 14 degrees off the vertical. Closed at the top: its highest reach (swell, outline, wander)
    // stays 6-12 m under the lowest ground round each vertex. Its own random numbers, after everything else in the cell:
    // every other cave comes out as before. All sizes are GUESSES. RAYLIBGAME_CAVE_FISSURES=0: none (A/B).
    static const bool fissuresOn = !(getenv("RAYLIBGAME_CAVE_FISSURES") && getenv("RAYLIBGAME_CAVE_FISSURES")[0] == '0');
    if (fissuresOn && f.gen.cliffs > 0.0f) {
        std::mt19937 rf((unsigned)(CaveCellHash{}(key) ^ 0xF1550FA1u));
        std::uniform_real_distribution<float> UF(0.0f, 1.0f);
        const float roll = UF(rf);
        const float fx = UF(rf), fy = UF(rf), fz = UF(rf);
        const Vector3 s0 = { (cx + fx) * kCaveCell, (cy + fy) * kCaveCell, (cz + fz) * kCaveCell };
        const float s0l = Vector3Length(s0);
        if (roll < std::min(0.95f, kFissureShare * abundance) && fabsf(s0l - R) < 2.0f * kCaveCell) {
            auto at = [&](Vector3 base, Vector3 off) { return Vector3Normalize(Vector3Add(Vector3Scale(base, R), off)); };
            auto fault = [&](Vector3 d, float* reg) { return Strata_FaultValue(Vector3Scale(d, R), seed, reg); };
            // One step from d onto the fault line (the field is close to linear over a few hundred metres): d moves to the
            // line; across: level, at right angles to the line (toward the raised side); off: how far d was from it (m).
            auto onLine = [&](Vector3& d, Vector3& across, float& off) {
                const Vector3 a1 = Vector3Normalize(Vector3CrossProduct(d, fabsf(d.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
                const Vector3 a2 = Vector3CrossProduct(d, a1);
                constexpr float h = 60.0f;
                float reg = 0.0f;
                const float v0 = fault(d, &reg);
                if (reg < 0.3f) return false;
                const float g1 = (fault(at(d, Vector3Scale(a1, h)), nullptr) - fault(at(d, Vector3Scale(a1, -h)), nullptr)) / (2.0f * h);
                const float g2 = (fault(at(d, Vector3Scale(a2, h)), nullptr) - fault(at(d, Vector3Scale(a2, -h)), nullptr)) / (2.0f * h);
                const float gl = sqrtf(g1 * g1 + g2 * g2);
                if (gl < 3e-6f) return false;                                  // (a line's is ~4e-5 a metre: no clear line here)
                off = fabsf(v0) / gl;
                if (off > 250.0f) return false;
                const Vector3 g = Vector3Add(Vector3Scale(a1, g1 / gl), Vector3Scale(a2, g2 / gl));
                d = at(d, Vector3Scale(g, -v0 / gl));
                across = Vector3Normalize(Vector3Subtract(g, Vector3Scale(d, Vector3DotProduct(g, d))));
                return true;
            };
            Vector3 d0 = Vector3Scale(s0, 1.0f / s0l), across0{};
            float off0 = 0.0f, offAgain = 0.0f;
            const bool onFault = onLine(d0, across0, off0) && off0 < 200.0f && onLine(d0, across0, offAgain);
            const Vector3 onR = Vector3Scale(d0, R);
            if (onFault && (int)floorf(onR.x / kCaveCell) == cx && (int)floorf(onR.y / kCaveCell) == cy && (int)floorf(onR.z / kCaveCell) == cz) {
                const float uH = UF(rf), uW = UF(rf), uL = UF(rf), uT = UF(rf), uD = UF(rf);
                const float rMid = 8.0f + 14.0f * uH, halfWidth = 1.0f + 1.5f * uW, flat = halfWidth / rMid;
                const float halfLen = 0.5f * (100.0f + 500.0f * uL * uL), cover = 6.0f + 6.0f * uT, lean = (uD - 0.5f) * 0.5f;
                constexpr float kStep = 20.0f;
                const int nSide = std::max(2, (int)(halfLen / kStep));
                struct Vtx { Vector3 pos; float r; };
                // A vertex on the line at d: the axis so deep that the slot's highest reach (the bore x its swell and
                // outline, plus the wander) stays `cover` under the lowest ground round it. False: the sea or inland water.
                auto vertex = [&](Vector3 d, Vector3 acr, float rr, Vtx& out) {
                    float e = f.elevation(d);
                    if (e < 3.0f || f.inlandWaterNear(d, 20.0f)) return false;
                    const Vector3 stk = Vector3CrossProduct(d, acr);
                    for (int k = 0; k < 4; ++k)
                        e = std::min(e, f.elevation(at(d, k == 0 ? Vector3Scale(acr, 6.0f) : k == 1 ? Vector3Scale(acr, -6.0f) : Vector3Scale(stk, k == 2 ? 10.0f : -10.0f))));
                    const float hk = std::min(1.0f, 8.0f / rr), bore = rr * (1.0f + 0.3f * hk) * (1.0f + 0.2f * hk);
                    out.pos = Vector3Scale(d, R + e - cover - bore * (1.0f + 0.4f * hk));
                    out.r = rr;
                    return true;
                };
                Vtx mid{};
                if (vertex(d0, across0, rMid, mid)) {
                    std::vector<Vtx> chain[2];
                    for (int sgn = 0; sgn < 2; ++sgn) {
                        Vector3 d = d0, acr = across0;
                        for (int k = 1; k <= nSide; ++k) {
                            Vector3 d2 = at(d, Vector3Scale(Vector3CrossProduct(d, acr), sgn == 0 ? kStep : -kStep)), acr2{};
                            float off2 = 0.0f;
                            if (!onLine(d2, acr2, off2)) break;
                            const float tk = (float)k / (float)nSide;
                            Vtx v{};
                            if (!vertex(d2, acr2, rMid * std::max(0.33f, sqrtf(1.0f - tk * tk)) * (0.85f + 0.3f * UF(rf)), v)) break;
                            chain[sgn].push_back(v);
                            d = d2; acr = acr2;
                        }
                    }
                    if (chain[0].size() + chain[1].size() >= 3) {              // 60 m or more, or none
                        std::vector<Vtx> line(chain[1].rbegin(), chain[1].rend());
                        line.push_back(mid);
                        line.insert(line.end(), chain[0].begin(), chain[0].end());
                        for (size_t k = 0; k + 1 < line.size(); ++k) {
                            const Vector3 ab = Vector3Normalize(Vector3Subtract(line[k + 1].pos, line[k].pos));
                            const Vector3 level = Vector3Normalize(Vector3CrossProduct(ab, Vector3Normalize(Vector3Add(line[k].pos, line[k + 1].pos)))); // across, level
                            const Vector3 rise = Vector3CrossProduct(level, ab);                                                                  // up the slot
                            CaveSeg sg; sg.a = line[k].pos; sg.b = line[k + 1].pos; sg.ra = line[k].r; sg.rb = line[k + 1].r; sg.flat = flat;
                            sg.up = Vector3Add(Vector3Scale(level, cosf(lean)), Vector3Scale(rise, sinf(lean)));
                            sg.kind = (int)CaveKind::Fissure;
                            segs->push_back(sg);
                        }
                        CaveMouth cm; cm.at = mid.pos; cm.out = d0; cm.kind = 6; // (kind 6: a fissure's middle, for the tests; no entrance)
                        cm.radius = 0.5f * kStep * (float)(line.size() - 1); cm.depth = R + f.elevation(d0) - Vector3Length(mid.pos);
                        data->mouths.push_back(cm);
                    }
                }
            }
        }
    }
    std::lock_guard<std::mutex> lock(sh.m);
    if (sh.map.size() > 4096) sh.map.clear();
    return sh.map.emplace(key, data).first->second;
}

// Segments of the cells within reach of a box (body-local), whose capsule (radius x 1.3 for the wall roughness) comes
// within `reach` of it. (seed: fieldSeed; the cells by the box corners' sea-level projections, +-kCaveCellReach.)
// (#2070) A segment is kept only if its capsule's radial range (distance from the body centre, +- the same bound rr) meets
// the box's: the axis-aligned box test alone lets a slanted passage at 150 m reach blocks 250-600 m down (its box spans a
// wide range of depths), and on the CPU path every listed segment costs a block ~20 ms (caves/block-cost). Such a segment
// is out of reach of every sample anyway, so the density is unchanged (--cave-stats R D hashes match with
// RAYLIBGAME_CAVE_RADIAL_CULL=0, the A/B).
static const bool gCaveRadialCull = !(getenv("RAYLIBGAME_CAVE_RADIAL_CULL") && getenv("RAYLIBGAME_CAVE_RADIAL_CULL")[0] == '0');
// (#1474) The crystal caves of the cells within reach of p's cell (by its sea-level projection, as GatherCaveSegs), kept
// per thread for the last cell asked (oreKind runs per mesh vertex: a chunk's vertices share a cell). Few: chambers are 2%
// of deep vertices and the crystal region about 12% of the deep rock.
// (#2070 step 3) The middle band's chambers too (the deep band has none) where p is within kCrystalBandReach of its top
// under the ground at p's cell (one elevation per cell, not per vertex: the margin covers the relief across the cells).
static const std::vector<CrystalCave>& CrystalCavesNear(const PlanetField& f, unsigned seed, Vector3 p) {
    constexpr float kCrystalBandReach = 400.0f; // m (GUESS: a chamber's half-height and the ground's relief over the cells)
    struct Cache { std::vector<CrystalCave> list; int x = 0, y = 0, z = 0; unsigned seed = 0, epoch = 0; bool baked = false, ok = false, middle = false; float ground = 0.0f; const void* f = nullptr; };
    thread_local Cache* cache = nullptr; if (!cache) cache = new Cache(); // (never destroyed: MinGW, #485)
    const float d = Vector3Length(p);
    const Vector3 s = Vector3Scale(p, f.radius / std::max(d, 1.0f));
    const int cx = (int)floorf(s.x / kCaveCell), cy = (int)floorf(s.y / kCaveCell), cz = (int)floorf(s.z / kCaveCell);
    Cache& k = *cache;
    const bool sameCell = k.ok && k.x == cx && k.y == cy && k.z == cz && k.seed == seed && k.f == &f && k.epoch == f.caveEpoch && k.baked == f.caveBaked();
    const float ground = sameCell ? k.ground : f.radius + (CaveBandsOn() ? f.elevation(Vector3Scale(s, 1.0f / f.radius)) : 0.0f);
    const bool middle = CaveBandsOn() && ground - d >= kDepth.middle - kCrystalBandReach;
    if (!sameCell || middle != k.middle) {
        k.list.clear();
        for (int band = 0; band <= (middle ? 1 : 0); ++band) {
            const Vector3 sb = Vector3Scale(s, (f.radius - kCaveBandSphere[band]) / f.radius);
            const int bx = (int)floorf(sb.x / kCaveCell), by = (int)floorf(sb.y / kCaveCell), bz = (int)floorf(sb.z / kCaveCell);
            for (int z = bz - kCaveCellReach; z <= bz + kCaveCellReach; ++z)
                for (int y = by - kCaveCellReach; y <= by + kCaveCellReach; ++y)
                    for (int x = bx - kCaveCellReach; x <= bx + kCaveCellReach; ++x)
                        for (const CrystalCave& cv : CaveCell(f, seed, x, y, z, band)->crystals) k.list.push_back(cv);
        }
        k.ok = true; k.x = cx; k.y = cy; k.z = cz; k.seed = seed; k.f = &f; k.epoch = f.caveEpoch; k.baked = f.caveBaked();
        k.middle = middle; k.ground = ground;
    }
    return k.list;
}

// (#1471) Whether p is in an ice formation (an icicle or an ice column of a frozen passage: CaveCellData::ice), or in the
// skin of rock round it (1.4 x its radius + 0.3 m: the wall roughness and a mesh vertex's stray). The formations of the
// shallow band's cells within reach of p's cell are kept per thread for the last cell asked (as CrystalCavesNear), and
// of those the ones near p's 32 m block in eight slots (a mesh chunk's vertices share a few blocks), so a vertex tests
// a handful. None outside the Frozen region: the list is empty and the answer immediate.
static bool IceFormAt(const PlanetField& f, unsigned seed, Vector3 p) {
    constexpr float kBlock = 32.0f;
    struct Block { std::vector<IceForm> list; int x = 0, y = 0, z = 0; bool ok = false; };
    struct Cache { std::vector<IceForm> list; int x = 0, y = 0, z = 0; unsigned seed = 0, epoch = 0; bool baked = false, ok = false; const void* f = nullptr; Block blocks[8]; };
    thread_local Cache* cache = nullptr; if (!cache) cache = new Cache(); // (never destroyed: MinGW, #485)
    const float d = Vector3Length(p);
    const Vector3 s = Vector3Scale(p, (f.radius - kCaveBandSphere[0]) / std::max(d, 1.0f));
    const int cx = (int)floorf(s.x / kCaveCell), cy = (int)floorf(s.y / kCaveCell), cz = (int)floorf(s.z / kCaveCell);
    Cache& k = *cache;
    if (!(k.ok && k.x == cx && k.y == cy && k.z == cz && k.seed == seed && k.f == &f && k.epoch == f.caveEpoch && k.baked == f.caveBaked())) {
        k.list.clear();
        for (int z = cz - kCaveCellReach; z <= cz + kCaveCellReach; ++z)
            for (int y = cy - kCaveCellReach; y <= cy + kCaveCellReach; ++y)
                for (int x = cx - kCaveCellReach; x <= cx + kCaveCellReach; ++x)
                    for (const IceForm& i : CaveCell(f, seed, x, y, z, 0)->ice) k.list.push_back(i);
        for (Block& b : k.blocks) b.ok = false;
        k.ok = true; k.x = cx; k.y = cy; k.z = cz; k.seed = seed; k.f = &f; k.epoch = f.caveEpoch; k.baked = f.caveBaked();
    }
    if (k.list.empty()) return false;
    auto reach = [](const IceForm& i) { return 1.4f * std::max(i.ra, i.rb) + 0.3f; };
    const int bx = (int)floorf(p.x / kBlock), by = (int)floorf(p.y / kBlock), bz = (int)floorf(p.z / kBlock);
    Block& b = k.blocks[((uint32_t)bx * 73856093u ^ (uint32_t)by * 19349663u ^ (uint32_t)bz * 83492791u) & 7u];
    if (!b.ok || b.x != bx || b.y != by || b.z != bz) {
        b.list.clear();
        const Vector3 lo = { bx * kBlock, by * kBlock, bz * kBlock }, hi = Vector3AddValue(lo, kBlock);
        for (const IceForm& i : k.list) {
            const float r = reach(i);
            const Vector3 ilo = Vector3SubtractValue(Vector3Min(i.a, i.b), r), ihi = Vector3AddValue(Vector3Max(i.a, i.b), r);
            if (ihi.x < lo.x || ilo.x > hi.x || ihi.y < lo.y || ilo.y > hi.y || ihi.z < lo.z || ilo.z > hi.z) continue;
            b.list.push_back(i);
        }
        b.ok = true; b.x = bx; b.y = by; b.z = bz;
    }
    for (const IceForm& i : b.list) {
        const Vector3 ab = Vector3Subtract(i.b, i.a);
        const float t = std::clamp(Vector3DotProduct(Vector3Subtract(p, i.a), ab) / std::max(Vector3DotProduct(ab, ab), 1e-6f), 0.0f, 1.0f);
        const float r = i.ra + (i.rb - i.ra) * t;
        if (Vector3Distance(p, Vector3Add(i.a, Vector3Scale(ab, t))) < 1.4f * r + 0.3f) return true;
    }
    return false;
}

// (#1474) The gem a crystal cave puts at p: its giant crystals are quartz (one in four amethyst), and its walls and floor
// are lined with quartz and amethyst from just inside the carved wall (what the cave carved is air anyway) to ~2.5 m behind
// it: amethyst where `patch` (a smooth noise in about [-1, 1], ~5 m patches) is over 0.25 (~30%, GUESS; 2 m hash blocks
// read as a checkerboard). -1: none.
static int CrystalCaveGemAt(const std::vector<CrystalCave>& caves, Vector3 p, float patch, int quartz, int amethyst) {
    for (const CrystalCave& cv : caves) {
        const Vector3 ab = Vector3Subtract(cv.b, cv.a);
        const float t = std::clamp(Vector3DotProduct(Vector3Subtract(p, cv.a), ab) / std::max(Vector3DotProduct(ab, ab), 1e-6f), 0.0f, 1.0f);
        const Vector3 q = Vector3Subtract(p, Vector3Add(cv.a, Vector3Scale(ab, t)));
        if (Vector3Length(q) > 1.4f * cv.r + 4.0f) continue;
        for (size_t i = 0; i < cv.spikes.size(); ++i) {
            const CrystalSpike& sp = cv.spikes[i];
            const Vector3 sab = Vector3Subtract(sp.b, sp.a);
            const float st = std::clamp(Vector3DotProduct(Vector3Subtract(p, sp.a), sab) / std::max(Vector3DotProduct(sab, sab), 1e-6f), 0.0f, 1.0f);
            const float rAt = sp.r * (1.0f - 0.8f * st); // (tapered as the solid)
            if (Vector3Distance(p, Vector3Add(sp.a, Vector3Scale(sab, st))) < 1.4f * rAt + 0.3f) return i % 4 == 3 ? amethyst : quartz; // (1.4: the solid's rubble swell)
        }
        const float v = Vector3DotProduct(q, cv.up);
        const Vector3 h = Vector3Subtract(q, Vector3Scale(cv.up, v));
        const float e = sqrtf(Vector3DotProduct(h, h) + (v / cv.flat) * (v / cv.flat)) / cv.r; // 1 at the bore's wall
        const bool wall = e > 0.75f && e < 1.0f + 2.5f / cv.r;
        const bool floor = e < 1.3f && v < -0.4f * cv.r * cv.flat + 0.3f && v > -0.4f * cv.r * cv.flat - 2.5f;
        if (!wall && !floor) continue;
        return patch > 0.25f ? amethyst : quartz;
    }
    return -1;
}

// (#2070 step 2) The bands whose caves can reach the box (bit b = band b): band 0 always (today's graph; the radial cull
// drops its segments far above a deep box), bands 1 and 2 where the box's depth range under the ground at its middle comes
// within kCaveBandReach of theirs. (#2070 step 3) The ground's lowest and highest over the box's middle and corners: a
// passage's depth is under its own ground, and a band dropped where the mask reads the ground too high or low would leave
// a seam against the neighbour block that keeps it (the reach covers the relief just outside the box).
static unsigned CaveBandMask(const PlanetField& f, Vector3 lo, Vector3 hi, float boxRlo, float boxRhi) {
    if (!CaveBandsOn()) return 1u;
    const Vector3 mid = Vector3Scale(Vector3Add(lo, hi), 0.5f);
    const float ml = Vector3Length(mid);
    if (ml < 1.0f) return 1u;
    float gLo = f.elevation(Vector3Scale(mid, 1.0f / ml)), gHi = gLo;
    for (int k = 0; k < 8; ++k) {
        const Vector3 q = { (k & 1) ? hi.x : lo.x, (k & 2) ? hi.y : lo.y, (k & 4) ? hi.z : lo.z };
        const float ql = Vector3Length(q);
        if (ql < 1.0f) continue;
        const float e = f.elevation(Vector3Scale(q, 1.0f / ql));
        gLo = std::min(gLo, e); gHi = std::max(gHi, e);
    }
    const float dLo = f.radius + gLo - boxRhi - kCaveBandReach, dHi = f.radius + gHi - boxRlo + kCaveBandReach; // m under the ground
    unsigned mask = 1u;
    if (dHi >= kDepth.middle && dLo <= kDepth.deep) mask |= 2u;
    if (dHi >= kDepth.deep) mask |= 4u;
    return mask;
}

// (#2528 step 7) The alcove record at a fall's lip; roofBase/poolLevel are m above sea level.
static bool AlcoveSegRecord(const RiverNetwork::Fall& f, float roofBase, float poolLevel, float planetRadius, float s[24]) {
    const float upRise = roofBase - f.top, downDrop = f.top - (poolLevel + 2.0f);
    if (upRise < 0.5f || downDrop < 0.5f) return false;
    const float depth = std::clamp(6.0f + 0.25f * f.drop, 10.0f, 20.0f); // m (surface-model.md:83-87: 10-20)
    const Vector3 up = Vector3Normalize(f.lip);
    const Vector3 tg = Vector3Subtract(f.down, Vector3Scale(up, Vector3DotProduct(f.down, up)));
    const float tl = Vector3Length(tg);
    if (tl < 1e-3f) return false; // vertical plunge: no into-rock direction
    const Vector3 axis = Vector3Scale(tg, -1.0f / tl), side = Vector3Normalize(Vector3CrossProduct(up, axis));
    const Vector3 lipW = Vector3Scale(f.lip, planetRadius + f.top);
    const Vector3 a = Vector3Subtract(lipW, Vector3Scale(axis, 0.5f * depth)), b = Vector3Add(lipW, Vector3Scale(axis, 0.5f * depth));
    const float W = std::max(4.0f, 2.0f * f.halfWidth + 0.5f * f.poolRadius);
    // (#5450) The box of the recess itself (a..b, +-W across, downDrop under to upRise over); GatherCaveSegs grows it by
    // the gather's reach. A box smaller than the shape cuts it, and the single sample's shrunk box dropped it altogether.
    Vector3 slo = Vector3Min(a, b), shi = Vector3Max(a, b);
    const Vector3 across = Vector3Scale({ fabsf(side.x), fabsf(side.y), fabsf(side.z) }, W);
    slo = Vector3Subtract(slo, across); shi = Vector3Add(shi, across);
    const Vector3 over = Vector3Scale(up, upRise), under = Vector3Scale(up, -downDrop);
    slo = Vector3Add(slo, Vector3Min(over, under)); shi = Vector3Add(shi, Vector3Max(over, under));
    const float e[24] = { a.x, a.y, a.z, upRise, b.x, b.y, b.z, W, up.x, up.y, up.z, downDrop,
                          slo.x, slo.y, slo.z, (float)CaveKind::Alcove, shi.x, shi.y, shi.z, 0.0f,
                          side.x, side.y, side.z, 0.0f };
    for (int k = 0; k < 24; ++k) s[k] = e[k];
    return true;
}

static void GatherCaveSegs(const PlanetField& f, unsigned seed, Vector3 lo, Vector3 hi, float reach, std::vector<float>& out) {
    out.clear();
    // The box's radial range: the nearest point of the box to the centre (it never holds the centre) and the farthest corner.
    const Vector3 near = { std::clamp(0.0f, lo.x, hi.x), std::clamp(0.0f, lo.y, hi.y), std::clamp(0.0f, lo.z, hi.z) };
    const float boxRlo = Vector3Length(near);
    float boxRhi = 0.0f;
    for (int k = 0; k < 8; ++k) {
        const Vector3 q = { (k & 1) ? hi.x : lo.x, (k & 2) ? hi.y : lo.y, (k & 4) ? hi.z : lo.z };
        boxRhi = std::max(boxRhi, Vector3Length(q));
        if (Vector3Length(q) < 1.0f) return;
    }
    auto emit = [&](const CaveSeg& s) {
        // The box beyond which the shape can't reach: the skeleton at most 1.3 x 1.4 r (swell, the large-scale term), its
        // centre wandering 0.4 of that sideways (2.55 r in all; the warp moves only the noise; solids 1.3 r); plus the reach.
        const float rmax = std::max(s.ra, s.rb);
        float rr = 3.0f * rmax + 2.0f + reach + std::max(0.0f, 0.8f * rmax - 6.4f); // (#1058: big chambers keep the single-sample bound)
        // (#1060) Halls (chambers, caverns, sheet caves: the kinds whose swell, outline, roof pockets and wander are scaled
        // to a passage's size, min(1, 8 m / r)) reach far less than 3 r: the bore at most W = r (1 + 0.3 k)(1 + 0.2 k), its
        // centre wandering at most 5 m (0.4 k W, greatest at r <= 8 m), the height at most x F = (1 + 0.5 k) of the flat
        // (k at the thinner end). A point d out of the box F (W + 5 - 2.57) is then at a distance >= d / F - 2.57 >=
        // 0.59 d - 2.57 of the wall: the single-sample bound caveDistance needs (#1037, #1052), as the passages' box gives
        // it. A 45 m chamber's box shrinks from +-167 m to +-58 m, so far fewer blocks list it and loop over it; no density
        // changes (--cave-stats hash, --test-terrain-gpu). RAYLIBGAME_CAVE_HALL_BOX=0: the wide box (A/B).
        static const bool hallBox = !(getenv("RAYLIBGAME_CAVE_HALL_BOX") && getenv("RAYLIBGAME_CAVE_HALL_BOX")[0] == '0')
                                 && !(getenv("RAYLIBGAME_CAVE_HALL_SWELL") && getenv("RAYLIBGAME_CAVE_HALL_SWELL")[0] == '1'); // (the old swell is not scaled)
        const CaveKindDef& K = kCaveKinds[CaveKind_Index((float)s.kind)];
        if (hallBox && K.solid == 0 && K.scaleToPassage == 1 && K.wander == 1 && K.lopsided == 0) {
            const float k = std::min(1.0f, 8.0f / rmax), kThin = std::min(1.0f, 8.0f / std::max(std::min(s.ra, s.rb), 0.01f));
            const float W = rmax * (1.0f + 0.3f * k) * (1.0f + 0.2f * k);
            const float F = std::max(1.0f, s.flat) * (1.0f + 0.5f * kThin);
            rr = std::min(rr, F * (W + 5.0f - 2.57f) + 1.0f + reach);
        }
        const Vector3 slo = Vector3SubtractValue(Vector3Min(s.a, s.b), rr), shi = Vector3AddValue(Vector3Max(s.a, s.b), rr);
        if (shi.x < lo.x || slo.x > hi.x || shi.y < lo.y || slo.y > hi.y || shi.z < lo.z || slo.z > hi.z) return;
        if (gCaveRadialCull) {
            // The segment's radial range: its point nearest the centre, and its farther end.
            const Vector3 ab = Vector3Subtract(s.b, s.a);
            const float abLen2 = Vector3DotProduct(ab, ab);
            const float t = abLen2 > 1e-6f ? std::clamp(-Vector3DotProduct(s.a, ab) / abLen2, 0.0f, 1.0f) : 0.0f;
            const float segRlo = Vector3Length(Vector3Add(s.a, Vector3Scale(ab, t)));
            const float segRhi = std::max(Vector3Length(s.a), Vector3Length(s.b));
            if (segRlo - rr > boxRhi || segRhi + rr < boxRlo) return;
        }
        Vector3 side = Vector3CrossProduct(s.up, Vector3Subtract(s.b, s.a));     // across the passage, level
        const float sl = Vector3Length(side);
        side = sl > 1e-4f ? Vector3Scale(side, 1.0f / sl) : Vector3{ 0, 0, 0 };
        const float e[24] = { s.a.x, s.a.y, s.a.z, s.ra, s.b.x, s.b.y, s.b.z, s.rb, s.up.x, s.up.y, s.up.z, s.flat,
                              slo.x, slo.y, slo.z, (float)s.kind, shi.x, shi.y, shi.z, 0.0f, side.x, side.y, side.z, 0.0f };
        out.insert(out.end(), e, e + 24);
    };
    const unsigned mask = CaveBandMask(f, lo, hi, boxRlo, boxRhi);
    for (int band = 0; band < kCaveBands; ++band) {
        if (!(mask & (1u << band))) continue;
        // The cells round the box's corners projected onto this band's sphere.
        const float sphere = f.radius - kCaveBandSphere[band];
        int clo[3] = { INT32_MAX, INT32_MAX, INT32_MAX }, chi[3] = { INT32_MIN, INT32_MIN, INT32_MIN };
        for (int k = 0; k < 8; ++k) {
            const Vector3 q = { (k & 1) ? hi.x : lo.x, (k & 2) ? hi.y : lo.y, (k & 4) ? hi.z : lo.z };
            const Vector3 s = Vector3Scale(q, sphere / Vector3Length(q));
            const int c[3] = { (int)floorf(s.x / kCaveCell), (int)floorf(s.y / kCaveCell), (int)floorf(s.z / kCaveCell) };
            for (int a = 0; a < 3; ++a) { clo[a] = std::min(clo[a], c[a] - kCaveCellReach); chi[a] = std::max(chi[a], c[a] + kCaveCellReach); }
        }
        for (int z = clo[2]; z <= chi[2]; ++z)
            for (int y = clo[1]; y <= chi[1]; ++y)
                for (int x = clo[0]; x <= chi[0]; ++x)
                    for (const CaveSeg& s : CaveCell(f, seed, x, y, z, band)->segs) emit(s);
    }
    // (#2528 step 7) Placed alcoves at fall sites: a recess behind each lip with a plunge pool (kind Alcove), so the
    // player can walk behind the falls. Roof = base of the first hard bed >= 12 m above the lip (walk up to 8 beds);
    // floor = pool water level + 2 m ledge; depth 10-20 m. RAYLIBGAME_ALCOVES=0: none (A/B).
    static const bool alcoves = !(getenv("RAYLIBGAME_ALCOVES") && getenv("RAYLIBGAME_ALCOVES")[0] == '0');
    if (alcoves && !f.moon) {
        if (const RiverNetwork* net = f.rivers()) {
            const Vector3 mid = Vector3Scale(Vector3Add(lo, hi), 0.5f);
            const float ml = Vector3Length(mid);
            if (ml > 1.0f) {
                const float pad = 0.5f * Vector3Length(Vector3Subtract(hi, lo)) + 80.0f + reach;
                net->forEachFallNear(Vector3Scale(mid, 1.0f / ml), pad, [&](const RiverNetwork::Fall& fl) {
                    if (fl.poolRadius <= 0.0f || fl.drop <= 0.0f) return;
                    const float scl = f.strataHeightScale(); // #587: the strata walk is in simulation heights; the same conversion as voxel.cpp:954
                    const RockColumn col = f.rockColumn(fl.lip);
                    float h = (fl.top + 12.0f) / scl, roofBase = 0.0f;
                    bool found = false;
                    for (int k = 0; k < 8 && !found; ++k) {
                        const StrataBed bd = Strata_BedAt(col, h, f.terrainSeed());
                        if (bd.hard) { roofBase = (h - bd.frac * bd.thick) * scl; found = true; }
                        else h += (1.0f - bd.frac) * bd.thick;
                    }
                    float s[24];
                    if (found && AlcoveSegRecord(fl, roofBase, fl.top - fl.drop, f.radius, s)) {
                        // (#5450) Every record's box holds the reach: a single sample shrinks the boxes of its 36 m gather
                        // (caveDistance), a block reads them as they are. Twice the reach: the recess is a box, its
                        // meshing reach at a corner is reach x sqrt(3).
                        for (int k = 0; k < 3; ++k) { s[12 + k] -= 2.0f * reach; s[16 + k] += 2.0f * reach; }
                        const Vector3 slo = { s[12], s[13], s[14] }, shi = { s[16], s[17], s[18] };
                        if (!(shi.x < lo.x || slo.x > hi.x || shi.y < lo.y || slo.y > hi.y || shi.z < lo.z || slo.z > hi.z))
                            out.insert(out.end(), s, s + 24);
                    }
                });
                // Dev river patch: under an undercut fall the recess follows the lip, one record per stretch of it that has
                // water passing (the pool is below), its roof 1 m under the lip.
                if (const DevRiver* dev = f.devRiver())
                    for (const DevRiver::Fall& df : dev->falls) {
                        if (df.face != DevRiver::Face::Undercut || df.top - df.foot < 5.0f || df.poolDepth <= 0.0f) continue;
                        if (Vector3Distance(mid, Vector3Scale(df.centre, ml)) >= pad + df.uMax - df.uMin) continue;
                        for (size_t k = 1; k < df.lip.size(); ++k) {
                            const Vector3 a = df.lip[k - 1].dir, b = df.lip[k].dir;
                            RiverNetwork::Fall fl;
                            fl.lip = Vector3Normalize(Vector3Add(a, b));
                            const Vector3 along = Vector3Scale(Vector3Subtract(b, a), f.radius);
                            if (df.lip[k - 1].crest > 0.2f && df.lip[k].crest > 0.2f) continue; // dry rock: it stands out
                            fl.down = Vector3Normalize(Vector3CrossProduct(along, fl.lip));
                            fl.top = df.top - 1.8f;
                            fl.drop = fl.top - df.foot;
                            fl.halfWidth = 0.4f * Vector3Length(along);
                            float s[24];
                            if (AlcoveSegRecord(fl, df.top - 1.0f, df.foot - 2.0f, f.radius, s)) {
                                // (#5450) Same as the river branch: the box holds the reach (twice it, the recess is a box).
                                for (int k = 0; k < 3; ++k) { s[12 + k] -= 2.0f * reach; s[16 + k] += 2.0f * reach; }
                                const Vector3 slo = { s[12], s[13], s[14] }, shi = { s[16], s[17], s[18] };
                                if (!(shi.x < lo.x || slo.x > hi.x || shi.y < lo.y || slo.y > hi.y || shi.z < lo.z || slo.z > hi.z))
                                    out.insert(out.end(), s, s + 24);
                            }
                        }
                    }
            }
        }
    }
    // (#1474) Geodes: the gem formations of shape geode (gem_formations.txt) carve a small round hollow, a segment of kind
    // geode (cavekinds.h) at the formation's centre. Through this list both the CPU density and the GPU's block list get
    // it, so the two stay bit-exact. RAYLIBGAME_GEODES=0: none (A/B).
    static const bool geodes = !(getenv("RAYLIBGAME_GEODES") && getenv("RAYLIBGAME_GEODES")[0] == '0');
    if (!geodes || f.moon) return;
    constexpr float kGeodeMaxR = 3.0f; // m (the lining's GUESS sizes are 1-2.5)
    const float pad = 3.0f * kGeodeMaxR + 2.0f + reach + kVeinReach;
    const int g0[3] = { (int)floorf((lo.x - pad) / kVeinCell), (int)floorf((lo.y - pad) / kVeinCell), (int)floorf((lo.z - pad) / kVeinCell) };
    const int g1[3] = { (int)floorf((hi.x + pad) / kVeinCell), (int)floorf((hi.y + pad) / kVeinCell), (int)floorf((hi.z + pad) / kVeinCell) };
    const auto& gems = GemFormations_All();
    for (int z = g0[2]; z <= g1[2]; ++z)
        for (int y = g0[1]; y <= g1[1]; ++y)
            for (int x = g0[0]; x <= g1[0]; ++x) {
                const VeinDeposit d = f.gemFormationOf(x, y, z);
                if (!d.exists || d.shape != VeinShape::Geode || d.family < 0 || d.family >= (int)gems.size()) continue;
                const float r = std::min(d.size, kGeodeMaxR);
                const float rr = 3.0f * r + 2.0f + reach; // (the segment bound above, for a small bore)
                const Vector3 up = Vector3Normalize(d.centre);
                const Vector3 a = Vector3Subtract(d.centre, Vector3Scale(up, 0.25f)), b = Vector3Add(d.centre, Vector3Scale(up, 0.25f)); // (a short axis: never a zero length)
                const Vector3 slo = Vector3SubtractValue(Vector3Min(a, b), rr), shi = Vector3AddValue(Vector3Max(a, b), rr);
                if (shi.x < lo.x || slo.x > hi.x || shi.y < lo.y || slo.y > hi.y || shi.z < lo.z || slo.z > hi.z) continue;
                const float e[24] = { a.x, a.y, a.z, r, b.x, b.y, b.z, r, up.x, up.y, up.z, 1.0f,
                                      slo.x, slo.y, slo.z, (float)CaveKind::Geode, shi.x, shi.y, shi.z, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f };
                out.insert(out.end(), e, e + 24);
            }
}

// (#2070 step 3) The cells within `range` (+1 cell) of dir on each band's sphere that holds mouths of `kind`: entrances
// (kinds 0-2, and "any" = -1) only in band 0, chamber and cavern centres (3, 4) in every band in use.
template <class Fn> static void ForMouthCellsNear(const PlanetField& f, unsigned seed, Vector3 dir, float range, int kind, Fn&& fn) {
    const int bands = kind >= 3 && CaveBandsOn() ? kCaveBands : 1;
    const Vector3 u = Vector3Normalize(dir);
    const int R = (int)ceilf(range / kCaveCell) + 1;
    for (int band = 0; band < bands; ++band) {
        const float sphere = f.radius - kCaveBandSphere[band];
        const Vector3 s = Vector3Scale(u, sphere);
        const int c0[3] = { (int)floorf(s.x / kCaveCell), (int)floorf(s.y / kCaveCell), (int)floorf(s.z / kCaveCell) };
        for (int z = -R; z <= R; ++z)
            for (int y = -R; y <= R; ++y)
                for (int x = -R; x <= R; ++x) {
                    const Vector3 cc = { (c0[0] + x + 0.5f) * kCaveCell, (c0[1] + y + 0.5f) * kCaveCell, (c0[2] + z + 0.5f) * kCaveCell };
                    if (fabsf(Vector3Length(cc) - sphere) > 2.0f * kCaveCell) continue; // only cells on the band's shell
                    fn(*CaveCell(f, seed, c0[0] + x, c0[1] + y, c0[2] + z, band));
                }
    }
}

bool PlanetField::nearestCaveMouth(Vector3 dir, float range, Vector3& at, Vector3& outward, int kind) const {
    if (!CavesGraph() || moon) return false;
    const Vector3 s = Vector3Scale(Vector3Normalize(dir), radius);
    float best = range;
    bool found = false;
    ForMouthCellsNear(*this, fieldSeed, dir, range, kind, [&](const CaveCellData& cell) {
        for (const CaveMouth& m : cell.mouths) {
            if (kind >= 0 ? m.kind != kind : m.kind >= 3) continue; // "any" = entrances (not chamber centres, #1058)
            const float dd = Vector3Distance(Vector3Scale(Vector3Normalize(m.at), radius), s);
            if (dd < best) { best = dd; at = m.at; outward = m.out; found = true; }
        }
    });
    return found;
}

void PlanetField::caveMouthsList(Vector3 dir, float range, int kind, std::vector<Vector3>& out, std::vector<float>* radii) const {
    out.clear(); if (radii) radii->clear();
    if (!CavesGraph() || moon) return;
    const Vector3 s = Vector3Scale(Vector3Normalize(dir), radius);
    ForMouthCellsNear(*this, fieldSeed, dir, range, kind, [&](const CaveCellData& cell) {
        for (const CaveMouth& m : cell.mouths)
            if (m.kind == kind && Vector3Distance(Vector3Scale(Vector3Normalize(m.at), radius), s) <= range) { out.push_back(m.at); if (radii) radii->push_back(m.radius); }
    });
}

void PlanetField::faultFissuresNear(Vector3 dir, int most, std::vector<Vector3>& out, std::vector<float>* halfLengths) const {
    out.clear(); if (halfLengths) halfLengths->clear();
    if (!CavesGraph() || moon) return;
    const Vector3 home = Vector3Normalize(dir);
    constexpr int kDirs = 200000;   // ~0.5 km apart on a 60 km planet
    std::vector<std::pair<float, Vector3>> onLine; // points within ~300 m of a fault line: the distance from dir, the direction
    for (int i = 0; i < kDirs; ++i) {
        const float y = 1.0f - 2.0f * (i + 0.5f) / kDirs, r = sqrtf(1.0f - y * y), a = 2.39996323f * i;
        const Vector3 d = { r * cosf(a), y, r * sinf(a) };
        float region = 0.0f;
        const float v = Strata_FaultValue(Vector3Scale(d, radius), fieldSeed, &region);
        if (region >= 0.3f && fabsf(v) < 0.012f) onLine.push_back({ Vector3Distance(d, home), d });
    }
    std::sort(onLine.begin(), onLine.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    std::vector<Vector3> mids;
    std::vector<float> radii;
    for (size_t k = 0; k < onLine.size() && k < 150 && (int)out.size() < most; ++k) {
        caveMouthsList(onLine[k].second, 200.0f, 6, mids, &radii);
        for (size_t m = 0; m < mids.size() && (int)out.size() < most; ++m) {
            bool dup = false;
            for (const Vector3& q : out) dup = dup || Vector3Distance(q, mids[m]) < 1.0f;
            if (dup) continue;
            out.push_back(mids[m]);
            if (halfLengths) halfLengths->push_back(radii[m]);
        }
    }
}

void PlanetField::caveLinksNear(Vector3 dir, float range, std::vector<CaveLinkPath>& out) const {
    out.clear();
    if (!CavesGraph() || moon || !CaveBandsOn()) return;
    const Vector3 u = Vector3Normalize(dir);
    const int Rc = (int)ceilf(range / kCaveCell) + 1;
    for (int band = 1; band < kCaveBands; ++band) {
        const float sphere = radius - kCaveBandSphere[band];
        const Vector3 s = Vector3Scale(u, sphere);
        const int c0[3] = { (int)floorf(s.x / kCaveCell), (int)floorf(s.y / kCaveCell), (int)floorf(s.z / kCaveCell) };
        for (int z = -Rc; z <= Rc; ++z)
            for (int y = -Rc; y <= Rc; ++y)
                for (int x = -Rc; x <= Rc; ++x) {
                    const Vector3 cc = { (c0[0] + x + 0.5f) * kCaveCell, (c0[1] + y + 0.5f) * kCaveCell, (c0[2] + z + 0.5f) * kCaveCell };
                    if (fabsf(Vector3Length(cc) - sphere) > 2.0f * kCaveCell) continue; // only cells on the band's shell
                    const auto cell = CaveCell(*this, fieldSeed, c0[0] + x, c0[1] + y, c0[2] + z, band);
                    for (const CaveLink& lk : cell->links) {
                        if (radius * Vector3Length(Vector3Subtract(Vector3Normalize(lk.top), u)) > range) continue;
                        CaveLinkPath p; p.band = band; p.spiral = lk.spiral; p.radius = cell->segs[lk.first].ra;
                        p.pts.push_back(lk.top);
                        for (int k = lk.first; k < lk.first + lk.count; ++k) p.pts.push_back(cell->segs[k].b);
                        out.push_back(std::move(p));
                    }
                }
    }
}

void PlanetField::shaftsNear(Vector3 lo, Vector3 hi, std::vector<CaveShaft>& out) const {
    // (#1067) The shaft entrances (kind 1) whose shaft (top to its depth, plus the light pool under its foot) can reach
    // the box: from the cells around the box's corners projected onto the sea-level sphere.
    out.clear();
    if (!CavesGraph() || moon) return;
    int clo[3] = { INT32_MAX, INT32_MAX, INT32_MAX }, chi[3] = { INT32_MIN, INT32_MIN, INT32_MIN };
    for (int k = 0; k < 8; ++k) {
        const Vector3 q = { (k & 1) ? hi.x : lo.x, (k & 2) ? hi.y : lo.y, (k & 4) ? hi.z : lo.z };
        const float d = Vector3Length(q);
        if (d < 1.0f) return;
        const Vector3 s = Vector3Scale(q, radius / d);
        const int c[3] = { (int)floorf(s.x / kCaveCell), (int)floorf(s.y / kCaveCell), (int)floorf(s.z / kCaveCell) };
        for (int a = 0; a < 3; ++a) { clo[a] = std::min(clo[a], c[a] - 1); chi[a] = std::max(chi[a], c[a] + 1); }
    }
    for (int z = clo[2]; z <= chi[2]; ++z)
        for (int y = clo[1]; y <= chi[1]; ++y)
            for (int x = clo[0]; x <= chi[0]; ++x)
                for (const CaveMouth& m : CaveCell(*this, fieldSeed, x, y, z)->mouths) {
                    if (m.kind != 1 || m.radius <= 0.0f) continue;
                    const float reach = 3.0f * m.radius + 12.0f;               // the pool's reach around the shaft
                    const Vector3 foot = Vector3Subtract(m.at, Vector3Scale(m.out, m.depth + 12.0f));
                    const Vector3 blo = Vector3SubtractValue(Vector3Min(m.at, foot), reach), bhi = Vector3AddValue(Vector3Max(m.at, foot), reach);
                    if (bhi.x < lo.x || blo.x > hi.x || bhi.y < lo.y || blo.y > hi.y || bhi.z < lo.z || blo.z > hi.z) continue;
                    out.push_back({ m.at, m.out, m.radius, m.depth });
                }
}


// (#1223) The cave graph's segments and entrances near a box, for creature spawning (creatures.cpp / animals.cpp): from the
// cells within kCaveCellReach of the box's corners projected onto the sea-level sphere, as shaftsNear looks them up.
// (#2153) No box half the radius down or deeper: no caves reach there, and a box round the centre projects its corners
// onto opposite sides of the sphere, so the loops would run over the whole planet's cells (~1e8 CaveCell builds: a hang).
// (#2070 step 3) Each band the box can reach (CaveBandMask), with that band's cells: fn(band, clo, chi).
template <class Fn> static void ForCaveCellsAround(const PlanetField& f, Vector3 lo, Vector3 hi, Fn&& fn) {
    const Vector3 mid = Vector3Scale(Vector3Add(lo, hi), 0.5f);
    if (Vector3Length(mid) - 0.5f * Vector3Distance(lo, hi) <= 0.5f * f.radius) return;
    const Vector3 near = { std::clamp(0.0f, lo.x, hi.x), std::clamp(0.0f, lo.y, hi.y), std::clamp(0.0f, lo.z, hi.z) };
    float boxRhi = 0.0f;
    for (int k = 0; k < 8; ++k) {
        const Vector3 q = { (k & 1) ? hi.x : lo.x, (k & 2) ? hi.y : lo.y, (k & 4) ? hi.z : lo.z };
        if (Vector3Length(q) < 1.0f) return;
        boxRhi = std::max(boxRhi, Vector3Length(q));
    }
    const unsigned mask = CaveBandMask(f, lo, hi, Vector3Length(near), boxRhi);
    for (int band = 0; band < kCaveBands; ++band) {
        if (!(mask & (1u << band))) continue;
        const float sphere = f.radius - kCaveBandSphere[band];
        int clo[3], chi[3];
        for (int a = 0; a < 3; ++a) { clo[a] = INT32_MAX; chi[a] = INT32_MIN; }
        for (int k = 0; k < 8; ++k) {
            const Vector3 q = { (k & 1) ? hi.x : lo.x, (k & 2) ? hi.y : lo.y, (k & 4) ? hi.z : lo.z };
            const Vector3 s = Vector3Scale(q, sphere / Vector3Length(q));
            const int c[3] = { (int)floorf(s.x / kCaveCell), (int)floorf(s.y / kCaveCell), (int)floorf(s.z / kCaveCell) };
            for (int a = 0; a < 3; ++a) { clo[a] = std::min(clo[a], c[a] - kCaveCellReach); chi[a] = std::max(chi[a], c[a] + kCaveCellReach); }
        }
        fn(band, clo, chi);
    }
}

void PlanetField::caveSpansNear(Vector3 lo, Vector3 hi, std::vector<CaveSpan>& out) const {
    out.clear();
    if (!CavesGraph() || moon) return;
    ForCaveCellsAround(*this, lo, hi, [&](int band, const int clo[3], const int chi[3]) {
        for (int z = clo[2]; z <= chi[2]; ++z)
            for (int y = clo[1]; y <= chi[1]; ++y)
                for (int x = clo[0]; x <= chi[0]; ++x)
                    for (const CaveSeg& s : CaveCell(*this, fieldSeed, x, y, z, band)->segs) {
                        const float r = std::max(s.ra, s.rb);
                        const Vector3 blo = Vector3SubtractValue(Vector3Min(s.a, s.b), r), bhi = Vector3AddValue(Vector3Max(s.a, s.b), r);
                        if (bhi.x < lo.x || blo.x > hi.x || bhi.y < lo.y || blo.y > hi.y || bhi.z < lo.z || blo.z > hi.z) continue;
                        out.push_back({ s.a, s.b, s.up, s.ra, s.rb, s.kind });
                    }
    });
}

void PlanetField::caveEntrancesNear(Vector3 lo, Vector3 hi, std::vector<CaveEntrance>& out) const {
    out.clear();
    if (!CavesGraph() || moon) return;
    ForCaveCellsAround(*this, lo, hi, [&](int band, const int clo[3], const int chi[3]) {
        for (int z = clo[2]; z <= chi[2]; ++z)
            for (int y = clo[1]; y <= chi[1]; ++y)
                for (int x = clo[0]; x <= chi[0]; ++x)
                    for (const CaveMouth& m : CaveCell(*this, fieldSeed, x, y, z, band)->mouths) {
                        if (m.kind == 3 || m.kind == 6) continue; // (#1859 L11) a chamber's centre is no entrance (it hid cave spawns there as "near a mouth"); nor is a fissure's middle (#1076)
                        if (m.at.x < lo.x || m.at.x > hi.x || m.at.y < lo.y || m.at.y > hi.y || m.at.z < lo.z || m.at.z > hi.z) continue;
                        out.push_back({ m.at, m.out, m.kind });
                    }
    });
}

void PlanetField::wetPassagesNear(Vector3 local, float range, int most, std::vector<WetPassage>& out) const {
    out.clear();
    if (moon || !CavesGraph()) return;
    std::vector<CaveSpan> spans;
    caveSpansNear(Vector3SubtractValue(local, range), Vector3AddValue(local, range), spans);
    std::vector<CaveEntrance> ents; // a karst sink's at is on the surface above its passage: expand the box by the reach
    const float r2 = range + 60.0f;
    caveEntrancesNear(Vector3SubtractValue(local, r2), Vector3AddValue(local, r2), ents);
    for (const CaveSpan& sp : spans) {
        if (sp.kind != 0 && sp.kind != 3) continue; // passages and chambers (as cavegas.cpp:141)
        const Vector3 ab = Vector3Subtract(sp.b, sp.a);
        const float t = std::clamp(Vector3DotProduct(Vector3Subtract(local, sp.a), ab) / std::max(1.0f, Vector3LengthSqr(ab)), 0.0f, 1.0f);
        const Vector3 at = Vector3Lerp(sp.a, sp.b, t);
        const float d = Vector3Distance(local, at);
        if (d > range) continue;
        float wet = 0.0f;
        for (const CaveEntrance& e : ents) // (#1052) a karst sink or resurgence near the axis marks the river passage
            if ((e.kind == 1 || e.kind == 2) && Vector3Distance(e.at, at) <= 60.0f) { wet = 1.0f; break; }
        if (wet <= 0.0f) {
            const float ml = Vector3Length(at);
            if (ml <= 1.0f) continue;
            const Vector3 dir = Vector3Scale(at, 1.0f / ml);
            wet = caveWetColumn(dir, elevation(dir)); // (#1226) the game's wet rule, as animals.cpp:1576
            if (wet <= 0.3f) wet = 0.0f;
        }
        if (wet > 0.0f) out.push_back({ at, sp.ra + (sp.rb - sp.ra) * t, wet, d });
    }
    std::sort(out.begin(), out.end(), [](const WetPassage& x, const WetPassage& y) { return x.dist < y.dist; });
    if ((int)out.size() > most) out.resize(std::max(0, most));
}

int PlanetField::caveMouthsNear(Vector3 dir, float range) const {
    if (!CavesGraph() || moon) return 0;
    const Vector3 s = Vector3Scale(Vector3Normalize(dir), radius);
    const int R = (int)ceilf(range / kCaveCell) + 1;
    const int c0[3] = { (int)floorf(s.x / kCaveCell), (int)floorf(s.y / kCaveCell), (int)floorf(s.z / kCaveCell) };
    int n = 0;
    for (int z = -R; z <= R; ++z)
        for (int y = -R; y <= R; ++y)
            for (int x = -R; x <= R; ++x) {
                const Vector3 cc = { (c0[0] + x + 0.5f) * kCaveCell, (c0[1] + y + 0.5f) * kCaveCell, (c0[2] + z + 0.5f) * kCaveCell };
                if (fabsf(Vector3Length(cc) - radius) > 2.0f * kCaveCell) continue;
                for (const CaveMouth& m : CaveCell(*this, fieldSeed, c0[0] + x, c0[1] + y, c0[2] + z)->mouths)
                    n += m.kind < 3 && Vector3Distance(Vector3Scale(Vector3Normalize(m.at), radius), s) <= range; // entrances only (#1058)
            }
    return n;
}

bool PlanetField::blockCaveSegs(Vector3 o, float stride, int S, float fp, std::vector<float>& out, int maxSegs) const {
    out.clear();
    if (!CavesGraph() || moon) return true;
    if (2.0f - fp / 8.0f <= 0.0f) return true;            // caveWeight 0 at this footprint: no caves to carve
    const float ext = stride * (float)(S - 1);
    const float reach = 2.0f * std::max(fp, 1.0f) + 2.0f; // densityNear's meshing reach
    GatherCaveSegs(*this, fieldSeed, o, Vector3AddValue(o, ext), reach, out);
    return (int)(out.size() / 24) <= maxSegs;
}

// The graph tunnels' distance at q (metres to the nearest wall), and `solid` (metres inside a rubble apron, < 0 outside).
// Organic shapes (#615 step 3, #1022; user 2026-11-19: "define the actual path and diameter, then apply heavy 3D noise
// inwards"): the skeleton is the graph segment's bore (radius x a +-30% swell and a 10 m outline term, a gently flattened
// ellipse whose centre wanders sideways, a floor 20-70% down that tilts across the passage, roof pockets). On it, heavy
// domain-warped 3D noise (2 octaves from ~4 m plus a gentle ~2 m one) only ever grows rock inward from the wall: none
// inside half the bore, so a clear core always runs through, and up to ~0.6 of the bore near the wall, so walls, ledges and
// overhangs come out of the noise. Mouths: a larger outline term, taller on one side, a level floor with low rubble. Solids
// (kind 2): rubble aprons and the lip over a mouth. A segment whose box doesn't hold q is skipped and the noises are looked
// up only once one does. The same operations in the same order as terrain.glsl's caveGraphDistance (bit-exact).
struct CaveNoises { const SimplexNoise &a, &b, &det, &cav, &mou; };
// RAYLIBGAME_CAVE_WALLS=0 (#1022 A/B): the cave walls as first merged (v22); default 1, the larger outcrops. The GPU gets it
// per block (c.w).
static const int gCaveWalls = getenv("RAYLIBGAME_CAVE_WALLS") && getenv("RAYLIBGAME_CAVE_WALLS")[0] == '0' ? 0 : 1;
static float CaveGraphDistance(const CaveNoises& N, Vector3 q, const float* segs, int n, float& solid, float shrink = 0.0f) {
    solid = -1e9f;
    bool any = false;
    float swell = 0.0f, lev = 0.0f, tilt = 0.0f, pocket = 0.0f, rub = 0.0f, shift = 0.0f, big = 0.0f;
    float m = 1e9f;
    for (int i = 0; i < n; ++i) {
        const float* s = segs + 24 * i;
        if (q.x < s[12] + shrink || q.y < s[13] + shrink || q.z < s[14] + shrink || q.x > s[16] - shrink || q.y > s[17] - shrink || q.z > s[18] - shrink) continue;
        if (!any) {
            any = true;
            // The noises carry their own base frequencies (a, b 1/150 m, det 1/70, cav 1/220, mou 1/700), so each factor
            // below is (the wanted features per metre) x (1 / that frequency): 0.09/m on a 1/150 noise is 13.5, and so on.
            // (#1022: before this, every factor was 70-700x too low, and all these terms were constant over a passage.)
            const float wx = q.x + 3.0f * N.a.fractal(1, q.x * 13.5f + 17.0f, q.y * 13.5f, q.z * 13.5f);   // warp: 3 m at ~11 m
            const float wy = q.y + 3.0f * N.a.fractal(1, q.x * 13.5f, q.y * 13.5f + 29.0f, q.z * 13.5f);
            const float wz = q.z + 3.0f * N.a.fractal(1, q.x * 13.5f, q.y * 13.5f, q.z * 13.5f + 41.0f);
            swell = 1.0f + 0.3f * N.b.fractal(1, wx * 15.0f, wy * 15.0f, wz * 15.0f);                     // the bore, +-30% over ~10 m
            lev = 0.45f + 0.25f * N.cav.fractal(1, wx * 13.2f, wy * 13.2f, wz * 13.2f);    // floor level, ~17 m
            tilt = 0.6f * N.mou.fractal(1, wx * 35.0f + 7.0f, wy * 35.0f, wz * 35.0f);       // floor tilt, ~20 m
            pocket = std::max(0.0f, N.det.fractal(1, wx * 14.0f + 53.0f, wy * 14.0f, wz * 14.0f)); // roof pockets, ~5 m
            rub = N.det.fractal(1, wx * 35.0f + 71.0f, wy * 35.0f, wz * 35.0f);             // rubble, ~2 m
            shift = 0.4f * N.b.fractal(1, wx * 6.0f + 13.0f, wy * 6.0f, wz * 6.0f);         // the bore wanders to one side, ~25 m
            big = N.cav.fractal(1, wx * 22.0f + 91.0f, wy * 22.0f, wz * 22.0f);             // (#1022) the large-scale outline, ~10 m
        }
        const float abx = s[4] - s[0], aby = s[5] - s[1], abz = s[6] - s[2];
        const float apx = q.x - s[0], apy = q.y - s[1], apz = q.z - s[2];
        const float num = apx * abx + apy * aby + apz * abz;
        const float den = abx * abx + aby * aby + abz * abz;
        const float t = std::clamp(num / den, 0.0f, 1.0f);
        const float hx = apx - abx * t, hy = apy - aby * t, hz = apz - abz * t;
        const float hv = hx * s[8] + hy * s[9] + hz * s[10];
        const float hhx = hx - s[8] * hv, hhy = hy - s[9] * hv, hhz = hz - s[10] * hv;
        const float hs = hhx * s[20] + hhy * s[21] + hhz * s[22];
        const float r = s[3] + (s[7] - s[3]) * t;
        const int ki = CaveKind_Index(s[15]); // (#1465) the kind's row (cavekinds.h): 0 passage, 1 mouth, 2 solid, 3 chamber (#1058)
        const CaveKindDef& K = kCaveKinds[ki];
        const bool hall = K.scaleToPassage == 1; // (the env A/B switches below name chambers)
        if (K.solid == 1) { // solid inside: a rubble apron, the lip over a mouth, a chamber's boulder or column
            const float va = hv / s[11];                                  // squashed: aprons 0.35, the lip over a mouth 0.2
            const float la2 = hhx * hhx + hhy * hhy + hhz * hhz + va * va;
            const float la = sqrtf(la2);
            const float rr = r * (1.0f + 0.3f * rub);
            solid = std::max(solid, rr - la);
            continue;
        }
        if (ki == (int)CaveKind::Alcove) { // (#2528) Alcove: recess behind a fall's lip, plain box, no noise
            if (den < 1e-6f) continue;
            const float depth = sqrtf(den);
            const float along = num / depth;
            const float dv = std::max(-s[11] - hv, hv - s[3]);
            const float cand = std::max(std::max(-along, along - depth), std::max(dv, fabsf(hs) - s[7]));
            m = std::min(m, cand);
            continue;
        }
        const float bk = K.outline;                                 // the large-scale term (mouths: a noise-cut outline)
        const float rough = 1.0f + bk * big;
        // (#1116) A chamber's swell (+-30% over ~10 m) and outline term at a passage's size: on a 30 m hall they moved the wall
        // +-9 m within 10 m and folded it back along rays (floating shells on the upper walls; --cave-islands 800 at seed 42:
        // 3349 m^3 -> 1500). The same operations as terrain.glsl (bit-exact; passages keep swell x rough).
        // RAYLIBGAME_CAVE_HALL_SWELL=1: as before (CPU only, A/B).
        static const bool hallSwellOld = getenv("RAYLIBGAME_CAVE_HALL_SWELL") && getenv("RAYLIBGAME_CAVE_HALL_SWELL")[0] == '1';
        float rs = swell * rough;
        if (hall && !hallSwellOld) {
            const float hk = std::min(1.0f, 8.0f / r);
            const float sw0 = swell - 1.0f, sw1 = sw0 * hk, sw = 1.0f + sw1;
            const float rg0 = rough - 1.0f, rg1 = rg0 * hk, rg = 1.0f + rg1;
            rs = sw * rg;
        }
        const float rw = r * std::max(0.7f, rs);                           // the skeleton: the clear bore (never pinched shut)
        static const bool pocketsTest = !(getenv("RAYLIBGAME_CAVE_POCKETS") && getenv("RAYLIBGAME_CAVE_POCKETS")[0] == '0'); // (#1116 isolation, CPU only)
        float pk = hv > 0.0f && pocketsTest ? pocket : 0.0f;
        float sh = shift;
        if (K.wander == 1) { // (#1465) caverns: roof pockets and wander at a passage's size (at full size they fold the dome)
            const float wk = std::min(1.0f, 8.0f / r);
            pk = pk * wk; sh = shift * wk;
        }
        const float vfac = s[11] * (1.0f + 0.5f * pk);                    // roof pockets
        const float hp = hs - sh * rw;
        const float hvT = K.lopsided == 1 ? hv - 0.5f * hp : hv;    // mouths: taller on one side
        const float v2 = hvT / vfac;
        const float l2 = std::max(0.0f, hhx * hhx + hhy * hhy + hhz * hhz - hs * hs + hp * hp) + v2 * v2;
        const float len = sqrtf(l2);
        const float rubble = K.rubble > 0.0f ? K.rubble * std::max(0.0f, rub) : 0.0f; // mouths: rubble mounds on the floor (<= ~0.3 m)
        const float levK = K.fixedLevel >= 0.0f ? K.fixedLevel : lev;      // mouths: a predictable, level floor (no tilt), so
        const float tiltK = K.tilt == 1 ? tilt : 0.0f;                     //   the opening meets the ground and stays open
        const float flo = K.floorR > 0.0f ? K.floorR * r : levK * rw;      // chambers: a level floor 0.4 r down, so boulders sit on it
        static const bool floorTest = !(getenv("RAYLIBGAME_CAVE_FLOORCUT") && getenv("RAYLIBGAME_CAVE_FLOORCUT")[0] == '0'); // (#1116 isolation, CPU only)
        const float floorCut = !floorTest && hall ? -1e9f : (0.0f - hv) - flo * s[11] + 0.5f * tiltK * hp + rubble;
        // (#1022, user) Heavy, jagged 3D noise grows the wall inward: none inside half the bore (a clear core; the floor
        // stays the floor), up to ~0.6 of it near the wall. Voids behind the faces come from the field falling again
        // further out along a ray from the axis, i.e. from the noise's radial change: the noise is looked up at a point
        // squeezed radially toward the skeleton's wall (radial distance x 0.1 around it), so it changes at full rate
        // across the wall (jagged faces) but 10x slower outward (solid rock behind them, no shells or floating pieces).
        // Only in the shell where it can matter (inside half the bore it is 0; 40 m out the distance is never used).
        float intrude = 0.0f;
        static const int wallNoiseTest = getenv("RAYLIBGAME_CAVE_WALLNOISE") ? atoi(getenv("RAYLIBGAME_CAVE_WALLNOISE")) : 1; // (#1116 isolation, CPU only: 0 none, 2 none in chambers)
        if (len > 0.5f * rw && len < rw + 40.0f && wallNoiseTest != 0 && !(wallNoiseTest == 2 && hall)) {
            const float hl2 = hx * hx + hy * hy + hz * hz;
            const float hl = sqrtf(hl2);
            if (hl > 1e-3f) {
                const float sc = 0.1f + 0.9f * rw / (K.slot == 1 ? len : hl);       // (#1076: a slot squeezes in its own measure, cavekinds.h)
                const float px = s[0] + abx * t + hx * sc, py = s[1] + aby * t + hy * sc, pz = s[2] + abz * t + hz * sc;
                // (#1022, user 2026-11-20) Large irregular outcrops: rock forms ~9 m (2 octaves) and creases ~3.2 m (|n|: hard
                // edges), weights 2.9 / 0.8. RAYLIBGAME_CAVE_WALLS=0: the walls as first merged (v22: ~3 m forms in 3 octaves,
                // ~1 m creases in 2, 2.6 / 1.4).
                const bool v22 = gCaveWalls == 0;
                const int o3 = v22 ? 3 : 2, o1 = v22 ? 2 : 1;
                const float f3 = v22 ? 24.5f : 7.8f, f1 = v22 ? 135.0f : 47.0f;
                const float g3 = v22 ? 2.6f : 2.9f, g1 = v22 ? 1.4f : 0.8f;
                const float r3 = N.det.fractal(o3, px * f3 + 101.0f, py * f3, pz * f3);
                const float r1 = N.b.fractal(o1, px * f1 + 7.0f, py * f1, pz * f1);
                const float g1k = g1 * K.crease;                               // (#2431: chambers 0.5, the kind table)
                const float wn = std::max(0.0f, 0.35f + g3 * r3 + g1k * (0.3f - fabsf(r1)));
                const float fa = (len - 0.5f * rw) / (0.4f * rw);
                const float fc = std::clamp(fa, 0.0f, 1.0f);
                const float fade = fc * fc * (3.0f - 2.0f * fc);
                static const float hallRa = getenv("RAYLIBGAME_CAVE_HALL_NOISE_RA") ? (float)atof(getenv("RAYLIBGAME_CAVE_HALL_NOISE_RA")) : 4.0f; // (#1116: 8 -> 4 m, floating 1500 -> 722 m^3 with the swell fix; the env is CPU only, tuning)
                const float cap = ki == (int)CaveKind::Chamber ? hallRa : K.outcropCap; // (the env tunes only chambers' cap, CPU only; its default = the table's 4)
                const float ra = cap > 0.0f ? std::min(rw, cap) : rw;          // chambers: outcrops at most passage-sized (else tens of metres)
                intrude = K.intrude * ra * fade * wn;
            }
        }
        // (#2025) smooth-min merge (k = kSminK): removes rock thinner than ~2.5 m between two bores (#2431: per sample).
        // RAYLIBGAME_CAVE_MINWALL=0: the old plain min. Not in the bake cache key (caves are carved per sample).
        static const float sminK = getenv("RAYLIBGAME_CAVE_MINWALL") && getenv("RAYLIBGAME_CAVE_MINWALL")[0] == '0' ? 0.0f : kSminK;
        const float cand = std::max(len - rw + intrude, floorCut);
        if (sminK > 0.0f) {
            const float sminH = std::clamp(0.5f + 0.5f * (cand - m) / sminK, 0.0f, 1.0f);
            m = cand + sminH * (m - cand) - sminK * sminH * (1.0f - sminH);
        } else {
            m = std::min(m, cand);
        }
    }
    return m;
}

// (#615 step 1) The caves: worm tunnels (with #549's mouth regions and their collapsing thin roofs, kept closed in wet
// lowlands by #971) and caverns. The same operations in the same order as terrain.glsl's caveDistance (bit-exact).
float PlanetField::caveDistance(Vector3 p, float d, float depth, float surface, float fp, const Column3D* col, CaveHit* hit, float* solidOut) const {
    if (solidOut) *solidOut = -1e9f;
    // Caves, from a few metres down to 20 m above the mantle (which stays intact). Each cave shape is
    // its own distance field in metres, combined with min(): rock density grows with depth, so
    // subtracting a fixed amount would only carve shallow caves.
    // - Worm tunnels (~14 m radius) where both cave fields cross zero: at 1/150 m the fields change
    //   ~0.01 per metre, so (t - kTunnelLevel) * 100 ~ metres from the tunnel wall.
    // - Caverns: rare chambers tens of metres across where a low-frequency field peaks, 30 m+ down.
    // Coarse LOD samples can't resolve them, so both fade out there.
    const float caveWeight = std::clamp(2.0f - fp / 8.0f, 0.0f, 1.0f);
    if (CavesGraph()) { // (#615 step 2) graph tunnels (never at the surface: no mouths yet) and the caverns
        float m = 1e9f;
        if (caveWeight > 0.0f && depth > -12.0f && d > mantleRadius + kDepth.mantleClearance) { // (#615 step 3: up to the surface at mouths)
            if (depth > -12.0f) {
                const float* segData = tlCaveSegs ? tlCaveSegs->data() : nullptr;
                int n = tlCaveSegs ? (int)(tlCaveSegs->size() / 24) : 0;
                if (!tlCaveSegs) { // a single sample: this 256 m cell's list, kept per thread (reach 36 m: any footprint that carves),
                    // binned (#1037) into 8^3 bins of 32 m, each a contiguous copy of the segments whose box overlaps it, so a
                    // sample tests only its bin's few instead of the whole cell's. The same result: CaveGraphDistance uses only
                    // segments whose box holds q, and every one of those overlaps q's bin (min / max don't depend on order).
                    constexpr int kBins = 8;
                    constexpr float kBin = kCaveCell / kBins;
                    struct CaveBins { std::vector<float> own, binned; std::vector<int> binStart; }; // (#1133, #485: MinGW frees thread_local storage before running its destructor at thread exit: never destroyed)
                    thread_local CaveBins* bins = nullptr; if (!bins) bins = new CaveBins(); auto& own = bins->own; auto& binned = bins->binned; auto& binStart = bins->binStart; // binStart: kBins^3 + 1 offsets (in segments) into binned
                    thread_local int ok = 0, kx = 0, ky = 0, kz = 0; thread_local unsigned kseed = 0, kepoch = 0; thread_local bool kbaked = false; thread_local const void* kf = nullptr;
                    const int cx = (int)floorf(p.x / kCaveCell), cy = (int)floorf(p.y / kCaveCell), cz = (int)floorf(p.z / kCaveCell);
                    const Vector3 lo = { cx * kCaveCell, cy * kCaveCell, cz * kCaveCell };
                    if (!ok || cx != kx || cy != ky || cz != kz || kseed != fieldSeed || kf != this || kepoch != caveEpoch || kbaked != (erosion() != nullptr)) { // (#1055: + epoch, bake)
                        GatherCaveSegs(*this, fieldSeed, lo, Vector3AddValue(lo, kCaveCell), 36.0f, own);
                        const int ns = (int)(own.size() / 24);
                        auto binRange = [&](const float* s, int a, int& b0, int& b1) {
                            const float l = a == 0 ? lo.x : a == 1 ? lo.y : lo.z;
                            b0 = std::clamp((int)floorf((s[12 + a] - l) / kBin), 0, kBins - 1);
                            b1 = std::clamp((int)floorf((s[16 + a] - l) / kBin), 0, kBins - 1);
                        };
                        std::vector<int> count(kBins * kBins * kBins + 1, 0);
                        for (int pass = 0; pass < 2; ++pass) {                  // count, then fill
                            if (pass == 1) {
                                binStart.assign(kBins * kBins * kBins + 1, 0);
                                for (int b = 0; b < kBins * kBins * kBins; ++b) binStart[b + 1] = binStart[b] + count[b];
                                binned.assign((size_t)binStart.back() * 24, 0.0f);
                                std::fill(count.begin(), count.end(), 0);
                            }
                            for (int i = 0; i < ns; ++i) {
                                const float* s = own.data() + 24 * i;
                                int x0, x1, y0, y1, z0, z1; binRange(s, 0, x0, x1); binRange(s, 1, y0, y1); binRange(s, 2, z0, z1);
                                for (int z = z0; z <= z1; ++z) for (int y = y0; y <= y1; ++y) for (int x = x0; x <= x1; ++x) {
                                    const int b = (z * kBins + y) * kBins + x;
                                    if (pass == 1) std::copy(s, s + 24, binned.begin() + (size_t)(binStart[b] + count[b]) * 24);
                                    ++count[b];
                                }
                            }
                        }
                        ok = 1; kx = cx; ky = cy; kz = cz; kseed = fieldSeed; kf = this; kepoch = caveEpoch; kbaked = erosion() != nullptr;
                    }
                    const int bx = std::clamp((int)floorf((p.x - lo.x) / kBin), 0, kBins - 1);
                    const int by = std::clamp((int)floorf((p.y - lo.y) / kBin), 0, kBins - 1);
                    const int bz = std::clamp((int)floorf((p.z - lo.z) / kBin), 0, kBins - 1);
                    const int b = (bz * kBins + by) * kBins + bx;
                    segData = binned.data() + (size_t)binStart[b] * 24;
                    n = binStart[b + 1] - binStart[b];
                }
                if (n > 0) {
                    float sol = -1e9f;
                    // (#1037) A single sample's list holds boxes grown by 36 m (any footprint that carves); a segment matters to
                    // this sample's density only within the meshing reach (2 x fp + 2, at least 4 m: the solids' -4 cut). Out of a
                    // segment's shape box by d, its distance is >= 0.59 d - 2.57 and its solid < -4 (bores flat <= 1, so at most
                    // x1.5 tall with roof pockets; radius <= 8 m; mouths' lopsided height x0.89; #1052 corrected the #1037 bound,
                    // which assumed x1.05), so testing the box shrunk to 1.7 x that reach + 4.5 m changes no density but skips
                    // most noise lookups in rock near caves. Blocks: 0.
                    const float keep = std::max(2.0f * std::max(fp, 1.0f) + 2.0f, 4.0f) * 1.7f + 4.5f;
                    const float shrink = tlCaveSegs ? 0.0f : std::max(0.0f, 36.0f - keep);
                    m = CaveGraphDistance(CaveNoises{ cavesA, cavesB, detail, caverns, caveMouths }, p, segData, n, sol, shrink) + (1.0f - caveWeight) * 20.0f;
                    if (solidOut && sol > -1e8f) *solidOut = sol - (1.0f - caveWeight) * 20.0f;
                    if (hit && m < 1e8f) hit->kind = 1;
                }
            }
            // (#1058) No noise caverns with graph caves: chambers in the graph replace them (RAYLIBGAME_CAVES=0 keeps them).
        }
        return m;
    }
    // Cave mouths (Plan 5 C): in some regions (~15%) tunnels may reach up through the surface, so caves are found
    // by walking; elsewhere they stay 5 m+ down. Only looked up for shallow samples.
    float caveTop = 5.0f;
    float mouth = 0.0f; // #549: in mouth regions tunnels open at full width where they meet the surface (no grille)
    if (depth < 14.0f && depth > -14.0f && caveWeight > 0.0f && !moon) {
        mouth = Smoothstep(0.3f, 0.45f, caveMouths.fractal(1, p.x, p.y, p.z));
        // (#971) wet lowlands keep their roofs: no mouth there (the GPU reads the same interpolated column, terrain.glsl)
        if (mouth > 0.0f) mouth = mouth * (1.0f - (col ? col->wet : caveWetColumn(Vector3Scale(p, 1.0f / d), surface - radius)));
        caveTop = 5.0f - 7.5f * mouth;
    }
    if (hit) hit->mouth = mouth;
    // #549 (playtest 8): a tunnel running just under the ground left a roof thin enough for the surface noise to punch
    // rows of small holes through it (the grille), and tor slabs bridged the mouth. In mouth regions a roof thinner than
    // kRoof collapses: every sample over the tunnel whose roof (its depth + its distance to the tunnel) is that thin is
    // carved. The roof depth is about the same all down a column, so whole columns open, with clean edges; up to the
    // tops of tors (14 m) so slabs over a collapsed roof go too.
    constexpr float kRoof = 4.0f;
    const float gate = mouth > 0.0f ? -14.0f : caveTop;
    float m = 1e9f;                                            // metres to the nearest cave wall (< 0 inside)
    if (caveWeight > 0.0f && depth > gate && d > mantleRadius + kDepth.mantleClearance) {
        const float near = 2.0f * std::max(fp, 1.0f) + 2.0f; // farther than this from a cave = plain rock for meshing
        const float reach = mouth > 0.0f ? std::max(near, kRoof + 1.0f - depth) : near; // a thin roof's samples too
        // A tunnel needs both fields near zero: if the first alone rules one out, skip the second.
        const float a = fabsf(cavesA.fractal(2, p.x, p.y, p.z));
        if ((a - kTunnelLevel) * 100.0f <= reach) {
            float top = std::clamp((depth - caveTop) / 8.0f, 0.0f, 1.0f);
            top = top + (1.0f - top) * mouth;
            const float fade = top * std::min(1.0f, (d - mantleRadius - kDepth.mantleClearance) / kDepth.mantleFade);
            const float t = std::max(a, fabsf(cavesB.fractal(2, p.x, p.y, p.z)));
            m = (t - kTunnelLevel) * 100.0f + (1.0f - fade * caveWeight) * 20.0f;
            if (hit) hit->kind = 1;
            if (mouth > 0.0f && m > 0.0f) {
                const float roof = depth + m;
                const float c = mouth * std::clamp((kRoof + 1.0f - roof) * 0.5f, 0.0f, 1.0f);
                m = m + (-2.0f - m) * c;
                if (hit && c > 0.0f) hit->collapsed = true;
            }
        }
        if (depth > kDepth.noiseCavernMin && d > mantleRadius + kDepth.noiseCavernMantle) { // (terrain.glsl mirrors kDepth)
            const float fade = std::min(1.0f, (depth - kDepth.noiseCavernMin) / kDepth.noiseCavernFade) * std::min(1.0f, (d - mantleRadius - kDepth.noiseCavernMantle) / kDepth.noiseCavernFade);
            const float c = caverns.fractal(2, p.x, p.y * 1.4f, p.z); // a little flattened: wider than tall
            const float mc = (kCavernLevel - c) * 120.0f + (1.0f - fade * caveWeight) * 30.0f;
            if (hit && mc < m) hit->kind = 2;
            m = std::min(m, mc);
        }
    }
    return m;
}

// Everything after the height map, shared by single samples and blocks so both agree exactly.
float PlanetField::densityNear(Vector3 p, float d, float surface, float fp, const Column3D* col, bool caves) const {
    float v = ISO_LEVEL + DENSITY_GRADIENT * (surface - d);
    const float depth = surface - d;
    if (depth < kBand3DBelow && depth > -kBand3DAbove) v += DENSITY_GRADIENT * terrain3D(p, d, surface, fp, col); // hills, cliffs, overhangs
    // (#1438) faded out in river channels: the detail and the rock features refilled the 1 m channel over its water
    float river = std::fabs(depth) < 14.0f ? (col ? col->river : riverChannel(Vector3Scale(p, 1.0f / d))) : 0.0f;
    if (fabsf(depth) < 6.0f) v += DENSITY_GRADIENT * 1.5f * (1.0f - river) * detail.fractalLimited(2, fp, p.x, p.y * 1.3f, p.z); // crags, overhangs
    if (depth < 3.0f && depth > -14.0f) {
        const float m = rockFeature(p, d, surface, fp) - 16.0f * river; // (#1438) none in a channel
        if (m > -4.0f) v = std::max(v, ISO_LEVEL + DENSITY_GRADIENT * m);
    }
    // (#4835) Stone size classes merge like the boulders; stoneField gates and fades.
    if (depth < 3.0f && depth > -14.0f) {
        const float m = stoneField(p, d, surface, fp) - 16.0f * river; // (#6097) none in a channel
        if (m > -4.0f) v = std::max(v, ISO_LEVEL + DENSITY_GRADIENT * m);
    }
    // Caves (#615 step 1: one shared caveDistance, bit-exact with terrain.glsl's): carved where under the meshing reach.
    if (caves) {
        float solid = -1e9f;
        const float m = caveDistance(p, d, depth, surface, fp, col, nullptr, &solid);
        const float near = 2.0f * std::max(fp, 1.0f) + 2.0f; // farther than this from a cave = plain rock for meshing
        if (m < near) v = std::min(v, ISO_LEVEL + DENSITY_GRADIENT * m);
        if (solid > -4.0f) v = std::max(v, ISO_LEVEL + DENSITY_GRADIENT * solid); // (#615 step 3) rubble aprons, after the carve
    }
    // Floating islands (Plan 5 C, rare): only for samples well above the ground.
    if (caves && depth < -15.0f && !moon) { const float m = floatingIsland(p, d); if (m > -4.0f) v = std::max(v, ISO_LEVEL + DENSITY_GRADIENT * m); }
    return v;
}

void PlanetField::baseDensityBlock(Vector3 o, float stride, int S, float fp, float* out) const {
    BlockGrid g;
    if (!prepareBlock(o, stride, S, fp, g)) { DensityField::baseDensityBlock(o, stride, S, fp, out); return; }
    sampleBlock(o, stride, S, fp, g, out);
}

bool PlanetField::blockIslands(Vector3 o, float stride, int S, std::vector<float>& out, int maxCells) const {
    out.clear();
    if (moon) return true;
    // The cells of the samples' sea-level points: bounded by the cells of the block corners' projections
    // (a block is small next to a 4 km cell, so its projection is close to the corners' box).
    const float ext = stride * (float)(S - 1);
    int lo[3] = { INT32_MAX, INT32_MAX, INT32_MAX }, hi[3] = { INT32_MIN, INT32_MIN, INT32_MIN };
    for (int k = 0; k < 8; ++k) {
        const Vector3 q = { o.x + ((k & 1) ? ext : 0.0f), o.y + ((k & 2) ? ext : 0.0f), o.z + ((k & 4) ? ext : 0.0f) };
        const float d = Vector3Length(q);
        if (d < 1.0f) return false;
        const Vector3 s = Vector3Scale(q, radius / d);
        const int c[3] = { (int)floorf(s.x / kIslandCell), (int)floorf(s.y / kIslandCell), (int)floorf(s.z / kIslandCell) };
        for (int a = 0; a < 3; ++a) { lo[a] = std::min(lo[a], c[a] - 1); hi[a] = std::max(hi[a], c[a] + 1); }
    }
    if ((hi[0] - lo[0] + 1) * (hi[1] - lo[1] + 1) * (hi[2] - lo[2] + 1) > maxCells) return false;
    for (int z = lo[2]; z <= hi[2]; ++z)
        for (int y = lo[1]; y <= hi[1]; ++y)
            for (int x = lo[0]; x <= hi[0]; ++x) {
                IslandInfo is;
                if (!IslandInCell(*this, x, y, z, is)) continue;
                const float e[12] = { (float)x, (float)y, (float)z, 1.0f, is.dir.x, is.dir.y, is.dir.z, is.waist, is.r, is.depth, 0.0f, 0.0f };
                out.insert(out.end(), e, e + 12);
            }
    return true;
}

namespace {
// (#5412) The height lattice, shared by the block sampler (the mesh) and point queries (collision): the face a block
// takes, its node spacing, and the one interpolation.
struct LatticeFace { Vector3 n, t1, t2; int face; };
// The cube face of a block's centre.
LatticeFace LatticeFaceOf(Vector3 c) {
    const int ax = fabsf(c.x) >= fabsf(c.y) && fabsf(c.x) >= fabsf(c.z) ? 0 : fabsf(c.y) >= fabsf(c.z) ? 1 : 2;
    const float sgn = (ax == 0 ? c.x : ax == 1 ? c.y : c.z) >= 0.0f ? 1.0f : -1.0f;
    const int face = ax * 2 + (sgn > 0.0f ? 1 : 0);
    if (ax == 0) return { { sgn, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, face };
    if (ax == 1) return { { 0, sgn, 0 }, { 0, 0, 1 }, { 1, 0, 0 }, face };
    return { { 0, 0, sgn }, { 1, 0, 0 }, { 0, 1, 0 }, face };
}
// Spaced at the footprint (>= 1 m) at the face centre, not the stride: nodes finer than 1 m (for edits)
// interpolate a height map that has no finer detail anyway. Gnomonic spacing tightens toward the face edges.
double LatticeSpacing(float stride, float fp, float radius) { return (double)std::max(stride, fp) / radius; }
// Bilinear between the rows r0 = (v00, v10) and r1 = (v01, v11), added to base (terrain_density.comp adds in this order).
void LatticeLerp(float base, const float* r0, const float* r1, const PlanetField::Column3D* c0, const PlanetField::Column3D* c1,
                 float au, float av, float& out, PlanetField::Column3D& col) {
    out = base + (r0[0] * (1 - au) + r0[1] * au) * (1 - av) + (r1[0] * (1 - au) + r1[1] * au) * av;
    col.mask = (c0[0].mask * (1 - au) + c0[1].mask * au) * (1 - av) + (c1[0].mask * (1 - au) + c1[1].mask * au) * av;
    col.wet = (c0[0].wet * (1 - au) + c0[1].wet * au) * (1 - av) + (c1[0].wet * (1 - au) + c1[1].wet * au) * av; // (#971) as the GPU
    col.river = (c0[0].river * (1 - au) + c0[1].river * au) * (1 - av) + (c1[0].river * (1 - au) + c1[1].river * au) * av; // (#1438) as the GPU
    col.f = (c0[0].f * (1 - au) + c0[1].f * au) * (1 - av) + (c1[0].f * (1 - au) + c1[1].f * au) * av;
}
// p's place in a block's grid and the values there.
void LatticeRead(const PlanetField::BlockGrid& g, Vector3 p, float base, float& out, PlanetField::Column3D& col) {
    const float s = Vector3DotProduct(p, g.n);
    const float fu = std::clamp(Vector3DotProduct(p, g.t1) / s / g.su - g.i0, 0.0f, (float)(g.nu - 1) - 1e-3f);
    const float fv = std::clamp(Vector3DotProduct(p, g.t2) / s / g.sv - g.j0, 0.0f, (float)(g.nv - 1) - 1e-3f);
    const int iu = (int)fu, iv = (int)fv;
    const size_t k = (size_t)iv * g.nu + iu;
    LatticeLerp(base, &g.h[k], &g.h[k + g.nu], &g.cols[k], &g.cols[k + g.nu], fu - iu, fv - iv, out, col);
}
} // namespace

// One node of a face's global lattice, shared with the blocks that use it (stacked blocks of a column read the same nodes).
void PlanetField::latticeNode(Vector3 n, Vector3 t1, Vector3 t2, int face, long long i, long long j, double du, float fp, float& h, Column3D& col) const {
    GridNodeCache::Key key{ i, j, 0u, face, (uint64_t)caveEpoch * 2u + (caveBaked() ? 1u : 0u) };
    memcpy(&key.fp, &fp, sizeof(float));
    GridNodeCache::Shard& sh = gridCache->shardOf(key);
    {
        std::lock_guard<std::mutex> lock(sh.m);
        if (auto it = sh.map.find(key); it != sh.map.end()) { h = it->second.h; col = it->second.col; return; }
    }
    const float u = (float)(i * du), v = (float)(j * du); // from the global index: identical in every block
    const Vector3 gdir = Vector3Normalize(Vector3Add(n, Vector3Add(Vector3Scale(t1, u), Vector3Scale(t2, v))));
    h = elevation(gdir, fp);
    col = terrain3DColumn(gdir, h); // the 3D band's column strength, once per node
    col.wet = caveWetColumn(gdir, h); // (#971)
    col.river = riverChannel(gdir); // (#1438)
    std::lock_guard<std::mutex> lock(sh.m);
    if (sh.map.size() >= GridNodeCache::kShardCap) sh.map.clear();
    sh.map.emplace(key, GridNodeCache::Node{ h, col });
}

float PlanetField::pointSurface(Vector3 p, float& surface, Column3D& col) const {
    // The level-0 chunk holding p, and its block as the mesher takes it (the face from the block's centre, not from p).
    const float size = kVoxelSize * (float)CHUNK_SIZE;
    const ChunkBlock b = ChunkBlockOf({ 0, (int)floorf(p.x / size), (int)floorf(p.y / size), (int)floorf(p.z / size) });
    const LatticeFace f = LatticeFaceOf(Vector3AddValue(b.origin, 0.5f * (b.stride * (float)(b.E - 1))));
    const double du = LatticeSpacing(b.stride, b.footprint, radius);
    const float s = Vector3DotProduct(p, f.n);
    const float fu = Vector3DotProduct(p, f.t1) / s / (float)du, fv = Vector3DotProduct(p, f.t2) / s / (float)du;
    const long long i = (long long)floorf(fu), j = (long long)floorf(fv);
    // The last cells this thread read (collision asks the same few over and over): no lock, no hash map.
    struct Cell { uint64_t ver; long long i, j; int face; float h[4]; Column3D col[4]; };
    thread_local Cell cells[256];
    const uint64_t ver = (uint64_t)caveEpoch * 2u + (caveBaked() ? 1u : 0u); // never 0: an empty entry matches nothing
    Cell& c = cells[((uint64_t)i * 31u + (uint64_t)j + (uint64_t)f.face * 97u) & 255u];
    if (c.ver != ver || c.i != i || c.j != j || c.face != f.face) {
        for (int k = 0; k < 4; ++k) latticeNode(f.n, f.t1, f.t2, f.face, i + (k & 1), j + (k >> 1), du, b.footprint, c.h[k], c.col[k]);
        c.ver = ver; c.i = i; c.j = j; c.face = f.face;
    }
    LatticeLerp(radius, &c.h[0], &c.h[2], &c.col[0], &c.col[2], fu - (float)i, fv - (float)j, surface, col);
    return b.footprint;
}

bool PlanetField::prepareBlock(Vector3 o, float stride, int S, float fp, BlockGrid& g) const {
    if (sandbox) return false; // #662: per sample (the plane is cheap; the GPU path is off too)
    const float ext = stride * (float)(S - 1);
    const Vector3 c = { o.x + 0.5f * ext, o.y + 0.5f * ext, o.z + 0.5f * ext };
    const float dc = sqrtf(c.x * c.x + c.y * c.y + c.z * c.z), halfDiag = 0.8661f * ext;
    const float outer = radius + maxElevation, inner = radius + minElevation;
    // Blocks wholly outside the surface band take the cheap per-sample paths anyway; blocks too large
    // for a tangent-plane grid (near the centre) fall back to the per-sample loop too.
    // (#2744) Not the blocks under the lowest ground that still reach over the mantle: since #2070 caves run there (the
    // bottom ~160 m), and without a grid such a block took the whole CPU path, its samples each looking up their own cave
    // cell (a 36 m block across a cell border regathered the cell's list on every row: ~10x a gridded cave block) and its
    // vertices each asking the height map for their depth. With a grid it is sampled like any other block (its samples
    // under the band never read the grid, on the CPU and in terrain_density.comp alike) and its vertices read the grid.
    // RAYLIBGAME_DEEP_GRID=0: as before (A/B).
    const bool underBand = dc + halfDiag < inner - 4.0f;
    if (dc - halfDiag > outer + 4.0f || (underBand && (!DeepGridOn() || dc + halfDiag < mantleRadius)) || halfDiag > 0.5f * dc) return false;
    // Height map on a gnomonic grid tangent at the block centre's direction: every sample along the
    // same line of sight from the planet centre shares one height, so a 35^3 block needs ~35^2
    // height evaluations instead of 35^3. Bilinear interpolation at one stride spacing is accurate
    // to centimetres (the finest height detail kept at this footprint is >= 2 strides long).
    // The plane is the cube face of the block's direction and the nodes sit on that face's global lattice (#251):
    // neighbouring blocks of a level share their nodes, so the interpolated surface is one function across them.
    // A grid tangent at each block's own centre interpolated a shared border from different nodes, and where the
    // height map kinks (pond bowls and banks, river beds) the borders disagreed: cracks along chunk seams. Only
    // the 12 cube edges still join two lattices.
    const LatticeFace face = LatticeFaceOf(c);
    const Vector3 n = face.n, t1 = face.t1, t2 = face.t2;
    float umin = 1e30f, umax = -1e30f, vmin = 1e30f, vmax = -1e30f;
    for (int k = 0; k < 8; ++k) {
        const Vector3 q = { o.x + ((k & 1) ? ext : 0.0f), o.y + ((k & 2) ? ext : 0.0f), o.z + ((k & 4) ? ext : 0.0f) };
        const float s = Vector3DotProduct(q, n);
        if (s <= 1e-3f) return false; // reaches past the face's hemisphere (only huge blocks): the per-sample path
        const float u = Vector3DotProduct(q, t1) / s, v = Vector3DotProduct(q, t2) / s;
        umin = std::min(umin, u); umax = std::max(umax, u); vmin = std::min(vmin, v); vmax = std::max(vmax, v);
    }
    const double du = LatticeSpacing(stride, fp, radius);
    const long long i0 = (long long)floor(umin / du) - 1, j0 = (long long)floor(vmin / du) - 1;
    const int nu = (int)std::min<long long>(256, (long long)ceil(umax / du) + 2 - i0), nv = (int)std::min<long long>(256, (long long)ceil(vmax / du) + 2 - j0);
    const float su = (float)du, sv = (float)du;
    std::vector<float>& h = g.h;
    std::vector<Column3D>& cols = g.cols;
    h.assign((size_t)nu * nv, 0.0f);
    cols.assign((size_t)nu * nv, Column3D{});
    for (int j = 0; j < nv; ++j)
        for (int i = 0; i < nu; ++i) latticeNode(n, t1, t2, face.face, i0 + i, j0 + j, du, fp, h[(size_t)j * nu + i], cols[(size_t)j * nu + i]);
    g.n = n; g.t1 = t1; g.t2 = t2;
    // (#2152) The first node's global index, not its coordinate: a sample's grid position is (u / su) - i0, where u / su
    // depends on the sample alone and the subtraction is exact, so every block puts a shared sample at the same spot. With
    // (u - umin) / su, each block's float umin rounded differently and neighbours interpolated their shared samples up to
    // ~0.1 m apart on cliffs: the overlap clip (world.cpp) then showed sky through the seam.
    g.i0 = (float)i0; g.j0 = (float)j0; g.su = su; g.sv = sv; g.nu = nu; g.nv = nv;
    return true;
}


bool PlanetField::gridSurface(const BlockGrid& g, Vector3 p, float& elev, Column3D& col) const {
    const float d = sqrtf(p.x * p.x + p.y * p.y + p.z * p.z);
    // (#2744) Under the band too: the density there doesn't read the grid, but a vertex's depth (ore, strata) is the same
    // interpolation; without it every vertex under the lowest ground asked the height map.
    if (g.nu < 2 || g.nv < 2 || (d < radius + minElevation - 4.0f && !DeepGridOn()) || d > radius + maxElevation + 4.0f) return false;
    if (Vector3DotProduct(p, g.n) <= 0.0f) return false;
    LatticeRead(g, p, 0.0f, elev, col);
    return true;
}

void PlanetField::sampleBlock(Vector3 o, float stride, int S, float fp, const BlockGrid& g, float* out) const {
    std::vector<float> caveSegs; // (#615 step 2) the block's cave segments: the same list the GPU gets (blockCaveSegs)
    if (CavesGraph()) blockCaveSegs(o, stride, S, fp, caveSegs, INT32_MAX);
    CaveSegScope caveScope(CavesGraph() ? &caveSegs : nullptr);
    const float outer = radius + maxElevation, inner = radius + minElevation;
    size_t idx = 0;
    for (int z = 0; z < S; ++z)
        for (int y = 0; y < S; ++y)
            for (int x = 0; x < S; ++x, ++idx) {
                const Vector3 p = { o.x + x * stride, o.y + y * stride, o.z + z * stride };
                const float d = sqrtf(p.x * p.x + p.y * p.y + p.z * p.z);
                if (d > outer + 4.0f) { out[idx] = ISO_LEVEL + DENSITY_GRADIENT * (outer - d); continue; }
                float surface = inner;
                Column3D col;
                if (d >= inner - 4.0f) LatticeRead(g, p, radius, surface, col);
                out[idx] = densityNear(p, d, surface, fp, &col);
            }
}

// ---------------------------------------------------------------------------------------------
// Biomes (Plan 5 B)
// ---------------------------------------------------------------------------------------------

const char* BiomeName(Biome b) {
    static const char* names[(int)Biome::Count] = { "Ocean", "Jungle", "Savanna", "Desert", "Badlands", "Forest", "Meadow", "Swamp", "Taiga", "Tundra", "Alpine", "Polar" };
    return (int)b < (int)Biome::Count ? names[(int)b] : "?";
}

PlanetField::Climate PlanetField::climateAt(Vector3 dir, float elev) const {
    Climate c;
    if (moon) { c.temp = -20.0f; c.moist = 0.0f; return c; }
    const float lat = fabsf(dir.y);
    const float bs = 1.0f / std::max(gen.biomeSize, 0.1f); // #504: larger biomes = the climate noise stretched
    const float x = dir.x * radius * bs, y = dir.y * radius * bs, z = dir.z * radius * bs;
    // Warm at the equator, cold at the poles; 6.5 C colder per km of height; regional patches +-7 C.
    c.temp = 30.0f - 44.0f * (lat * sqrtf(lat)) - 6.5f * std::max(elev, 0.0f) / 1000.0f + 7.0f * tempNoise.fractal(2, x, y, z);
    // Moisture: regional wet and dry patches, wetter in the lowlands near the sea.
    c.moist = 0.5f + 0.85f * moistNoise.fractal(3, x, y, z) + 0.08f * (1.0f - Smoothstep(10.0f, 150.0f, elev)); // noise sits mostly in +-0.4
    c.moist += 0.15f * (gen.waterCycle - 1.0f); // #637: a busier water cycle, wetter climates (biomes follow)
    c.moist = std::clamp(c.moist, 0.0f, 1.0f);
    return c;
}

Biome PlanetField::biomeOf(const Climate& c, float elev) const {
    if (moon) return Biome::Polar;
    if (elev < 0.0f) return Biome::Ocean;
    if (c.temp < -12.0f) return Biome::Polar;
    if (elev > 850.0f) return Biome::Alpine;
    if (c.temp < -2.0f) return Biome::Tundra;
    if (c.temp < 7.0f) return c.moist > 0.3f ? Biome::Taiga : Biome::Tundra;
    if (c.temp < 19.0f) {
        if (c.moist < 0.33f) return Biome::Meadow;
        if (c.moist > 0.74f && elev < 90.0f) return Biome::Swamp;
        return Biome::Forest;
    }
    if (c.moist < 0.24f) return Biome::Desert;
    if (c.moist < 0.37f) return Biome::Badlands;
    if (c.moist < 0.58f) return Biome::Savanna;
    if (c.moist > 0.8f && elev < 70.0f) return Biome::Swamp;
    return Biome::Jungle;
}

Biome PlanetField::biomeAt(Vector3 dir, float elev) const {
    Climate c = climateAt(dir, elev);
    // A fine wobble (~90 m) on the climate: neighbouring biomes interleave over ~100-150 m at a border.
    const float j = biomeJitter.fractal(2, dir.x * radius, dir.y * radius, dir.z * radius);
    c.temp += 1.2f * j;
    c.moist += 0.035f * j;
    return biomeOf(c, elev);
}

float PlanetField::biomeJitterAt(Vector3 dir) const { return biomeJitter.fractal(2, dir.x * radius, dir.y * radius, dir.z * radius); }

float PlanetField::variantU(Vector3 dir) const { return variantU(dir, biomeJitterAt(dir)); }

float PlanetField::variantU(Vector3 dir, float j) const {
    const float bs = 1.0f / std::max(gen.biomeSize, 0.1f); // larger biomes, larger variant patches
    const float x = dir.x * radius, y = dir.y * radius, z = dir.z * radius;
    // The fine border wobble (as biomeAt's) so variants interleave over ~100 m instead of meeting on a line.
    const float v = variantNoise.fractal(2, x * bs, y * bs, z * bs) + 0.02f * j;
    if (v <= variantQ[0]) return 0.0f;
    if (v >= variantQ[64]) return 0.999999f;
    const int k = (int)(std::upper_bound(variantQ, variantQ + 65, v) - variantQ) - 1; // variantQ[k] <= v < variantQ[k + 1]
    const float span = variantQ[k + 1] - variantQ[k];
    return std::min(0.999999f, (k + (span > 0.0f ? (v - variantQ[k]) / span : 0.0f)) / 64.0f);
}

int PlanetField::variantOf(Biome type, const Climate& c, float elev, float u) const {
    const BiomeVariantTable& t = BiomeVariants();
    const std::vector<int>& ids = t.byType[(int)type];
    if (ids.size() <= 1) return t.base(type);
    int k = 0;
    while (k + 1 < (int)ids.size() && u >= t.bandHi[ids[k]]) ++k;
    for (int n = 0; n < (int)ids.size(); ++n) { // a failed gate: the next band (the base, first, has none)
        const int id = ids[(k + n) % ids.size()];
        if (t.defs[id].admits(elev, c.temp, c.moist)) return id;
    }
    return ids[0];
}

int PlanetField::variantAt(Vector3 dir, float elev) const { return variantAt(dir, elev, dir); }

int PlanetField::variantAt(Vector3 dir, float elev, Vector3 uDir) const { return variantAt(dir, elev, uDir, climateAt(dir, elev)); }

int PlanetField::variantAt(Vector3 dir, float elev, Vector3 uDir, Climate c) const { return variantAt(dir, elev, uDir, c, biomeJitterAt(dir)); }

int PlanetField::variantAtKnown(Vector3 dir, float elev, Climate c, float j) const {
    c.temp += 1.2f * j;
    c.moist += 0.035f * j;
    return variantOf(biomeOf(c, elev), c, elev, variantU(dir, j));
}

int PlanetField::variantAt(Vector3 dir, float elev, Vector3 uDir, Climate c, float j) const { // j as biomeAt's
    c.temp += 1.2f * j;
    c.moist += 0.035f * j;
    return variantOf(biomeOf(c, elev), c, elev, variantU(uDir));
}

static void SpawnRingDirs(Vector3 t1, Vector3 t2, Vector3* out) {
    for (int k = 0; k < 8; ++k) {
        const float a = k * PI / 4.0f;
        out[k] = Vector3Normalize(Vector3Add(Vector3Scale(t1, det::Cosf(a)), Vector3Scale(t2, det::Sinf(a))));
    }
}

Vector3 PlanetField::findSpawnDir(unsigned int seed) const {
    const RawRocks raw; // (#5829) the clearings are placed from the start: it can't depend on them
    const char* se = getenv("RAYLIBGAME_SPAWN_SCORE");
    const bool scoreOn = !se || strcmp(se, "0") != 0;
    std::mt19937 rng(seed ^ 0x5eedu);
    std::uniform_real_distribution<float> unit(0.0f, 1.0f);
    Vector3 best = { 0, 1, 0 };
    float bestScore = -1e30f;
    std::vector<Vector3> spots;
    spots.reserve(12);
    // (#2824) A kept pick skips the search too: the search alone held a join's frame 1.5 s on the main thread (-O1, loaded).
    static std::mutex m; static std::map<std::pair<uint64_t, unsigned int>, Vector3> cache;
    const auto key = std::make_pair(cacheVer(), seed);
    bool kept = false;
    if (scoreOn) {
        std::lock_guard<std::mutex> lock(m);
        if (const auto it = cache.find(key); it != cache.end()) { best = it->second; kept = true; }
    }
    for (int attempt = 0; !kept && attempt < 4000; ++attempt) {
        // Temperate band: 25-45 degrees north or south.
        const float lat = (25.0f + 20.0f * unit(rng)) * DEG2RAD * (unit(rng) < 0.5f ? 1.0f : -1.0f);
        const float lon = unit(rng) * 2.0f * PI;
        const Vector3 dir = { det::Cosf(lat) * det::Cosf(lon), det::Sinf(lat), det::Cosf(lat) * det::Sinf(lon) };
        const float e = elevation(dir);
        if (moon || e < 8.0f || e > 400.0f) continue;
        // Slope from the height a few metres away in two tangent directions.
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(dir, { 0, 1, 0 }));
        const Vector3 t2 = Vector3CrossProduct(t1, dir);
        const float step = 4.0f, ang = step / (radius + e);
        const float e1 = elevation(Vector3Normalize(Vector3Add(dir, Vector3Scale(t1, ang))));
        const float e2 = elevation(Vector3Normalize(Vector3Add(dir, Vector3Scale(t2, ang))));
        const Vector3 normal = Vector3Normalize(Vector3Subtract(dir, Vector3Add(Vector3Scale(t1, (e1 - e) / step), Vector3Scale(t2, (e2 - e) / step))));
        const float slope = 1.0f - Vector3DotProduct(normal, dir);
        if (slope > 0.05f) continue;
        const Vector3 surface = Vector3Scale(dir, radius + e - 0.3f);
        if (materialLod(surface, 1.0f, 0.0f, normal) != VoxelMaterial::Grass) continue;
        // Solid underfoot (caves and ravines carve the density, not the height map).
        bool solid = true;
        for (float depth : { 1.0f, 3.0f, 6.0f, 12.0f })
            if (baseDensity(Vector3Scale(dir, radius + e - depth)) < ISO_LEVEL) { solid = false; break; }
        if (!solid) continue;
        // Prefer flat, low ground: good enough is good enough.
        // Start in a temperate forest or meadow (Plan 5 B); other biomes only when none is found.
        const Biome b = biomeAt(dir, e);
        const bool temperate = b == Biome::Forest || b == Biome::Meadow;
        if (scoreOn && temperate) { spots.push_back(dir); if (spots.size() == 12) break; }
        const float score = -slope * 100.0f - e * 0.01f - (temperate ? 0.0f : 1000.0f);
        if (score > bestScore) { bestScore = score; best = dir; }
        if (!scoreOn && slope < 0.01f && temperate) break;
    }
    if (scoreOn && !spots.empty()) {
        std::lock_guard<std::mutex> lock(m);
        auto it = cache.find(key);
        if (it == cache.end()) {
            Vector3 pick = spots.front();
            float pickScore = spawnScore(pick);
            for (size_t n = 1; n < spots.size(); ++n) {
                const float sc = spawnScore(spots[n]);
                if (sc > pickScore) { pickScore = sc; pick = spots[n]; }
            }
            it = cache.emplace(key, pick).first;
        }
        best = it->second;
    }
    if (gSpawnPond && !moon) { // bench override: the rim of the nearest pond within 6 km (cached per field)
        static std::mutex m; static std::unordered_map<uint64_t, Vector3> cache; // (by cacheVer)
        std::lock_guard<std::mutex> lock(m);
        auto it = cache.find(cacheVer());
        if (it == cache.end()) {
            const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(best, { 0, 1, 0 })), t2 = Vector3CrossProduct(t1, best);
            float bestDist = 1e30f; Vector3 rim = best;
            for (int pass = 0; pass < 2 && bestDist > 1e29f; ++pass) // 6 km at 24 m; then 20 km at 60 m (#360)
                for (float e = pass ? -20000.0f : -6000.0f; e <= (pass ? 20000.0f : 6000.0f); e += pass ? 60.0f : 24.0f)
                for (float nn = pass ? -20000.0f : -6000.0f; nn <= (pass ? 20000.0f : 6000.0f); nn += pass ? 60.0f : 24.0f) {
                    const float dist = sqrtf(e * e + nn * nn);
                    if (dist >= bestDist) continue;
                    const Vector3 d = Vector3Normalize(Vector3Add(best, Vector3Add(Vector3Scale(t1, e / radius), Vector3Scale(t2, nn / radius))));
                    const WaterSource ws = waterSourceAt(d);
                    if (ws.kind != 3) continue;
                    bestDist = dist;
                    const Vector3 out = Vector3Normalize(Vector3CrossProduct(ws.pondDir, { 0, 1, 0 }));
                    rim = getenv("RAYLIBGAME_POND_CENTRE") ? ws.pondDir : Vector3Normalize(Vector3Add(ws.pondDir, Vector3Scale(out, ws.pondR / radius))); // (centre: #367 checks)
                }
            it = cache.emplace(cacheVer(), rim).first;
        }
        return it->second;
    }
    if (gSpawnBiome >= 0 && gSpawnBiome < (int)Biome::Count) { // bench override: start in that biome (cached per field)
        static std::mutex m; static std::unordered_map<uint64_t, Vector3> cache; // (by cacheVer)
        std::lock_guard<std::mutex> lock(m);
        auto it = cache.find(cacheVer());
        if (it == cache.end()) it = cache.emplace(cacheVer(), nearestBiomeDir(best, (Biome)gSpawnBiome)).first;
        return it->second;
    }
    if (gSpawnVariant >= 0) { // ...or that biome variant (#1977)
        static std::mutex m; static std::unordered_map<uint64_t, Vector3> cache; // (by cacheVer)
        std::lock_guard<std::mutex> lock(m);
        auto it = cache.find(cacheVer());
        if (it == cache.end()) {
            it = cache.emplace(cacheVer(), nearestVariantDir(best, gSpawnVariant)).first;
            const Vector3 d = it->second;
            printf("bench: --bench-biome: start in %s, %.1f km from the default start%s\n", BiomeVariantName(variantAt(d, elevation(d))),
                   ArcAngle(d, best) * radius / 1000.0f, variantAt(d, elevation(d)) == gSpawnVariant ? "" : " (none found: the default start)");
        }
        return it->second;
    }
    return best;
}

float PlanetField::spawnScore(Vector3 dir) const {
    const float e = elevation(dir);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(dir, { 0, 1, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, dir);
    Vector3 tang[8];
    SpawnRingDirs(t1, t2, tang);
    int flat = 0;
    for (int k = 0; k < 8; ++k)
        for (float r = 50.0f; r <= 300.0f; r += 50.0f) {
            const Vector3 p = Vector3Normalize(Vector3Add(dir, Vector3Scale(tang[k], r / radius)));
            const float pe = elevation(p);
            if (pe <= 0.0f) continue;
            const float step = 4.0f, ang = step / (radius + pe);
            const float e1 = elevation(Vector3Normalize(Vector3Add(p, Vector3Scale(t1, ang))));
            const float e2 = elevation(Vector3Normalize(Vector3Add(p, Vector3Scale(t2, ang))));
            const Vector3 normal = Vector3Normalize(Vector3Subtract(p, Vector3Add(Vector3Scale(t1, (e1 - pe) / step), Vector3Scale(t2, (e2 - pe) / step))));
            if (1.0f - Vector3DotProduct(normal, p) <= 0.05f) ++flat;
        }
    const float flatPts = 25.0f * (float)flat / 48.0f;
    int waterM = -1;
    for (float r = 50.0f; r <= 300.0f && waterM < 0; r += 50.0f)
        for (int k = 0; k < 8; ++k)
            if (waterSourceAt(Vector3Normalize(Vector3Add(dir, Vector3Scale(tang[k], r / radius)))).kind >= 1) { waterM = (int)r; break; }
    const float waterPts = waterM >= 0 ? 20.0f + 10.0f * (1.0f - (float)waterM / 300.0f) : 0.0f;
    static const char* tierIds[] = { "iron", "copper", "tin", "coal" };
    int tierIndex[4] = { -1, -1, -1, -1 };
    for (float d = 5.0f; d <= 40.0f; d += 5.0f) {
        const int k = oreKind(Vector3Scale(dir, radius + e - d), d);
        if (k < 0) continue;
        const OreDef* o = Ores_Get(k);
        if (!o) continue;
        for (int n = 0; n < 4; ++n) if (o->id == tierIds[n]) { tierIndex[n] = k; break; }
    }
    int tiers = 0;
    for (int n = 0; n < 4; ++n) if (tierIndex[n] >= 0) ++tiers;
    const float orePts = 5.0f * (float)tiers;
    return flatPts + waterPts + orePts;
}

// The nearest deep patch of biome b (the same biome 200 m out on four sides) to home, from 60k random directions;
// home if none. Used by --bench-biome (gSpawnBiome).
Vector3 PlanetField::nearestBiomeDir(Vector3 home, Biome b) const {
    return nearestDeepDir(home, [&](Vector3 d, float e) { return biomeAt(d, e) == b; });
}

Vector3 PlanetField::nearestVariantDir(Vector3 home, int variant) const {
    return nearestDeepDir(home, [&](Vector3 d, float e) { return variantAt(d, e) == variant; });
}

Vector3 PlanetField::nearestDeepDir(Vector3 home, const std::function<bool(Vector3, float)>& is) const {
    std::mt19937 rng(11);
    std::uniform_real_distribution<float> u(-1.0f, 1.0f);
    float best = -2.0f;
    Vector3 out = home;
    for (int i = 0; i < 60000; ++i) {
        Vector3 d = { u(rng), u(rng), u(rng) };
        if (Vector3LengthSqr(d) > 1.0f || Vector3LengthSqr(d) < 1e-4f) continue;
        d = Vector3Normalize(d);
        const float close = Vector3DotProduct(d, home);
        if (close <= best) continue;
        const float e = elevation(d, 32.0f);
        if (e < 6.0f || !is(d, e)) continue;
        if (inlandWaterNear(d, 0)) continue; // #1937: an inland lake is not a deep patch of the biome
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(d, { 0, 1, 0 })), t2 = Vector3CrossProduct(t1, d);
        bool deep = true;
        for (int s = 0; s < 4 && deep; ++s) {
            const Vector3 q = Vector3Normalize(Vector3Add(d, Vector3Scale(s < 2 ? t1 : t2, (s & 1 ? 200.0f : -200.0f) / radius)));
            deep = is(q, elevation(q, 32.0f));
        }
        if (deep) { best = close; out = d; }
    }
    return out;
}

// The surface material of a stratum's rock (#587; soft rock is plain rock).
static VoxelMaterial RockMaterialOf(RockType r) {
    switch (r) {
        case RockType::Granite: return VoxelMaterial::Granite;
        case RockType::Basalt: return VoxelMaterial::Basalt;
        case RockType::Sandstone: return VoxelMaterial::Sandstone;
        case RockType::Limestone: return VoxelMaterial::Limestone;
        case RockType::Marble: return VoxelMaterial::Marble;
        case RockType::Shale: return VoxelMaterial::Shale;
        default: return VoxelMaterial::Rock;
    }
}

VoxelMaterial PlanetField::materialSkyHinted(Vector3 p, float base, float fp, Vector3 normal, float& sky, const float* elevHint, const Column3D* colHint) const {
    sky = 1.0f;
    const float d = sqrtf(p.x * p.x + p.y * p.y + p.z * p.z);
    if (d < mantleRadius + 0.5f || d < 1e-3f) { sky = 0.0f; return VoxelMaterial::Rock; } // mantle: always deep underground
    // Depth below the original surface, from the height map (the density is no measure of depth
    // here: cave tunnels take the minimum with it, so cave walls stay rock rather than topsoil).
    // `base` (the unedited density) tells undug ground (near the iso level) from dug-out ground.
    const Vector3 up = { p.x / d, p.y / d, p.z / d };
    const float surfaceElevation = elevHint ? *elevHint : elevation(up, fp);
    // Against the surface this LOD meshes, moved by the 3D terrain band (a carved alcove 10 m under the
    // height map is open air, not buried rock: it keeps its sky light and surface materials).
    const float depth = radius + surfaceElevation - d + terrain3D(p, d, radius + surfaceElevation, fp, colHint);
    // A coarse LOD mesh strays from the height map it approximates by up to a couple of samples, so
    // its "depth" must allow for that, or whole patches of surface read as buried (black, no sun) and
    // take underground materials (seen from orbit as black triangles on peaks and rings along the grid).
    // On steep ground a vertex a sample off sideways stands up to (footprint x gradient) under the height map: the slack
    // grows as the surface tilts (#541: steep rock walls at mid range read as half-buried - dark blotches, no sky).
    const float upDot = std::max(0.25f, Vector3DotProduct(normal, up));
    const float slack = fp > 1.0f ? 2.0f * fp / upDot : 0.0f;
    sky = std::clamp(1.0f - (depth - 2.0f - slack) / 8.0f, 0.0f, 1.0f); // buried more than ~10 m: no sky (caves, deep pits)
    if (moon) return depth < 2.5f + slack ? VoxelMaterial::Regolith : (oreKind(p, depth) >= 0 ? VoxelMaterial::Ore : VoxelMaterial::Rock); // grey dust over rock; (#1276) ore pockets under the dust
    // Bare rock is its stratum's (#587): granite, basalt, sandstone, limestone, marble, or plain (soft) rock.
    auto rockHere = [&] { return RockMaterialOf(rockTypeAt(p, depth, fp < 4.0f)); }; // (fine beds only where the mesh can hold them)
    if (depth < -15.0f) return Vector3DotProduct(normal, up) > 0.35f ? VoxelMaterial::Grass : rockHere(); // floating islands: turf on top, rock beneath
    // (#1591) How far up a volcano this is (0 off one, 1 at the vent); only the surface asks
    const float vw = depth < 2.5f + slack && gen.volcanoes ? volcanoWeight(p) : 0.0f;
    // Outcrops and boulders are bare rock (snow still caps them up high, below); a volcano's upper cone has its own ground.
    if (depth < 2.5f + slack && surfaceElevation < 1050.0f && vw <= 0.5f && rockFeature(p, d, radius + surfaceElevation, fp) > -0.35f) return rockHere();
    if (depth < 2.5f + slack) {
        // Surface biome from height above sea level, latitude, slope and a climate wobble. The top
        // ~0.6 m is the surface material; below it a soil layer (dirt under grass, sand under sand,
        // gravel under scree), then rock.
        const float wobble = climate.fractal(2, p.x, p.y, p.z);
        const float lat = fabsf(up.y);                                     // 0 at the equator, 1 at the poles
        const float slope = 1.0f - std::clamp(Vector3DotProduct(normal, up), -1.0f, 1.0f); // 0 flat .. 1 vertical
        const float e = surfaceElevation;
        const bool skin = depth < 0.6f + slack;
        // Snow (#548, user 2026-11-16): today's altitude, varied along the slopes - shaded (poleward-facing) slopes hold it
        // ~120 m lower, sunny ones lose it ~120 m higher, steep faces shed it (up to +300 m), and a fine noise makes the
        // edge ragged. Ice only in the coldest hollows: high, flattish and shaded (cirque floors), plus the polar caps.
        Vector3 pole = { -up.x * up.y, 1.0f - up.y * up.y, -up.z * up.y };   // the tangent toward the nearer pole
        const float pl = Vector3Length(pole);
        pole = pl > 1e-4f ? Vector3Scale(pole, (up.y >= 0.0f ? 1.0f : -1.0f) / pl) : Vector3{ 0, 0, 0 };
        const float shade = std::clamp(Vector3DotProduct(normal, pole) * 3.0f, -1.0f, 1.0f); // +1 facing the pole
        const float ragged = 45.0f * climate.fractal(2, p.x * 25.0f, p.y * 25.0f, p.z * 25.0f);
        // (#1591) A volcano's heat keeps its upper cone bare: the snow line climbs toward the vent (w 0 at the foot, 1 at the
        // vent), so the cone stands dark above a snowy skirt. GUESS values.
        const float snowLine = 1050.0f + 150.0f * wobble - 120.0f * shade + std::min(300.0f, 900.0f * slope) + ragged
                             + 3000.0f * std::clamp((vw - 0.4f) / 0.4f, 0.0f, 1.0f);
        if (lat > 0.93f + 0.03f * wobble) return VoxelMaterial::Ice;                                         // polar cap
        if (vw > 0.5f) {
            // (#1591) Volcanic ground: the crater floor's level patches a glowing lava crust (walkable, hot); ash and scoria
            // round the vent; basalt flanks with ash drifts lower down. Basalt under the skin.
            const float patch = climate.fractal(2, p.x * 6.0f + 91.0f, p.y * 6.0f, p.z * 6.0f);
            if (vw > 0.94f && slope < 0.2f && patch > -0.1f) return skin ? VoxelMaterial::Lava : VoxelMaterial::Basalt;
            if (vw > 0.78f) return skin ? VoxelMaterial::Ash : VoxelMaterial::Basalt;
            if (e < snowLine) return skin && patch > 0.25f ? VoxelMaterial::Ash : VoxelMaterial::Basalt;
        }
        if (e > snowLine + 250.0f && slope < 0.06f && shade > -0.2f) return VoxelMaterial::Ice;              // cold hollows
        if (lat > 0.82f + 0.08f * wobble + 0.02f * ragged / 45.0f || e > snowLine) return skin ? VoxelMaterial::Snow : rockHere(); // rock under the snow (ice only in the hollows)
        // Inland water (#609, playtest 8: "rivers should replace existing terrain materials in the shape that already exists"):
        // a material swap on the ground as it lies, by how wet it is - its height over the water, its distance from the
        // water's edge (scaled to the river: a trickle wets almost nothing) and how fast the reach runs. No band of a fixed
        // width: every edge is a threshold on a smooth wetness dithered by a fine (~1.5 m) and a coarse (~15 m) noise, so
        // the per-vertex materials blend into ragged, mottled edges instead of a line. Beds by flow speed (#595): river
        // stones in fast reaches, sand with gravel bars at a moderate pace, silt and sand in slow ones, clay under the skin
        // (#206: digging a river bed finds clay); lakes and ponds keep clay with gravel bars in the deeper middle.
        constexpr float kWetReach = 60.0f; // m: floodplains and wet shores at most this far out
        // Under sea level only a bed with inland water over it (#940: a river reaching the coast through a swamp, its bed
        // a metre under the sea's level, read as beach sand - no clay to dig); the sea floor by a river mouth stays the sea's.
        auto inlandBedBelowSea = [&] { if (e <= -12.0f || !inlandWaterNear(up, 0.0f)) return false; const float w0 = waterElevation(up, fp); return w0 != kNoWater && w0 > 0.0f && e < w0; };
        if ((e > 0.0f || inlandBedBelowSea()) && inlandWaterNear(up, kWetReach)) {
            const RiverNetwork::NaturalScope natural; // a river dried by a dam keeps its bed and banks (#656)
            const RiverNetwork* net = rivers();
            const RiverNetwork::Hit rh = net && fp < 128.0f ? net->nearest(up, kWetReach + 50.0f) : RiverNetwork::Hit{};
            const float w = waterElevation(up, fp);
            const float fine = rocks.fractal(2, p.x * 14.0f + 97.0f, p.y * 14.0f, p.z * 14.0f);   // ~1.5 m mottling
            const float patch = rocks.fractal(2, p.x * 1.5f + 311.0f, p.y * 1.5f, p.z * 1.5f);    // ~15 m patches
            const float mid = rocks.fractal(2, p.x * 3.7f + 53.0f, p.y * 3.7f, p.z * 3.7f);       // ~6 m
            // The edges' threshold noise: mostly the ~6 m one, so an edge is a smooth wandering curve at the vertices (the
            // 1.5 m one alone flipped single vertices: stair steps); the shader's height blend frays it at the pixel scale.
            const float dither = 0.25f * fine + 0.5f * mid + 0.25f * patch;
            const float flat = Vector3DotProduct(normal, up);
            // A bed's skin is thicker than the turf's: a coarse mesh across a rapid's step strays up to ~1 m under the height map, and
            // its lower vertices read as buried clay (round terracotta patches in the bed). Digging a bed still finds clay.
            const bool bedSkin = depth < 1.2f + slack;
            // Speed class of the reach: 0 fast (stones), 1 moderate (sand, gravel), 2 slow (silt, mud).
            const int speed = !rh.found ? 2 : rh.slope > 0.015f ? 0 : rh.slope > 0.003f ? 1 : 2;
            // The ground right at the waterline: cobbles by fast water, sand at a moderate pace, mud with sand by slow water.
            auto waterline = [&]() {
                if (!bedSkin) return speed == 0 ? VoxelMaterial::Gravel : VoxelMaterial::Clay;
                if (speed == 0) return fine > 0.4f ? VoxelMaterial::Gravel : VoxelMaterial::Pebbles;
                if (speed == 1) return fine > 0.3f ? VoxelMaterial::Gravel : VoxelMaterial::Sand;
                return patch + 0.5f * fine > 0.15f ? VoxelMaterial::Sand : VoxelMaterial::Mud;
            };
            // The river's size: 0 for a trickle (half width 0.8 m at a head), 1 from ~6 m.
            const float size = rh.found ? std::clamp((rh.halfWidth - 0.8f) / 5.2f, 0.0f, 1.0f) : 1.0f;
            // How much beach the bank has here (0..1): patches along the river (grass meets the water in some, a strand in
            // others), more by slow water, less by fast; on gentle ground the same height band spreads wider by itself.
            const float beach = std::clamp(0.45f + 1.3f * patch + 0.5f * mid + (speed == 2 ? 0.25f : speed == 0 ? -0.25f : 0.0f), 0.0f, 1.0f);
            bool keepCover = false; // a shallow margin that keeps the ground's own cover (turf to the water's edge)
            // In a lake's water a river's channel is the lake's floor (#634: river stones and silt showed on lake floors where a
            // stream enters or leaves; its pieces cross the lake at the lake's level).
            float lakeLv = 0.0f, lakeOut = 0.0f;
            const bool inLake = net && fp < 1024.0f && net->lakeAt(up, lakeLv, lakeOut) && lakeOut < RiverNetwork::kLakeMargin;
            if (w != kNoWater && e < w) { // under the water (ground just over it is the bank's, below: its beach varies)
                const float deep = w - e; // the water's depth over this ground
                const bool river = !inLake && rh.found && rh.dist < rh.halfWidth * 1.05f && fabsf(rh.level - w) < 1.5f; // (a pond in a river stands a little over it)
                // The shallow margin (up to ~0.45 m deep, by the beach and ragged) is the waterline's ground - by a small
                // stream mostly the meadow's own turf, by a river where it has no beach - and the bed beyond it by the speed.
                if (deep < 0.06f + 0.4f * beach * (0.6f + dither)) {
                    keepCover = river && skin && (dither + 0.5f > 0.3f + 1.4f * size || beach < 0.2f + 0.3f * dither);
                    if (!keepCover) return waterline();
                } else {
                    if (!bedSkin) return VoxelMaterial::Clay;
                    if (river && speed == 0) return fine > 0.45f ? VoxelMaterial::Gravel : VoxelMaterial::Pebbles;
                    if (river && speed == 1) return deep > 0.6f && patch + 0.4f * fine > 0.2f ? VoxelMaterial::Gravel : VoxelMaterial::Sand;
                    if (river) return patch + 0.4f * fine > 0.3f ? VoxelMaterial::Sand : VoxelMaterial::Silt;
                    return deep > 1.4f && patch > 0.25f ? VoxelMaterial::Gravel : VoxelMaterial::Clay;
                }
            }
            if (!keepCover && !inLake && rh.found && rh.dist > rh.halfWidth * 0.9f) {
                // Beside a river.
                const float edge = std::max(0.0f, rh.dist - rh.halfWidth); // m out from the water's edge
                const float over = e - rh.level;                            // m over the water
                // The waterline: a thin wet margin, 0.3 m by a trickle to ~2.5 m by a river (none to ~3.5 m by the beach), only
                // near the water's own height.
                const float wl = (0.3f + 2.2f * size) * (0.1f + 1.3f * beach);
                const float wet = (1.0f - Smoothstep(0.0f, wl, edge)) * (1.0f - Smoothstep(0.1f, (0.5f + 0.4f * size) * (0.3f + 1.2f * beach), over));
                if (over > -0.5f && wet > 0.5f + 0.7f * dither) return waterline();
                // Floodplain silt: only by real rivers, on flat ground barely over the water, in ragged patches thinning
                // out with the distance and the height; none by streams.
                const float reach = size * size * (rh.halfWidth + 15.0f);
                const float high = 0.3f + 1.2f * size;
                const float plain = (1.0f - Smoothstep(0.3f * reach, reach, edge)) * (1.0f - Smoothstep(0.4f * high, high, over));
                if (skin && flat > 0.97f && reach > 1.0f && over > -0.3f && plain > 0.55f + 0.5f * patch + 0.4f * fine) return VoxelMaterial::Silt;
            }
            // Lake and pond shores: wet mud and sand by the height over the level, ragged.
            if (skin && flat > 0.9f) {
                float lv, lo;
                if (net && fp < 1024.0f && net->lakeAt(up, lv, lo) && lo < 2.0f * RiverNetwork::kLakeMargin && e > lv - 0.5f) {
                    const float wet = 1.0f - Smoothstep(0.1f, 0.9f, e - lv);
                    if (wet > 0.5f + 0.7f * dither) return patch + 0.5f * fine > 0.2f ? VoxelMaterial::Sand : VoxelMaterial::Mud;
                }
                float pondWet = 0.0f;
                if (fp < 96.0f)
                    ForPondCellsNear(Vector3Scale(up, radius), kPondReach, [&](int x, int y, int z) {
                        const Pond pd = pondOfCell(x, y, z);
                        if (!pd.exists) return;
                        const float dist = Vector3Distance(up, pd.dir) * radius;
                        const float sr = pondShore(pd, up);
                        if (dist > sr * 0.9f && dist < sr + 6.0f && e > pd.level - 0.4f)
                            pondWet = std::max(pondWet, 1.0f - Smoothstep(0.1f, 0.8f, e - pd.level));
                    });
                if (pondWet > 0.5f + 0.7f * dither) return VoxelMaterial::Mud;
            }
        }
        if (slope > 0.45f) return rockHere();                                                               // cliffs: bare stone
        if (e < -80.0f) return VoxelMaterial::Gravel;                                                        // deep sea floor
        // Beaches, shallows: a ragged edge (#609: the smooth climate wobble alone drew the sand's edge as a line).
        if (e < 7.5f + 4.0f * wobble && e < 6.0f + 4.0f * wobble + 1.5f * rocks.fractal(2, p.x * 6.0f + 53.0f, p.y * 6.0f, p.z * 6.0f)) return VoxelMaterial::Sand;
        // Biomes (Plan 5 B). The terrain shader tints each by the climate (red sand in the badlands,
        // dry grass on the savanna, dark mud in swamps).
        const Biome biome = biomeAt(up, e);
        if (biome == Biome::Desert) return VoxelMaterial::Sand;                                              // dunes all the way down
        if (biome == Biome::Badlands) return slope > 0.18f ? rockHere() : skin ? VoxelMaterial::Sand : rockHere(); // red sand over banded rock
        if (slope > 0.3f || e > 800.0f + 100.0f * wobble) return VoxelMaterial::Gravel;                     // scree, alpine
        if (biome == Biome::Tundra) return skin ? VoxelMaterial::Gravel : VoxelMaterial::Regolith;          // tundra: stony ground over dirt
        if (biome == Biome::Swamp) { // mud flats between the reeds: clay (#206), and clay under the swamp's turf
            if (skin && rocks.fractal(1, p.x * 0.12f, p.y * 0.12f, p.z * 0.12f) > 0.15f + 0.2f * rocks.fractal(2, p.x * 14.0f + 97.0f, p.y * 14.0f, p.z * 14.0f)) return VoxelMaterial::Clay; // ragged edges (#609)
            if (!skin) return VoxelMaterial::Clay;
        }
        // Grassland. Grass is a state of the generated surface (#1085): the band within ~1 m of the density surface, and the
        // height map's 0.6 m skin, read as turf (the mesh strays from the height map, which used to bare patches of dirt); an
        // edit that exposes or makes ground writes bare dirt over it in the material channel (TerrainDeltas::apply), so a dig
        // never shows turf. (The skin stays: the spawn search, trees and other height-map samplers read it - without it seed
        // 42's start moved to frozen tundra.)
        const bool natural = base < ISO_LEVEL + DENSITY_GRADIENT * (1.0f + slack);
        if (natural && slope < 0.3f) return VoxelMaterial::Grass;
        if (skin) return VoxelMaterial::Grass;
        // Rare small clay pockets in the dirt (#206: a dry start can still find clay by digging), a metre or two across.
        if (rocks.fractal(2, p.x * 0.35f + 731.0f, p.y * 0.35f, p.z * 0.35f) > 0.42f) return VoxelMaterial::Clay;
        return VoxelMaterial::Regolith;                                                                     // grassland over dirt
    }
    // (#1471) An icicle or an ice column of a frozen passage is ice all through (dug into as well), and before the ores:
    // no ore pocket shows in one. (The depths: the ice caves' band below, kIceMinDepth to frozenMax + kIceEdge.)
    if (depth > 10.0f && depth < kDepth.frozenMax + 20.0f && CavesGraph() && IceFormAt(*this, fieldSeed, p)) return VoxelMaterial::Ice;
    // Ore: deposits of one kind, and scattered pockets of the common ores (oreKind).
    if (depth > 3.0f && oreKind(p, depth) >= 0) return VoxelMaterial::Ore;
    // (#2737) Ice caves: in the Frozen underground region (underground.h) the natural walls and floors of a cave (undug
    // ground at the cave's surface, too deep for the sky) are ice in ragged ~8 m patches: nearly all of the floor, where
    // the cold air pools, about half of the walls, little of the roof. The region is per 256 m cell: it is read at a
    // point moved up to kIceEdge m by a ~45 m noise, so the ice ends in a ragged edge and not on a cell's face.
    // Materials only: the density, and so every cave's shape, stays as it was. RAYLIBGAME_ICE_CAVES=0: none (A/B). GUESSES.
    static const bool iceCavesOn = !(getenv("RAYLIBGAME_ICE_CAVES") && getenv("RAYLIBGAME_ICE_CAVES")[0] == '0');
    // (#1471) Fungal caves: in the Fungal region the same surfaces carry a glowing fungal mat (Mycelium) in ragged patches:
    // most of the floor, about a quarter of the walls, almost none of the roof; ragged at the region's edge as the ice is.
    // RAYLIBGAME_FUNGAL_CAVES=0: none (A/B). GUESSES.
    static const bool fungalCavesOn = !(getenv("RAYLIBGAME_FUNGAL_CAVES") && getenv("RAYLIBGAME_FUNGAL_CAVES")[0] == '0');
    // (#1471) Geothermal vent fields: in the Volcanic region, from kVentMinDepth down, fields ~40 m across where the cave's
    // floor and lower walls are crusted with yellow sulfur (SulfurCrust); rare in the shallow caves, a quarter of the
    // ground or so from the middle band down, where the heat with depth starts (#1472). RAYLIBGAME_VENT_FIELDS=0: none. GUESSES.
    static const bool ventFieldsOn = !(getenv("RAYLIBGAME_VENT_FIELDS") && getenv("RAYLIBGAME_VENT_FIELDS")[0] == '0');
    // (#1471) Salt caverns: in the Salt region (old evaporite beds under dry ground) the cave cuts through level seams of
    // rock salt a metre or two thick (SaltCrust: about a third of the heights, the seams' levels drifting over ~60 m), and
    // salt crusts much of the floor; on the dry walls between the seams nitre grows in powdery patches (NitreCrust).
    // RAYLIBGAME_SALT_CAVES=0: none. GUESSES.
    static const bool saltCavesOn = !(getenv("RAYLIBGAME_SALT_CAVES") && getenv("RAYLIBGAME_SALT_CAVES")[0] == '0');
    constexpr float kIceMinDepth = 10.0f, kIceEdge = 20.0f, kVentMinDepth = 40.0f;
    const bool iceBand = iceCavesOn && depth > kIceMinDepth && depth < kDepth.frozenMax + kIceEdge;
    const bool fungalBand = fungalCavesOn && depth > kDepth.fungalMin - kIceEdge && depth < kDepth.fungalMax + kIceEdge;
    const bool ventBand = ventFieldsOn && depth > kVentMinDepth;
    const bool saltBand = saltCavesOn && depth > kDepth.saltMin - kIceEdge && depth < kDepth.saltMax + kIceEdge;
    if ((iceBand || fungalBand || ventBand || saltBand) && base < ISO_LEVEL + DENSITY_GRADIENT * (1.0f + slack)) {
        const Vector3 q = { p.x + kIceEdge * rocks.fractal(1, p.x * 0.5f + 419.0f, p.y * 0.5f, p.z * 0.5f),
                            p.y + kIceEdge * rocks.fractal(1, p.x * 0.5f, p.y * 0.5f + 419.0f, p.z * 0.5f),
                            p.z + kIceEdge * rocks.fractal(1, p.x * 0.5f, p.y * 0.5f, p.z * 0.5f + 419.0f) };
        const UndergroundRegion region = Underground_RegionAt(*this, q);
        if (iceBand && region == UndergroundRegion::Frozen) {
            const float patch = rocks.fractal(2, p.x * 3.0f + 173.0f, p.y * 3.0f, p.z * 3.0f);
            if (patch > -0.45f * Vector3DotProduct(normal, up)) return VoxelMaterial::Ice;
        }
        if (fungalBand && region == UndergroundRegion::Fungal) {
            const float mat = rocks.fractal(2, p.x * 3.0f + 611.0f, p.y * 3.0f, p.z * 3.0f) + 0.5f * rocks.fractal(2, p.x * 14.0f, p.y * 14.0f + 611.0f, p.z * 14.0f);
            if (mat > 0.3f - 0.55f * Vector3DotProduct(normal, up)) return VoxelMaterial::Mycelium;
        }
        if (ventBand && region == UndergroundRegion::Volcanic) {
            // The field: a ~40 m noise over a bar that falls from the shallow caves to the middle band.
            const float field = rocks.fractal(2, p.x * 0.6f + 907.0f, p.y * 0.6f, p.z * 0.6f);
            const float bar = 0.42f - 0.22f * Smoothstep(kVentMinDepth, kDepth.middle, depth);
            if (field > bar) {
                // (a fine noise breaks the crust up: bare rock shows through, more of it toward the field's edge)
                const float crust = rocks.fractal(2, p.x * 5.0f, p.y * 5.0f + 907.0f, p.z * 5.0f) + 0.5f * rocks.fractal(2, p.x * 14.0f + 907.0f, p.y * 14.0f, p.z * 14.0f)
                                    - 2.0f * (field - bar);
                if (crust < 0.1f + 0.5f * Vector3DotProduct(normal, up)) return VoxelMaterial::SulfurCrust;
            }
        }
        if (saltBand && region == UndergroundRegion::Salt) {
            const float facing = Vector3DotProduct(normal, up);
            // The seams: a noise of the height (`rocks` is a 1/22 m noise: x 4.4 is a seam every ~5 m) whose levels a
            // ~55 m noise shifts by up to 6 m.
            const float level = sqrtf(p.x * p.x + p.y * p.y + p.z * p.z) + 6.0f * rocks.fractal(1, p.x * 0.4f + 283.0f, p.y * 0.4f, p.z * 0.4f);
            const float seam = rocks.fractal(2, level * 4.4f, 283.0f, 0.0f);
            const float fine = rocks.fractal(2, p.x * 9.0f + 283.0f, p.y * 9.0f, p.z * 9.0f);
            if (seam + 0.15f * fine > 0.12f) return VoxelMaterial::SaltCrust;
            if (facing > 0.55f && rocks.fractal(2, p.x * 2.5f, p.y * 2.5f + 283.0f, p.z * 2.5f) + 0.4f * fine > -0.1f) return VoxelMaterial::SaltCrust; // the floor's crust
            if (fabsf(facing) < 0.5f && rocks.fractal(2, p.x * 3.5f, p.y * 3.5f, p.z * 3.5f + 283.0f) + 0.5f * fine > 0.4f) return VoxelMaterial::NitreCrust; // walls
        }
    }
    return rockHere();
}

Vector3 PlanetField::fallbackUp(Vector3 p) const {
    const float pl = sqrtf(p.x * p.x + p.y * p.y + p.z * p.z);
    return pl > 1e-6f ? Vector3{ p.x / pl, p.y / pl, p.z / pl } : Vector3{ 0, 1, 0 };
}

bool PlanetField::editable(Vector3 p) const {
    return p.x * p.x + p.y * p.y + p.z * p.z > mantleRadius * mantleRadius;
}

// ---------------------------------------------------------------------------------------------
// Chunk meshing (worker thread)
// ---------------------------------------------------------------------------------------------

ChunkBlock ChunkBlockOf(const NodeKey& key) {
    // Sample one extra layer on every side (E = S + 2 per axis): normals are central differences of
    // this grid, so they need no extra field evaluations, and neighbouring chunks see the same
    // samples on their shared face (consistent lighting across seams).
    ChunkBlock b;
    b.stride = (float)key.stride();
    b.E = CHUNK_SIZE + 4;
    b.origin = Vector3AddValue(key.origin(), -b.stride);
    // Footprint at least 1 m: the generated terrain keeps no detail finer than it had on the 1 m lattice
    // (finer nodes exist for edits: the dig spheres), and sub-metre octaves would only cost.
    b.footprint = std::max(b.stride, 1.0f);
    return b;
}

void BuildChunkMesh(const DensityField& field, const TerrainDeltas& deltas, ChunkMeshData& out) {
    const auto t0 = std::chrono::steady_clock::now();
    const ChunkBlock b = ChunkBlockOf(out.key);
    std::vector<float> base((size_t)b.E * b.E * b.E);
    // Planets: sample through the block's height grid (as baseDensityBlock does) and keep it for the materials (#148).
    PlanetField::BlockGrid grid;
    const auto* pf = dynamic_cast<const PlanetField*>(&field);
    const bool gridded = pf && pf->prepareBlock(b.origin, b.stride, b.E, b.footprint, grid);
    if (gridded) pf->sampleBlock(b.origin, b.stride, b.E, b.footprint, grid, base.data());
    else field.baseDensityBlock(b.origin, b.stride, b.E, b.footprint, base.data());
    BuildChunkMeshFromBase(field, deltas, out, base.data(), std::chrono::duration<float, std::milli>(std::chrono::steady_clock::now() - t0).count(), gridded ? &grid : nullptr);
}

// Sky light under overhangs (#369, Plan 8 item 2): the depth under the height map darkens caves and pits, but ground
// under rock that stands over it (a cliff lip, a 3D-band shelf, a tor, a dug-out hollow) read as open sky. Five short
// rays (up, and four tilted 45 degrees) through the block's own samples (edits included): the open share sets the light,
// the up ray counting double, so a shelter's mouth is dim and a few metres in is black. The up ray continues past the
// block through the full field to 12 m (so block borders don't show).
// #541: the rays start half a sample off the surface along the vertex normal and read the block trilinearly. They used to
// start on the vertex and take the nearest sample: on a steep wall a point a metre above a vertex rounded to the solid
// sample behind it about half the time once samples were 1-2 m apart, so mid-range cliffs read as roofed (dark blotches),
// up to the stride where the probe stops (a ring).
// (#899) A mesh vertex's depth under the surface (m), for the sky terms. Hinted: from the block's height grid (gridElev).
// Unhinted (dug ground, cave blocks on the CPU path): from the height map - it was 1e9 m, so those blocks skipped the
// opening and open-column terms while their hinted neighbours took them (a straight lit/dark step at the border).
// unhintedDepth false: as before (RAYLIBGAME_SKY_UNHINTED=0).
static float VertexDepth(const PlanetField* planet, bool hinted, float gridElev, Vector3 p, float stride, bool unhintedDepth) {
    if (!planet) return 1e9f;
    if (hinted) return planet->radius + gridElev - Vector3Length(p);
    if (!unhintedDepth) return 1e9f;
    return planet->radius + planet->elevation(Vector3Normalize(p), std::max(stride, 1.0f)) - Vector3Length(p);
}

// Solid at q, from a chunk build's own samples (`ext`: E per axis from `eo`, `stride` apart, edits included), trilinear.
// inside: q lies in the block (else the answer is false and the caller asks the field).
static bool BlockSolidAt(const float* ext, int E, Vector3 eo, float stride, Vector3 q, bool& inside) {
    const float fx = (q.x - eo.x) / stride, fy = (q.y - eo.y) / stride, fz = (q.z - eo.z) / stride;
    inside = fx >= 0.0f && fy >= 0.0f && fz >= 0.0f && fx <= E - 1.0f && fy <= E - 1.0f && fz <= E - 1.0f;
    if (!inside) return false;
    const int x0 = std::min((int)fx, E - 2), y0 = std::min((int)fy, E - 2), z0 = std::min((int)fz, E - 2);
    const float tx = fx - x0, ty = fy - y0, tz = fz - z0;
    auto A = [&](int x, int y, int z) { return ext[((size_t)z * E + y) * E + x]; };
    const float c00 = A(x0, y0, z0) + (A(x0 + 1, y0, z0) - A(x0, y0, z0)) * tx;
    const float c10 = A(x0, y0 + 1, z0) + (A(x0 + 1, y0 + 1, z0) - A(x0, y0 + 1, z0)) * tx;
    const float c01 = A(x0, y0, z0 + 1) + (A(x0 + 1, y0, z0 + 1) - A(x0, y0, z0 + 1)) * tx;
    const float c11 = A(x0, y0 + 1, z0 + 1) + (A(x0 + 1, y0 + 1, z0 + 1) - A(x0, y0 + 1, z0 + 1)) * tx;
    const float c0 = c00 + (c10 - c00) * ty, c1 = c01 + (c11 - c01) * ty;
    return c0 + (c1 - c0) * tz >= ISO_LEVEL;
}

static float OverheadOpenness(const DensityField& field, const TerrainDeltas& deltas, const float* ext, int E, Vector3 eo, float stride,
                              Vector3 p, Vector3 n, const PlanetField::Column3D* col, const float* elev, bool verifyOutside = false) {
    const float d = Vector3Length(p);
    if (d < 1e-3f) return 1.0f;
    const Vector3 up = Vector3Scale(p, 1.0f / d);
    p = Vector3Add(p, Vector3Scale(n, 0.5f * stride)); // clear of the vertex's own surface cell
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(up, t1);
    const Vector3 dirs[5] = { up,
        Vector3Normalize(Vector3Add(up, t1)), Vector3Normalize(Vector3Subtract(up, t1)),
        Vector3Normalize(Vector3Add(up, t2)), Vector3Normalize(Vector3Subtract(up, t2)) };
    // Past the block only where something can stand over the ground there: the 3D band (no column info:
    // assume so). On plain height-map ground nothing natural is above a surface vertex beyond its own block.
    const bool mayRoof = !col || col->mask > 0.0f;
    auto blockSolid = [&](Vector3 q, bool& inside) { return BlockSolidAt(ext, E, eo, stride, q, inside); };
    float open = 0.0f;
    for (int r = 0; r < 5; ++r) {
        bool blocked = false, inside = true;
        // Eight distances, closer together near the vertex (a low roof matters most), from clear of its own surface.
        static const float kDist[8] = { 1.0f, 1.5f, 2.0f, 3.0f, 4.0f, 6.0f, 8.0f, 12.0f };
        int k = 0;
        for (; k < 8 && !blocked; ++k) {
            if (blockSolid(Vector3Add(p, Vector3Scale(dirs[r], kDist[k])), inside)) blocked = true;
            if (!inside) break;
        }
        if (!blocked && !inside && r == 0 && (mayRoof || verifyOutside)) { // the up ray beyond the block: the rest from the field (#898: also for a buried vertex)
            // Straight up stays in this vertex's column, so with the column known (the block's grid) the surface is too:
            // densityNear skips the height map, which made full density() calls here the bulk of a build in the 3D band
            // (no erosion: "Preparing spawn" 8 s -> 40 s, #387).
            const auto* pf = (col && elev) ? dynamic_cast<const PlanetField*>(&field) : nullptr;
            const float fp = std::max(stride, 1.0f);
            for (; k < 8 && !blocked; k += 2) {
                const Vector3 q = Vector3Add(p, Vector3Scale(up, kDist[k]));
                const float v = pf ? pf->densityInColumn(q, d + kDist[k], *elev, fp, col) + deltas.sample(q)
                                   : field.density(q, &deltas, fp);
                blocked = v >= ISO_LEVEL;
            }
        }
        if (!blocked && !inside && verifyOutside && r != 0) {
            // (#898) a buried vertex: a ray that left the block is open only if the ground beyond really is (else cave walls
            // at a block's edge would read as lit), from the field itself.
            const float fp = std::max(stride, 1.0f);
            for (; k < 8 && !blocked; k += 2) blocked = field.density(Vector3Add(p, Vector3Scale(dirs[r], kDist[k])), &deltas, fp) >= ISO_LEVEL; // (every other: the cost)
        }
        if (!blocked) open += r == 0 ? 3.0f : 1.0f; // (#899) the sky overhead weighs most
    }
    // (#899) Open ground and ground by one wall stay 1; under an overhang (only the up ray blocked) 0.71, in an alcove 0.54. With
    // the old weights (up 2, x1.5) an overhang open at the sides read as full sky.
    return std::clamp(open / 7.0f * 1.25f, 0.0f, 1.0f);
}

// ---------------------------------------------------------------------------------------------
// Water (#360): one surface for the generated water and the simulation's published cells
// ---------------------------------------------------------------------------------------------

// The generated water a chunk may hold (never stored, from the field): whether it spans the sea's radius, and whether
// inland water (rivers, lakes, ponds) may lie in it. Its levels come from the water surface map (watersurface.h, #639).
static ChunkWaterGen GeneratedWaterOf(const DensityField& field, Vector3 origin, int cells, float stride) {
    ChunkWaterGen g;
    const float sea = field.seaLevelRadius();
    if (sea <= 0.0f) return g;
    const Vector3 lo = origin, hi = Vector3AddValue(origin, cells * stride);
    const Vector3 nearest = { std::clamp(0.0f, lo.x, hi.x), std::clamp(0.0f, lo.y, hi.y), std::clamp(0.0f, lo.z, hi.z) };
    const float dmin = Vector3Length(nearest);
    const float dmax = Vector3Length({ std::max(fabsf(lo.x), fabsf(hi.x)), std::max(fabsf(lo.y), fabsf(hi.y)), std::max(fabsf(lo.z), fabsf(hi.z)) });
    const PlanetField* pf = dynamic_cast<const PlanetField*>(&field);
    const Vector3 mid = Vector3Scale(Vector3Add(lo, hi), 0.5f);
    const float extent = Vector3Distance(lo, hi) * 0.5f;
    g.seaSpan = dmin < sea && dmax > sea;
    g.inland = pf && !pf->moon && dmax > sea && dmin < sea + pf->maxElevation && Vector3Length(mid) > 1.0f &&
               pf->inlandWaterNear(Vector3Normalize(mid), extent, stride);
    return g;
}

// Every fluid surface of a chunk from the one water field: per kind, marching cubes on a density that is the
// published simulation cells' surface where a brick covers the sample (WaterField::ChunkSampler) and the generated
// water's level elsewhere - the same plane where nothing moved, so the two meet without a seam. Triangles inside
// the terrain (the chunk's own density) are dropped, so the water meets the shore at the chunk's resolution; the
// generated water also stays out of caves under it (only over the original bed), the simulated water does not
// (cave water, dug channels). The vertex's second texcoord carries the fluid kind (water.fs colours it).
// m: water within this of the ground is not drawn (MeshChunkWater). One value for awake and sleeping water (#3420, user 2026-12-09: resting
// water under 15 cm shows; the old 15 cm skin for sleeping bricks hid it and cut the film's edge in straight lines at brick borders).
// Which cells are films at all is decided per cell in waterfield.cpp (kFilmMin); films are lifted ~5 cm there.
static constexpr float kSkin = 0.02f;
static std::atomic<long long> gWaterPhaseNs[4];
static std::atomic<long long> gWaterSamples[2]; // exact water density samples, all samples (#381)
void ChunkWaterPhases(long long out[6]) { for (int i = 0; i < 4; ++i) out[i] = gWaterPhaseNs[i].load(); out[4] = gWaterSamples[0].load(); out[5] = gWaterSamples[1].load(); }
// Moving simulated water's vertices (#677, --test-flow-shade): all, steep ones (surface 40+ degrees off level), steep ones
// drawn with a current of 1 m/s or more along their surface.
static std::atomic<long long> gSimFlowVerts[3];
// RAYLIBGAME_FLOW_SURFACE=0: the current stays level and simulated water keeps its gradient normal (before #677/#696), for A/B.
static const bool kFlowSurface = [] { const char* e = getenv("RAYLIBGAME_FLOW_SURFACE"); return !(e && e[0] == '0'); }();
void ChunkWaterFlowStats(long long out[3]) { for (int i = 0; i < 3; ++i) out[i] = gSimFlowVerts[i].load(); }
// (#1773) Test probe: the water triangles builds put (a corner) inside a box (body-local), for scenarios that check the drawn mesh.
static struct { std::atomic<bool> on{ false }; uint64_t body = 0; Vector3 lo{}, hi{}; std::mutex mx; std::vector<Vector3> got; } gWaterProbe;
static void WaterProbeAdd(Vector3 a, Vector3 b, Vector3 c) {
    auto inBox = [](Vector3 p) { return p.x >= gWaterProbe.lo.x && p.y >= gWaterProbe.lo.y && p.z >= gWaterProbe.lo.z && p.x <= gWaterProbe.hi.x && p.y <= gWaterProbe.hi.y && p.z <= gWaterProbe.hi.z; };
    if (!inBox(a) && !inBox(b) && !inBox(c)) return;
    std::lock_guard<std::mutex> lock(gWaterProbe.mx);
    gWaterProbe.got.insert(gWaterProbe.got.end(), { a, b, c });
}
void WaterTriangleProbe_Set(uint64_t body, Vector3 lo, Vector3 hi) {
    std::lock_guard<std::mutex> lock(gWaterProbe.mx);
    gWaterProbe.body = body; gWaterProbe.lo = lo; gWaterProbe.hi = hi; gWaterProbe.got.clear();
    gWaterProbe.on = true;
}
void WaterTriangleProbe_Take(std::vector<Vector3>& out) {
    std::lock_guard<std::mutex> lock(gWaterProbe.mx);
    out.swap(gWaterProbe.got);
    gWaterProbe.got.clear();
}
// RAYLIBGAME_WATER_COARSE=0: sample every water density point (no coarse-first skipping), for A/B.
static const bool kWaterCoarse = [] { const char* e = getenv("RAYLIBGAME_WATER_COARSE"); return !(e && e[0] == '0'); }();
static std::atomic<int> gWaterCoarseForce{ -1 }; // tests only: 0 = never coarse-first, 1 = force coarse-first on (whatever RAYLIBGAME_WATER_COARSE says), -1 = follow RAYLIBGAME_WATER_COARSE
static long long NowNs() { return std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static void MeshChunkWater(const DensityField& field, ChunkMeshData& out, const float* dens, const PlanetField::BlockGrid* grid,
                           const ChunkWaterGen& gen, WaterField::ChunkSampler& sim) {
    const int cells = CHUNK_SIZE + 1, S = cells + 1;
    const float stride = (float)out.key.stride();
    const Vector3 origin = out.key.origin();
    const float sea = field.seaLevelRadius();
    const bool genAny = sea > 0.0f && (gen.seaSpan || gen.inland);
    const uint8_t kinds = sim.any() ? sim.kinds() : 0;
    if (!genAny && !kinds) return;
    const PlanetField* pf = dynamic_cast<const PlanetField*>(&field);
    const RiverNetwork* rivers = pf ? pf->rivers() : nullptr; // the current on river water (#361)
    // Inland levels from the water surface map at this chunk's sample spacing (#639): one shared 2D map, so a stream
    // narrower than the old per-chunk lattice (every 4 samples) is still drawn and shores don't grow teeth between nodes.
    std::unique_ptr<WaterSurface::Reader> surf;
    if (gen.inland && pf) surf = std::make_unique<WaterSurface::Reader>(*pf, stride);
    auto levelAt = [&](int x, int y, int z) {
        if (!surf) return sea;
        return sea + surf->drawLevel(Vector3Normalize({ origin.x + x * stride, origin.y + y * stride, origin.z + z * stride }));
    };
    // Trilinear over an S^3 grid in sample coordinates.
    auto trilinear = [&](const float* f, Vector3 g) {
        const int x0 = std::clamp((int)floorf(g.x), 0, S - 2), y0 = std::clamp((int)floorf(g.y), 0, S - 2), z0 = std::clamp((int)floorf(g.z), 0, S - 2);
        const float fx = std::clamp(g.x - x0, 0.0f, 1.0f), fy = std::clamp(g.y - y0, 0.0f, 1.0f), fz = std::clamp(g.z - z0, 0.0f, 1.0f);
        auto d = [&](int x, int y, int z) { return f[((size_t)z * S + y) * S + x]; };
        const float c00 = d(x0, y0, z0) * (1 - fx) + d(x0 + 1, y0, z0) * fx, c10 = d(x0, y0 + 1, z0) * (1 - fx) + d(x0 + 1, y0 + 1, z0) * fx;
        const float c01 = d(x0, y0, z0 + 1) * (1 - fx) + d(x0 + 1, y0, z0 + 1) * fx, c11 = d(x0, y0 + 1, z0 + 1) * (1 - fx) + d(x0 + 1, y0 + 1, z0 + 1) * fx;
        return (c00 * (1 - fy) + c10 * fy) * (1 - fz) + (c01 * (1 - fy) + c11 * fy) * fz;
    };
    // Height-map elevation under a body point: from the block's grid when there is one (#148), as the terrain.
    auto groundAt = [&](Vector3 point, Vector3 dir) {
        float e; PlanetField::Column3D col;
        if (grid && pf && pf->gridSurface(*grid, point, e, col)) return e;
        return pf->elevation(dir, stride);
    };
    // (#4881) Water under a built roof or over 2 m under the original surface is flagged: Minimal gives it no sun (water.fs).
    std::shared_ptr<const GrassBlockers> roofSnap;
    std::vector<const GrassBlockPlot*> roofPlots;
    const bool wantShut = gSunShutFlags; // (#4881) only for Minimal: a probe per water vertex
    if (wantShut && stride <= 2.0f && (roofSnap = Grass_BlockersOf(&field))) {
        const Vector3 cc = Vector3AddValue(origin, 0.5f * out.key.size());
        const float reach = 0.8660254f * out.key.size() + 12.0f;
        for (const GrassBlockPlot& b : *roofSnap)
            if (!b.solid.empty() && (DVec3{ cc.x, cc.y, cc.z } - b.origin).length() <= reach + b.radius) roofPlots.push_back(&b);
    }
    auto sunShut = [&](Vector3 p, Vector3 up) {
        if (!wantShut) return false;
        if (pf && pf->radius + groundAt(p, up) - Vector3Length(p) > 2.0f) {
            float sky = 1.0f;
            pf->materialSky(p, 1.0f, stride, up, sky); // the terrain's rule, its 3D band and LOD slack included
            if (sky < 0.999f) return true;
        }
        constexpr float kCellSize = 0.5f; // plots.h (not included here)
        for (const GrassBlockPlot* b : roofPlots) {
            const DVec3 d = DVec3{ p.x, p.y, p.z } - b->origin;
            const Vector3 l = { (float)d.x, (float)d.y, (float)d.z };
            const Vector3 c = { Vector3DotProduct(l, b->east) / kCellSize, Vector3DotProduct(l, b->up) / kCellSize, Vector3DotProduct(l, b->north) / kCellSize };
            for (float s = 0.6f; s <= 24.0f; s += 0.5f) // cells: 12 m straight up
                if (b->solid.count(Int3{ (int)floorf(c.x), (int)floorf(c.y + s), (int)floorf(c.z) })) return true;
        }
        return false;
    };
    // (#1773) The plots near this chunk with whole blocks in them: simulated water stays on its cells' side of them (below).
    std::shared_ptr<const GrassBlockers> wallSnap;
    std::vector<const GrassBlockPlot*> wallPlots;
    if (kinds && stride <= 1.0f && (wallSnap = Grass_BlockersOf(&field))) {
        const Vector3 cc = Vector3AddValue(origin, 0.5f * out.key.size());
        const float reach = 0.8660254f * out.key.size() + 1.0f;
        for (const GrassBlockPlot& b : *wallSnap)
            if (!b.full.empty() && (DVec3{ cc.x, cc.y, cc.z } - b.origin).length() <= reach + b.radius) wallPlots.push_back(&b);
    }
    std::vector<float> wd((size_t)S * S * S);
    std::vector<Vector3> wv;
    std::vector<int> wi;
    std::vector<int> cache((size_t)S * S * S * 3);
    // Coarse-first sampling (#381), level-0 chunks or generated water only (#4898): the coarse lattice lines and, per axis, the blocks a sample lies in
    // (one between two coarse lines, two on a shared line), the corner lines of the first and its fraction between them
    // (0 or 1 on a shared line, where the blocks agree).
    // (#4898, user 2026-12-20) Also at any level when only generated water is here (kinds == 0): its density is the smooth
    // sea/river level, so a block skipped as one-sided is off the exact surface by under a block; the simulated columns
    // (1 m, kinds != 0) still need level 0 (#381 review). Revert: `|| kinds == 0` off.
    const int force = gWaterCoarseForce.load();
    const bool coarse = (force < 0 ? kWaterCoarse : force > 0) && S >= 4 && (out.key.level == 0 || kinds == 0);
    std::vector<int> cc, A0, A1, Lo, Hi, work;
    std::vector<float> T;
    std::vector<char> mixed, done; // per block: holds a surface (1) or was taken in (2); per sample: exact
    int NB = 0;
    if (coarse) {
        for (int v = 0; v < S - 1; v += 2) cc.push_back(v);
        cc.push_back(S - 1);
        NB = (int)cc.size() - 1;
        auto isC = [&](int v) { return (v & 1) == 0 || v == S - 1; };
        A0.resize(S); A1.resize(S); Lo.resize(S); Hi.resize(S); T.resize(S);
        for (int v = 0; v < S; ++v) {
            if (!isC(v)) A0[v] = A1[v] = (v - 1) / 2;
            else if (v == S - 1) A0[v] = A1[v] = NB - 1;
            else { A0[v] = std::max(0, v / 2 - 1); A1[v] = std::min(NB - 1, v / 2); }
            Lo[v] = cc[A0[v]]; Hi[v] = cc[A0[v] + 1];
            T[v] = (float)(v - Lo[v]) / (float)(Hi[v] - Lo[v]);
        }
        mixed.resize((size_t)NB * NB * NB);
        done.resize((size_t)S * S * S);
    }
    for (int kind = 0; kind < 8; ++kind) {
        const bool simKind = (kinds >> kind) & 1;
        const bool genKind = kind == 0 && genAny;
        if (!simKind && !genKind) continue;
        size_t k = 0;
        bool anyIn = false, anyOut = false;
        long long tPhase = NowNs();
        auto phase = [&](int i) { const long long t = NowNs(); gWaterPhaseNs[i] += t - tPhase; tPhase = t; };
        auto exact = [&](int x, int y, int z) {
            const Vector3 p = { origin.x + x * stride, origin.y + y * stride, origin.z + z * stride };
            float w;
            if (!(simKind && sim.density(p, kind, w))) {
                const float pl = sqrtf(p.x * p.x + p.y * p.y + p.z * p.z);
                w = genKind ? ISO_LEVEL + DENSITY_GRADIENT * (levelAt(x, y, z) - pl) : ISO_LEVEL - DENSITY_GRADIENT;
                // (#1590) Under the original ground the generated water is not there, as the triangle rule below says - here in
                // the density too: a pit dug below the water's level beside the simulated bricks read as wet just past them, and
                // the wet/dry step at the brick edge stood as a vertical sheet in the dry pit (its triangles' centres slipped
                // past the rule). The margin keeps the water body's new floor a metre inside the terrain, never through a bed.
                if (genKind && pf && w > ISO_LEVEL && pl > 1.0f && groundAt(p, Vector3Scale(p, 1.0f / pl)) > pl - sea + std::max(1.0f, 2.0f * stride))
                    w = ISO_LEVEL - DENSITY_GRADIENT;
            }
            return w;
        };
        long long exactCount = 0;
        if (!coarse) {
            for (int z = 0; z < S; ++z)
                for (int y = 0; y < S; ++y)
                    for (int x = 0; x < S; ++x, ++k) wd[k] = exact(x, y, z);
            exactCount = (long long)S * S * S;
        } else {
            // Coarse first (#381): the samples on every other lattice line (and the last), then the 2-sample blocks between
            // them. A block whose 8 corners are all on one side of the surface, a quarter metre or more from it, holds no
            // surface; its other samples are interpolated, not asked. Blocks with a corner near or across the surface are
            // sampled in full, with a one-sample border (the normals read half a sample around their vertices), and a block
            // one of those exact samples shows on the other side of its corners (a feature thinner than a block) is taken in
            // as well, until none is left: every cube that makes triangles has exact corners. Fine chunks only: a cell is
            // 2 blocks across there, so a simulated column (1 m) can't hide between coarse lines (#381 review).
            auto at = [&](int x, int y, int z) -> float& { return wd[((size_t)z * S + y) * S + x]; };
            std::fill(done.begin(), done.end(), (char)0);
            auto ex = [&](int x, int y, int z) {
                const size_t i = ((size_t)z * S + y) * S + x;
                if (!done[i]) { wd[i] = exact(x, y, z); done[i] = 1; ++exactCount; }
                return wd[i];
            };
            for (int z : cc) for (int y : cc) for (int x : cc) ex(x, y, z);
            constexpr float kMargin = 0.25f * DENSITY_GRADIENT; // a quarter metre of the fluid's (or the sea's) surface
            std::fill(mixed.begin(), mixed.end(), (char)0);
            for (int bz = 0; bz < NB; ++bz)
                for (int by = 0; by < NB; ++by)
                    for (int bx = 0; bx < NB; ++bx) {
                        bool in = false, outS = false, nearS = false;
                        for (int c = 0; c < 8; ++c) {
                            const float w = at(cc[bx + (c & 1)], cc[by + ((c >> 1) & 1)], cc[bz + (c >> 2)]);
                            if (w >= ISO_LEVEL) in = true; else outS = true;
                            if (fabsf(w - ISO_LEVEL) < kMargin) nearS = true;
                        }
                        if ((in && outS) || nearS) { mixed[((size_t)bz * NB + by) * NB + bx] = 1; work.push_back(((bz * NB) + by) * NB + bx); }
                    }
            while (!work.empty()) {
                const int b = work.back();
                work.pop_back();
                const int bx = b % NB, by = (b / NB) % NB, bz = b / (NB * NB);
                for (int z = std::max(0, cc[bz] - 1); z <= std::min(S - 1, cc[bz + 1] + 1); ++z)
                    for (int y = std::max(0, cc[by] - 1); y <= std::min(S - 1, cc[by + 1] + 1); ++y)
                        for (int x = std::max(0, cc[bx] - 1); x <= std::min(S - 1, cc[bx + 1] + 1); ++x) {
                            if (done[((size_t)z * S + y) * S + x]) continue;
                            const bool wet = ex(x, y, z) >= ISO_LEVEL;
                            for (int qz = A0[z]; qz <= A1[z]; ++qz)
                                for (int qy = A0[y]; qy <= A1[y]; ++qy)
                                    for (int qx = A0[x]; qx <= A1[x]; ++qx) {
                                        char& m = mixed[((size_t)qz * NB + qy) * NB + qx];
                                        if (!m && wet != (at(cc[qx], cc[qy], cc[qz]) >= ISO_LEVEL)) { m = 2; work.push_back((qz * NB + qy) * NB + qx); }
                                    }
                        }
            }
            for (int z = 0; z < S; ++z)
                for (int y = 0; y < S; ++y)
                    for (int x = 0; x < S; ++x) {
                        if (done[((size_t)z * S + y) * S + x]) continue;
                        // Trilinear in the first block holding it (its corners all on one side: so is the result).
                        const float tx = T[x], ty = T[y], tz = T[z];
                        const int xa = Lo[x], xb = Hi[x], ya = Lo[y], yb = Hi[y], za = Lo[z], zb = Hi[z];
                        const float c00 = at(xa, ya, za) * (1 - tx) + at(xb, ya, za) * tx, c10 = at(xa, yb, za) * (1 - tx) + at(xb, yb, za) * tx;
                        const float c01 = at(xa, ya, zb) * (1 - tx) + at(xb, ya, zb) * tx, c11 = at(xa, yb, zb) * (1 - tx) + at(xb, yb, zb) * tx;
                        at(x, y, z) = (c00 * (1 - ty) + c10 * ty) * (1 - tz) + (c01 * (1 - ty) + c11 * ty) * tz;
                    }
        }
        gWaterSamples[0] += exactCount; gWaterSamples[1] += (long long)S * S * S;
        for (size_t i = 0; i < (size_t)S * S * S; ++i) { if (wd[i] >= ISO_LEVEL) anyIn = true; else anyOut = true; }
        phase(0);
        if (!anyIn || !anyOut) continue;
        const size_t v0 = out.waterPositions.size() / 3, i0 = out.waterIndices.size(); // this kind's start
        wv.clear(); wi.clear();
        std::fill(cache.begin(), cache.end(), -1);
        if (coarse) {
            // Coarse sampling: only the blocks that hold a surface can make triangles (a skipped block's cubes all lie on one
            // side), so march just their cubes. The same triangles as the full sweep, in another order.
            for (int bz = 0; bz < NB; ++bz)
                for (int by = 0; by < NB; ++by)
                    for (int bx = 0; bx < NB; ++bx) {
                        if (!mixed[((size_t)bz * NB + by) * NB + bx]) continue;
                        for (int z = cc[bz]; z < cc[bz + 1]; ++z)
                            for (int y = cc[by]; y < cc[by + 1]; ++y)
                                for (int x = cc[bx]; x < cc[bx + 1]; ++x) marchCube(x, y, z, wd, S, wv, wi, cache, ISO_LEVEL);
                    }
        } else {
            for (int z = 0; z < cells; ++z)
                for (int y = 0; y < cells; ++y)
                    for (int x = 0; x < cells; ++x)
                        marchCube(x, y, z, wd, S, wv, wi, cache, ISO_LEVEL);
        }
        phase(1);
        // The shore (#423): a triangle crossing the ground keeps only its part out of the ground, cut where its edges
        // cross the terrain's iso level (linear in the terrain density), so the waterline is a continuous curve instead
        // of the edge of whichever whole triangles stayed out (the cull below dropped a triangle by its centre).
        {
            std::vector<int> clipped;
            clipped.reserve(wi.size());
            auto cut = [&](int a, int b, float da, float db) {
                const float t = da / (da - db); // da, db: terrain density - ISO, of opposite signs
                wv.push_back(Vector3Lerp(wv[a], wv[b], t));
                return (int)wv.size() - 1;
            };
            // The terrain density at each marched vertex, once (a vertex is shared by ~6 triangles; #381).
            const size_t nv = wv.size();
            std::vector<float> vd(nv);
            for (size_t i = 0; i < nv; ++i) vd[i] = trilinear(dens, wv[i]) - ISO_LEVEL;
            for (size_t t = 0; t + 2 < wi.size(); t += 3) {
                int v[3] = { wi[t], wi[t + 1], wi[t + 2] };
                float d[3];
                int in = 0;
                for (int e = 0; e < 3; ++e) { d[e] = vd[v[e]]; in += d[e] >= 0.0f ? 1 : 0; }
                if (in == 0) { clipped.insert(clipped.end(), { v[0], v[1], v[2] }); continue; }
                if (in == 3) continue;
                // Rotate (keeping the winding) so that: one in the ground -> it is first; two -> the one out is last.
                for (int r = 0; r < 3; ++r) {
                    const bool ok = in == 1 ? d[0] >= 0.0f : d[2] < 0.0f;
                    if (ok) break;
                    std::swap(v[0], v[1]); std::swap(v[1], v[2]); std::swap(d[0], d[1]); std::swap(d[1], d[2]);
                }
                if (in == 1) { // X in, Y Z out: the quad P Y Z Q
                    const int p = cut(v[0], v[1], d[0], d[1]), q = cut(v[0], v[2], d[0], d[2]);
                    clipped.insert(clipped.end(), { p, v[1], v[2], p, v[2], q });
                } else {       // X Y in, Z out: the triangle P Z Q
                    const int p = cut(v[1], v[2], d[1], d[2]), q = cut(v[2], v[0], d[2], d[0]);
                    clipped.insert(clipped.end(), { p, v[2], q });
                }
            }
            wi.swap(clipped);
        }
        // (#1773) Placed blocks: the fluid cells (0.25 m, in the site's own frame) don't line up with a plot's blocks, so cells the
        // simulation counts as open reach past a block's face. Inside a block that is hidden, but where two blocks meet only
        // along an edge (a diagonal corner) the surface between them crossed the open cell beyond, and the water showed on the
        // dry side the simulation (rightly) lets none through. Here an open plot cell beside a block, with no wet fluid cell's
        // middle in it, in the open cells beside it or in the one under it, takes no water: triangles are cut along its faces
        // and the part inside it dropped. (Water rounding into a dry cell beside a wet one stays.)
        if (simKind && !wallPlots.empty()) {
            constexpr float kCell = 0.5f; // plots.h (not included here)
            for (const GrassBlockPlot* b : wallPlots) {
                const Vector3 o = { (float)b->origin.x, (float)b->origin.y, (float)b->origin.z };
                auto plotCells = [&](Vector3 g) { // chunk sample coordinates -> plot cells (affine, so cuts interpolate alike)
                    const Vector3 l = Vector3Subtract(Vector3Add(origin, Vector3Scale(g, stride)), o);
                    return Vector3{ Vector3DotProduct(l, b->east) / kCell, Vector3DotProduct(l, b->up) / kCell, Vector3DotProduct(l, b->north) / kCell };
                };
                auto whole = [&](Int3 c) { return b->full.count(c) > 0; };
                std::unordered_map<Int3, char> wetMemo, dryMemo;
                auto holdsWet = [&](Int3 c) { // a wet fluid cell's middle lies in plot cell c (4 x 4 x 4 probes, 12.5 cm apart)
                    auto it = wetMemo.find(c);
                    if (it != wetMemo.end()) return (bool)it->second;
                    bool wet = false;
                    for (int k = 0; k < 64 && !wet; ++k) {
                        const Vector3 q = { c.x + ((k & 3) + 0.5f) * 0.25f, c.y + (((k >> 2) & 3) + 0.5f) * 0.25f, c.z + ((k >> 4) + 0.5f) * 0.25f };
                        const Vector3 p = Vector3Add(o, Vector3Add(Vector3Add(Vector3Scale(b->east, q.x * kCell), Vector3Scale(b->up, q.y * kCell)), Vector3Scale(b->north, q.z * kCell)));
                        Vector3 mid;
                        if (!sim.wetCellMiddle(p, kind, mid)) continue;
                        const Vector3 l = Vector3Subtract(mid, o);
                        wet = (int)floorf(Vector3DotProduct(l, b->east) / kCell) == c.x && (int)floorf(Vector3DotProduct(l, b->up) / kCell) == c.y &&
                              (int)floorf(Vector3DotProduct(l, b->north) / kCell) == c.z;
                    }
                    wetMemo[c] = wet;
                    return wet;
                };
                auto dryBeside = [&](Int3 c) { // an open cell by a block, with no water of its own or beside it
                    auto it = dryMemo.find(c);
                    if (it != dryMemo.end()) return (bool)it->second;
                    static const Int3 kN[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 0, 1 }, { 0, 0, -1 }, { 0, -1, 0 }, { 0, 1, 0 } };
                    bool byBlock = false;
                    for (const Int3& d : kN) byBlock = byBlock || whole({ c.x + d.x, c.y + d.y, c.z + d.z });
                    bool dry = !whole(c) && byBlock && !holdsWet(c);
                    for (int i = 0; i < 5 && dry; ++i) { // the four sides and the cell under it
                        const Int3 n = { c.x + kN[i].x, c.y + kN[i].y, c.z + kN[i].z };
                        dry = whole(n) || !holdsWet(n);
                    }
                    dryMemo[c] = dry;
                    return dry;
                };
                struct PV { int i; Vector3 c; }; // a polygon vertex: its index in wv, its plot cell coordinates
                std::vector<int> work(wi.begin(), wi.end()), kept;
                kept.reserve(wi.size());
                std::vector<PV> poly, in, outP;
                for (size_t t = 0; t + 2 < work.size(); t += 3) {
                    if (work.size() > wi.size() * 4 + 3000) { kept.insert(kept.end(), work.begin() + t, work.end()); break; } // (a bound: never loops)
                    const int tv[3] = { work[t], work[t + 1], work[t + 2] };
                    Vector3 pc[3], lo{ 1e30f, 1e30f, 1e30f }, hi{ -1e30f, -1e30f, -1e30f };
                    for (int e = 0; e < 3; ++e) { pc[e] = plotCells(wv[tv[e]]); lo = Vector3Min(lo, pc[e]); hi = Vector3Max(hi, pc[e]); }
                    constexpr float kEps = 1e-4f, kGrow = 0.02f; // a piece touching the cut box is not in it; the box reaches 1 cm into the blocks around (the cut no longer lies on their faces: specks)
                    Int3 dryCell{};
                    bool found = false;
                    for (int z = (int)floorf(lo.z - kGrow + kEps); z <= (int)floorf(hi.z + kGrow - kEps) && !found; ++z)
                        for (int y = (int)floorf(lo.y - kGrow + kEps); y <= (int)floorf(hi.y + kGrow - kEps) && !found; ++y)
                            for (int x = (int)floorf(lo.x - kGrow + kEps); x <= (int)floorf(hi.x + kGrow - kEps) && !found; ++x)
                                if (dryBeside({ x, y, z })) { dryCell = { x, y, z }; found = true; }
                    if (!found) { kept.insert(kept.end(), { tv[0], tv[1], tv[2] }); continue; }
                    // Cut by the cell's six faces: the part outside each goes back on the list (it may reach another dry cell),
                    // the part inside goes on to the next face; what is left at the end is inside the cell: dropped.
                    poly = { { tv[0], pc[0] }, { tv[1], pc[1] }, { tv[2], pc[2] } };
                    for (int f = 0; f < 6 && poly.size() >= 3; ++f) {
                        const int ax = f >> 1;
                        const float bound = (float)(ax == 0 ? dryCell.x : ax == 1 ? dryCell.y : dryCell.z) + (f & 1 ? 1.0f + kGrow : -kGrow);
                        auto side = [&](const Vector3& c) { const float v = ax == 0 ? c.x : ax == 1 ? c.y : c.z; return f & 1 ? bound - v : v - bound; }; // >= 0: inside
                        in.clear(); outP.clear();
                        for (size_t k = 0; k < poly.size(); ++k) {
                            const PV& a = poly[k];
                            const PV& bb = poly[(k + 1) % poly.size()];
                            const float da = side(a.c), db = side(bb.c);
                            if (da >= 0.0f) in.push_back(a); else outP.push_back(a);
                            if ((da >= 0.0f) != (db >= 0.0f)) {
                                const float s = da / (da - db);
                                wv.push_back(Vector3Lerp(wv[a.i], wv[bb.i], s));
                                const PV cut = { (int)wv.size() - 1, Vector3Lerp(a.c, bb.c, s) };
                                in.push_back(cut); outP.push_back(cut);
                            }
                        }
                        for (size_t k = 1; k + 1 < outP.size(); ++k) work.insert(work.end(), { outP[0].i, outP[k].i, outP[k + 1].i });
                        poly.swap(in);
                    }
                }
                wi.swap(kept);
            }
        }
        phase(2);
        std::vector<int> remap(wv.size(), -1);
        for (size_t t = 0; t + 2 < wi.size(); t += 3) {
            const Vector3 c = Vector3Scale(Vector3Add(Vector3Add(wv[wi[t]], wv[wi[t + 1]]), wv[wi[t + 2]]), 1.0f / 3.0f);
            if (trilinear(dens, c) >= ISO_LEVEL) continue; // under land
            const Vector3 wc = Vector3Add(origin, Vector3Scale(c, stride));
            const bool covered = simKind && sim.covered(wc);
            if (covered) {
                // Simulated water within kSkin of the ground: not drawn (its plane at the ground's own height broke up over every
                // ripple of the bed into a grid of spikes, the films a drained pond leaves; the film's lift keeps real films clear of
                // it). Generated shores keep their shallow band (#382 review). Awake or asleep alike (#3420).
                // (#3420) RAYLIBGAME_WATER_FILM_DRAPE=1: films drape at their true thickness (<= 2 cm), inside kSkin - the cull
                // would delete every draped film, so simulated water keeps its triangles and the shader fades the thin edge.
                if (!WaterField::FilmDrapeOn()) {
                    const Vector3 down = Vector3Scale(Vector3Normalize(wc), -kSkin / stride);
                    if (trilinear(dens, Vector3Add(c, down)) >= ISO_LEVEL) continue;
                }
            } else {
                if (!genKind) continue;
                if (pf) {
                    // Underground: where the original ground stands over the water (a cave or tunnel under a river, or
                    // below sea level) the generated water surface is not open water. Rivers used to line the cave walls. The margin is the
                    // density's own (exact(), 1 m or 2 strides): at 0.15 m the height map (smoother than the terrain mesh the shore
                    // is clipped on) cut a toothed waterline out of the clipped slivers on every beach (#423).
                    const float wl = Vector3Length(wc);
                    if (wl > 1.0f && groundAt(wc, Vector3Scale(wc, 1.0f / wl)) > wl - sea + std::max(1.0f, 2.0f * stride)) continue; // near: only over the original bed
                    // Steep: generated water lies (nearly) flat - a river's rapids slope at most ~0.4. A steep surface is the
                    // level lattice interpolated across a waterfall's drop: blobs in the rock behind the fall, and from far
                    // LODs (their lattice is coarse) a giant slanted sheet (#613). The fall's own sheet draws the water there.
                    const Vector3 tn = Vector3CrossProduct(Vector3Subtract(wv[wi[t + 1]], wv[wi[t]]), Vector3Subtract(wv[wi[t + 2]], wv[wi[t]]));
                    const float tl = Vector3Length(tn);
                    if (wl > 1.0f && tl > 1e-9f && fabsf(Vector3DotProduct(tn, wc)) < 0.7f * tl * wl) continue;
                }
            }
            if (gWaterProbe.on.load(std::memory_order_relaxed) && out.planetoidId == gWaterProbe.body) {
                auto at = [&](int e) { return Vector3Add(origin, Vector3Scale(wv[wi[t + e]], stride)); };
                WaterProbeAdd(at(0), at(1), at(2));
            }
            for (int e = 0; e < 3; ++e) {
                int& r = remap[wi[t + e]];
                if (r < 0) {
                    r = (int)(out.waterPositions.size() / 3);
                    const Vector3 g = wv[wi[t + e]];
                    const Vector3 lp = Vector3Scale(g, stride);
                    const Vector3 bp = Vector3Add(origin, lp);
                    const Vector3 radial = Vector3Normalize(bp);
                    Vector3 n = radial; // the sea is a sphere: radial normals
                    Vector3 simFlow{}; float simSpeed = 0.0f; // simulated water's current (#677)
                    float depth = 50.0f;
                    bool genVert = false; // (#1164) undisturbed generated water (sea, lake): its shores foam (water.fs)
                    bool handVert = false; // (#3453) the top surface of a column the height surface draws (waterhf.cpp): water.fs holds it back for the nearer water
                    if (simKind && sim.covered(bp)) {
                        // Moving fluid: the surface's own normal (falls, steps), the fluid under it for the tint.
                        const float h = 0.5f;
                        // Central differences kept inside the sample grid, divided by the step actually taken: at a chunk's
                        // lower faces the lookup clamped to the edge and halved that axis's difference, which tilted the
                        // normal of a surface not aligned with the axes - a shading line along chunk borders.
                        const float lo = 0.0f, hiG = (float)(S - 1);
                        auto d = [&](float c) { return std::pair<float, float>{ std::max(lo, c - h), std::min(hiG, c + h) }; };
                        const auto [x0, x1] = d(g.x); const auto [y0, y1] = d(g.y); const auto [z0, z1] = d(g.z);
                        const Vector3 grad = { (trilinear(wd.data(), { x1, g.y, g.z }) - trilinear(wd.data(), { x0, g.y, g.z })) / std::max(1e-3f, x1 - x0),
                                               (trilinear(wd.data(), { g.x, y1, g.z }) - trilinear(wd.data(), { g.x, y0, g.z })) / std::max(1e-3f, y1 - y0),
                                               (trilinear(wd.data(), { g.x, g.y, z1 }) - trilinear(wd.data(), { g.x, g.y, z0 })) / std::max(1e-3f, z1 - z0) };
                        const float gl = Vector3Length(grad);
                        if (gl > 1e-6f) n = Vector3Scale(grad, -1.0f / gl);
                        handVert = Vector3DotProduct(n, radial) > 0.5f && sim.handedOver(bp); // a surface facing up (60 degrees): not a fall, an underside or a bank
                        // (#2493) A filling pit read as crumpled foil: over a near-level fill the density's gradient is mostly the
                        // tiny steps between columns, so it tilts every vertex its own way. The columns' surface heights over ~1 m
                        // (slope(), the current's own grade) give the surface's real tilt: take that normal for a surface, and keep
                        // the gradient's for a sheet or a fall (near-vertical gradient) and for steep steps, where it is the shape.
                        // RAYLIBGAME_WATER_HF_NORMAL=0: the gradient normal everywhere, as before (A/B).
                        static const bool hfNormal = !(getenv("RAYLIBGAME_WATER_HF_NORMAL") && getenv("RAYLIBGAME_WATER_HF_NORMAL")[0] == '0');
                        Vector3 hfDown; float hfGrade;
                        if (hfNormal && sim.slope(bp, kind, hfDown, hfGrade)) {
                            const float up = Vector3DotProduct(n, radial);
                            auto smooth = [](float a, float b, float x) { const float t = std::clamp((x - a) / (b - a), 0.0f, 1.0f); return t * t * (3.0f - 2.0f * t); };
                            // The columns decide: where their surface is gentle (grade < 0.6, 31 deg) the vertex is on it however
                            // far the gradient tilted it; a fall or a step between columns is steep there and keeps its own. An
                            // underside (the gradient pointing down) keeps its own too.
                            const float w = smooth(-0.3f, 0.0f, up) * (1.0f - smooth(0.6f, 1.2f, hfGrade));
                            if (w > 0.0f) {
                                const Vector3 hn = Vector3Normalize(Vector3Add(radial, Vector3Scale(hfDown, hfGrade))); // tilts towards downhill
                                n = Vector3Normalize(Vector3Lerp(n, hn, w));
                            }
                        }
                        // (#3446) The real depth, no 0.3 m floor: water.fs fades a film's opacity and tint by the thickness it sees
                        // behind each pixel, which a floor here painted over as a half-opaque 0.3 m pool with a hard edge.
                        // RAYLIBGAME_WATER_THICKNESS=0: the floor and the old shading (A/B; the shader reads the same switch).
                        static const bool thicknessShading = !(getenv("RAYLIBGAME_WATER_THICKNESS") && getenv("RAYLIBGAME_WATER_THICKNESS")[0] == '0');
                        depth = std::max(thicknessShading ? 0.0f : 0.3f, sim.depthBelow(bp, kind));
                        if (thicknessShading && kind == 0 && Vector3DotProduct(n, radial) > 0.5f) {
                            // A film (under ~6 cm: GUESS, as kFilmThin in water.fs) has no surface shape of its own: the fill grid's
                            // gradient only tilts it from vertex to vertex. Blend to the planet's up as the depth goes to 0.
                            const float tf = std::clamp((depth - 0.03f) / 0.03f, 0.0f, 1.0f), film = 1.0f - tf * tf * (3.0f - 2.0f * tf);
                            if (film > 0.0f) n = Vector3Normalize(Vector3Lerp(n, radial, film));
                        }
                        // Its current (#677): down the simulated surface's slope at Manning's speed, v = depth^(2/3) sqrt(slope) /
                        // n (n 0.03, at most 4 m/s): a channel runs, a level pool stands still - awake, steady or asleep alike.
                        // One point's current: the solver's own flow, published per column (#695), else Manning down the slope.
                        auto currentAt = [&](Vector3 q, Vector3& dir, float& speed) {
                            Vector3 down; float grade;
                            if (sim.simFlow(q, dir, speed)) return true;
                            // Only where the water is awake (#3417): a steady-state river formula on a slope the solver has put to
                            // sleep is a frozen tilt (<= 1.6 cm), not a stream - it drew a resting pool as a 1-2 m/s river.
                            if (sim.moving(q) && sim.slope(q, kind, down, grade) && grade > 1e-4f) {
                                dir = down;
                                speed = std::min(4.0f, powf(std::max(0.05f, sim.depthBelow(q, kind)), 2.0f / 3.0f) * sqrtf(grade) / 0.03f);
                                return true;
                            }
                            return false;
                        };
                        // (#2493) The drawn current is the mean over ~1 m around the vertex (the point and 1 m each way along the
                        // surface), faded by how much those agree. water.fs carries its pattern metres along the current, so a
                        // direction or speed that changed from column to column (a pit filling from the sea swirls, its slope
                        // steps) sheared the pattern into shards with foam on their edges. A river or a chute agrees with itself
                        // and keeps its current; a swirl draws nearly still. RAYLIBGAME_WATER_FLOW_MEAN=0: the vertex's own column (A/B).
                        static const bool flowMean = !(getenv("RAYLIBGAME_WATER_FLOW_MEAN") && getenv("RAYLIBGAME_WATER_FLOW_MEAN")[0] == '0');
                        Vector3 cDir; float cSpeed;
                        if (currentAt(bp, cDir, cSpeed)) {
                            Vector3 sum = Vector3Scale(cDir, cSpeed);
                            float speedSum = cSpeed;
                            int count = 1;
                            const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(radial, fabsf(radial.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
                            const Vector3 t2 = Vector3CrossProduct(radial, t1);
                            const Vector3 offs[4] = { t1, Vector3Negate(t1), t2, Vector3Negate(t2) };
                            for (const Vector3& o : offs) {
                                if (!flowMean) break;
                                Vector3 d; float v;
                                if (currentAt(Vector3Add(bp, o), d, v)) { sum = Vector3Add(sum, Vector3Scale(d, v)); speedSum += v; ++count; }
                            }
                            const float meanLen = Vector3Length(sum);
                            const float agree = speedSum > 1e-4f ? meanLen / speedSum : 0.0f; // 1: all one way, ~0: a swirl
                            const Vector3 dir = meanLen > 1e-4f ? Vector3Scale(sum, 1.0f / meanLen) : cDir;
                            simFlow = Vector3Subtract(dir, Vector3Scale(radial, Vector3DotProduct(dir, radial)));
                            const float fl = Vector3Length(simFlow);
                            simFlow = fl > 1e-4f ? Vector3Scale(simFlow, 1.0f / fl) : Vector3{ 0, 0, 0 };
                            const float a = std::clamp((agree - 0.5f) / 0.4f, 0.0f, 1.0f);
                            simSpeed = speedSum / (float)count * a * a * (3.0f - 2.0f * a);
                        }
                        // Along the water's own surface (#677): the solver's flow is level (east, north), so on a step, a chute or
                        // a falling sheet it pointed into the surface and water.fs had nothing left to draw. Moving water on a
                        // slope runs down it: tilt the current into the surface plane, towards its downhill as it steepens, and a
                        // sheet sliding down a step or a fall is fast (3 m/s at vertical) even where its column's flow is small.
                        const float upN = Vector3DotProduct(n, radial); // 1: level, 0: a vertical sheet, < 0: an underside
                        if (kFlowSurface && upN < 0.97f && upN > -0.3f && sim.moving(bp)) {
                            const Vector3 along = Vector3Subtract(simFlow, Vector3Scale(n, Vector3DotProduct(simFlow, n)));
                            Vector3 downhill = Vector3Subtract(Vector3Scale(n, upN), radial);
                            const float dl = Vector3Length(downhill);
                            if (dl > 1e-4f) {
                                downhill = Vector3Scale(downhill, 1.0f / dl);
                                const float steep = std::clamp((0.97f - upN) / 0.6f, 0.0f, 1.0f);
                                // (#3420) Only water that moves, or a real fall: a film at rest tilted past 14 degrees by the
                                // chunk lattice was forced to 3 * steep m/s and drew a stripe mosaic of fast water.
                                const bool runs = simSpeed > 0.05f || steep >= 0.5f;
                                const Vector3 f = Vector3Add(Vector3Scale(along, 1.0f - steep), Vector3Scale(downhill, steep));
                                const float fl = Vector3Length(f);
                                if (runs && fl > 1e-4f) { simFlow = Vector3Scale(f, 1.0f / fl); simSpeed = std::min(4.0f, std::max(simSpeed, 3.0f * steep)); }
                            }
                        }
                        if (sim.moving(bp)) {
                            ++gSimFlowVerts[0];
                            if (upN < 0.77f && upN > -0.3f) {
                                ++gSimFlowVerts[1];
                                const float alongN = fabsf(Vector3DotProduct(simFlow, n)); // drawn along the surface, not into it
                                if (simSpeed >= 1.0f && alongN < 0.2f) ++gSimFlowVerts[2];
                            }
                        }
                        // Shade near-level water with the radial normal, as the generated water is (#696): the fill grid's
                        // gradient tilts from cell to cell over a resting or gently running surface (its levels step), and
                        // at grazing angles that tilt cost most of the Fresnel sky reflection - disturbed water turned clear
                        // and dull along a hard line where it met the generated water. Steps and falls keep their own normal.
                        if (kFlowSurface && upN > 0.5f) {
                            const float t = std::clamp((upN - 0.5f) / 0.4f, 0.0f, 1.0f), w = t * t * (3.0f - 2.0f * t);
                            n = Vector3Normalize(Vector3Lerp(n, radial, w));
                        }
                        // Over simulated sea or lake cells: no shallower than the generated water around them (a lighter
                        // square at the edge of a site otherwise: the column count stops at 8 m, #382 review).
                        if (genKind && pf) depth = std::max(depth, Vector3Length(bp) - sea - groundAt(bp, radial));
                    } else if (pf) {
                        genVert = true;
                        // Depth to the sea floor from the height map (the shader grades clarity and colour by it). Signed
                        // (#423): negative where the floor is above the surface (vertices under the sand), so the shore foam's
                        // edge interpolates to a straight line along the shore instead of following the triangles (the
                        // shader clamps it at 0 for the colour).
                        const float surfaceE = Vector3Length(bp) - sea; // the water surface's height above sea level
                        depth = std::max(-2.0f, surfaceE - groundAt(bp, radial));
                    }
                    out.waterPositions.insert(out.waterPositions.end(), { lp.x, lp.y, lp.z });
                    out.waterNormals.insert(out.waterNormals.end(), { n.x, n.y, n.z });
                    // +0.25: generated, +0.125: handed over (#3453), +16: no sun in Minimal (#4881); water.vs reads them back
                    out.waterDepth.insert(out.waterDepth.end(), { depth, (float)kind + (genVert ? 0.25f : 0.0f) + (handVert ? 0.125f : 0.0f) + (sunShut(bp, radial) ? 16.0f : 0.0f) });
                    out.waterHandVerts += handVert ? 1 : 0;
                    // The current (#361): generated river water flows downstream, ~1 m/s mid-channel, slower to the banks.
                    // Lakes and the sea stand still here; simulated water runs down its surface (#677, above).
                    Vector3 flow = simFlow; float speed = simSpeed;
                    // (#1121, playtest: settled rivers lost their moving-water look) Simulated water whose solver current has
                    // died down (its bricks settled or asleep: < 5 cm/s) is still a river where a river runs: it takes the river's
                    // current as the generated water does. Ponds and lakes have no river there and stay still.
                    // RAYLIBGAME_SETTLED_RIVER_FLOW=0: as before.
                    static const bool settledRiver = !(getenv("RAYLIBGAME_SETTLED_RIVER_FLOW") && getenv("RAYLIBGAME_SETTLED_RIVER_FLOW")[0] == '0');
                    const bool simHere = simKind && sim.covered(bp);
                    if (kind == 0 && gen.inland && rivers && (!simHere || (settledRiver && simSpeed < 0.05f))) {
                        const RiverNetwork::Hit hr = rivers->nearest(radial, 60.0f);
                        if (hr.found && hr.dist < hr.halfWidth + 3.0f) {
                            flow = Vector3Subtract(hr.down, Vector3Scale(radial, Vector3DotProduct(hr.down, radial))); // along the surface
                            const float fl = Vector3Length(flow);
                            if (fl > 1e-4f) { flow = Vector3Scale(flow, 1.0f / fl); speed = 1.0f * sqrtf(std::max(0.0f, 1.0f - hr.dist / (hr.halfWidth + 3.0f))); }
                        }
                    }
                    auto enc = [](float c) { return (unsigned char)std::clamp((int)lroundf((c * 0.5f + 0.5f) * 255.0f), 0, 255); };
                    out.waterFlow.insert(out.waterFlow.end(), { enc(flow.x), enc(flow.y), enc(flow.z), (unsigned char)std::clamp((int)lroundf(speed / 4.0f * 255.0f), 0, 255) });
                }
                out.waterIndices.push_back((unsigned short)r);
            }
        }
        phase(3);
        if (out.waterPositions.size() / 3 > 65535) { out.waterPositions.resize(v0 * 3); out.waterNormals.resize(v0 * 3); out.waterDepth.resize(v0 * 2); out.waterFlow.resize(v0 * 4); out.waterIndices.resize(i0); }
    }
    // (16-bit indices: a kind that would pass 65535 vertices is dropped alone, never the water before it.)
}

void BuildChunkWater(const DensityField& field, const ChunkWaterCache& cache, ChunkMeshData& out) {
    const auto t0 = std::chrono::steady_clock::now();
    const WaterField::SnapshotPtr snap = WaterField::Current();
    const Vector3 origin = out.key.origin();
    WaterField::ChunkSampler sim(snap.get(), out.planetoidId, origin, Vector3AddValue(origin, (CHUNK_SIZE + 1) * (float)out.key.stride()));
    out.waterSeq = snap->seq;
    out.waterOnly = true;
    MeshChunkWater(field, out, cache.dens.data(), cache.grid.get(), cache.gen, sim);
    out.buildMs = std::chrono::duration<float, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

static std::atomic<long long> gWaterCacheBytes{ 0 };
ChunkWaterCache::ChunkWaterCache() = default;
ChunkWaterCache::~ChunkWaterCache() { gWaterCacheBytes -= counted; }
long long ChunkWaterCacheBytes() { return gWaterCacheBytes.load(); }

// #679 A/B: RAYLIBGAME_DELTA_POINT=1 = coarse nodes point-sample the edit lattice (the old way).
static const bool gDeltaPointSample = [] { const char* e = getenv("RAYLIBGAME_DELTA_POINT"); return e && e[0] == '1'; }();

// Player edits on a coarse node (#679). A carve writes its exact shape only within 1 m of it (the lattice there holds
// the carved density); farther out the field is the unedited ground again, a step of up to the dig's depth in density.
// A coarse sample a stride under a dug floor read that step, and a sample over it the ground the dig took away, so
// marching cubes put the floor anywhere between them: a flat dug floor came out lumpy by up to half a stride (a
// honeycomb under shallow water, the floor plane cutting the sample lattice at a slant) and a dig shallower than a
// stride could vanish between two samples.
// Along a vertical column the unedited density is linear (gradient times the height under the height map), so the
// edit at a point q above a sample p says what the field at p would be if q's edit reached down to it:
// base(p) + delta(q) (the floor-plane value). Each coarse sample takes, within two strides along its column (the
// lattice axis nearest the vertical): the most negative such dig delta - from above only while p is solid (a dig
// below solid ground must not open it), from either side once p is air (it only gets more air) - and the most
// positive fill delta, mirrored. Off-vertical columns pay the base's drift (1 - cos) per step. A sample keeps its own
// delta when nothing in reach goes further. The result is exact for flat floors and walls a stride from a sample
// (the samples bracketing them read the floor plane), and unedited ground is never touched.
static void AddDeltasColumnFiltered(const DensityField& field, const std::vector<std::pair<TerrainDeltas::Key, const DeltaChunk*>>& near,
                                    float* ext, int E, int st, Vector3 eo) {
    std::unordered_map<TerrainDeltas::Key, const DeltaChunk*> chunks;
    chunks.reserve(near.size() * 2);
    for (const auto& c : near) chunks.emplace(c.first, c.second);
    const float ext3 = (E - 1) * st * kVoxelSize;
    Vector3 up = dynamic_cast<const TerrainField*>(&field) ? Vector3{ 0, 1, 0 }
                                                           : Vector3Normalize(Vector3AddValue(eo, 0.5f * ext3));
    const float ua[3] = { up.x, up.y, up.z };
    const int a = fabsf(ua[0]) >= fabsf(ua[1]) && fabsf(ua[0]) >= fabsf(ua[2]) ? 0 : fabsf(ua[1]) >= fabsf(ua[2]) ? 1 : 2;
    const int b = (a + 1) % 3, c = (a + 2) % 3;
    const int upSign = ua[a] >= 0.0f ? 1 : -1;
    const float penU = DENSITY_GRADIENT * kVoxelSize * (1.0f - fabsf(ua[a])) / kDeltaStep; // stored units per lattice step
    const int o[3] = { (int)lroundf(eo.x / kVoxelSize), (int)lroundf(eo.y / kVoxelSize), (int)lroundf(eo.z / kVoxelSize) };
    const int W = 2 * st;
    auto fdiv = [](int v) { return v >= 0 ? v / kDeltaChunk : -((-v + kDeltaChunk - 1) / kDeltaChunk); };
    struct Entry { int pos; int v; };
    std::vector<Entry> col;
    const int A0 = o[a] - W, A1 = o[a] + (E - 1) * st + W;
    const int strides[3] = { 1, E, E * E }; // ext index = (z * E + y) * E + x
    for (int ic = 0; ic < E; ++ic)
        for (int ib = 0; ib < E; ++ib) {
            int L[3];
            L[b] = o[b] + ib * st; L[c] = o[c] + ic * st;
            const int cb = fdiv(L[b]), cc = fdiv(L[c]);
            const int lb = L[b] - cb * kDeltaChunk, lc = L[c] - cc * kDeltaChunk;
            col.clear();
            for (int pos = A0; pos <= A1;) {
                const int ca = fdiv(pos);
                int C[3]; C[a] = ca; C[b] = cb; C[c] = cc;
                auto it = chunks.find(TerrainDeltas::KeyOf(C[0], C[1], C[2]));
                const int chunkEnd = (ca + 1) * kDeltaChunk; // first lattice index past this chunk along the axis
                if (it == chunks.end() || it->second->empty()) { pos = chunkEnd; continue; }
                const DeltaChunk* dc = it->second;
                for (; pos <= A1 && pos < chunkEnd;) {
                    int l[3]; l[a] = pos - ca * kDeltaChunk; l[b] = lb; l[c] = lc;
                    const int i = (l[2] * kDeltaChunk + l[1]) * kDeltaChunk + l[0];
                    if (!dc->slot[DeltaChunk::BrickOf(i)]) { pos += DeltaChunk::kBrick - (l[a] & (DeltaChunk::kBrick - 1)); continue; }
                    const int v = dc->get(i);
                    if (v) col.push_back({ pos, v });
                    ++pos;
                }
            }
            if (col.empty()) continue;
            size_t first = 0;
            for (int k = 0; k < E; ++k) {
                const int pk = o[a] + k * st;
                while (first < col.size() && col[first].pos < pk - W) ++first;
                int v0 = 0;
                float dneg = 1e30f, dpos = -1e30f;
                int idx3[3]; idx3[a] = k; idx3[b] = ib; idx3[c] = ic;
                float& e = ext[(size_t)idx3[0] * strides[0] + (size_t)idx3[1] * strides[1] + (size_t)idx3[2] * strides[2]];
                for (size_t q = first; q < col.size() && col[q].pos <= pk + W; ++q) if (col[q].pos == pk) { v0 = col[q].v; break; }
                const bool solid = e + v0 * kDeltaStep >= ISO_LEVEL;
                for (size_t q = first; q < col.size() && col[q].pos <= pk + W; ++q) {
                    const int off = (col[q].pos - pk) * upSign, dist = off >= 0 ? off : -off;
                    if (col[q].v < 0) { if (!solid || off >= 0) dneg = std::min(dneg, col[q].v + penU * dist); }
                    else if (solid || off <= 0) dpos = std::max(dpos, col[q].v - penU * dist);
                }
                float d = (float)v0;
                if (dneg < d) d = dneg;
                else if (dpos > d) d = dpos;
                e += d * kDeltaStep;
            }
        }
}

// (#2370) LOD skirts. Neighbouring nodes of different levels sample the surface at different spacings, and the one-cell
// overlap (+x/+y/+z) was the only cover for the gap between them: along a sharp ridge the coarser node's crest lies lower
// than the finer node's (up to a coarse cell, 64-128 m on far mountains), and the sky showed between the finer mesh's
// open edge and it - thin bright cracks on far ridges (#2370, likely the #2152 cliff slits too). Every open edge of the
// mesh (marching cubes meshes are closed inside the node, so these are its edges on the node's faces) gets a strip pushed
// 2 cells into the ground along the inward normal, with the edge vertex's own normal and material: it shades like the
// surface above it and fills any gap up to a neighbour one level coarser. Toward a same-level neighbour it lies under that
// neighbour's surface (+ faces: past the overlap clip, discarded). Not on level 0 (the walkable ground, collision and grass
// meshes stay as they were). After the grass scatter (no tufts on skirts). RAYLIBGAME_LOD_SKIRTS=0: off (A/B).
static void AddLodSkirts(ChunkMeshData& out) {
    static const bool on = !(getenv("RAYLIBGAME_LOD_SKIRTS") && getenv("RAYLIBGAME_LOD_SKIRTS")[0] == '0');
    if (!on || out.key.level < 1 || out.indices.empty() || out.overflow) return;
    const size_t nv = out.positions.size() / 3, nt = out.indices.size() / 3;
    // Directed edges a->b of every triangle; an edge whose reverse b->a no triangle has is open.
    auto key = [](uint32_t a, uint32_t b) { return (uint64_t)a << 32 | b; };
    std::unordered_set<uint64_t> edges;
    edges.reserve(nt * 3 * 2);
    for (size_t t = 0; t < nt; ++t)
        for (int e = 0; e < 3; ++e) edges.insert(key(out.indices[t * 3 + e], out.indices[t * 3 + (e + 1) % 3]));
    std::vector<std::pair<uint32_t, uint32_t>> open;
    for (size_t t = 0; t < nt; ++t)
        for (int e = 0; e < 3; ++e) {
            const uint32_t a = out.indices[t * 3 + e], b = out.indices[t * 3 + (e + 1) % 3];
            if (!edges.count(key(b, a))) open.push_back({ a, b });
        }
    if (open.empty()) return;
    std::unordered_map<uint32_t, uint32_t> lower; // edge vertex -> its skirt vertex
    for (const auto& e : open) { lower.emplace(e.first, 0u); lower.emplace(e.second, 0u); }
    if (nv + lower.size() > 65535) return; // 16-bit indices: no skirt rather than no mesh
    const float depth = 2.0f * (float)out.key.stride(); // positions are in voxels (node-relative)
    uint32_t next = (uint32_t)nv;
    for (auto& [v, s] : lower) {
        s = next++;
        const float nx = out.normals[v * 3], ny = out.normals[v * 3 + 1], nz = out.normals[v * 3 + 2];
        out.positions.push_back(out.positions[v * 3] - nx * depth);
        out.positions.push_back(out.positions[v * 3 + 1] - ny * depth);
        out.positions.push_back(out.positions[v * 3 + 2] - nz * depth);
        for (int k = 0; k < 3; ++k) out.normals.push_back(out.normals[v * 3 + k]);
        for (int k = 0; k < 4; ++k) out.colors.push_back(out.colors[v * 4 + k]);
        for (int k = 0; k < 2; ++k) out.texcoords.push_back(out.texcoords[v * 2 + k]);
        for (int k = 0; k < 2; ++k) out.texcoords2.push_back(out.texcoords2[v * 2 + k]);
        for (int k = 0; k < 4; ++k) out.tangents.push_back(out.tangents[v * 4 + k]);
        out.occlusion.push_back(out.occlusion[v]);
        out.matIds.push_back(out.matIds[v]);
    }
    // The strip continues the surface across the open edge a->b: (b, a, a') and (b, a', b') wind as the triangle beside it would.
    for (const auto& [a, b] : open) {
        const uint32_t la = lower[a], lb = lower[b];
        for (uint32_t i : { b, a, la, b, la, lb }) out.indices.push_back((unsigned short)i);
    }
}

// (#5242) The ore kind (tangents z, (1 + kind) / 256; 0 = none) is decoded as an integer in the fragment
// shader, so it must be constant over a triangle: interpolated, a border triangle sweeps through every
// kind below the ore's. fragOreKind is `flat` (lighting.fs:16) and no glProvokingVertex is set anywhere,
// so the card takes it from the LAST corner. A triangle with an ore corner is therefore turned
// (a b c -> b c a -> c a b) until an ore corner is last: turning keeps the winding, and no vertex is
// copied. fragClimate is flat too and now reads from that corner in these few triangles.
static void OreCornerLast(ChunkMeshData& out) {
    const size_t nv = out.positions.size() / 3;
    if (nv == 0 || out.tangents.size() < nv * 4 || out.indices.size() < 3) return;
    for (size_t t = 0; t + 2 < out.indices.size(); t += 3) {
        const float z[3] = { out.tangents[out.indices[t] * 4 + 2], out.tangents[out.indices[t + 1] * 4 + 2], out.tangents[out.indices[t + 2] * 4 + 2] };
        if (z[2] > 0.0f) continue; // already an ore corner last (or an all-rock triangle)
        if (z[0] <= 0.0f && z[1] <= 0.0f) continue; // no ore corner: nothing to show
        const uint32_t c[3] = { out.indices[t], out.indices[t + 1], out.indices[t + 2] };
        if (z[0] > 0.0f) { out.indices[t] = c[1]; out.indices[t + 1] = c[2]; out.indices[t + 2] = c[0]; } // ore corner first: one turn puts it last
        else { out.indices[t] = c[2]; out.indices[t + 1] = c[0]; out.indices[t + 2] = c[1]; } // ore corner second: two turns
    }
}

// (#2581) Translucent ground (a spell's mana field): marks the block's samples (E^3, `ext` with the edits in) whose
// edit-lattice point carries a translucent material (VoxelMaterialTranslucent): 1 where solid (the field), 2 where air (the
// air a field's fill raised round it). Placed materials live only in the delta channel, so a block without delta
// materials costs one pass over `near`. False (and `mask` untouched) when no sample is marked.
static bool TranslucentMask(const std::vector<std::pair<TerrainDeltas::Key, const DeltaChunk*>>& near, const float* ext, int E, int st, Vector3 eo,
                            std::vector<uint8_t>& mask) {
    bool anyMats = false;
    for (const auto& c : near) anyMats |= c.second->mats != nullptr;
    if (!anyMats) return false;
    auto fdiv = [](int a) { return a >= 0 ? a / kDeltaChunk : -((-a + kDeltaChunk - 1) / kDeltaChunk); };
    auto chunkAt = [&](int cx, int cy, int cz) -> const DeltaChunk* {
        const TerrainDeltas::Key key = TerrainDeltas::KeyOf(cx, cy, cz);
        for (const auto& c : near) if (c.first == key) return c.second->mats ? c.second : nullptr;
        return nullptr;
    };
    const int ox = (int)lroundf(eo.x / kVoxelSize), oy = (int)lroundf(eo.y / kVoxelSize), oz = (int)lroundf(eo.z / kVoxelSize);
    bool any = false;
    size_t k = 0;
    for (int z = 0; z < E; ++z)
        for (int y = 0; y < E; ++y) {
            const int wy = oy + y * st, wz = oz + z * st, cy = fdiv(wy), cz = fdiv(wz);
            int lastCx = INT32_MIN;
            const DeltaChunk* c = nullptr;
            for (int x = 0; x < E; ++x, ++k) {
                const int wx = ox + x * st, cx = fdiv(wx);
                if (cx != lastCx) { lastCx = cx; c = chunkAt(cx, cy, cz); }
                if (!c) continue;
                const int lx = wx - cx * kDeltaChunk, ly = wy - cy * kDeltaChunk, lz = wz - cz * kDeltaChunk;
                if (!VoxelMaterialTranslucent(MatOf(c->mat((lz * kDeltaChunk + ly) * kDeltaChunk + lx)))) continue;
                if (!any) { mask.assign((size_t)E * E * E, 0); any = true; }
                mask[k] = ext[k] >= ISO_LEVEL ? 1 : 2;
            }
        }
    return any;
}

// (#2581) The translucent ground's shell: marching cubes over `text` (E^3: the translucent samples' density, every other
// sample as air) into out.trans*. `ext` is the opaque block (translucent samples already turned to air), `mask` the
// translucent samples. A vertex on an edge from translucent to opaque ground lies where the opaque mesh has its surface
// (both meshes mirror the other side's density about the iso level), so a triangle made only of such vertices is the
// field's face against the ground: left out (it would z-fight the ground). Triangles reaching air keep their vertices on
// the ground, so the shell meets it without a gap.
static void MeshTranslucentGround(const std::vector<float>& text, const std::vector<uint8_t>& mask, const std::vector<float>& ext, int E, int S, int cells,
                                  float stride, ChunkMeshData& out) {
    auto ei = [E](int x, int y, int z) { return ((size_t)z * E + y) * E + x; }; // extended coords
    std::vector<float> dens((size_t)S * S * S);
    bool any = false;
    size_t i = 0;
    for (int z = 0; z < S; ++z)
        for (int y = 0; y < S; ++y)
            for (int x = 0; x < S; ++x, ++i) {
                dens[i] = text[ei(x + 1, y + 1, z + 1)];
                any |= mask[ei(x + 1, y + 1, z + 1)] == 1;
            }
    if (!any) return;
    std::vector<Vector3> verts;
    std::vector<int> idx;
    std::vector<int> edgeCache((size_t)S * S * S * 3, -1);
    // The node's own cells, not the overlap cell the opaque mesh shares with its +x/+y/+z neighbours: a blended surface
    // drawn twice there would show as a brighter band (the overlap only covers LOD cracks, and fields fade before those).
    for (int z = 0; z < cells - 1; ++z)
        for (int y = 0; y < cells - 1; ++y)
            for (int x = 0; x < cells - 1; ++x)
                marchCube(x, y, z, dens, S, verts, idx, edgeCache, ISO_LEVEL);
    if (verts.empty() || verts.size() > 65535) return; // 16-bit indices, as the opaque mesh
    std::vector<int> edgeOf(verts.size(), -1); // marchCube's edge key: (lower sample's index) * 3 + axis
    for (size_t k = 0; k < edgeCache.size(); ++k) if (edgeCache[k] >= 0) edgeOf[edgeCache[k]] = (int)k;
    auto ends = [&](int v, int lo[3], int& axis) {
        const int key = edgeOf[v], s = key / 3;
        axis = key % 3;
        lo[0] = s % S; lo[1] = (s / S) % S; lo[2] = s / (S * S);
    };
    auto opaque = [&](size_t k) { return mask[k] != 1 && ext[k] >= ISO_LEVEL; };
    auto onGround = [&](int v) {
        int lo[3], axis;
        ends(v, lo, axis);
        const size_t a = ei(lo[0] + 1, lo[1] + 1, lo[2] + 1), b = ei(lo[0] + 1 + (axis == 0), lo[1] + 1 + (axis == 1), lo[2] + 1 + (axis == 2));
        return (mask[a] == 1 && opaque(b)) || (mask[b] == 1 && opaque(a));
    };
    auto gradient = [&](int x, int y, int z) { // inner coords, central differences on the extended block
        return Vector3{ text[ei(x + 2, y + 1, z + 1)] - text[ei(x, y + 1, z + 1)], text[ei(x + 1, y + 2, z + 1)] - text[ei(x + 1, y, z + 1)],
                        text[ei(x + 1, y + 1, z + 2)] - text[ei(x + 1, y + 1, z)] };
    };
    std::vector<int> remap(verts.size(), -1);
    for (size_t t = 0; t + 2 < idx.size(); t += 3) {
        if (onGround(idx[t]) && onGround(idx[t + 1]) && onGround(idx[t + 2])) continue;
        for (int c = 0; c < 3; ++c) {
            const int v = idx[t + c];
            if (remap[v] < 0) {
                remap[v] = (int)(out.transPositions.size() / 3);
                int lo[3], axis;
                ends(v, lo, axis);
                const float f = (axis == 0 ? verts[v].x : axis == 1 ? verts[v].y : verts[v].z) - (float)lo[axis];
                const Vector3 grad = Vector3Lerp(gradient(lo[0], lo[1], lo[2]), gradient(lo[0] + (axis == 0), lo[1] + (axis == 1), lo[2] + (axis == 2)), f);
                const float gl = Vector3Length(grad);
                const Vector3 n = gl > 1e-6f ? Vector3Scale(grad, -1.0f / gl) : Vector3{ 0, 1, 0 };
                const Vector3 lp = Vector3Scale(verts[v], stride);
                out.transPositions.insert(out.transPositions.end(), { lp.x, lp.y, lp.z });
                out.transNormals.insert(out.transNormals.end(), { n.x, n.y, n.z });
                out.transGround.push_back(onGround(v) ? 1.0f : 0.0f);
            }
            out.transIndices.push_back((unsigned short)remap[v]);
        }
    }
}

void BuildChunkMeshFromBase(const DensityField& field, const TerrainDeltas& deltas, ChunkMeshData& out, const float* base, float sampledMs, const PlanetField::BlockGrid* grid,
                            std::shared_ptr<const PlanetField::BlockGrid> gridShared) {
    const auto t0 = std::chrono::steady_clock::now() - std::chrono::duration_cast<std::chrono::steady_clock::duration>(std::chrono::duration<float, std::milli>(sampledMs));
    const int cells = CHUNK_SIZE + 1;        // +1 cell overlap with the positive neighbours (LOD crack cover)
    const int S = cells + 1;                 // samples per axis
    const float stride = (float)out.key.stride();
    const Vector3 origin = out.key.origin();
    // `base` (E = S + 2 per axis, ChunkBlockOf) keeps the unedited values for materials ("original surface"
    // vs "dug out").
    const int E = S + 2;
    const Vector3 eo = Vector3AddValue(origin, -stride);
    std::vector<float> ext(base, base + (size_t)E * E * E);
    // (#908) The plots near this chunk with building blocks in them: the sky probe below lets their roofs shade the ground.
    std::shared_ptr<const GrassBlockers> roofSnap;
    std::vector<const GrassBlockPlot*> roofPlots;
    static const bool roofSkyOn = !(getenv("RAYLIBGAME_ROOF_SKY") && getenv("RAYLIBGAME_ROOF_SKY")[0] == '0');
    if (roofSkyOn && stride <= 2.0f && (roofSnap = Grass_BlockersOf(&field))) {
        const Vector3 cc = Vector3AddValue(origin, 0.5f * out.key.size());
        const float reach = 0.8660254f * out.key.size() + 12.0f;
        for (const GrassBlockPlot& b : *roofSnap) {
            if (b.solid.empty()) continue;
            if ((DVec3{ cc.x, cc.y, cc.z } - b.origin).length() <= reach + b.radius) roofPlots.push_back(&b);
        }
    }
    // (#1067) The cave shafts open to the sky that reach this chunk (karst sinks, tube skylights): their light pool below.
    static const bool shaftSkyOn = !(getenv("RAYLIBGAME_SHAFT_SKY") && getenv("RAYLIBGAME_SHAFT_SKY")[0] == '0');
    std::vector<PlanetField::CaveShaft> shafts;
    if (shaftSkyOn && stride <= 1.0f)
        if (const auto* pfs = dynamic_cast<const PlanetField*>(&field)) pfs->shaftsNear(origin, Vector3AddValue(origin, out.key.size()), shafts);
    // Player edits: the delta lattice at the samples (lattice points at every stride); coarse nodes filter it along
    // their columns (AddDeltasColumnFiltered, #679), so big excavations show from afar with flat floors. Cost depends
    // on the edited chunks here, never on how many strokes the world has had.
    std::vector<std::pair<TerrainDeltas::Key, const DeltaChunk*>> near;
    deltas.chunksIn(eo, Vector3AddValue(eo, (E - 1) * stride), near);
    const int stEdit = out.key.latticeStride();
    if (!near.empty() && stEdit > 1 && !gDeltaPointSample) {
        // Coarse nodes (#679): the column filter below, not a point sample. Needs the deltas a column filter reaches.
        near.clear();
        const float reach = 2.0f * stEdit * kVoxelSize;
        deltas.chunksIn(Vector3AddValue(eo, -reach), Vector3AddValue(eo, (E - 1) * stride + reach), near);
        AddDeltasColumnFiltered(field, near, ext.data(), E, stEdit, eo);
    } else if (!near.empty()) {
        // Lattice indices (kVoxelSize apart): a node of level L samples every 2^L-th lattice point.
        const int st = stEdit, ox = (int)lroundf(eo.x / kVoxelSize), oy = (int)lroundf(eo.y / kVoxelSize), oz = (int)lroundf(eo.z / kVoxelSize);
        auto chunkAt = [&](int cx, int cy, int cz) -> const DeltaChunk* {
            const TerrainDeltas::Key key = TerrainDeltas::KeyOf(cx, cy, cz);
            for (const auto& c : near) if (c.first == key) return c.second;
            return nullptr;
        };
        auto fdiv = [](int a) { return a >= 0 ? a / kDeltaChunk : -((-a + kDeltaChunk - 1) / kDeltaChunk); };
        size_t k = 0;
        for (int z = 0; z < E; ++z)
            for (int y = 0; y < E; ++y) {
                const int wy = oy + y * st, wz = oz + z * st, cy = fdiv(wy), cz = fdiv(wz);
                int lastCx = INT32_MIN;
                const DeltaChunk* c = nullptr;
                for (int x = 0; x < E; ++x, ++k) {
                    const int wx = ox + x * st, cx = fdiv(wx);
                    if (cx != lastCx) { lastCx = cx; c = chunkAt(cx, cy, cz); }
                    if (!c) continue;
                    const int lx = wx - cx * kDeltaChunk, ly = wy - cy * kDeltaChunk, lz = wz - cz * kDeltaChunk;
                    ext[k] += c->get((lz * kDeltaChunk + ly) * kDeltaChunk + lx) * kDeltaStep;
                }
            }
    }
    // (#2581) Translucent ground (a mana field) is air to everything below (the opaque mesh, its normals, AO and sky probes),
    // so the ground behind a field is meshed; near levels mesh its shell with air separately (`text`), and coarse levels
    // leave it out (it fades out before them). For the opaque mesh a field point takes the unedited ground's density there
    // (the field only filled air, so the ground under it meshes exactly as before it was cast, no step up to meet it);
    // where that was solid (the field fills a hole dug earlier) its density mirrored about the iso level. The shell's
    // `text` mirrors the opaque ground the same way.
    // Collision, fluids and digging read the density, not the mesh: a field holds weight and dams water.
    // RAYLIBGAME_TRANSLUCENT=0: drawn opaque, as placed ground.
    std::vector<uint8_t> tmask;
    std::vector<float> text, extSolid; // the translucent shell's density; the block as solid ground (the water mesh)
    if (!near.empty() && Translucent_Enabled() && TranslucentMask(near, ext.data(), E, stEdit, eo, tmask)) {
        extSolid = ext;
        if (stride <= 2.0f) text = ext;
        for (size_t k = 0; k < ext.size(); ++k) {
            const float mirrored = std::min(2.0f * ISO_LEVEL - ext[k], ISO_LEVEL - 1e-4f);
            if (tmask[k] == 1) ext[k] = base[k] < ISO_LEVEL ? base[k] : mirrored;
            else if (tmask[k] == 2) { if (base[k] < ISO_LEVEL) ext[k] = base[k]; } // the field's raised air: the ground's own air
            else if (!text.empty() && ext[k] >= ISO_LEVEL) text[k] = mirrored;
        }
    }
    auto at =[&](const float* g, int x, int y, int z) { return g[((size_t)z * E + y) * E + x]; }; // extended coords

    std::vector<float> dens((size_t)S * S * S);
    bool anySolid = false, anyEmpty = false;
    size_t i = 0;
    for (int z = 0; z < S; ++z)
        for (int y = 0; y < S; ++y)
            for (int x = 0; x < S; ++x, ++i) {
                const float d = at(ext.data(), x + 1, y + 1, z + 1);
                dens[i] = d;
                if (d >= ISO_LEVEL) anySolid = true; else anyEmpty = true;
            }

    out.sampleMs = std::chrono::duration<float, std::milli>(std::chrono::steady_clock::now() - t0).count();
    // Density gradient at an inner sample (inner coords), by central differences on the extended grid.
    auto gradient = [&](int x, int y, int z) {
        return Vector3{ at(ext.data(), x + 2, y + 1, z + 1) - at(ext.data(), x, y + 1, z + 1),
                        at(ext.data(), x + 1, y + 2, z + 1) - at(ext.data(), x + 1, y, z + 1),
                        at(ext.data(), x + 1, y + 1, z + 2) - at(ext.data(), x + 1, y + 1, z) };
    };
    if (anySolid && anyEmpty) {
        std::vector<Vector3> verts;
        std::vector<int> idx;
        std::vector<int> edgeCache((size_t)S * S * S * 3, -1);
        verts.reserve(4096);
        idx.reserve(12288);
        for (int z = 0; z < cells; ++z)
            for (int y = 0; y < cells; ++y)
                for (int x = 0; x < cells; ++x)
                    marchCube(x, y, z, dens, S, verts, idx, edgeCache, ISO_LEVEL);

        if (verts.size() > 65535) {
            out.overflow = true; // raylib meshes use 16-bit indices
        } else if (!verts.empty()) {
            out.positions.resize(verts.size() * 3);
            out.normals.resize(verts.size() * 3);
            out.colors.assign(verts.size() * 4, 0);
            out.texcoords.assign(verts.size() * 2, 0.0f);
            out.texcoords2.assign(verts.size() * 2, 0.0f);
            out.tangents.assign(verts.size() * 4, 0.0f);
            out.occlusion.assign(verts.size(), 0.0f);
            out.matIds.assign(verts.size(), 0);
            const PlanetField* planetLife = dynamic_cast<const PlanetField*>(&field);
            if (planetLife && !planetLife->foliage) planetLife = nullptr;
            const PlanetField* gridField = grid ? dynamic_cast<const PlanetField*>(&field) : nullptr;
            const PlanetField* planetField = dynamic_cast<const PlanetField*>(&field); // (#898/#1067) depth without the grid hint
            for (size_t v = 0; v < verts.size(); ++v) {
                const Vector3 lp = Vector3Scale(verts[v], stride);     // node-relative, in voxels
                const Vector3 p = Vector3Add(origin, lp);
                // A marching-cubes vertex lies on a grid edge: interpolate the gradient (and the unedited
                // density) between the edge's two samples, at the vertex's position along it.
                const Vector3 g = verts[v];
                int ax = 0;
                float t = g.x - floorf(g.x);
                if (g.y - floorf(g.y) > t) { ax = 1; t = g.y - floorf(g.y); }
                if (g.z - floorf(g.z) > t) { ax = 2; t = g.z - floorf(g.z); }
                const int x0 = std::min((int)floorf(g.x), S - 1), y0 = std::min((int)floorf(g.y), S - 1), z0 = std::min((int)floorf(g.z), S - 1);
                const int x1 = std::min(x0 + (ax == 0 ? 1 : 0), S - 1), y1 = std::min(y0 + (ax == 1 ? 1 : 0), S - 1), z1 = std::min(z0 + (ax == 2 ? 1 : 0), S - 1);
                const Vector3 grad = Vector3Lerp(gradient(x0, y0, z0), gradient(x1, y1, z1), t);
                const float gl = Vector3Length(grad);
                const Vector3 n = gl > 1e-6f ? Vector3Scale(grad, -1.0f / gl) : field.fallbackUp(p);
                const float b = at(base, x0 + 1, y0 + 1, z0 + 1) * (1.0f - t) + at(base, x1 + 1, y1 + 1, z1 + 1) * t;
                float sky = 1.0f;
                // The surface under the vertex from the block's height grid (the one its density was sampled from), not
                // a fresh height-map evaluation per vertex (#148).
                float gElev = 0.0f;
                PlanetField::Column3D gCol;
                const bool hinted = gridField && gridField->gridSurface(*grid, p, gElev, gCol);
                // Dug ground (#679): the materials allow a coarse mesh to stray metres from the height map (slack ~ 2 x
                // the footprint), so a floor dug 3 m down still read as undug turf on coarse nodes: grass under the water
                // of a dug basin from afar. Where the edge's samples were dug by more than half a metre, judge the vertex
                // at a 1 m footprint (no slack): the edit, not the LOD, put the surface there.
                const bool dugHere = !near.empty() && !gDeltaPointSample && std::min(at(ext.data(), x0 + 1, y0 + 1, z0 + 1) - at(base, x0 + 1, y0 + 1, z0 + 1),
                                                              at(ext.data(), x1 + 1, y1 + 1, z1 + 1) - at(base, x1 + 1, y1 + 1, z1 + 1)) < -0.5f * DENSITY_GRADIENT;
                const float matFp = dugHere ? std::min(stride, 1.0f) : stride;
                VoxelMaterial m = hinted ? gridField->materialSkyHinted(p, b, matFp, n, sky, &gElev, &gCol) : field.materialSky(p, b, matFp, n, sky);
                if (!near.empty()) { const int placed = deltas.materialAt(p, !tmask.empty()); if (placed >= 0) m = (VoxelMaterial)placed; } // placed ground keeps its material (#2581: not a field's beside it)
                // (#4881) Over 2 m under the original surface (caves, pits, shafts): materialSky's own sky is under 1 there, before
                // the probes below lift it for openings. Minimal gives such vertices no direct sun (the flag rides in `occlusion`).
                const bool underGround = planetField && sky < 0.999f;
                float roofOpen = 1.0f; // (#908) the built roofs' share of the sky here (ambient only: folded into the occlusion below)
                if (gSkyProbes && stride <= 2.0f) {
                    const PlanetField::Column3D* pc = hinted ? &gCol : nullptr; const float* pe = hinted ? &gElev : nullptr;
                    // (#898) Under the surface (the depth term < 1) and less than 40 m down: light comes in where the sky can be
                    // seen (a cave mouth, a shaft, a pit): at least 0.6 x (1 - depth / 40 m) of the open share (0.42 at 12 m: walls stay
                    // under the open ground and fall off deeper in), the rays checked past the block. The
                    // depth term alone cut to black ~10 m down, under an opening or not; a closed tunnel stays black.
                    // (#899, #898/#1067) A block meshed without the grid hint - dug or edited ground, and cave blocks over the
                    // 32-segment GPU limit (the CPU path, common at mouths) - read its depth as 1e9 m, so it skipped the opening and
                    // open-column terms below while the hinted block beside it took them: a hard, straight lit/dark step along the
                    // block border under overhangs and at cave mouths (#899), and dug pits lost their sky. Its depth now comes from
                    // the height map. RAYLIBGAME_SKY_UNHINTED=0: as before (A/B).
                    static const bool skyUnhinted = !(getenv("RAYLIBGAME_SKY_UNHINTED") && getenv("RAYLIBGAME_SKY_UNHINTED")[0] == '0');
                    const float depthHere = hinted ? VertexDepth(gridField, true, gElev, p, stride, true)
                                          : (sky < 0.999f ? VertexDepth(planetField, false, 0.0f, p, stride, skyUnhinted) : 1e9f);
                    static const bool mouthOn = !(getenv("RAYLIBGAME_CAVE_MOUTH_SKY") && getenv("RAYLIBGAME_CAVE_MOUTH_SKY")[0] == '0'); // A/B (#898): 0 = the depth term alone
                    if (mouthOn && sky < 0.999f && depthHere < 40.0f && stride <= 1.0f) sky = std::max(sky, 0.6f * (1.0f - depthHere / 40.0f)) * OverheadOpenness(field, deltas, ext.data(), E, eo, stride, p, n, pc, pe, true);
                    else if (sky > 0.02f) sky *= OverheadOpenness(field, deltas, ext.data(), E, eo, stride, p, n, pc, pe);
                    // (#1067, user on Plan 10: "a vertical pit or shaft open to the sky must be lit properly from outside all the way
                    // down") The probes above see only 12 m and a shaft's walls block their tilted rays, so a shaft read as buried.
                    // 1. A vertex (not a roof facing down) whose column is open all the way to the surface sees the sky straight up:
                    //    at least 0.85, at any depth (the column walked in 2 m steps; a closed cave stops at its first roof sample).
                    // 2. Under a shaft's foot (karst sink, tube skylight): a pool of up to 0.5, fading from the shaft's radius to 2.5
                    //    radii around its axis and from 4 to 12 m below its foot. RAYLIBGAME_SHAFT_SKY=0: off.
                    if (shaftSkyOn && stride <= 1.0f && depthHere > 2.0f && depthHere < 150.0f && sky < 0.85f) {
                        const Vector3 upv = Vector3Normalize(p);
                        if (Vector3DotProduct(n, upv) > -0.3f) {
                            const Vector3 p0 = Vector3Add(p, Vector3Scale(n, 0.5f * stride));
                            const float fpc = std::max(stride, 1.0f);
                            bool open = true;
                            // (#2744) Each step of the walk was a full density() call: 13 of the 20 ms a shallow cave chunk
                            // spent after its density pass (a cave floor's walk ends at the roof, a few samples up). Inside the
                            // block the build's own samples answer; past it, in a column the block's grid knows, densityInColumn
                            // (no height map, as OverheadOpenness). RAYLIBGAME_SHAFT_WALK_BLOCK=0: as before (A/B).
                            static const bool walkBlock = !(getenv("RAYLIBGAME_SHAFT_WALK_BLOCK") && getenv("RAYLIBGAME_SHAFT_WALK_BLOCK")[0] == '0');
                            for (float t = 1.0f; t < depthHere + 3.0f && open; t += 2.0f) {
                                const Vector3 q = Vector3Add(p0, Vector3Scale(upv, t));
                                bool inside = false;
                                if (walkBlock && BlockSolidAt(ext.data(), E, eo, stride, q, inside)) open = false;
                                else if (walkBlock && inside) continue;
                                else if (walkBlock && hinted) open = gridField->densityInColumn(q, Vector3Length(q), gElev, fpc, &gCol) + deltas.sample(q) < ISO_LEVEL;
                                else open = field.density(q, &deltas, fpc) < ISO_LEVEL;
                            }
                            if (open) sky = std::max(sky, 0.85f);
                        }
                        for (const PlanetField::CaveShaft& s : shafts) {
                            const Vector3 v = Vector3Subtract(p, s.top);
                            const float along = -Vector3DotProduct(v, s.up);      // metres below the shaft's top
                            if (along < 0.5f * s.depth || along > s.depth + 12.0f) continue;
                            const float horiz = Vector3Length(Vector3Add(v, Vector3Scale(s.up, along)));
                            const float a = std::clamp((horiz - s.radius) / (1.5f * s.radius), 0.0f, 1.0f);
                            const float b = std::clamp((along - s.depth - 4.0f) / 8.0f, 0.0f, 1.0f);
                            sky = std::max(sky, 0.5f * (1.0f - a * a * (3.0f - 2.0f * a)) * (1.0f - b * b * (3.0f - 2.0f * b)));
                        }
                    }
                    // (#908) Built roofs: the same rays (up, and four at 45 degrees; the up one weighs 3) through the solid cells of the
                    // plots near this chunk (the #830 snapshot): the ground under a shelter, a covered yard or a house without a floor
                    // no longer takes the full sky. RAYLIBGAME_ROOF_SKY=0: off.
                    if (sky > 0.02f && !roofPlots.empty()) {
                        constexpr float kCellSize = 0.5f; // plots.h (not included here)
                        float partsOpen = 1.0f;
                        for (const GrassBlockPlot* b : roofPlots) {
                            const DVec3 d = DVec3{ p.x, p.y, p.z } - b->origin;
                            const Vector3 l = { (float)d.x, (float)d.y, (float)d.z };
                            const Vector3 c = { Vector3DotProduct(l, b->east) / kCellSize, Vector3DotProduct(l, b->up) / kCellSize, Vector3DotProduct(l, b->north) / kCellSize };
                            if (Vector3Length(c) * kCellSize > b->radius + 12.0f) continue;
                            static const Vector3 dirs[5] = { { 0, 1, 0 }, { 0.7071f, 0.7071f, 0 }, { -0.7071f, 0.7071f, 0 }, { 0, 0.7071f, 0.7071f }, { 0, 0.7071f, -0.7071f } };
                            float open = 0.0f;
                            for (int r = 0; r < 5; ++r) {
                                bool blocked = false;
                                for (float s = 0.6f; s <= 24.0f && !blocked; s += 0.5f) { // cells: 12 m
                                    const Vector3 q = Vector3Add(c, Vector3Scale(dirs[r], s));
                                    blocked = b->solid.count(Int3{ (int)floorf(q.x), (int)floorf(q.y), (int)floorf(q.z) }) > 0;
                                }
                                if (!blocked) open += r == 0 ? 3.0f : 1.0f;
                            }
                            partsOpen = std::min(partsOpen, std::clamp(open / 7.0f * 1.25f, 0.0f, 1.0f));
                        }
                        roofOpen = partsOpen; // not the sky term: that scales the sun too, and a roof's shadow comes from the shadow maps (parts cast)
                    }
                }
                out.tangents[v * 4 + 3] = sky;
                // Ambient occlusion (#132): how much of the hemisphere over the vertex is solid within ~1.5 m, from the
                // block's own samples (edits included): 5 directions (the normal, and four 45 degrees off it) at 0.6 and
                // 1.4 m. Dug holes, crevices and the foot of walls darken; open ground stays 0. Near LODs only (the
                // samples are too coarse beyond 2 m spacing).
                if (gTerrainAO && stride <= 2.0f) {
                    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(n, fabsf(n.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
                    const Vector3 t2 = Vector3CrossProduct(n, t1);
                    const Vector3 dirs[5] = { n, Vector3Normalize(Vector3Add(n, t1)), Vector3Normalize(Vector3Subtract(n, t1)),
                                              Vector3Normalize(Vector3Add(n, t2)), Vector3Normalize(Vector3Subtract(n, t2)) };
                    auto solidAt = [&](Vector3 e) { // trilinear on the extended block (coords in samples)
                        e.x = std::clamp(e.x, 0.0f, E - 1.001f); e.y = std::clamp(e.y, 0.0f, E - 1.001f); e.z = std::clamp(e.z, 0.0f, E - 1.001f);
                        const int x0 = (int)e.x, y0 = (int)e.y, z0 = (int)e.z;
                        const float fx = e.x - x0, fy = e.y - y0, fz = e.z - z0;
                        auto A = [&](int x, int y, int z) { return at(ext.data(), x, y, z); };
                        const float c00 = A(x0, y0, z0) * (1 - fx) + A(x0 + 1, y0, z0) * fx, c10 = A(x0, y0 + 1, z0) * (1 - fx) + A(x0 + 1, y0 + 1, z0) * fx;
                        const float c01 = A(x0, y0, z0 + 1) * (1 - fx) + A(x0 + 1, y0, z0 + 1) * fx, c11 = A(x0, y0 + 1, z0 + 1) * (1 - fx) + A(x0 + 1, y0 + 1, z0 + 1) * fx;
                        return (c00 * (1 - fy) + c10 * fy) * (1 - fz) + (c01 * (1 - fy) + c11 * fy) * fz >= ISO_LEVEL;
                    };
                    const Vector3 e0 = Vector3AddValue(g, 1.0f); // the vertex in extended-block samples
                    float occ = 0.0f;
                    for (int r = 0; r < 5; ++r)
                        for (float m : { 0.6f, 1.4f })
                            if (solidAt(Vector3Add(e0, Vector3Scale(dirs[r], m / stride)))) occ += (r == 0 ? 1.5f : 1.0f) * (m < 1.0f ? 1.3f : 0.7f);
                    out.occlusion[v] = std::clamp(occ / 7.0f, 0.0f, 1.0f);
                }
                if (roofOpen < 1.0f) out.occlusion[v] = std::max(out.occlusion[v], 1.0f - roofOpen); // (#908) also with RAYLIBGAME_AO=0
                // (#4881) No sun in Minimal under ground or a built roof (not by the occlusion: the foot of a wall is in the open sun).
                if (underGround || (planetField && roofOpen < 0.3f)) out.occlusion[v] += 2.0f; // terrainarena.cpp takes it back out into the code's bit 14
                if (m == VoxelMaterial::Ore) {
                    // Which ore (the shader's ore table, ores.txt): 1 + kind, over 256 (#1466: was over 8, at most 7 kinds).
                    if (const auto* pfo = dynamic_cast<const PlanetField*>(&field)) {
                        const float dl = Vector3Length(p);
                        const int k = dl > 1.0f ? pfo->oreKind(p, pfo->radius + (hinted ? gElev : pfo->elevation(Vector3Scale(p, 1.0f / dl), (float)stride)) - dl) : -1;
                        out.tangents[v * 4 + 2] = (k + 1) / 256.0f;
                    }
                }
                if (planetLife) { // under overhangs too: there was no climate where the sky was hidden, so no tint (#254)
                    // The climate (Plan 5 B) for the terrain shader's biome tints, packed in y: 2 + the
                    // temperature step (0-62 over -30..40 C) + moisture in the fraction (0 = no climate). The shader reads it
                    // flat (per triangle): interpolated, the packing swept through whole steps and striped the tint (#254).
                    const float d = Vector3Length(p);
                    const Vector3 up = Vector3Scale(p, 1.0f / d);
                    const PlanetField::Climate cl = planetLife->climateAt(up, d - planetLife->radius);
                    const bool canopy = sky > 0.9f && (m == VoxelMaterial::Grass || m == VoxelMaterial::Regolith);
                    const float jit = canopy || BiomeTintOn() ? planetLife->biomeJitterAt(up) : 0.0f; // once for the variant and the canopy (#4897)
                    // (#2032) The biome variant for its grass and canopy tints, read ~100 m off at random per vertex as the
                    // flora reads it per plant (trees.cpp), so neighbouring variants' colours cross-fade over ~200 m.
                    int variant = -1;
                    if (BiomeTintOn()) {
                        uint32_t hv = (uint32_t)(int32_t)floorf(p.x * 2.0f) * 0x8da6b343u ^ (uint32_t)(int32_t)floorf(p.y * 2.0f) * 0xd8163841u ^ (uint32_t)(int32_t)floorf(p.z * 2.0f) * 0xcb1ab31fu;
                        hv ^= hv >> 15; hv *= 0x2c1b3c6du; hv ^= hv >> 12;
                        const float ox = (float)(hv & 0xffffu) / 65535.0f * 2.0f - 1.0f, oy = (float)(hv >> 16) / 65535.0f * 2.0f - 1.0f, k = 100.0f / planetLife->radius;
                        const Vector3 u1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
                        const Vector3 u2 = Vector3CrossProduct(u1, up);
                        const Vector3 uDir = Vector3Normalize(Vector3Add(up, Vector3Add(Vector3Scale(u1, ox * k), Vector3Scale(u2, oy * k))));
                        variant = planetLife->variantAt(up, d - planetLife->radius, uDir, cl, jit); // cl: the same climateAt (#2032)
                    }
                    out.tangents[v * 4 + 1] = BiomeClimateCode(cl.temp, cl.moist, variant); // from 2 (#254)
                    // Distant forests: canopy cover (x), painted in where the real trees fade out.
                    if (canopy) {
                        const float steep = 1.0f - Vector3DotProduct(n, up);
                        out.tangents[v * 4 + 0] = TreeCanopy(up, planetLife->radius, d - planetLife->radius, planetLife->foliageSeed, planetLife, cl.temp, cl.moist, jit) * std::clamp(1.0f - (steep - 0.1f) / 0.15f, 0.0f, 1.0f);
                    }
                }
                out.positions[v * 3 + 0] = lp.x;
                out.positions[v * 3 + 1] = lp.y;
                out.positions[v * 3 + 2] = lp.z;
                out.normals[v * 3 + 0] = n.x;
                out.normals[v * 3 + 1] = n.y;
                out.normals[v * 3 + 2] = n.z;
                out.matIds[v] = (unsigned char)m; // #480: the arena's per-chunk palette
                // The legacy one-hot weight (per-chunk draws, grass scattering): materials past the 8 channels show as
                // their table row's `lod as` (clay as dirt; #2785: always one of the 8, the table's loader checks it).
                const int mi = TerrainMaterial_Get(m).lodAs;
                if (mi < 4) out.colors[v * 4 + mi] = 255;
                else if (mi < 6) out.texcoords[v * 2 + (mi - 4)] = 1.0f;
                else out.texcoords2[v * 2 + (mi - 6)] = 1.0f;
            }
            out.indices.assign(idx.begin(), idx.end());
        }
    }
    if (!text.empty()) MeshTranslucentGround(text, tmask, ext, E, S, cells, stride, out);
    // The water meets a field as it meets solid ground (fields dam water: the fluids read the density).
    if (!extSolid.empty())
        for (int z = 0, k = 0; z < S; ++z)
            for (int y = 0; y < S; ++y)
                for (int x = 0; x < S; ++x, ++k) dens[k] = at(extSolid.data(), x + 1, y + 1, z + 1);

    // Water (#360): the generated water and the simulation's published cells, one surface. Runs even when the node
    // holds no terrain surface (open ocean). Chunks next to simulated water keep what a water-only rebuild needs.
    {
        const WaterField::SnapshotPtr snap = WaterField::Current();
        WaterField::ChunkSampler sim(snap.get(), out.planetoidId, origin, Vector3AddValue(origin, cells * stride));
        out.waterSeq = snap->seq;
        ChunkWaterGen gen = GeneratedWaterOf(field, origin, cells, stride);
        MeshChunkWater(field, out, dens.data(), grid, gen, sim);
        if (sim.any() && gWaterCacheBytes.load() < kChunkWaterCacheCap) {
            auto wc = std::make_shared<ChunkWaterCache>();
            wc->dens = dens;
            wc->gen = std::move(gen);
            const bool copied = !gridShared && grid;
            // The grid the build already shares (GPU path), else a copy (the CPU path's grid lives on its stack).
            if (gridShared) wc->grid = std::move(gridShared);
            else if (grid) wc->grid = std::make_shared<const PlanetField::BlockGrid>(*grid);
            wc->counted = (long long)wc->dens.size() * (long long)sizeof(float) + (copied ? (long long)sizeof(PlanetField::BlockGrid) + (long long)grid->h.size() * 4 + (long long)grid->cols.size() * (long long)sizeof(PlanetField::Column3D) : 0);
            gWaterCacheBytes += wc->counted;
            out.waterCache = std::move(wc);
        }
    }
    ScatterGrass(field, out); // foliage: grass tufts on the finest level (in the build time)
    AddLodSkirts(out); // (#2370) after the grass: no tufts on the skirts
    OreCornerLast(out); // (#5242) ore corner last, before either draw path packs it
    if (TerrainArena_PackOnWorkers() && !out.positions.empty()) TerrainArena_Pack(out, out.arena); // #302: off the main thread
    out.buildMs = std::chrono::duration<float, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

// ---------------------------------------------------------------------------------------------
// Ore: deposits and scattered pockets
// ---------------------------------------------------------------------------------------------

namespace {
    constexpr float kDepositCell = kVeinCell;
    uint32_t OreHash(int x, int y, int z, uint32_t seed) { return OreVeins_Hash(x, y, z, seed); }
    float OreUnit(uint32_t& h) { return OreVeins_Unit(h); }
    float MinDepth(int kind) { const OreDef* o = Ores_Get(kind); return o ? o->minDepth : 1e30f; }
    const char* RockName(RockType r) {
        static const char* n[] = { "rock", "granite", "basalt", "sandstone", "limestone", "marble", "rock" }; // shale hosts ores as rock
        return (int)r < (int)(sizeof(n) / sizeof(n[0])) ? n[(int)r] : "rock";
    }
}

// (#1467) A cell's deposit: a vein family picked by the rock, depth, biome and region at its centre (oreveins.h). Those
// lookups are dear and oreKind runs per mesh vertex on the workers, so each thread keeps the cells it has seen (the result
// is a pure function of the field and the cell: no locks). Bounded: cleared past 65536 cells.
VeinDeposit PlanetField::depositOf(int cx, int cy, int cz) const { return cachedDeposit(cx, cy, cz, false); }
VeinDeposit PlanetField::gemFormationOf(int cx, int cy, int cz) const { return cachedDeposit(cx, cy, cz, true); }

// (#1474) The gem layer's seed and existence chance per 96 m cell (GUESS: a formation in roughly one cell in eight before
// the host rock and depth gates; most cells' rock fits no formation).
constexpr uint32_t kGemSeedSalt = 0x6e3a1474u;
constexpr float kGemFormationChance = 0.12f;

VeinDeposit PlanetField::cachedDeposit(int cx, int cy, int cz, bool gem) const {
    // (the seed tells the layers apart in one cache: the gem layer's is the ore seed with kGemSeedSalt)
    struct Key { uint64_t ver; uint32_t seed; int x, y, z; bool operator==(const Key& o) const { return ver == o.ver && seed == o.seed && x == o.x && y == o.y && z == o.z; } };
    struct KeyHash { size_t operator()(const Key& k) const { return (size_t)OreVeins_Hash(k.x, k.y, k.z, k.seed ^ (uint32_t)k.ver); } };
    // (#1802) Never destroyed: a thread_local with a destructor crashed at thread exit under MinGW (#485), and its
    // __cxa_thread_atexit pulls a second __imp__assert into the link (w64devkit: logger.cpp's override then collides).
    thread_local std::unordered_map<Key, VeinDeposit, KeyHash>* cacheP = nullptr;
    if (!cacheP) cacheP = new std::unordered_map<Key, VeinDeposit, KeyHash>();
    auto& cache = *cacheP;
    const uint32_t seed = gem ? oreSeed ^ kGemSeedSalt : oreSeed;
    const Key key{ cacheVer(), seed, cx, cy, cz };
    if (auto it = cache.find(key); it != cache.end()) return it->second;
    if (cache.size() > 65536) cache.clear();
    VeinDeposit d = OreVeins_Make(cx, cy, cz, OreHash(cx, cy, cz, seed), [&](Vector3 c) {
        VeinSite s;
        const float r = Vector3Length(c);
        const Vector3 dir = Vector3Scale(c, 1.0f / std::max(r, 1.0f));
        const float elev = elevation(dir, 8.0f);
        s.depth = radius + elev - r;
        // (#3678 slice 2) Host rock follows the province field; province 0 keeps bed rock.
        const uint8_t prov = Strata_RockProvince(dir, fieldSeed, s.depth);
        s.rock = prov == 1 ? "granite" : prov == 2 ? "basalt" : prov == 3 ? "limestone" : RockName(rockTypeAt(c));
        s.biome = BiomeName(biomeAt(dir, elev));
        s.region = UndergroundRegion_Name(Underground_RegionAt(*this, c)); // (#1548) the underground region map
        return s;
    }, gem ? &GemFormations_All() : nullptr, gem ? kGemFormationChance : 0.35f);
    // A geode's hollow is a cave segment, and caves stop mantleClearance above the mantle (caveDistance): one lower would
    // be a solid ball of crystal, so it isn't there.
    if (gem && d.exists && d.shape == VeinShape::Geode && Vector3Length(d.centre) - OreVeins_GeodeLining(d.size) < mantleRadius + kDepth.mantleClearance)
        d.exists = false;
    cache.emplace(key, d);
    return d;
}

const char* PlanetField::OreKindName(int kind) {
    const OreDef* o = Ores_Get(kind); // (#1466) ores.txt
    return o ? o->item.c_str() : nullptr;
}
int PlanetField::OreKindCount() { return Ores_Count(); }

void PlanetField::setBodyResources(const std::vector<std::string>& resources) { // (#1276)
    bodyResources = resources;
    moonOreKinds.clear();
    for (int i = 0; i < Ores_Count(); ++i) {
        const OreDef* o = Ores_Get(i);
        if (!o) continue;
        for (const std::string& r : bodyResources) if (o->item == r) { moonOreKinds.push_back(i); break; }
    }
}

// (#1276) Shallow pockets on a moon: only ores.txt kinds whose item the body's world file lists (Luna: anorthite).
// Threshold GUESS: the planet's scattered-pocket noise at its base threshold; tuning may change it.
int PlanetField::moonOreKind(Vector3 p, float depth) const {
    if (moonOreKinds.empty()) return -1;
    const float pocket = veins.fractal(1, p.x * 4.0f, p.y * 4.0f, p.z * 4.0f);
    if (pocket <= 0.72f) return -1; // GUESS
    const uint32_t h = OreHash((int)floorf(p.x / 8.0f), (int)floorf(p.y / 8.0f), (int)floorf(p.z / 8.0f), oreSeed ^ 0x5eedu);
    const int k = moonOreKinds[std::min((int)(OreUnit(const_cast<uint32_t&>(h)) * (float)moonOreKinds.size()), (int)moonOreKinds.size() - 1)];
    return depth >= MinDepth(k) ? k : -1;
}

int PlanetField::oreKind(Vector3 p, float depth) const {
    if (moon) return moonOreKind(p, depth); // (#1276) a moon's ore is what its world file's resources list names
    if (depth < kDepth.oreMin) return -1;
    // A deposit of a vein family in its shape (#1467; every shape stays inside its own cell: centre at least 24 m from the
    // edges, kVeinReach 22 m), each point one of the family's ores
    const int cx = (int)floorf(p.x / kDepositCell), cy = (int)floorf(p.y / kDepositCell), cz = (int)floorf(p.z / kDepositCell);
    auto in = [&](const VeinDeposit& d) {
        if (!d.exists || Vector3Distance(p, d.centre) >= kVeinReach + 1.0f) return -1;
        const float n1 = veins.fractal(2, p.x * 3.0f, p.y * 3.0f, p.z * 3.0f);
        const float s = d.shape == VeinShape::Stockwork ? 30.0f / std::max(d.size, 1.0f) : 0.0f; // (veins is 1/30 m: veins d.size apart)
        const float n2 = d.shape == VeinShape::Stockwork ? veins.fractal(1, p.x * s + 517.0f, p.y * s, p.z * s) : 1.0f;
        if (!OreVeins_Inside(d, p, n1, n2)) return -1;
        const int k = OreVeins_Member(d, p);
        return k >= 0 && depth >= MinDepth(k) ? k : -1;
    };
    if (const int k = in(depositOf(cx, cy, cz)); k >= 0) return k;
    if (const int k = in(gemFormationOf(cx, cy, cz)); k >= 0) return k; // (#1474) a gem formation where no ore is
    // (#1474) A crystal cave's lining and giant crystals (only as deep as chambers: their walls reach at most ~30 m above
    // the centre; the crystal region's own depth is its region cell's, not the point's, so it can't gate this).
    if (depth > kDepth.chamberMin - 40.0f && CavesGraph()) {
        const std::vector<CrystalCave>& caves = CrystalCavesNear(*this, fieldSeed, p);
        if (!caves.empty()) {
            int quartz = -1, amethyst = -1; // (looked up here, not cached: ores.txt may load after a first call)
            for (int i = 0; i < Ores_Count(); ++i) {
                if (Ores_Get(i)->item == "quartz") quartz = i;
                if (Ores_Get(i)->item == "amethyst") amethyst = i;
            }
            if (quartz >= 0 && amethyst >= 0)
                if (const int k = CrystalCaveGemAt(caves, p, veins.fractal(2, p.x * 6.0f + 211.0f, p.y * 6.0f, p.z * 6.0f), quartz, amethyst); k >= 0) return k;
        }
    }
    if (oreHook) if (const int k = oreHook(*this, p, depth); k >= 0) return k; // (#4308) the magic layer's mana_steel
    // Scattered pockets of the common ores and coal, more of them near the surface.
    const float pocket = veins.fractal(1, p.x * 4.0f, p.y * 4.0f, p.z * 4.0f);
    const float threshold = 0.72f + kDepth.pocketFadeThreshold * std::clamp((depth - kDepth.pocketFadeStart) / kDepth.pocketFadeSpan, 0.0f, 1.0f) - 0.08f * (gen.resources - 1.0f); // #504: richer, more pockets
    if (pocket > threshold) {
        uint32_t h = OreHash((int)floorf(p.x / 8.0f), (int)floorf(p.y / 8.0f), (int)floorf(p.z / 8.0f), oreSeed ^ 0x5eedu);
        return Ores_PocketKind(OreUnit(h)); // (#1466) ores.txt: the pocket shares (today iron, copper, tin and coal)
    }
    return -1;
}

bool PlanetField::depositAt(Vector3 p, Vector3& centre, float& radius, int& kind) const {
    if (moon) return false;
    const VeinDeposit d = depositOf((int)floorf(p.x / kDepositCell), (int)floorf(p.y / kDepositCell), (int)floorf(p.z / kDepositCell));
    if (!d.exists) return false;
    const auto& fams = OreFamilies_All();
    centre = d.centre; radius = d.envelope; kind = fams[d.family].members.empty() ? -1 : fams[d.family].members[0].kind; // its main ore
    return kind >= 0;
}

const char* PlanetField::depositFamilyAt(Vector3 p) const {
    if (moon) return nullptr;
    const VeinDeposit d = depositOf((int)floorf(p.x / kDepositCell), (int)floorf(p.y / kDepositCell), (int)floorf(p.z / kDepositCell));
    return d.exists ? OreFamilies_All()[d.family].id.c_str() : nullptr;
}

int PlanetField::depositNear(Vector3 p, float reach) const {
    const int x0 = (int)floorf((p.x - reach) / kDepositCell), x1 = (int)floorf((p.x + reach) / kDepositCell);
    const int y0 = (int)floorf((p.y - reach) / kDepositCell), y1 = (int)floorf((p.y + reach) / kDepositCell);
    const int z0 = (int)floorf((p.z - reach) / kDepositCell), z1 = (int)floorf((p.z + reach) / kDepositCell);
    int best = -1;
    float bestD = 1e30f;
    for (int z = z0; z <= z1; ++z)
        for (int y = y0; y <= y1; ++y)
            for (int x = x0; x <= x1; ++x) {
                const VeinDeposit d = depositOf(x, y, z);
                if (!d.exists || d.family < 0 || OreFamilies_All()[d.family].members.empty()) continue;
                const float dist = Vector3Distance(p, d.centre) - d.envelope;
                if (dist < reach && dist < bestD) { bestD = dist; best = OreFamilies_All()[d.family].members[0].kind; } // its main ore
            }
    return best;
}

StrataColumn PlanetField::bakeStrataColumn(Vector3 dir, float h0) const {
    StrataColumn col = strataColumn(dir);
    if (!SwampInBake() && !BakeBiomeOn()) return col;
    // One sample per cell: at 100 m a step in rock across a biome border is what a real contact does, and the borders
    // follow the climate noise (no straight lines). Lighting keeps biomeOf/variantAt bake-free (#1989), so the bake never
    // reads itself.
    const Climate c = climateAt(dir, h0);
    if (SwampInBake()) col.upliftMul = 1.0f - swampWeight(c.temp, c.moist, h0); // (#2524; h0 has the swamp's floor)
    if (!BakeBiomeOn()) return col;
    const BiomeVariantTable& t = BiomeVariants();
    const int v = variantAt(dir, h0, dir, c);
    if (v >= 0 && v < (int)t.bake.size()) {
        const BiomeVariantTable::BakeMul& m = t.bake[v];
        col.kMul = m.k; col.talusMul = m.talus; col.creepMul = m.creep; col.glacialMul = m.glacial;
    }
    return col;
}

bool PlanetField::gemFormationNear(Vector3 p, float reach, Vector3& centre, int& kind) const {
    if (moon) return false;
    const auto& fams = GemFormations_All();
    const int x0 = (int)floorf((p.x - reach) / kDepositCell), x1 = (int)floorf((p.x + reach) / kDepositCell);
    const int y0 = (int)floorf((p.y - reach) / kDepositCell), y1 = (int)floorf((p.y + reach) / kDepositCell);
    const int z0 = (int)floorf((p.z - reach) / kDepositCell), z1 = (int)floorf((p.z + reach) / kDepositCell);
    float bestD = 1e30f;
    bool found = false;
    for (int z = z0; z <= z1; ++z)
        for (int y = y0; y <= y1; ++y)
            for (int x = x0; x <= x1; ++x) {
                const VeinDeposit d = gemFormationOf(x, y, z);
                if (!d.exists || d.family < 0 || d.family >= (int)fams.size() || fams[d.family].members.empty()) continue;
                const float dist = Vector3Distance(p, d.centre) - d.envelope;
                if (dist < reach && dist < bestD) { bestD = dist; centre = d.centre; kind = fams[d.family].members[0].kind; found = true; }
            }
    return found;
}

bool PlanetField::crystalCaveNear(Vector3 p, float reach, Vector3& wall, int& kind) const {
    if (moon || !CavesGraph()) return false;
    int quartz = -1;
    for (int i = 0; i < Ores_Count(); ++i) if (Ores_Get(i)->item == "quartz") quartz = i;
    if (quartz < 0) return false;
    float bestD = reach;
    bool found = false;
    for (const CrystalCave& cv : CrystalCavesNear(*this, fieldSeed, p)) {
        const Vector3 ab = Vector3Subtract(cv.b, cv.a);
        const float t = std::clamp(Vector3DotProduct(Vector3Subtract(p, cv.a), ab) / std::max(Vector3DotProduct(ab, ab), 1e-6f), 0.0f, 1.0f);
        const Vector3 c = Vector3Add(cv.a, Vector3Scale(ab, t)), q = Vector3Subtract(p, c);
        const float len = Vector3Length(q), dist = fabsf(len - cv.r); // (the bore's nominal wall; inside the cave, the wall around you)
        if (dist >= bestD) continue;
        bestD = dist; found = true; kind = quartz;
        wall = Vector3Add(c, Vector3Scale(len > 1e-3f ? Vector3Scale(q, 1.0f / len) : Vector3Negate(cv.up), cv.r));
    }
    return found;
}

bool PlanetField::depositBelow(Vector3 base, float reach, VeinDeposit& out, int& ocx, int& ocy, int& ocz) const {
    if (moon) return false;
    const Vector3 down = Vector3Scale(Vector3Normalize(base), -1.0f), end = Vector3Add(base, Vector3Scale(down, reach));
    const float pad = kVeinReach; // a deposit's centre is within kVeinReach of what it touches
    const int x0 = (int)floorf((std::min(base.x, end.x) - pad) / kDepositCell), x1 = (int)floorf((std::max(base.x, end.x) + pad) / kDepositCell);
    const int y0 = (int)floorf((std::min(base.y, end.y) - pad) / kDepositCell), y1 = (int)floorf((std::max(base.y, end.y) + pad) / kDepositCell);
    const int z0 = (int)floorf((std::min(base.z, end.z) - pad) / kDepositCell), z1 = (int)floorf((std::max(base.z, end.z) + pad) / kDepositCell);
    float bestAlong = 1e30f;
    bool found = false;
    for (int z = z0; z <= z1; ++z)
        for (int y = y0; y <= y1; ++y)
            for (int x = x0; x <= x1; ++x) {
                const VeinDeposit d = depositOf(x, y, z);
                if (!d.exists || d.family < 0 || OreFamilies_All()[d.family].members.empty()) continue;
                // The closest point of the drill's line to the deposit's centre
                const float along = std::clamp(Vector3DotProduct(Vector3Subtract(d.centre, base), down), 0.0f, reach);
                const float off = Vector3Distance(d.centre, Vector3Add(base, Vector3Scale(down, along)));
                if (off > d.envelope || along >= bestAlong) continue;
                bestAlong = along; out = d; ocx = x; ocy = y; ocz = z; found = true;
            }
    return found;
}

StrataColumn PlanetField::strataColumn(Vector3 dir) const {
    // The continent value at a fixed coarse footprint: the bake's cells and the mesher's vertices see the same province.
    const float sx = dir.x * radius, sy = dir.y * radius, sz = dir.z * radius;
    const float c = continents.fractalLimited(4, 2000.0f, sx, sy, sz) - 0.15f * gen.ocean;
    StrataColumn col = Strata_Column({ sx, sy, sz }, c, fieldSeed);
    // #1990 step 4 (user 2026-11-27, option B): the climate shapes the rock, height-free (at sea level: the bake, land()
    // and the mesher all ask for a column from the direction alone, and land() calls this). Where it is dry and warm
    // (badlands, desert) resistant beds are more common and thicker over the soft ones: mesas and buttes; where humid and
    // warm, karst reaches further. Weights and amounts are GUESSES (the user tunes the look).
    float karstAt = 0.3f;
    if (gStrataClimate && !moon) {
        const Climate cl = climateAt(dir, 0.0f);
        const float dry = Smoothstep(0.40f, 0.24f, cl.moist) * Smoothstep(15.0f, 21.0f, cl.temp);
        const float humid = Smoothstep(0.50f, 0.65f, cl.moist) * Smoothstep(10.0f, 16.0f, cl.temp);
        if (col.province == 0) {
            col.hardShare = (uint8_t)std::min(255.0f, col.hardShare + 50.0f * dry);
            col.thick *= 1.0f + 0.5f * dry;
            col.caprock = dry;
        }
        karstAt -= 0.15f * humid;
    }
    col.hardShare = (uint8_t)std::clamp(col.hardShare * gen.cliffs, 0.0f, 255.0f); // New World "Cliffs and canyons" (#589)
    if (gen.karst && col.province == 0 && Strata_KarstWeight({ sx, sy, sz }, fieldSeed) > karstAt) col.province = 3; // karst limestone (#592)
    if (canyonFault(sx, sy, sz) > 0.3f) { col.province = 0; col.hardShare = 0; } // canyon lines are shattered, soft rock (#544)
    if (gen.volcanoes) { float vw = 0.0f; if (Strata_Volcano({ sx, sy, sz }, radius, fieldSeed, &vw) > 0.0f) col.province = 2; } // lava over ash (#593)
    return col;
}

float PlanetField::canyonLine(float sx, float sy, float sz) const { return fabsf(ravines.fractal(2, sx, sy, sz)); }

float PlanetField::canyonFault(float sx, float sy, float sz) const {
    // The ravine lines (zero crossings of `ravines` in the `ravineMask` regions) as a 0..1 notch ~200 m wide (#544).
    const float region = Smoothstep(0.25f, 0.4f, ravineMask.fractal(2, sx, sy, sz));
    if (region <= 0.0f) return 0.0f;
    const float r = canyonLine(sx, sy, sz);
    if (r >= 0.02f) return 0.0f;
    const float t = 1.0f - r / 0.02f;
    return t * t * (3.0f - 2.0f * t) * region;
}

std::string CliffField_JoinRefusal(const std::string& worldgen, bool on) {
    const bool server = ("\n" + worldgen).find(std::string("\n") + kCliffFieldJoinLine) != std::string::npos;
    if (server == on) return std::string();
    return server ? "the server has the cliff field on: start the game with RAYLIBGAME_CLIFF_FIELD=1"
                  : "the server has the cliff field off: start the game without RAYLIBGAME_CLIFF_FIELD";
}

RockType PlanetField::rockTypeAt(Vector3 p) const {
    const float d = Vector3Length(p);
    if (moon || d < 1.0f) return rockTypeAt(p, 0.0f);
    return rockTypeAt(p, radius + elevation(Vector3Scale(p, 1.0f / d)) - d);
}

bool PlanetField::bakeHeight(Vector3 dir, float& h) const {
    const PlanetErosion* eroded = erosion();
    if (eroded) h = eroded->slopeAt(dir, 0.0f).h;
    return eroded != nullptr;
}

RockColumn PlanetField::rockColumn(Vector3 dir) const {
    RockColumn r;
    static_cast<StrataColumn&>(r) = strataColumn(dir);
    if (!gStrataSeq || moon || r.province != 0) return r;
    const float sx = dir.x * radius, sy = dir.y * radius, sz = dir.z * radius;
    const float c = continents.fractalLimited(4, 2000.0f, sx, sy, sz) - 0.15f * gen.ocean;
    r.seq = true;
    r.q.x = sx; r.q.y = sy; r.q.z = sz; r.q.seed = fieldSeed; r.q.caprock = r.caprock;
    rockseq::Weights(sx, sy, sz, c, fieldSeed, r.q.w);
    r.shatter = Strata_Shatter(canyonFault(sx, sy, sz));
    // The baked zone: a granite core within 200 m along the surface.
    const Vector3 e = Vector3Normalize(Vector3CrossProduct(fabsf(dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }, dir));
    const Vector3 n = Vector3CrossProduct(dir, e);
    for (const Vector3 t : { e, Vector3Negate(e), n, Vector3Negate(n) })
        if (Strata_Column({ sx + 200.0f * t.x, sy + 200.0f * t.y, sz + 200.0f * t.z }, c, fieldSeed).province == 1) { r.baked = true; break; }
    return r;
}

RockType PlanetField::rockTypeAt(Vector3 p, float depth, bool fine) const {
    if (moon) return RockType::Basalt; // the maria: dark basalt plains
    const float d = Vector3Length(p);
    if (d < 1.0f) return RockType::Soft;
    const PlanetErosion* eroded = erosion();
    const float scale = eroded && eroded->heightScale > 0.0f ? eroded->heightScale : 1.0f;
    const RockColumn c = rockColumn(Vector3Scale(p, 1.0f / d)); // (#6263) this point's own column
    if (!c.seq) return Strata_RockAtDepth(static_cast<const StrataColumn&>(c), p, (d - radius) / scale, depth, scale, fieldSeed);
    const RockType r = Strata_RockAtDepth(c, p, (d - radius) / scale, depth, scale, fieldSeed);
    return fine && depth < 15.0f ? Strata_FineRock(c, (d - radius) / scale, r) : r;
}

float PlanetField::cliffFace(Vector3 s, float h, Vector3 grad, float fp) const {
    // Plan 9 step 5 (#588): the bake's 50 m grid spreads a resistant layer's outcrop over a cell or two, never sheer.
    // Where the bake left the ground steep and the layer here is resistant, its height range is redistributed into one
    // face in the layer's middle half, a ledge above it and a talus apron below; the column keeps its mean height and
    // the soft layers between stay as the bake made them. One face per resistant layer (they are irregular: 40-150 m,
    // 35-60% of the layers, warped and tilted), not the regular treads of the old terraces (#543). Granite cores keep
    // the bake's shape. Fine footprints only (faded out by 32 m).
    if (!gCliffFaces || fp >= 32.0f || h < 2.0f) return 0.0f;
    const float d = Vector3Length(s);
    if (d < 1.0f) return 0.0f;
    // #2527 (gCliffField, off by default): the bake's cliff-band field adds to the slope rule. It stores one bed per 50 m cell, so a cell cropping
    // another bed counts as the slope here, and the field never weakens a face below the slope rule's.
    const PlanetErosion* eroded = erosion();
    const bool field = gCliffField && eroded && eroded->hasCliffField();
    const Vector3 dir = Vector3Scale(s, 1.0f / d);
    float steep = Smoothstep(0.6f, 1.2f, Vector3Length(grad));
    if (steep <= 0.0f && !(field && eroded->bandNear(dir))) return 0.0f;
    // (#6263) This point's own column, never one shared with its neighbours: the ground must not depend on who asked first.
    RockColumn c = rockColumn(dir);
    if (c.province == 1) return 0.0f;
    if (c.seq) { c.q.x = s.x; c.q.y = s.y; c.q.z = s.z; }
    const float scale = eroded && eroded->heightScale > 0.0f ? eroded->heightScale : 1.0f;
    const float hs = h / scale;
    if (!c.seq && Strata_RockAt(c, hs, fieldSeed) == RockType::Soft) return 0.0f;
    const StrataBed b = Strata_BedAt(c, hs, fieldSeed); // (#2064: the bed's own thickness, not one per column)
    // (the face term is zero at a bed's ends: continuous in height. The bake marked beds of the plain strata column: a
    // sequence column's bed numbers are others, so it keeps the slope rule)
    if (field && !c.seq) steep = std::max(steep, eroded->bandStrength(dir, b.index));
    const float face = Smoothstep(0.25f, 0.75f, b.frac);
    const float ledge = c.seq ? Strata_LedgeAt(c, hs) : 1.0f; // (the whole member: an interbed cutting it would jump the ground where it pinches out)
    return (face - b.frac) * b.thick * scale * steep * std::clamp(2.0f - fp / 16.0f, 0.0f, 1.0f) * (1.0f - 0.4f * c.shatter) * ledge;
}

// The rock item at a point: its stratum's (#587: one data source with the bake and the surface material).
const char* PlanetField::stoneKind(Vector3 p) const { return Strata_Item(rockTypeAt(p)); }



std::string PlanetField::debugColumn(Vector3 dir) const {
    char buf[512];
    const Land l = land(dir, 0.0f);
    int n = snprintf(buf, sizeof(buf), "land %.1f (fp 256: %.1f) base %.1f final %.1f", l.h, land(dir, 256.0f).h, elevationBase(dir, 0.0f), elevation(dir, 0.0f));
    if (const RiverNetwork* net = rivers()) {
        const RiverNetwork::Hit rh = net->nearest(dir, net->reach());
        if (rh.found) n += snprintf(buf + n, sizeof(buf) - n, "; river %.0f m away, level %.1f, half %.1f", rh.dist, rh.level, rh.halfWidth);
        float lv, lo; int id;
        if (net->lakeAt(dir, lv, lo, id)) n += snprintf(buf + n, sizeof(buf) - n, "; lake %d level %.1f outside %.0f", id, lv, lo);
    }
    return buf;
}

std::vector<Vector3> PlanetField::bakePondsByDistance(Vector3 dir) const {
    std::vector<Vector3> out;
    const PlanetErosion* ero = moon ? nullptr : erosion();
    if (!ero) return out;
    for (const PlanetErosion::Pond& p : ero->ponds()) out.push_back(p.dir);
    std::sort(out.begin(), out.end(), [&](const Vector3& a, const Vector3& b) { return Vector3DotProduct(dir, a) > Vector3DotProduct(dir, b); });
    return out;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <fstream>
// (#2526) A pond's shore is 16 radii at directions spaced evenly in "diamond angle": the angle round-trips through its
// unit direction, the radius interpolates linearly between the two nearest radii, and a constant shore stays constant.
TEST(PondShore, DiamondAngleRoundTripsAndInterpolates) {
    for (int k = 0; k < 16; ++k) {
        float x, y; PondShoreDir(k, x, y);
        EXPECT_NEAR(PondDiamond(x, y) * 4.0f, (float)k, 1e-5f);
    }
    float shore[16];
    for (int k = 0; k < 16; ++k) shore[k] = 10.0f + (float)k;
    for (int k = 0; k < 16; ++k) {
        float x, y; PondShoreDir(k, x, y);
        EXPECT_NEAR(PondShoreAt(shore, x, y), 10.0f + (float)k, 1e-4f);
    }
    for (int k = 0; k < 16; ++k) shore[k] = 37.5f;
    for (int i = 0; i < 64; ++i) {
        const float x = (float)(i * 37 % 101 - 50), y = (float)(i * 53 % 103 - 51);
        EXPECT_EQ(PondShoreAt(shore, x, y), 37.5f);
    }
    EXPECT_EQ(PondDiamond(0.0f, 0.0f), 0.0f);
}

// (#2526) The fitted shore follows the bake's ground: it stops where the ground reaches the level, the level never
// rises above the bake's, and the radii stay inside their bounds.
TEST(PondShore, FitFollowsTheGroundAndBoundsTheLevel) {
    const float R = 3000.0f;
    const Vector3 centre = { 0, 1, 0 };
    // (a) a bowl: the level is the bake's and the shore sits near the pond's radius.
    {
        auto ground = [&](Vector3 dir) { const float dist = Vector3Distance(dir, centre) * R; return 97.0f + 3.0f * (dist / 20.0f) * (dist / 20.0f); };
        float shore[16], level = 0.0f;
        FitPondShore(ground, centre, R, 20.0f, 100.0f, shore, level);
        EXPECT_EQ(level, 100.0f);
        for (int k = 0; k < 16; ++k) EXPECT_GE(shore[k], 19.0f) << k;
        for (int k = 0; k < 16; ++k) EXPECT_LE(shore[k], 21.0f) << k;
    }
    // (b) the same bowl lowered on one side: the level drops to what that side can hold, and the radii stay bounded.
    {
        auto ground = [&](Vector3 dir) { const float dist = Vector3Distance(dir, centre) * R;
            return dir.x > 0.0f && dist > 6.0f ? 90.0f : 97.0f + 3.0f * (dist / 20.0f) * (dist / 20.0f); };
        float shore[16], level = 0.0f;
        FitPondShore(ground, centre, R, 20.0f, 100.0f, shore, level);
        EXPECT_LE(level, 91.0f);
        for (int k = 0; k < 16; ++k) EXPECT_GE(shore[k], 4.0f) << k;
        for (int k = 0; k < 16; ++k) EXPECT_LE(shore[k], 30.0f) << k;
    }
    // (c) flat ground: the level is the ring's ground raised, and no direction ever reaches it, so every radius is the cap.
    {
        auto ground = [&](Vector3 dir) { const float dist = Vector3Distance(dir, centre) * R; (void)dist; return 50.0f; };
        float shore[16], level = 0.0f;
        FitPondShore(ground, centre, R, 12.0f, 55.0f, shore, level);
        EXPECT_FLOAT_EQ(level, 51.0f);
        for (int k = 0; k < 16; ++k) EXPECT_FLOAT_EQ(shore[k], 18.0f) << k;
    }
}

TEST(PondNoBake, StillWaterGivesNoNoisePonds) {
    PlanetField::tIgnoreBake = true;
    PlanetField f(42u, 8000.0f, false);
    int n = 0;
    for (int cx = -15; cx <= 15; ++cx)
        for (int cy = -3; cy <= 3; ++cy)
            for (int cz = -15; cz <= 15; ++cz)
                if (f.testPondExists(cx, cy, cz)) ++n;
    PlanetField::tIgnoreBake = false;
    EXPECT_EQ(n, 0);
}

// (#1905) The CPU terrain the same on every platform: the planet (seed 42, the erosion bake left out) sampled at 24 fixed
// directions (integer lattice points, normalised: no libm in choosing them), its elevation and the density 2 m above, 3 m
// below and 40 m below the surface, hashed bit for bit against one golden that the Windows (w64devkit) and Linux (GCC) CI legs
// both check. Every sample is printed as hex bits, so a failing leg's log shows which direction and depth differ first.
TEST(Voxel, TerrainSamplesMatchOneGoldenOnEveryPlatform) {
    PlanetField::tIgnoreBake = true;
    PlanetField f(42u, 32000.0f, false);
    static const int kDirs[24][3] = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { -1, 0, 0 }, { 0, -1, 0 }, { 0, 0, -1 },
                                      { 1, 1, 0 }, { 1, 0, 1 }, { 0, 1, 1 }, { -1, 1, 0 }, { 1, -1, 1 }, { 0, -1, -1 },
                                      { 2, 1, 0 }, { 1, 2, 3 }, { -3, 1, 2 }, { 2, -3, 1 }, { 1, 1, -3 }, { -2, -1, 3 },
                                      { 3, 2, 1 }, { -1, 3, -2 }, { 2, 2, -1 }, { -3, -2, -1 }, { 1, -2, -2 }, { 3, -1, 2 } };
    auto bits = [](float v) { uint32_t u; memcpy(&u, &v, sizeof u); return u; };
    uint64_t h = 1469598103934665603ull;
    auto mix = [&h](uint32_t u) { for (int b = 0; b < 4; ++b) h = (h ^ ((u >> (8 * b)) & 0xFF)) * 1099511628211ull; };
    for (int k = 0; k < 24; ++k) {
        const Vector3 dir = Vector3Normalize({ (float)kDirs[k][0], (float)kDirs[k][1], (float)kDirs[k][2] });
        const float e = f.elevation(dir);
        const float r = f.radius + e;
        const float above = f.baseDensity(Vector3Scale(dir, r + 2.0f)), below = f.baseDensity(Vector3Scale(dir, r - 3.0f)),
                    deep = f.baseDensity(Vector3Scale(dir, r - 40.0f));
        for (float v : { e, above, below, deep }) mix(bits(v));
        printf("terrain probe %2d: elevation %08x (%.6f m), density +2 m %08x, -3 m %08x, -40 m %08x\n", k, bits(e), e, bits(above), bits(below), bits(deep));
    }
    PlanetField::tIgnoreBake = false;
    // The C library's float functions on fixed arguments (printed only): where the two legs' lines differ, so does libm.
    // a = 2.39996323 i are WorldFingerprint's own sample angles.
    for (int i = 1; i <= 8; ++i) {
        const float a = 2.39996323f * (float)i, x = 0.1234567f * (float)i;
        printf("libm probe %d: sinf %08x cosf %08x expf %08x powf %08x logf %08x asinf %08x\n", i, bits(sinf(a)), bits(cosf(a)),
               bits(expf(-x * 3.0f)), bits(powf(x * 7.0f, 0.45f)), bits(logf(x * 1000.0f)), bits(asinf(x - 0.5f)));
    }
    printf("terrain probe hash %016llx\n", (unsigned long long)h);
    constexpr uint64_t kGolden = 0xa4bb0b89a43475e8ull; // Linux GCC (hosted CI); without the 3D band, as the game runs (#2516), single samples on the mesh's lattice (#5412)
    EXPECT_EQ(h, kGolden) << "(#1905) one CI leg only: the platforms' terrain differs (compare the two legs' probe lines); both: a deliberate terrain change, update the constant";
}

// (#5334) The ground height S0's beds are made from, the same bits on every platform: 4096 columns of seed 42 at the game's
// radius (the bake left out), 64 patches of 8 x 8 columns 1 m apart spread over the planet, their float bits and their
// height in whole um. The hosted CI's Windows (w64devkit) and Linux legs both check the one golden. A hash per 8 patches
// is printed, so a failing leg's log shows where the two part.
TEST(Voxel, S0BedHeightsMatchOneGoldenOnEveryPlatform) {
    PlanetField::tIgnoreBake = true;
    PlanetField f(42u, 60000.0f, false);
    uint64_t h = 1469598103934665603ull;
    auto mix = [&h](uint64_t u) { for (int b = 0; b < 8; ++b) h = (h ^ ((u >> (8 * b)) & 0xFF)) * 1099511628211ull; };
    float lo = 1e30f, hi = -1e30f;
    for (int q = 0; q < 64; ++q) {
        const float y = 1.0f - 2.0f * (q + 0.5f) / 64.0f, rr = sqrtf(std::max(0.0f, 1.0f - y * y)), a = 2.39996323f * (float)q;
        const Vector3 dir = { rr * det::Cosf(a), y, rr * det::Sinf(a) };
        const Vector3 e = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir)), n = Vector3CrossProduct(dir, e);
        for (int j = 0; j < 8; ++j)
            for (int i = 0; i < 8; ++i) {
                const Vector3 d = Vector3Normalize(Vector3Add(dir, Vector3Add(Vector3Scale(e, (float)i / f.radius), Vector3Scale(n, (float)j / f.radius))));
                const float z = f.elevation(d);
                uint32_t bits;
                memcpy(&bits, &z, sizeof bits);
                mix(bits);
                mix((uint64_t)llround((double)z * 1e6));
                lo = std::min(lo, z); hi = std::max(hi, z);
            }
        if (q % 8 == 7) printf("S0 bed probe, patches to %2d: %016llx\n", q, (unsigned long long)h);
    }
    PlanetField::tIgnoreBake = false;
    printf("S0 bed probe: 4096 columns, %.3f to %.3f m\n", lo, hi);
    EXPECT_GT(hi - lo, 100.0f) << "the patches should span real relief";
    constexpr uint64_t kGolden = 0x385533238a7ecab8ull; // Linux GCC (sandbox)
    EXPECT_EQ(h, kGolden) << std::hex << "(#5334) one CI leg only: the platforms' ground differs (compare the probe lines), so a client cannot make S0's beds itself; both: a deliberate terrain change, update the constant. got 0x" << h;
}

// (#4052) The bake pool is capped by the machine cap, never above it.
// (#4285) Hermetic: save both vars, remove RAYLIBGAME_BAKE_THREADS (it outranks the cap), restore both after.
TEST(Voxel, BakeThreadsHonoursCpuThreadsCap) {
    const std::string cpuWas = getenv("RAYLIBGAME_CPU_THREADS") ? getenv("RAYLIBGAME_CPU_THREADS") : "";
    const std::string bakeWas = getenv("RAYLIBGAME_BAKE_THREADS") ? getenv("RAYLIBGAME_BAKE_THREADS") : "";
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_BAKE_THREADS", ""); // an empty value removes it
    _putenv_s("RAYLIBGAME_CPU_THREADS", "2");
#else
    unsetenv("RAYLIBGAME_BAKE_THREADS");
    setenv("RAYLIBGAME_CPU_THREADS", "2", 1);
#endif
    EXPECT_GE(BakeThreads(), 1);
    EXPECT_LE(BakeThreads(), 2);
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_BAKE_THREADS", bakeWas.c_str());
    _putenv_s("RAYLIBGAME_CPU_THREADS", cpuWas.c_str());
#else
    if (!bakeWas.empty()) setenv("RAYLIBGAME_BAKE_THREADS", bakeWas.c_str(), 1); else unsetenv("RAYLIBGAME_BAKE_THREADS");
    if (!cpuWas.empty()) setenv("RAYLIBGAME_CPU_THREADS", cpuWas.c_str(), 1); else unsetenv("RAYLIBGAME_CPU_THREADS");
#endif
    const std::string cpuNow = getenv("RAYLIBGAME_CPU_THREADS") ? getenv("RAYLIBGAME_CPU_THREADS") : "";
    const std::string bakeNow = getenv("RAYLIBGAME_BAKE_THREADS") ? getenv("RAYLIBGAME_BAKE_THREADS") : "";
    EXPECT_EQ(cpuNow, cpuWas);
    EXPECT_EQ(bakeNow, bakeWas);
}

// (#2278) Two neighbouring density blocks give the samples on their shared face bit for bit the same values: each block's
// height grid sits on the face's global lattice, and a sample's grid position must not depend on which block asks. With a
// float grid origin per block they differed (up to ~0.1 on cliffs): neighbouring chunks' meshes disagreed at the seam.
TEST(Voxel, NeighbouringBlocksAgreeOnTheirSharedFace) {
    PlanetField::tIgnoreBake = true;
    PlanetField f(42u, 32000.0f, false);
    static const int kDirs[6][3] = { { 1, 0, 0 }, { 2, 1, 3 }, { -3, 1, 2 }, { 1, -2, -2 }, { 3, 2, 1 }, { -1, 3, -2 } };
    constexpr int S = 17; // samples a side (16 cells)
    std::vector<float> a((size_t)S * S * S), b((size_t)S * S * S);
    long long compared = 0, differ = 0, faceEdges = 0;
    for (const auto& dv : kDirs)
        for (float stride : { 1.0f, 4.0f, 16.0f })
            for (int axis = 0; axis < 3; ++axis) {
                const Vector3 dir = Vector3Normalize({ (float)dv[0], (float)dv[1], (float)dv[2] });
                const Vector3 at = Vector3Scale(dir, f.radius + f.elevation(dir));
                const float cell = stride * (S - 1);
                // On the lattice of chunk origins (whole multiples of the block size), the surface inside the first block.
                const Vector3 oa = { floorf(at.x / cell) * cell, floorf(at.y / cell) * cell, floorf(at.z / cell) * cell };
                Vector3 ob = oa;
                (axis == 0 ? ob.x : axis == 1 ? ob.y : ob.z) += cell;
                f.baseDensityBlock(oa, stride, S, stride, a.data());
                f.baseDensityBlock(ob, stride, S, stride, b.data());
                // Both on one cube face's lattice (the pair on a cube edge, -y beside -z, joins two lattices: a known seam
                // of a few mm, not this test's subject).
                PlanetField::BlockGrid ga, gb;
                ASSERT_TRUE(f.prepareBlock(oa, stride, S, stride, ga) && f.prepareBlock(ob, stride, S, stride, gb));
                if (Vector3DistanceSqr(ga.n, gb.n) > 0.0f) { ++faceEdges; continue; }
                for (int i = 0; i < S; ++i)
                    for (int j = 0; j < S; ++j) {
                        auto at3 = [](int x, int y, int z) { return (size_t)x + (size_t)S * ((size_t)y + (size_t)S * (size_t)z); };
                        const size_t ia = axis == 0 ? at3(S - 1, i, j) : axis == 1 ? at3(i, S - 1, j) : at3(i, j, S - 1);
                        const size_t ib = axis == 0 ? at3(0, i, j) : axis == 1 ? at3(i, 0, j) : at3(i, j, 0);
                        ++compared;
                        if (memcmp(&a[ia], &b[ib], sizeof(float)) != 0) ++differ;
                    }
            }
    PlanetField::tIgnoreBake = false;
    EXPECT_LE(faceEdges, 3); // (one direction of the six lies on a cube edge)
    EXPECT_GT(compared, 10000);
    EXPECT_EQ(differ, 0) << differ << " of " << compared << " shared-face samples differ between neighbouring blocks";
}

// (#2153) A cave query round the planet's centre (a player whose body-local place was never set, from a stale save):
// nothing, at once. It used to run over the whole planet's cave cells (~1e8 builds), freezing the game on load.
TEST(Voxel, CaveQueriesAtTheCentreReturnNothing) {
    PlanetField::tIgnoreBake = true;
    PlanetField f(42u, 32000.0f, false);
    std::vector<PlanetField::CaveSpan> spans{ PlanetField::CaveSpan{} };
    f.caveSpansNear({ -50.0f, -10.0f, -50.0f }, { 50.0f, 90.0f, 50.0f }, spans);
    EXPECT_TRUE(spans.empty());
    std::vector<PlanetField::CaveEntrance> entrances{ PlanetField::CaveEntrance{} };
    f.caveEntrancesNear({ -50.0f, -10.0f, -50.0f }, { 50.0f, 90.0f, 50.0f }, entrances);
    EXPECT_TRUE(entrances.empty());
    PlanetField::tIgnoreBake = false;
}

TEST(Voxel, WetPassagesNearIsBoundedSortedAndDeterministic) {
    PlanetField::tIgnoreBake = true;
    PlanetField f(42u, 60000.0f, false);
    const Vector3 at = Vector3Scale(f.findSpawnDir(42u), f.radius - 90.0f); // 90 m under sea level, as CaveGas's test
    std::vector<PlanetField::WetPassage> a, b;
    f.wetPassagesNear(at, 60.0f, 2, a);
    f.wetPassagesNear(at, 60.0f, 2, b);
    EXPECT_EQ(a.size(), b.size());
    for (size_t i = 0; i < a.size(); ++i) {
        EXPECT_LE(a[i].dist, 60.0f);
        EXPECT_GT(a[i].wetness, 0.0f);
        EXPECT_LE(a[i].wetness, 1.0f);
        EXPECT_GE(a[i].radius, 0.0f);
        if (i + 1 < a.size()) EXPECT_LE(a[i].dist, a[i + 1].dist);
        EXPECT_FLOAT_EQ(a[i].dist, b[i].dist);
        EXPECT_FLOAT_EQ(a[i].wetness, b[i].wetness);
    }
    std::vector<PlanetField::WetPassage> one;
    f.wetPassagesNear(at, 60.0f, 1, one);
    EXPECT_LE(one.size(), 1u);
    PlanetField m(42u, 60000.0f, true);
    std::vector<PlanetField::WetPassage> none;
    m.wetPassagesNear(Vector3Scale(f.findSpawnDir(42u), m.radius - 90.0f), 60.0f, 2, none);
    EXPECT_TRUE(none.empty());
    PlanetField::tIgnoreBake = false;
}

// (#1905) The erosion bake's input heights give the same bits on every platform: a Linux server and a Windows client
// baked different planets from one seed, and their first difference was already in these samples. Each term is hashed
// on its own and printed, so the hosted CI's two legs show which one parts.
TEST(Voxel, BakeInputMatchesOneGoldenOnEveryPlatform) {
    PlanetField::tIgnoreBake = true;
    PlanetField f(42u, 32000.0f, false);
    enum { kLand, kCanyon, kFault, kVolcano, kKarst, kFold, kStrata, kTerms };
    static const char* kNames[kTerms] = { "land", "canyon", "fault", "volcano", "karst", "fold", "strata" };
    uint64_t h[kTerms];
    for (uint64_t& v : h) v = 1469598103934665603ull;
    auto mix = [&h](int t, float v) { uint32_t u; memcpy(&u, &v, sizeof u); for (int b = 0; b < 4; ++b) h[t] = (h[t] ^ ((u >> (8 * b)) & 0xFF)) * 1099511628211ull; };
    for (int i = 0; i < 4096; ++i) { // a Fibonacci sphere of directions (det:: trig: the directions themselves don't differ)
        const float y = 1.0f - 2.0f * (i + 0.5f) / 4096.0f, rr = sqrtf(std::max(0.0f, 1.0f - y * y)), a = 2.39996323f * (float)i;
        const Vector3 dir = { rr * det::Cosf(a), y, rr * det::Sinf(a) };
        const Vector3 s = Vector3Scale(dir, f.radius);
        const float land = f.testBakeInputHeight(dir, 200.0f);
        mix(kLand, land);
        mix(kCanyon, f.canyonFault(s.x, s.y, s.z));
        mix(kFault, Strata_FaultUplift(s, 42u));
        mix(kVolcano, Strata_Volcano(s, f.radius, 42u));
        mix(kKarst, Strata_KarstWeight(s, 42u) * Strata_KarstRelief(s, 42u));
        const StrataColumn col = f.strataColumn(dir);
        mix(kFold, Strata_FoldWeight(s, 42u) * Strata_OutcropBump(col, std::max(land, 1.0f), 42u));
        mix(kStrata, col.offset); mix(kStrata, col.thick);
    }
    PlanetField::tIgnoreBake = false;
    for (int t = 0; t < kTerms; ++t) printf("bake input probe %-8s %016llx\n", kNames[t], (unsigned long long)h[t]);
    constexpr uint64_t kGolden = 0x273659eee8d9496aull; // the land hash, Linux GCC (sandbox)
    EXPECT_EQ(h[kLand], kGolden) << std::hex << "(#1905) one CI leg only: the platforms' bake input differs (compare the legs' probe lines); both: a deliberate terrain change, update the constant. got 0x" << h[kLand];
}

// (#6166) A point at the planet's centre normalizes to the zero vector: elevation() crashed on it (a baked planet).
TEST(PlanetBake, ElevationAtTheCentreDoesNotCrash) {
    PlanetField f(42u, 6000.0f, false);
    f.bakeErosion("");
    ASSERT_NE(f.testErosion(), nullptr);
    const float pole = f.elevation({ 0.0f, 1.0f, 0.0f });
    EXPECT_EQ(f.elevation({ 0.0f, 0.0f, 0.0f }), pole);
    EXPECT_EQ(f.elevation({ NAN, NAN, NAN }), pole);
}

// (#2875) Seed 574793467's longest river: station 7334 read 26.79 m over neighbours at 26.57 m - at a piece joint a
// higher reach crossing it beat the joint's own level in RiverNetwork::nearest. Walking the path every 5 m, the wet
// surface must never rise (same 0.05 m slack as world/rivers-downstream).
TEST(Voxel, LongestRiverNeverRisesSeed574793467) {
    PlanetField f(574793467u, 60000.0f, false);
    f.bakeErosion("");
    const RiverNetwork* net = f.rivers();
    ASSERT_NE(net, nullptr);
    std::vector<Vector3> dirs;
    std::vector<float> levels;
    net->longestPath(5.0f, dirs, levels);
    ASSERT_GT(dirs.size(), 100u);
    float worstUp = 0.0f, prev = 1e30f;
    size_t worstAt = 0;
    for (size_t i = 0; i < dirs.size(); ++i) {
        const float w = f.waterElevation(dirs[i]);
        const float e = f.elevation(dirs[i]);
        if (w != PlanetField::kNoWater && e < w - 0.2f) {
            if (prev < 1e29f && w - prev > worstUp) { worstUp = w - prev; worstAt = i; }
            prev = std::min(prev, w);
        } else { prev = 1e30f; }
    }
    EXPECT_LT(worstUp, 0.05f) << "worst rise at station " << worstAt;
}

// (#2875) A point 10 m before a link's downstream joint must keep the span's interpolated level, even when a
// neighbour's end cap at the joint is lower.
static bool SpanBeforeJointCandidate(const std::vector<RiverNetwork::Link>& links, int i, float& expected, Vector3& point, bool requireThree) {
    const RiverNetwork::Link& l = links[i];
    if (l.inLake) return false;
    const float fall = std::max(l.la, l.lb) - std::min(l.la, l.lb);
    if (fall < 0.5f) return false; // m
    const float length = Vector3Distance(l.a, l.b);
    if (length < 30.0f) return false; // m
    const bool aDown = l.la < l.lb;
    const Vector3 joint = aDown ? l.a : l.b;
    const Vector3 other = aDown ? l.b : l.a;
    const float jointLevel = aDown ? l.la : l.lb;
    const float otherLevel = aDown ? l.lb : l.la;
    point = Vector3Add(joint, Vector3Scale(Vector3Subtract(other, joint), 10.0f / length)); // 10 m before the joint
    expected = jointLevel + (otherLevel - jointLevel) * (10.0f / length);
    // Endpoint grid (4 m cells), cached per links vector: links sharing a joint are the cap candidates.
    struct Grid { std::unordered_map<uint64_t, std::vector<int>> cells; };
    static const std::vector<RiverNetwork::Link>* cachedFor = nullptr;
    static Grid grid;
    auto keyOf = [](float x, float y, float z) {
        return (uint64_t)(int64_t)floorf(x / 4.0f) * 73856093ull ^ (uint64_t)(int64_t)floorf(y / 4.0f) * 19349663ull ^ (uint64_t)(int64_t)floorf(z / 4.0f) * 83492791ull;
    };
    if (cachedFor != &links) {
        cachedFor = &links;
        grid.cells.clear();
        for (int j = 0; j < (int)links.size(); ++j) {
            grid.cells[keyOf(links[j].a.x, links[j].a.y, links[j].a.z)].push_back(j);
            grid.cells[keyOf(links[j].b.x, links[j].b.y, links[j].b.z)].push_back(j);
        }
    }
    std::vector<int> near;
    for (int dx = -1; dx <= 1; ++dx) for (int dy = -1; dy <= 1; ++dy) for (int dz = -1; dz <= 1; ++dz) {
        const auto it = grid.cells.find(keyOf(joint.x + dx * 4.0f, joint.y + dy * 4.0f, joint.z + dz * 4.0f));
        if (it != grid.cells.end()) near.insert(near.end(), it->second.begin(), it->second.end());
    }
    std::sort(near.begin(), near.end());
    near.erase(std::unique(near.begin(), near.end()), near.end());
    // Link wa/wb are full widths (forEachLink: 2 * half width).
    auto capHolds = [&](const RiverNetwork::Link& m, float& level) {
        const Vector3 ab = Vector3Subtract(m.b, m.a);
        const float l2 = Vector3DotProduct(ab, ab);
        const float t = l2 > 0.0f ? std::clamp(Vector3DotProduct(Vector3Subtract(point, m.a), ab) / l2, 0.0f, 1.0f) : 0.0f;
        if (!(t <= 0.0f || t >= 1.0f)) return false;
        const float d = Vector3Distance(point, Vector3Add(m.a, Vector3Scale(ab, t)));
        if (d >= 0.5f * (m.wa + (m.wb - m.wa) * t)) return false; // half width at clamped t
        level = m.la + (m.lb - m.la) * t;
        return true;
    };
    auto nearJoint = [&](const RiverNetwork::Link& m) { return Vector3Distance(m.a, joint) <= 1.0f || Vector3Distance(m.b, joint) <= 1.0f; }; // 1 m
    bool hasLowerNeighbour = false;
    int atJoint = 0;
    for (int j : near) {
        if (j == i) continue;
        if (nearJoint(links[j])) ++atJoint;
        float level;
        if (!capHolds(links[j], level)) continue;
        if (level < expected - 0.05f) hasLowerNeighbour = true; // m
        if (level < expected - 0.01f && !nearJoint(links[j])) return false; // m
    }
    if (!hasLowerNeighbour) return false;
    if (requireThree && atJoint < 3) return false;
    return true;
}

TEST(Voxel, RiverCapDoesNotStealSpanTenMetresBeforeJoint) {
    PlanetField f(574793467u, 60000.0f, false);
    f.bakeErosion("");
    const RiverNetwork* net = f.rivers();
    ASSERT_NE(net, nullptr);
    std::vector<RiverNetwork::Link> links;
    net->forEachLink([&](const RiverNetwork::Link& l) { links.push_back(l); });
    int checked = 0;
    for (int i = 0; i < (int)links.size(); ++i) {
        float expected; Vector3 point;
        if (!SpanBeforeJointCandidate(links, i, expected, point, false)) continue;
        ++checked;
        const RiverNetwork::Hit hit = net->nearest(Vector3Normalize(point), 60.0f);
        EXPECT_TRUE(hit.found) << "link " << i;
        EXPECT_EQ(hit.piece, i) << "link " << i;
        EXPECT_NEAR(hit.level, expected, 0.01f) << "link " << i;
    }
    EXPECT_GT(checked, 0);
}

TEST(Voxel, RiverCapDoesNotStealSpanAtThreeLinkJoint) {
    PlanetField f(574793467u, 60000.0f, false);
    f.bakeErosion("");
    const RiverNetwork* net = f.rivers();
    ASSERT_NE(net, nullptr);
    std::vector<RiverNetwork::Link> links;
    net->forEachLink([&](const RiverNetwork::Link& l) { links.push_back(l); });
    // Joints with >= 3 links ending within 1.0 m of a common endpoint (endpoint grid: 4 m cells).
    auto cellKey = [](float x, float y, float z) {
        return (uint64_t)(int64_t)floorf(x / 4.0f) * 73856093ull ^ (uint64_t)(int64_t)floorf(y / 4.0f) * 19349663ull ^ (uint64_t)(int64_t)floorf(z / 4.0f) * 83492791ull;
    };
    std::unordered_map<uint64_t, std::vector<int>> endpoints;
    for (int j = 0; j < (int)links.size(); ++j) {
        endpoints[cellKey(links[j].a.x, links[j].a.y, links[j].a.z)].push_back(j);
        endpoints[cellKey(links[j].b.x, links[j].b.y, links[j].b.z)].push_back(j);
    }
    std::vector<Vector3> counted;
    int joints = 0;
    for (const RiverNetwork::Link& l : links) {
        for (const Vector3* e : { &l.a, &l.b }) {
            bool seen = false;
            for (const Vector3& c : counted) if (Vector3Distance(c, *e) <= 1.0f) { seen = true; break; }
            if (seen) continue;
            std::vector<int> near;
            for (int dx = -1; dx <= 1; ++dx) for (int dy = -1; dy <= 1; ++dy) for (int dz = -1; dz <= 1; ++dz) {
                const auto it = endpoints.find(cellKey(e->x + dx * 4.0f, e->y + dy * 4.0f, e->z + dz * 4.0f));
                if (it != endpoints.end()) near.insert(near.end(), it->second.begin(), it->second.end());
            }
            std::sort(near.begin(), near.end());
            near.erase(std::unique(near.begin(), near.end()), near.end());
            int n = 0;
            for (int j : near)
                if (Vector3Distance(links[j].a, *e) <= 1.0f || Vector3Distance(links[j].b, *e) <= 1.0f) ++n;
            if (n >= 3) { ++joints; counted.push_back(*e); }
        }
    }
    EXPECT_GT(joints, 0);
    int checked = 0;
    for (int i = 0; i < (int)links.size(); ++i) {
        float expected; Vector3 point;
        if (!SpanBeforeJointCandidate(links, i, expected, point, true)) continue;
        ++checked;
        const RiverNetwork::Hit hit = net->nearest(Vector3Normalize(point), 60.0f);
        EXPECT_TRUE(hit.found) << "link " << i;
        EXPECT_EQ(hit.piece, i) << "link " << i;
        EXPECT_NEAR(hit.level, expected, 0.01f) << "link " << i;
    }
    printf("RiverCapDoesNotStealSpanAtThreeLinkJoint checked %d\n", checked);
    EXPECT_GT(checked, 0);
}

// (#2516, step 7 slice P) Today's BAKED ground, pinned: the goldens above skip the erosion bake, so they can't show that a
// switched-off terrain step leaves the ground as it was. A small baked planet (seed 42, 6 km, baked here, never read from a
// cache: a stale one would hide a change): the bake's params key and hash, the river network's content hash, and the
// elevation and density (2 m above, 3 m and 40 m below the surface) at 256 places over the planet and on up to 256 along
// its rivers. One test, so the planet is baked once. A deliberate terrain change updates the constants.
// Measured in a fresh process (a threadsafe death test): in-process values can still differ (#5842: caches shared
// between tests). The constants are
// what a fresh process gets, as a game does at start.
static void CheckBakedGroundGolden() {
    PlanetField f(42u, 6000.0f, false);
    f.bakeErosion("");
    ASSERT_NE(f.testErosion(), nullptr);
    const RiverNetwork* net = f.rivers();
    ASSERT_NE(net, nullptr);
    ASSERT_TRUE(net->bakeNative());
    std::vector<Vector3> dirs;
    for (int i = 0; i < 256; ++i) { // a Fibonacci sphere (det:: trig)
        const float y = 1.0f - 2.0f * (i + 0.5f) / 256.0f, rr = sqrtf(std::max(0.0f, 1.0f - y * y)), a = 2.39996323f * (float)i;
        dirs.push_back({ rr * det::Cosf(a), y, rr * det::Sinf(a) });
    }
    std::vector<Vector3> wet;
    net->forEachCentrePoint(50.0f, [&wet](Vector3 d, float, float) { wet.push_back(d); });
    ASSERT_GE(wet.size(), 64u) << "the planet needs rivers to pin the ground beside them";
    for (size_t i = 0, step = std::max<size_t>(1, wet.size() / 256); i < wet.size() && dirs.size() < 512; i += step) dirs.push_back(wet[i]);
    uint64_t h = 1469598103934665603ull;
    auto mix = [&h](float v) { uint32_t u; memcpy(&u, &v, sizeof u); for (int b = 0; b < 4; ++b) h = (h ^ ((u >> (8 * b)) & 0xFF)) * 1099511628211ull; };
    for (size_t k = 0; k < dirs.size(); ++k) {
        const float e = f.elevation(dirs[k]);
        const float r = f.radius + e;
        mix(e);
        for (float off : { 2.0f, -3.0f, -40.0f }) mix(f.baseDensity(Vector3Scale(dirs[k], r + off)));
        if (k % 32 == 31) printf("baked ground probe, places to %3zu: %016llx\n", k, (unsigned long long)h);
    }
    // The params key as the cache file holds it (bakeErosion fills the params from the biome table and env).
    const std::string path = ::testing::TempDir() + "test-2516.erosion";
    uint64_t key = 0; unsigned seed = 0;
    ASSERT_TRUE(f.testErosion()->save(path) && PlanetErosion::PeekKey(path, key, seed));
    std::remove(path.c_str());
    const uint64_t bake = f.testErosion()->hash(), rivers = net->contentHash();
    printf("baked ground: params key %016llx, bake %016llx, rivers %016llx, ground %016llx (%zu places)\n",
           (unsigned long long)key, (unsigned long long)bake, (unsigned long long)rivers, (unsigned long long)h, dirs.size());
    constexpr uint64_t kKey = 0x2e338754b1084e82ull, kBake = 0xeeda5cbcc4869e62ull, kRivers = 0x7e2da3a5f51522c9ull, kGround = 0xa9bcf539523024e9ull; // Linux GCC (#6398: open lakes lowered, rivers only)
    EXPECT_EQ(key, kKey) << std::hex << "the erosion params key changed (parameters or kErosionBakeVersion). got 0x" << key;
    EXPECT_EQ(bake, kBake) << std::hex << "the bake's result changed (on one CI leg only: the platforms part). got 0x" << bake;
    EXPECT_EQ(rivers, kRivers) << std::hex << "the river network changed. got 0x" << rivers;
    EXPECT_EQ(h, kGround) << std::hex << "the ground a player gets changed. got 0x" << h;
}
TEST(Voxel, BakedGroundMatchesOneGoldenOnEveryPlatform) {
    GTEST_FLAG_SET(death_test_style, "threadsafe"); // re-runs the binary: no state from earlier tests
    EXPECT_EXIT({ CheckBakedGroundGolden(); fflush(stdout); std::_Exit(::testing::Test::HasFailure() ? 1 : 0); },
                ::testing::ExitedWithCode(0), "");
}

// (#6436) The ground is squeezed near the top of the elevation bound; every water level read from the bake must be too.
// The bound is pulled down after the bake, so the knee lies at 10 m and a small planet's water stands over it.
TEST(Voxel, EveryBakeWaterLevelIsInTheGroundsHeights) {
    PlanetField f(42u, 6000.0f, false);
    f.bakeErosion("");
    const PlanetErosion* ero = f.testErosion();
    ASSERT_NE(ero, nullptr);
    RiverNetwork::Params plain; // no squeeze: the bake's own levels
    plain.riverArea = 1.0e6f;
    plain.lakeDepth = 1.5f;
    const RiverNetwork raw(*ero, f.radius, plain);
    f.maxElevation = 10.0f + 265.0f;
    const RiverNetwork* net = f.rivers();
    ASSERT_NE(net, nullptr);

    int lakeCells = 0, riverHigh = 0, pondsHigh = 0;
    for (const auto& fc : ero->filledCells()) { // lakes (their level is the spill or the fill)
        float was, is, o0, o1;
        const Vector3 d = ero->flowDir(fc.first);
        if (!raw.lakeAt(d, was, o0) || o0 > 0.0f || !net->lakeAt(d, is, o1) || o1 > 0.0f) continue;
        ASSERT_LE(is, f.squeezeHeight(was)); // the open-water pass (#6398) only lowers
        lakeCells += was > 10.0f && is == f.squeezeHeight(was); // bit for bit where it left the lake
    }
    float rawTop = 0.0f, top = 0.0f; // rivers
    raw.forEachLink([&](const RiverNetwork::Link& l) { rawTop = std::max(rawTop, l.la); });
    net->forEachLink([&](const RiverNetwork::Link& l) { top = std::max(top, l.la); riverHigh += l.la > 10.0f; });
    EXPECT_GT(rawTop, 230.0f) << "no river high enough to tell";
    EXPECT_LT(top, 215.0f) << "a river level left in the bake's heights";
    for (const PlanetErosion::Pond& p : ero->ponds()) { // ponds
        const PlanetField::WaterSource ws = f.waterSourceAt(p.dir);
        if (ws.kind != 3 || Vector3Distance(ws.pondDir, p.dir) * f.radius > 0.5f) continue;
        EXPECT_LE(ws.level, f.squeezeHeight(p.level)) << "a pond over its squeezed level " << p.level;
        pondsHigh += p.level > 11.0f;
    }
    EXPECT_GT(lakeCells, 0);
    EXPECT_GT(riverHigh, 0);
    EXPECT_GT(pondsHigh, 0);
}

// (#6436) A node's eased position can lie in a squeezed lake: the river ends there at the lake's level. This small planet
// has one such node.
TEST(Voxel, ARiverEndingInASqueezedLakeHoldsItsLevel) {
    PlanetField f(2u, 12000.0f, false);
    f.bakeErosion("");
    f.maxElevation = 10.0f + 265.0f; // the knee at 10 m
    const RiverNetwork* net = f.rivers();
    ASSERT_NE(net, nullptr);
    int ends = 0;
    net->forEachLink([&](const RiverNetwork::Link& l) {
        float level, outside;
        if (!net->lakeAt(Vector3Normalize(l.b), level, outside) || outside > 0.0f || level <= 10.0f) return;
        ++ends;
        EXPECT_LE(l.lb, level + 0.5f) << "a river end over its lake";
    });
    EXPECT_GT(ends, 0);
}

// (#2516) The river network is the same for any thread count: every machine builds its own from the bake (host and clients
// alike). The hook passes the core count, so a small CI runner splits the work the same ways as a big machine.
TEST(Voxel, RiverNetworkSameForAnyThreadCount) {
    for (unsigned seed : { 42u, 2554u }) {
        PlanetField f(seed, 6000.0f, false);
        f.bakeErosion("");
        ASSERT_NE(f.testErosion(), nullptr);
        uint64_t first = 0;
        for (int threads : { 1, 2, 3, 4, 6, 8, 16 }) {
            gRiverThreadsForTest = threads;
            const uint64_t h = f.buildRivers()->contentHash();
            gRiverThreadsForTest = 0;
            if (threads == 1) first = h;
            EXPECT_EQ(h, first) << "seed " << seed << ", " << threads << " threads";
        }
    }
}

// (#6229) The ground the network builds its levels from must not remember what its thread looked up before: each thread gets
// other points, so the levels changed with the core count. The same points, forwards and backwards, on fresh threads.
TEST(Voxel, RiverGroundIgnoresWhatWasAskedBefore) {
    PlanetField f(42u, 6000.0f, false);
    f.bakeErosion("");
    ASSERT_NE(f.testErosion(), nullptr);
    std::vector<Vector3> dirs;
    f.rivers()->forEachCentrePoint(4.0f, [&](Vector3 d, float, float) {
        const Vector3 e = Vector3Normalize(Vector3CrossProduct(fabsf(d.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }, d));
        for (float off : { -6.0f, 0.0f, 6.0f }) dirs.push_back(Vector3Normalize(Vector3Add(d, Vector3Scale(e, off / f.radius))));
    });
    ASSERT_GE(dirs.size(), 1000u);
    std::vector<float> fwd(dirs.size()), back(dirs.size());
    std::thread([&] { for (size_t i = 0; i < dirs.size(); ++i) fwd[i] = f.riverBakeGround(dirs[i]); }).join();
    std::thread([&] { for (size_t i = dirs.size(); i-- > 0;) back[i] = f.riverBakeGround(dirs[i]); }).join();
    size_t differ = 0;
    for (size_t i = 0; i < dirs.size(); ++i) differ += memcmp(&fwd[i], &back[i], sizeof(float)) != 0;
    EXPECT_EQ(differ, 0u) << "of " << dirs.size();
}

// (#5842) What is kept per thread for a field is that field's alone: a later planet in the same storage (one address, as a
// reloaded world can get from the allocator) reads its strata columns and floating islands as a planet elsewhere does.
TEST(Voxel, ALaterPlanetAtTheSameAddressReadsNothingOfTheEarlierOne) {
    PlanetField::tIgnoreBake = true;
    std::vector<Vector3> dirs;
    for (int i = 0; i < 256; ++i) { // a Fibonacci sphere (det:: trig)
        const float y = 1.0f - 2.0f * (i + 0.5f) / 256.0f, rr = sqrtf(std::max(0.0f, 1.0f - y * y)), a = 2.39996323f * (float)i;
        dirs.push_back({ rr * det::Cosf(a), y, rr * det::Sinf(a) });
    }
    auto read = [&dirs](const PlanetField& f, std::vector<int>& rocks, std::vector<float>& islands) {
        for (const Vector3& d : dirs) rocks.push_back((int)f.rockTypeAt(Vector3Scale(d, f.radius - 30.0f), 30.0f, false));
        std::vector<Vector3> found;
        for (size_t i = 0; i < dirs.size(); i += 16) {
            f.floatingIslandsNear(dirs[i], 12000.0f, found);
            islands.push_back((float)found.size());
            for (const Vector3& v : found) islands.insert(islands.end(), { v.x, v.y, v.z });
        }
    };
    std::vector<int> wantRocks, rocks, scratchRocks;
    std::vector<float> wantIslands, islands, scratchIslands;
    { // the reference: a planet of its own, on its own thread (nothing kept yet)
        const PlanetField ref(7u, 32000.0f, false);
        std::thread([&] { PlanetField::tIgnoreBake = true; read(ref, wantRocks, wantIslands); }).join();
    }
    std::optional<PlanetField> slot;
    slot.emplace(42u, 32000.0f, false);
    read(*slot, scratchRocks, scratchIslands);
    slot.emplace(7u, 32000.0f, false);
    read(*slot, rocks, islands);
    PlanetField::tIgnoreBake = false;
    ASSERT_NE(scratchRocks, wantRocks) << "the two planets must differ here for the test to mean anything";
    ASSERT_NE(scratchIslands, wantIslands);
    EXPECT_EQ(rocks, wantRocks);
    EXPECT_EQ(islands, wantIslands);
}

// (#3678 step 1) RAYLIBGAME_RIVER_REACHES: the erosion bake is the same, bit for bit, off and on (the new river rock is
// not in its input); only the river network's cache key differs, and with the switch off again it is the old one.
TEST(Voxel, RiverReachesLeavesTheBakeAlone) {
    PlanetField::tIgnoreBake = true;
    PlanetField f(42u, 3000.0f, false);
    const ErosionParams p;
    auto bake = [&](PlanetErosion& b) {
        b.build([&](Vector3 d, float fp) { return f.testBakeInputHeight(d, fp); }, f.radius, 42u, p, 2,
                [&](Vector3 d, float h0) { return f.bakeStrataColumn(d, h0); });
    };
    auto set = [](bool on) {
#ifdef _WIN32
        _putenv(on ? "RAYLIBGAME_RIVER_REACHES=1" : "RAYLIBGAME_RIVER_REACHES=");
#else
        if (on) setenv("RAYLIBGAME_RIVER_REACHES", "1", 1); else unsetenv("RAYLIBGAME_RIVER_REACHES");
#endif
    };
    set(false);
    PlanetErosion off, on;
    bake(off);
    const uint64_t paramsOff = ErosionParamsKey(p), riverOff = RiverCacheKey(RiverNetwork::Params{}, off, f.radius);
    EXPECT_EQ(f.testRiverRockCut(), kRiverRockCut);
    set(true);
    EXPECT_TRUE(RiverReachesOn());
    EXPECT_EQ(RiverRockCut(), kRiverReachRockCut);
    EXPECT_EQ(f.testRiverRockCut(), kRiverReachRockCut);
    bake(on);
    const uint64_t paramsOn = ErosionParamsKey(p), riverOn = RiverCacheKey(RiverNetwork::Params{}, off, f.radius);
    set(false);
    PlanetField::tIgnoreBake = false;
    ASSERT_TRUE(off.ready() && on.ready());
    EXPECT_EQ(off.hash(), on.hash());
    EXPECT_EQ(paramsOff, paramsOn);
    EXPECT_NE(riverOff, riverOn);
    EXPECT_EQ(riverOff, RiverCacheKey(RiverNetwork::Params{}, off, f.radius));
}

// (#1977) Biome variants over a whole 60 km planet, at a fixed 100 m elevation (no bake needed): the variant axis is
// even (its quantile table works), each ungated variant covers its biomes.txt share of its type, gates hold, and a
// variant's type is always biomeAt's biome.
TEST(Voxel, BiomeVariantsCoverTheirShares) {
    PlanetField::tIgnoreBake = true;
    PlanetField f(42u, 60000.0f, false);
    const BiomeVariantTable& t = BiomeVariants();
    ASSERT_GT((int)t.defs.size(), (int)Biome::Count) << "biomes.txt did not load (tests run from the repo root)";
    constexpr int N = 120000;
    constexpr float kElev = 100.0f;
    int decile[10] = {}, typeCount[(int)Biome::Count] = {}, mismatch = 0;
    std::vector<int> count(t.defs.size(), 0);
    for (int i = 0; i < N; ++i) {
        const float y = 1.0f - 2.0f * (i + 0.5f) / N, r = sqrtf(std::max(0.0f, 1.0f - y * y)), a = 2.39996323f * i;
        const Vector3 d = { cosf(a) * r, y, sinf(a) * r };
        ++decile[std::min(9, (int)(f.variantU(d) * 10.0f))];
        const int v = f.variantAt(d, kElev);
        ASSERT_GE(v, 0);
        ++count[v];
        ++typeCount[(int)t.defs[v].type];
        if (t.defs[v].type != f.biomeAt(d, kElev)) ++mismatch;
    }
    EXPECT_EQ(mismatch, 0);
    for (int k = 0; k < 10; ++k) EXPECT_NEAR(decile[k] / (float)N, 0.1f, 0.03f) << "decile " << k;
    int checked = 0;
    for (int b = 0; b < (int)Biome::Count; ++b) {
        if (typeCount[b] < 4000) continue; // too little of this type on the planet to measure shares
        bool anyGate = false;
        float total = 0.0f;
        for (int id : t.byType[b]) { anyGate |= t.defs[id].gated(); total += t.defs[id].weight; }
        for (int id : t.byType[b]) {
            const float share = count[id] / (float)typeCount[b];
            if (kElev < t.defs[id].elevMin || kElev > t.defs[id].elevMax) EXPECT_EQ(count[id], 0) << t.defs[id].key << " outside its elevation gate";
            if (anyGate) continue; // a failed gate moves points to the next band: no exact shares
            EXPECT_NEAR(share, t.defs[id].weight / total, 0.08f) << t.defs[id].key;
            ++checked;
        }
    }
    EXPECT_GE(checked, 9); // shares measured on at least three types
    PlanetField::tIgnoreBake = false;
}

// (#1856 M11) The rivers' smooth land takes the world's roughness as land() does (without it, rivers left the land on a
// rough or smooth world): linear in it, and its hills gone at roughness 0.
TEST(Voxel, RiverLandFollowsRoughness) {
    PlanetField::tIgnoreBake = true;
    auto at = [](float roughness, Vector3 dir) {
        PlanetField f(42u, 32000.0f, false);
        WorldGenParams p; p.roughness = roughness;
        f.setGenParams(p);
        return f.testBroadLand(dir, 4.0f);
    };
    float most = 0.0f;
    for (const Vector3 raw : { Vector3{ 0.3f, 0.8f, 0.5f }, Vector3{ -0.6f, 0.2f, 0.77f }, Vector3{ 0.1f, -0.9f, 0.4f } }) {
        const Vector3 dir = Vector3Normalize(raw);
        const float b0 = at(0.0f, dir), b1 = at(1.0f, dir), b2 = at(2.0f, dir);
        EXPECT_NEAR(b2 - b1, b1 - b0, 0.01f);
        most = std::max(most, fabsf(b1 - b0));
    }
    EXPECT_GT(most, 0.5f); // the hills count for something somewhere
    PlanetField::tIgnoreBake = false;
}
// (#1856 M12) A cell whose cave made a chamber can still have an entrance (the chamber's centre marker counted as one, so
// those cells never got a hillside mouth): over the cells under a patch of the surface, some chamber cells have one.
TEST(Voxel, ChamberCellsCanHaveAnEntrance) {
    PlanetField::tIgnoreBake = true;
    PlanetField f(42u, 32000.0f, false);
    int chambers = 0, withEntrance = 0;
    const int r0 = (int)floorf(32000.0f / kCaveCell) - 2, r1 = r0 + 3; // the shell of cells round the surface
    for (int cx = r0; cx <= r1; ++cx)
        for (int cy = -40; cy <= 40; ++cy)
            for (int cz = -40; cz <= 40; ++cz) {
                const auto cell = CaveCell(f, f.terrainSeed(), cx, cy, cz);
                bool chamber = false, entrance = false;
                for (const CaveMouth& m : cell->mouths) { chamber = chamber || m.kind == 3; entrance = entrance || m.kind != 3; }
                chambers += chamber;
                withEntrance += chamber && entrance;
            }
    PlanetField::tIgnoreBake = false;
    EXPECT_GT(chambers, 0);
    EXPECT_GT(withEntrance, 0) << chambers << " chamber cells, none with an entrance";
}

// (#1859 L11) Entrances near a chamber's centre never list the centre itself (creatures took it for a mouth).
TEST(Voxel, ChamberCentreIsNoEntrance) {
    if (!PlanetField::CavesGraph()) GTEST_SKIP() << "graph caves off";
    PlanetField::tIgnoreBake = true;
    PlanetField f(42u, 32000.0f, false);
    const int r0 = (int)floorf(32000.0f / kCaveCell) - 2, r1 = r0 + 3;
    int checked = 0;
    for (int cx = r0; cx <= r1 && checked < 5; ++cx)
        for (int cy = -40; cy <= 40 && checked < 5; ++cy)
            for (int cz = -40; cz <= 40 && checked < 5; ++cz)
                for (const CaveMouth& m : CaveCell(f, f.terrainSeed(), cx, cy, cz)->mouths) {
                    if (m.kind != 3) continue;
                    std::vector<PlanetField::CaveEntrance> ents;
                    f.caveEntrancesNear(Vector3SubtractValue(m.at, 1.0f), Vector3AddValue(m.at, 1.0f), ents);
                    for (const PlanetField::CaveEntrance& e : ents) EXPECT_NE(e.kind, 3);
                    ++checked;
                }
    PlanetField::tIgnoreBake = false;
    EXPECT_GT(checked, 0);
}
// (#1076) Fault fissures: cells on a fault line start them; each is a chain of slot segments (kind fissure) whose `up` lies
// across the slot (at right angles to its run and, but for the lean, to the vertical), narrow against its height, open
// along its axis, roofed (rock 5 m under the ground over it), and no entrance. Cells off the fault regions have none.
TEST(Voxel, FaultFissuresFollowTheFaultLines) {
    if (!PlanetField::CavesGraph()) GTEST_SKIP() << "graph caves off";
    if (getenv("RAYLIBGAME_CAVE_FISSURES") && getenv("RAYLIBGAME_CAVE_FISSURES")[0] == '0') GTEST_SKIP() << "fissures off";
    PlanetField::tIgnoreBake = true;
    const float R = 32000.0f;
    PlanetField f(42u, R, false);
    // Directions on a fault line (|value| within ~100 m of the crossing, well inside a region), ~450 m apart, on land.
    constexpr int kDirs = 60000;
    int lineCells = 0, fissures = 0, segsSeen = 0, open = 0, offRegion = 0, offRegionFissures = 0;
    std::vector<Vector3> seen;
    for (int i = 0; i < kDirs && fissures < 6; ++i) {
        const float y = 1.0f - 2.0f * (i + 0.5f) / kDirs, rr = sqrtf(1.0f - y * y), a = 2.39996323f * i;
        const Vector3 d = { rr * cosf(a), y, rr * sinf(a) };
        float region = 0.0f;
        const float v = Strata_FaultValue(Vector3Scale(d, R), f.terrainSeed(), &region);
        const Vector3 s = Vector3Scale(d, R);
        const int c[3] = { (int)floorf(s.x / kCaveCell), (int)floorf(s.y / kCaveCell), (int)floorf(s.z / kCaveCell) };
        if (region <= 0.0f) {
            if (offRegion < 200) { ++offRegion; for (const CaveMouth& m : CaveCell(f, f.terrainSeed(), c[0], c[1], c[2])->mouths) offRegionFissures += m.kind == 6; }
            continue;
        }
        if (region < 0.9f || fabsf(v) > 0.004f || f.elevation(d) < 20.0f) continue;
        ++lineCells;
        for (int dz = -1; dz <= 1; ++dz) for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
            const auto cell = CaveCell(f, f.terrainSeed(), c[0] + dx, c[1] + dy, c[2] + dz);
            for (const CaveMouth& m : cell->mouths) {
                if (m.kind != 6) continue;
                bool dup = false;
                for (const Vector3& q : seen) dup = dup || Vector3Distance(q, m.at) < 1.0f;
                if (dup) continue;
                seen.push_back(m.at);
                ++fissures;
                EXPECT_GE(m.radius, 30.0f); EXPECT_LE(m.radius, 310.0f);
                float reg = 0.0f;
                EXPECT_LT(fabsf(Strata_FaultValue(Vector3Scale(m.out, R), f.terrainSeed(), &reg)), 0.0008f) << "its middle is on the line (~20 m)";
                EXPECT_GE(reg, 0.3f);
                std::vector<PlanetField::CaveEntrance> ents;
                f.caveEntrancesNear(Vector3SubtractValue(m.at, 1.0f), Vector3AddValue(m.at, 1.0f), ents);
                for (const PlanetField::CaveEntrance& e : ents) EXPECT_NE(e.kind, 6) << "a fissure's middle is no entrance";
            }
            for (const CaveSeg& sg : cell->segs) {
                if (sg.kind != (int)CaveKind::Fissure) continue;
                ++segsSeen;
                const Vector3 mid = Vector3Scale(Vector3Add(sg.a, sg.b), 0.5f), up = Vector3Normalize(mid);
                const Vector3 ab = Vector3Normalize(Vector3Subtract(sg.b, sg.a));
                EXPECT_NEAR(Vector3Length(sg.up), 1.0f, 1e-3f);
                EXPECT_LT(fabsf(Vector3DotProduct(sg.up, ab)), 1e-3f) << "up is across the run";
                EXPECT_LT(fabsf(Vector3DotProduct(sg.up, up)), 0.27f) << "up is level but for the lean (14 degrees)";
                EXPECT_GT(sg.flat, 0.04f); EXPECT_LT(sg.flat, 0.32f);
                EXPECT_NEAR(Vector3Distance(sg.a, sg.b), 20.0f, 12.0f);
                const float ground = R + f.elevation(up);
                EXPECT_GE(f.baseDensity(Vector3Scale(up, ground - 5.0f)), ISO_LEVEL) << "rock over the slot: closed at the top";
                open += f.baseDensity(mid) < ISO_LEVEL;
            }
        }
    }
    PlanetField::tIgnoreBake = false;
    printf("fissures: %d on %d fault-line points, %d segments (%d open at the middle); %d cells off the regions\n", fissures, lineCells, segsSeen, open, offRegion);
    EXPECT_GT(lineCells, 0) << "no fault line found on this planet";
    EXPECT_GT(fissures, 0);
    EXPECT_GE(segsSeen, 3 * fissures);
    EXPECT_GE(5 * open, 4 * segsSeen) << "four fifths or more of the segments are open at their middle";
    EXPECT_EQ(offRegionFissures, 0);
}
// (#2528) An alcove is a plain box recess: open inside its roof/floor/width band, solid beyond each face, and never open
// past its ends. The five noises differ from the alcove branch (no noise is read), so they only stand in for real ones.
TEST(Voxel, AlcoveRecessReadsSolidBehindRoofAndOpenAtFloor) {
    const SimplexNoise n0(0.01f, 1.0f, 2.0f, 0.5f, 11.0f, 22.0f, 33.0f);
    const SimplexNoise n1(0.01f, 1.0f, 2.0f, 0.5f, 11.0f, 22.0f, 44.0f);
    const SimplexNoise n2(0.01f, 1.0f, 2.0f, 0.5f, 11.0f, 22.0f, 55.0f);
    const SimplexNoise n3(0.01f, 1.0f, 2.0f, 0.5f, 11.0f, 22.0f, 66.0f);
    const SimplexNoise n4(0.01f, 1.0f, 2.0f, 0.5f, 11.0f, 22.0f, 77.0f);
    CaveNoises N{ n0, n1, n2, n3, n4 };
    const float segs[24] = { 0.0f, 0.0f, 0.0f, 4.0f, 15.0f, 0.0f, 0.0f, 6.0f, 0.0f, 1.0f, 0.0f, 3.0f,
                             -20.0f, -20.0f, -20.0f, 8.0f, 35.0f, 20.0f, 20.0f, 0.0f, 0.0f, 0.0f, 1.0f, 0.0f };
    auto dist = [&](const Vector3& q) {
        float sol = 0.0f;
        const float d = CaveGraphDistance(N, q, segs, 1, sol);
        EXPECT_FALSE(std::isnan(d)) << q.x << "," << q.y << "," << q.z; // (q is a Vector3, not streamable)
        return d;
    };
    EXPECT_LT(dist({ 7.0f, -1.0f, 2.0f }), 0.0f) << "inside the recess, between roof and floor";
    EXPECT_GT(dist({ 7.0f, 6.0f, 0.0f }), 0.0f) << "above the roof: rock";
    const float dFloor = dist({ 7.0f, -4.0f, 0.0f }), dDeep = dist({ 7.0f, -8.0f, 0.0f });
    EXPECT_GT(dFloor, 0.0f) << "below the floor: rock";
    EXPECT_GT(dDeep, 0.0f);
    EXPECT_GT(dDeep, dFloor) << "deeper under the floor reads farther";
    EXPECT_GT(dist({ 20.0f, 0.0f, 0.0f }), 0.0f) << "past the far end";
    EXPECT_GT(dist({ 7.0f, 0.0f, 8.0f }), 0.0f) << "beyond the half-width";
}
// (#2070 step 2) A box gathers the middle and deep bands' cells only where its depth comes within kCaveBandReach of them:
// a block at the surface or in the shallow band reads band 0 alone (its gather costs what it did), a middle one band 0 and
// 1, a deep one all three. Band 0's key hashes as before the band was in it (its random numbers stay).
TEST(Voxel, CaveBandsByDepth) {
    PlanetField f(42u, 60000.0f, false);
    // A flat spot (the mask takes the ground's range over the box's corners: on a slope the margins below would not hold).
    Vector3 dir = Vector3Normalize(Vector3{ 0.3f, 0.8f, 0.5f });
    bool flat = false;
    for (int i = 0; i < 400 && !flat; ++i) {
        const Vector3 d = Vector3Normalize(Vector3{ 0.3f + 0.01f * (i % 20), 0.8f, 0.5f + 0.01f * (i / 20) });
        const Vector3 a1 = Vector3Normalize(Vector3CrossProduct(d, Vector3{ 0, 0, 1 })), a2 = Vector3CrossProduct(d, a1);
        const float e0 = f.elevation(d);
        float relief = 0.0f;
        for (float u : { -40.0f, 40.0f })
            for (float v : { -40.0f, 40.0f })
                relief = std::max(relief, fabsf(f.elevation(Vector3Normalize(Vector3Add(Vector3Scale(d, f.radius), Vector3Add(Vector3Scale(a1, u), Vector3Scale(a2, v))))) - e0));
        if (relief < 3.0f) { dir = d; flat = true; }
    }
    ASSERT_TRUE(flat);
    const float ground = f.radius + f.elevation(dir);
    auto maskAt = [&](float depth) { // a 32 m block centred `depth` m under the ground
        const Vector3 c = Vector3Scale(dir, ground - depth);
        const Vector3 lo = Vector3SubtractValue(c, 16.0f), hi = Vector3AddValue(c, 16.0f);
        return CaveBandMask(f, lo, hi, Vector3Length(c) - 28.0f, Vector3Length(c) + 28.0f);
    };
    EXPECT_EQ(maskAt(0.0f), 1u);
    EXPECT_EQ(maskAt(kDepth.middle - kCaveBandReach - 60.0f), 1u);
    EXPECT_EQ(maskAt(kDepth.middle + 10.0f), 3u);                       // (260 m: the deep band's reach starts at 272 m)
    EXPECT_EQ(maskAt(0.5f * (kDepth.middle + kDepth.deep)), 7u);
    EXPECT_EQ(maskAt(kDepth.deep + kCaveBandReach + 60.0f), 5u);
    CaveCellKey k0{ 7u, 1, 2, 3 }, k1 = k0;
    k1.band = 1;
    EXPECT_EQ(CaveCellHash{}(k0), ((size_t)7u * 2654435761u) ^ ((size_t)1 * 73856093u) ^ ((size_t)2 * 19349663u) ^ ((size_t)3 * 83492791u));
    EXPECT_NE(CaveCellHash{}(k1), CaveCellHash{}(k0));
    EXPECT_FALSE(k0 == k1);
}
// (#2070 step 3) The middle and deep networks: every passage point of the middle band lies 250-500 m under its own ground,
// every one of the deep band 500 m+ under it with its radius clear of the mantle by mantleClearance; the large caverns are
// in the deep band and no longer in band 0 (bands on, the default).
TEST(Voxel, CaveBandNetworksKeepToTheirDepths) {
    if (!CaveBandsOn()) GTEST_SKIP() << "RAYLIBGAME_CAVE_BANDS=0";
    PlanetField f(42u, 60000.0f, false);
    const Vector3 dir = Vector3Normalize(Vector3{ 0.3f, 0.8f, 0.5f });
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(dir, Vector3{ 0, 0, 1 })), t2 = Vector3CrossProduct(dir, t1);
    int passages[kCaveBands] = {}, caverns[kCaveBands] = {}, outside = 0;
    for (int band = 0; band < kCaveBands; ++band)
        for (int i = -8; i < 8; ++i)
            for (int j = -8; j < 8; ++j) {
                const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(dir, f.radius), Vector3Add(Vector3Scale(t1, i * kCaveCell), Vector3Scale(t2, j * kCaveCell))));
                const Vector3 s = Vector3Scale(d, f.radius - kCaveBandSphere[band]);
                const auto cell = CaveCell(f, 42u, (int)floorf(s.x / kCaveCell), (int)floorf(s.y / kCaveCell), (int)floorf(s.z / kCaveCell), band);
                for (const CaveMouth& m : cell->mouths) caverns[band] += m.kind == 4;
                if (band == 0) continue;
                for (const CaveSeg& sg : cell->segs) {
                    if (sg.kind != 0 || sg.link) continue;                       // passages (not the chambers' rooms and solids, nor the connectors)
                    ++passages[band];
                    for (int e = 0; e < 2; ++e) {
                        const Vector3 p = e ? sg.b : sg.a;
                        const float r = e ? sg.rb : sg.ra, pl = Vector3Length(p);
                        const float depth = f.radius + f.elevation(Vector3Scale(p, 1.0f / pl)) - pl;
                        const bool ok = band == 1 ? depth >= kDepth.middle - 0.5f && depth <= kDepth.deep + 0.5f
                                                  : depth >= kDepth.deep - 0.5f && pl - r >= f.mantleRadius + kDepth.mantleClearance - 0.5f;
                        outside += !ok;
                    }
                }
            }
    EXPECT_GT(passages[1], 50);
    EXPECT_GT(passages[2], 50);
    EXPECT_EQ(outside, 0);
    EXPECT_EQ(caverns[0], 0);
    EXPECT_GT(caverns[2], 0);
}
// (#2070 step 4) Connectors: over 16 x 16 cells of the middle and the deep band, each band has connectors (some of them
// spiral ramps); each starts at a passage vertex of the band above and ends at one of its own band, its segments chained
// end to end, wide enough to walk (radius >= kLinkMinR) and never steeper than kLinkSlope (+1%).
TEST(Voxel, CaveConnectorsJoinTheBands) {
    if (!CaveBandsOn() || !CaveConnectOn()) GTEST_SKIP() << "RAYLIBGAME_CAVE_BANDS=0 or RAYLIBGAME_CAVE_CONNECT=0";
    PlanetField f(42u, 60000.0f, false);
    const Vector3 dir = Vector3Normalize(Vector3{ 0.3f, 0.8f, 0.5f });
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(dir, Vector3{ 0, 0, 1 })), t2 = Vector3CrossProduct(dir, t1);
    int links[kCaveBands] = {}, spirals = 0, badEnds = 0, steep = 0, narrow = 0, broken = 0;
    float worst = 0.0f;
    auto isVertexOf = [](const CaveCellData& c, Vector3 p) {
        for (const CaveSeg& sg : c.segs) if (!sg.link && sg.kind == 0 && Vector3Distance(sg.b, p) < 1e-3f) return true;
        return false;
    };
    for (int band = 1; band < kCaveBands; ++band)
        for (int i = -8; i < 8; ++i)
            for (int j = -8; j < 8; ++j) {
                const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(dir, f.radius), Vector3Add(Vector3Scale(t1, i * kCaveCell), Vector3Scale(t2, j * kCaveCell))));
                const Vector3 s = Vector3Scale(d, f.radius - kCaveBandSphere[band]);
                const auto cell = CaveCell(f, 42u, (int)floorf(s.x / kCaveCell), (int)floorf(s.y / kCaveCell), (int)floorf(s.z / kCaveCell), band);
                for (const CaveLink& lk : cell->links) {
                    ++links[band]; spirals += lk.spiral;
                    // The top: a vertex of the band above's cell under the top (the one the connector read).
                    const Vector3 uq = Vector3Scale(Vector3Normalize(lk.top), f.radius - kCaveBandSphere[band - 1]);
                    bool topOk = false;
                    for (int dz = -kCaveCellReach; dz <= kCaveCellReach && !topOk; ++dz)
                        for (int dy = -kCaveCellReach; dy <= kCaveCellReach && !topOk; ++dy)
                            for (int dx = -kCaveCellReach; dx <= kCaveCellReach && !topOk; ++dx)
                                topOk = isVertexOf(*CaveCell(f, 42u, (int)floorf(uq.x / kCaveCell) + dx, (int)floorf(uq.y / kCaveCell) + dy, (int)floorf(uq.z / kCaveCell) + dz, band - 1), lk.top);
                    badEnds += !topOk || !isVertexOf(*cell, lk.bottom);
                    ASSERT_GT(lk.count, 0);
                    broken += Vector3Distance(cell->segs[lk.first].a, lk.top) > 1e-3f || Vector3Distance(cell->segs[lk.first + lk.count - 1].b, lk.bottom) > 1e-3f;
                    for (int k = lk.first; k < lk.first + lk.count; ++k) {
                        const CaveSeg& sg = cell->segs[k];
                        if (k > lk.first) broken += Vector3Distance(cell->segs[k - 1].b, sg.a) > 1e-3f;
                        narrow += std::min(sg.ra, sg.rb) < kLinkMinR;
                        const float dr = Vector3Length(sg.a) - Vector3Length(sg.b), len = Vector3Distance(sg.a, sg.b);
                        const float run = sqrtf(std::max(len * len - dr * dr, 1e-6f));
                        worst = std::max(worst, dr / run);
                        steep += dr / run > kLinkSlope * 1.01f;
                    }
                }
            }
    EXPECT_GT(links[1], 10);
    EXPECT_GT(links[2], 10);
    EXPECT_GT(spirals, 0);
    EXPECT_EQ(badEnds, 0);
    EXPECT_EQ(broken, 0);
    EXPECT_EQ(narrow, 0);
    EXPECT_EQ(steep, 0) << "steepest " << worst;
    printf("connectors: middle %d, deep %d, spirals %d, steepest %.3f (limit %.3f)\n", links[1], links[2], spirals, worst, kLinkSlope);
}
// #899: a vertex in a block meshed without the grid hint (dug ground, a cave block on the CPU path) has the same depth as
// in a hinted neighbour at their shared border - not 1e9 m, which skipped the sky terms there and left a straight lit/dark
// step along the border. (The old behaviour stays behind RAYLIBGAME_SKY_UNHINTED=0: unhintedDepth false.)
TEST(Voxel, UnhintedVertexDepthMatchesTheHintedNeighbour) {
    PlanetField f(42u, 32000.0f, false);
    for (const Vector3 raw : { Vector3{ 0.3f, 0.8f, 0.5f }, Vector3{ -0.6f, 0.2f, 0.77f }, Vector3{ 0.1f, -0.9f, 0.4f } }) {
        const Vector3 dir = Vector3Normalize(raw);
        const float e = f.elevation(dir, 1.0f);                       // the grid hint's height here (the same height map)
        const Vector3 p = Vector3Scale(dir, f.radius + e - 5.0f);      // a vertex 5 m under the surface
        const float hinted = VertexDepth(&f, true, e, p, 1.0f, true);
        const float unhinted = VertexDepth(&f, false, 0.0f, p, 1.0f, true);
        EXPECT_NEAR(hinted, 5.0f, 0.02f);
        EXPECT_NEAR(unhinted, hinted, 0.05f) << "an unhinted block's vertex depth must match its hinted neighbour's";
        EXPECT_GT(VertexDepth(&f, false, 0.0f, p, 1.0f, false), 1e8f); // the A/B switch keeps the old 1e9
    }
}

// (#2744) A block wholly under the lowest ground (the band's floor, 740 m under the datum) that still reaches over the
// mantle gets a height grid, so it is sampled like any other block (on the GPU in the game) and its vertices read their
// depth from the grid; and its samples are bit for bit the single samples there (what collision reads), at deep caves too.
// Without the grid such a block took the per-sample CPU path: ~190 ms for a 36 m cave block against 45 ms.
TEST(Voxel, BlocksUnderTheLowestGroundGetAGridAndTheSingleSamplesDensity) {
    if (!PlanetField::CavesGraph() || !CaveBandsOn()) GTEST_SKIP() << "no graph caves or RAYLIBGAME_CAVE_BANDS=0";
    if (!DeepGridOn()) GTEST_SKIP() << "RAYLIBGAME_DEEP_GRID=0";
    PlanetField f(42u, 60000.0f, false);
    const float inner = f.radius + f.minElevationValue(), mantle = f.mantleRadiusValue();
    ASSERT_GT(inner - mantle, 100.0f); // there is rock between the band's floor and the mantle
    constexpr int S = 17;              // samples a side (16 cells)
    constexpr float stride = 1.0f, cell = stride * (S - 1);
    std::vector<float> a((size_t)S * S * S), b((size_t)S * S * S);
    std::vector<PlanetField::CaveSpan> spans;
    int blocks = 0;
    long long differ = 0, loose = 0, carved = 0, hintOff = 0;
    for (const Vector3 raw : { Vector3{ 0.3f, 0.8f, 0.5f }, Vector3{ -0.6f, 0.2f, 0.77f }, Vector3{ 0.1f, -0.9f, 0.4f } }) {
        const Vector3 mid = Vector3Scale(Vector3Normalize(raw), 0.5f * (inner + mantle));
        spans.clear();
        f.caveSpansNear(Vector3AddValue(mid, -400.0f), Vector3AddValue(mid, 400.0f), spans);
        int here = 0;
        for (const auto& sp : spans) {
            if (here >= 8) break;
            const Vector3 m = Vector3Scale(Vector3Add(sp.a, sp.b), 0.5f);
            const Vector3 o = { floorf(m.x / cell) * cell, floorf(m.y / cell) * cell, floorf(m.z / cell) * cell };
            const Vector3 c = Vector3AddValue(o, 0.5f * cell);
            if (sp.kind != 0 || Vector3Length(c) + 0.8661f * cell >= inner - 4.0f || Vector3Length(c) - 0.8661f * cell < mantle + 25.0f) continue; // wholly under the band, over the mantle
            PlanetField::BlockGrid g;
            ASSERT_TRUE(f.prepareBlock(o, stride, S, 1.0f, g)) << "no height grid for a block " << inner - Vector3Length(c) << " m under the band's floor";
            f.sampleBlock(o, stride, S, 1.0f, g, a.data());
            f.DensityField::baseDensityBlock(o, stride, S, 1.0f, b.data()); // the single samples
            for (size_t i = 0; i < a.size(); ++i) {
                carved += a[i] < ISO_LEVEL;
                if (memcmp(&a[i], &b[i], sizeof(float)) != 0) {
                    ++differ;
                    // (#2025) smin broke bit-exactness: the paths fold different segment sets (block: shape box + 4 m;
                    // single sample: + 11.3 m), so the single sample blends near walls. Differences stay at walls or
                    // rubble (12 m covers carve reach 4 m and solid reach <= 10.4 m).
                    loose += std::min(a[i], b[i]) >= ISO_LEVEL + DENSITY_GRADIENT * 12.0f;
                }
            }
            // A vertex there reads its depth from the grid, as the height map gives it.
            float e = 0.0f; PlanetField::Column3D col;
            ASSERT_TRUE(f.gridSurface(g, c, e, col));
            hintOff += fabsf(e - f.elevation(Vector3Normalize(c), 1.0f)) > 0.05f;
            ++here; ++blocks;
        }
    }
    EXPECT_GE(blocks, 6);
    EXPECT_GT(carved, 1000) << "the blocks should hold cave";
    EXPECT_EQ(loose, 0) << loose << " of " << differ << " samples differ in " << blocks << " blocks away from any cave wall or rubble (#2025 smin blends the single-sample's wider segment set)";
    EXPECT_EQ(hintOff, 0);
}

// (#1591) A volcano's surface is its own, not the climate's snow: lava crust or ash at the vent, ash round it, basalt (or
// ash drifts) on the upper flanks; never snow or ice on the upper cone, however high it stands.
TEST(Voxel, AVolcanoHasAshAndLavaNotSnow) {
    PlanetField f(42u, 60000.0f, false);
    Vector3 vent{};
    float best = 0.0f;
    for (int i = 0; i < 60000 && best < 0.985f; ++i) { // a Fibonacci sphere, ~0.5 km apart
        const float y = 1.0f - 2.0f * (i + 0.5f) / 60000.0f, r = sqrtf(1.0f - y * y), a = 2.39996323f * i;
        const Vector3 d = { r * cosf(a), y, r * sinf(a) };
        const float w = f.volcanoWeight(Vector3Scale(d, f.radius));
        if (w > best) { best = w; vent = d; }
    }
    if (best < 0.9f) GTEST_SKIP() << "no volcano found on this planet";
    // Walk outward from the vent; at each weight band, the surface's skin
    auto skinAt = [&](Vector3 d, float& w) {
        w = f.volcanoWeight(Vector3Scale(d, f.radius));
        // The real surface (the 3D band moves it off the height map on steep crater walls): down to the first solid
        float h = f.radius + f.elevation(d, 0.0f) + 30.0f;
        for (int k = 0; k < 600 && f.baseDensity(Vector3Scale(d, h)) < ISO_LEVEL; ++k) h -= 0.1f;
        const Vector3 p = Vector3Scale(d, h - 0.15f);
        float sky = 0.0f;
        return f.materialSky(p, 0.0f, 0.0f, d, sky);
    };
    const Vector3 t = Vector3Normalize(Vector3CrossProduct(vent, { 0, 1, 0 }));
    int lavaOrAsh = 0, flank = 0, upper = 0, nearVent = 0, nearAsh = 0;
    for (float km = 0.0f; km < 6.0f; km += 0.05f) {
        const Vector3 d = Vector3Normalize(Vector3Add(vent, Vector3Scale(t, km * 1000.0f / f.radius)));
        float w = 0.0f;
        const VoxelMaterial m = skinAt(d, w);
        if (w > 0.6f) {
            ++upper;
            EXPECT_NE(m, VoxelMaterial::Snow) << "w " << w << " at " << km << " km: heat keeps the upper cone bare";
            EXPECT_NE(m, VoxelMaterial::Ice) << "w " << w;
        }
        if (w > 0.94f) lavaOrAsh += (m == VoxelMaterial::Lava || m == VoxelMaterial::Ash || m == VoxelMaterial::Basalt);
        else if (w > 0.78f) { ++nearVent; nearAsh += (m == VoxelMaterial::Ash || m == VoxelMaterial::Lava); } // (carved walls there: basalt)
        else if (w > 0.55f && (m == VoxelMaterial::Basalt || m == VoxelMaterial::Ash)) ++flank;
    }
    EXPECT_GT(upper, 5);
    ASSERT_GT(nearVent, 3);
    EXPECT_GE(nearAsh * 10, nearVent * 7) << nearAsh << " of " << nearVent << " near the vent ash or lava (the rest: carved walls, basalt)";
    EXPECT_GT(flank, 0) << "basalt or ash on the upper flanks";
    EXPECT_EQ(std::string(VoxelMaterialName(VoxelMaterial::Lava)), "lava");
    EXPECT_EQ(std::string(VoxelMaterialName(VoxelMaterial::Ash)), "ash");
}

// (#2581) Translucent ground: a mana field painted by the delta channel leaves the opaque mesh (the ground behind it is
// meshed, the field's colour stays off the ground beside it) and gets its own shell with air, without the face it shares
// with the ground. Level 0 node over flat rock: one field floats, one sits half sunk in the ground.
namespace {
struct ManaFlatField : DensityField {
    static constexpr float kGround = -5.0f; // m
    float baseDensity(Vector3 p) const override { return ISO_LEVEL - DENSITY_GRADIENT * (p.y - kGround) / kVoxelSize; }
    VoxelMaterial material(Vector3, float) const override { return VoxelMaterial::Rock; }
    Vector3 fallbackUp(Vector3) const override { return { 0, 1, 0 }; }
    float maxRadius() const override { return 1e6f; }
};
}

TEST(Voxel, ManaFieldMeshesTranslucentApartFromTheGround) {
    if (!Translucent_Enabled()) GTEST_SKIP() << "RAYLIBGAME_TRANSLUCENT=0";
    const ManaFlatField field;
    TerrainDeltas empty;
    TerrainDeltasBuilder b(empty);
    const Vector3 floating = { 2.0f, -2.0f, 2.0f }, sunk = { 6.0f, ManaFlatField::kGround, 6.0f };
    const float radius = 1.0f;
    for (Vector3 c : { floating, sunk }) {
        TerrainEdit e{}; e.fill = true; e.center = c; e.radius = radius; e.paint = (int)VoxelMaterial::ManaField;
        b.apply(e, field);
    }
    const auto deltas = b.finish();
    ChunkMeshData m;
    m.key = { 0, 0, -1, 0 }; // x, z 0-8 m, y -8-0 m
    BuildChunkMesh(field, *deltas, m);
    const Vector3 o = m.key.origin();
    auto at = [&](const std::vector<float>& pos, size_t v) { return Vector3Add(o, { pos[v * 3], pos[v * 3 + 1], pos[v * 3 + 2] }); };
    auto flatDist = [](Vector3 a, Vector3 c) { return sqrtf((a.x - c.x) * (a.x - c.x) + (a.z - c.z) * (a.z - c.z)); };

    // Opaque: nothing of either field; the flat ground runs on under the sunk one; no vertex takes the field's material.
    int nearFloating = 0, groundUnderSunk = 0, manaOpaque = 0, groundMoved = 0;
    for (size_t v = 0; v < m.positions.size() / 3; ++v) {
        const Vector3 p = at(m.positions, v);
        nearFloating += Vector3Distance(p, floating) < radius + 0.3f;
        // The field only fills air: the ground under it and around its foot is exactly where it was (user, 2026-11-30: the
        // ground must not rise to meet the field).
        if (flatDist(p, sunk) < radius + 0.5f) { groundUnderSunk += flatDist(p, sunk) < 0.5f; groundMoved += fabsf(p.y - ManaFlatField::kGround) > 0.01f; }
        manaOpaque += m.matIds[v] == (unsigned char)VoxelMaterial::ManaField;
    }
    EXPECT_EQ(nearFloating, 0) << "the floating field is in the opaque mesh";
    EXPECT_GT(groundUnderSunk, 0) << "the ground under the sunk field is not meshed";
    EXPECT_EQ(groundMoved, 0) << "the ground under or beside the sunk field moved (or its dome is in the opaque mesh)";
    EXPECT_EQ(manaOpaque, 0) << "opaque vertices took the field's material";

    // Translucent: both fields' shells, nothing else, and no face lying on the ground.
    ASSERT_FALSE(m.transIndices.empty());
    ASSERT_EQ(m.transPositions.size(), m.transNormals.size());
    ASSERT_EQ(m.transGround.size() * 3, m.transPositions.size());
    int onFloating = 0, onSunk = 0, stray = 0, below = 0, outward = 0, rimFloating = 0, rimSunk = 0, rimOff = 0;
    float rimHighest = 0.0f; // m above the ground: the highest flagged vertex
    for (size_t v = 0; v < m.transPositions.size() / 3; ++v) {
        const Vector3 p = at(m.transPositions, v);
        const Vector3 n = { m.transNormals[v * 3], m.transNormals[v * 3 + 1], m.transNormals[v * 3 + 2] };
        const float df = Vector3Distance(p, floating), ds = Vector3Distance(p, sunk);
        const bool rim = m.transGround[v] > 0.5f;
        if (df < radius + 0.35f) { ++onFloating; outward += Vector3DotProduct(n, Vector3Subtract(p, floating)) > 0.0f; rimFloating += rim; }
        else if (ds < radius + 0.35f) { ++onSunk; below += p.y < ManaFlatField::kGround - 0.05f; rimSunk += rim;
            // On an edge from a field sample to a ground one, where the field's own density crosses: on the ground or up to a
            // cell above it (marching cubes puts it along the edge), never under it and never higher.
            if (rim) { rimHighest = std::max(rimHighest, p.y - ManaFlatField::kGround); rimOff += p.y < ManaFlatField::kGround - 0.05f || p.y > ManaFlatField::kGround + 1.0f; } }
        else ++stray;
    }
    // (#2775) The rim flags (the shader fades the shell out there): the sunk field's ring on the ground, none in the air.
    EXPECT_EQ(rimFloating, 0) << "a floating field's shell is flagged as meeting the ground";
    EXPECT_GT(rimSunk, 4) << "the sunk field's rim on the ground is not flagged";
    EXPECT_EQ(rimOff, 0) << "a flagged rim vertex is under the ground or over a cell above it (highest " << rimHighest << " m)";
    EXPECT_GT(onFloating, 20);
    EXPECT_GT(onSunk, 10);
    EXPECT_EQ(stray, 0);
    EXPECT_EQ(below, 0) << "the sunk field's shell goes into the ground";
    EXPECT_GE(outward * 10, onFloating * 9) << "the shell's normals point out of the field";
    // Inside the disk where the sunk field meets the ground only the shared face could lie (the rim's triangles reach air).
    int flatOnGround = 0;
    for (size_t t = 0; t + 2 < m.transIndices.size(); t += 3) {
        bool all = true;
        for (int k = 0; k < 3; ++k) {
            const Vector3 p = at(m.transPositions, m.transIndices[t + k]);
            all &= fabsf(p.y - ManaFlatField::kGround) < 0.15f && flatDist(p, sunk) < radius - 0.3f;
        }
        flatOnGround += all;
    }
    EXPECT_EQ(flatOnGround, 0) << "the field's face against the ground was kept (it z-fights the ground)";
    EXPECT_EQ(std::string(VoxelMaterialName(VoxelMaterial::ManaField)), "mana_field");
}

// (#2581) The material only arrives through the deltas: a block with no edits builds no translucent mesh, and a field far
// out (stride > 2 m) is left out of both meshes.
TEST(Voxel, ManaFieldStaysOutOfCoarseAndUneditedMeshes) {
    if (!Translucent_Enabled()) GTEST_SKIP() << "RAYLIBGAME_TRANSLUCENT=0";
    const ManaFlatField field;
    TerrainDeltas empty;
    ChunkMeshData plain;
    plain.key = { 0, 0, -1, 0 };
    BuildChunkMesh(field, empty, plain);
    EXPECT_FALSE(plain.positions.empty());
    EXPECT_TRUE(plain.transPositions.empty());

    TerrainDeltasBuilder b(empty);
    const Vector3 c = { 12.0f, 6.0f, 12.0f }; // in the air, 11 m over the ground
    TerrainEdit e{}; e.fill = true; e.center = c; e.radius = 3.0f; e.paint = (int)VoxelMaterial::ManaField;
    b.apply(e, field);
    const auto deltas = b.finish();
    ChunkMeshData coarse;
    coarse.key = { 4, 0, 0, 0 }; // stride 4 m, 128 m across, y 0-128 m: only the field (the ground is below)
    BuildChunkMesh(field, *deltas, coarse);
    EXPECT_TRUE(coarse.positions.empty()) << "a far field drew as opaque ground";
    EXPECT_TRUE(coarse.transPositions.empty()) << "a far field got a translucent shell (near levels only)";
}

// (#2581, user 2026-11-30) A field doesn't blend with the ground: the opaque ground is the same mesh before the field is
// cast, while it stands and after it expires (TerrainEdit::unfill), and after the expiry no delta or shell is left.
TEST(Voxel, ManaFieldLeavesTheGroundAsItWasWhileThereAndAfterItExpires) {
    const ManaFlatField field;
    TerrainDeltas empty;
    ChunkMeshData before;
    before.key = { 0, 0, -1, 0 };
    BuildChunkMesh(field, empty, before);

    const Vector3 sunk = { 4.0f, ManaFlatField::kGround + 0.3f, 4.0f }, floating = { 2.0f, -2.0f, 2.0f };
    TerrainDeltasBuilder b(empty);
    for (Vector3 c : { sunk, floating }) {
        TerrainEdit e{}; e.fill = true; e.center = c; e.radius = 1.6f; e.paint = (int)VoxelMaterial::ManaField;
        b.apply(e, field);
    }
    const auto cast = b.finish();
    if (Translucent_Enabled()) {
        ChunkMeshData during;
        during.key = before.key;
        BuildChunkMesh(field, *cast, during);
        EXPECT_EQ(during.positions, before.positions) << "the ground moved under the field";
        EXPECT_FALSE(during.transPositions.empty());
    }

    TerrainDeltasBuilder u(*cast);
    for (Vector3 c : { sunk, floating }) {
        TerrainEdit e{}; e.unfill = true; e.center = c; e.radius = 1.6f;
        u.apply(e, field);
    }
    const auto gone = u.finish();
    ChunkMeshData after;
    after.key = before.key;
    BuildChunkMesh(field, *gone, after);
    EXPECT_EQ(after.positions, before.positions) << "the ground changed when the field expired";
    EXPECT_EQ(after.matIds, before.matIds) << "the ground's material changed when the field expired";
    EXPECT_TRUE(after.transPositions.empty()) << "a shell is left after the expiry";
    int left = 0;
    for (int z = 0; z < 32; ++z) for (int y = -32; y < 0; ++y) for (int x = 0; x < 32; ++x) left += gone->at(x, y, z) != 0;
    EXPECT_EQ(left, 0) << "delta left on the lattice after the expiry";

    // (#2789) A loaded save's fields have no timers: unfillAll expires every one, the same as their own unfills.
    TerrainDeltasBuilder all(*cast);
    std::unordered_set<TerrainDeltas::Key> touched;
    EXPECT_GT(all.unfillAll(field, &touched), 0);
    EXPECT_FALSE(touched.empty());
    const auto swept = all.finish();
    int differ = 0;
    for (int z = -8; z < 40; ++z) for (int y = -40; y < 8; ++y) for (int x = -8; x < 40; ++x) differ += swept->at(x, y, z) != gone->at(x, y, z);
    EXPECT_EQ(differ, 0) << "the load sweep left the lattice unlike the fields' own expiry";
    EXPECT_EQ(TerrainDeltasBuilder(*swept).unfillAll(field), 0) << "a field point left after the sweep";
}
namespace {
// (#1883) w64devkit (MinGW) has _putenv_s but no setenv/unsetenv; one helper keeps the test portable.
void SetEnvVar(const char* name, const char* value) { // value nullptr removes the variable
#ifdef _WIN32
    _putenv_s(name, value ? value : ""); // an empty value removes it on Windows
#else
    if (value) setenv(name, value, 1);
    else unsetenv(name);
#endif
}
} // namespace
TEST(Voxel, SpawnScoringABSwitchMovesTheSeed42Start) {
    PlanetField scored(42u, 60000.0f, false);
    const Vector3 a = scored.findSpawnDir(42u);
    const Vector3 b = scored.findSpawnDir(42u);
    EXPECT_GT(Vector3DotProduct(a, b), 0.999999f) << "the scored pick is not deterministic";
    SetEnvVar("RAYLIBGAME_SPAWN_SCORE", "0");
    PlanetField legacy(42u, 60000.0f, false);
    const Vector3 oldPick = legacy.findSpawnDir(42u);
    SetEnvVar("RAYLIBGAME_SPAWN_SCORE", nullptr);
    EXPECT_LT(Vector3DotProduct(a, oldPick), 0.999999f) << "scoring moved the start nowhere";
    const float ea = scored.elevation(a);
    EXPECT_GE(ea, 8.0f);
    EXPECT_LE(ea, 400.0f);
    EXPECT_TRUE(scored.biomeAt(a, ea) == Biome::Forest || scored.biomeAt(a, ea) == Biome::Meadow) << "the start left its temperate biome";
}

TEST(Voxel, AlcoveSegRecordLayout) {
    RiverNetwork::Fall fl;
    fl.lip = { 1, 0, 0 };
    fl.down = Vector3Normalize(Vector3{ 0, -1, 0.6 });
    fl.top = 300.0f;
    fl.drop = 40.0f;
    fl.halfWidth = 5.0f;
    fl.poolRadius = 12.0f;
    float s[24] = {};
    EXPECT_TRUE(AlcoveSegRecord(fl, 315.0f, 260.0f, 32000.0f, s));
    EXPECT_EQ(s[15], 8.0f);
    const Vector3 up = { s[8], s[9], s[10] };
    EXPECT_NEAR(Vector3Length(up), 1.0f, 1e-4f);
    EXPECT_NEAR(Vector3DotProduct(up, fl.lip), 1.0f, 1e-4f);
    const Vector3 a = { s[0], s[1], s[2] }, b = { s[4], s[5], s[6] };
    EXPECT_GT(s[3], 0.0f);
    EXPECT_GT(s[11], 0.0f);
    const Vector3 ab = Vector3Subtract(b, a);
    const float depth = Vector3Length(ab);
    EXPECT_GE(depth, 10.0f);
    EXPECT_LE(depth, 20.0f);
    const Vector3 centre = { 0.5f * (a.x + b.x), 0.5f * (a.y + b.y), 0.5f * (a.z + b.z) };
    const Vector3 expectedCentre = Vector3Scale(fl.lip, 32000.0f + fl.top);
    EXPECT_NEAR(centre.x, expectedCentre.x, 1e-2f);
    EXPECT_NEAR(centre.y, expectedCentre.y, 1e-2f);
    EXPECT_NEAR(centre.z, expectedCentre.z, 1e-2f);
    EXPECT_LT(std::abs(Vector3DotProduct(Vector3Scale(ab, 1.0f / depth), up)), 1e-3f);
    EXPECT_FALSE(AlcoveSegRecord(fl, 300.0f, 260.0f, 32000.0f, s));
    EXPECT_FALSE(AlcoveSegRecord(fl, 315.0f, 299.0f, 32000.0f, s));
}

// (#5450) An alcove's recess reads the same from a block (the mesher) and from single samples (collision): the single
// sample's shrunk boxes had dropped it, so it was drawn open and collided as rock.
TEST(Voxel, AlcoveBlockSamplesEqualTheSingleSamples) {
    if (!PlanetField::CavesGraph()) GTEST_SKIP() << "no graph caves";
    PlanetField f(42u, 16000.0f, false); // (a small planet: its bake is quick)
    f.bakeErosion("");                   // the falls are the baked network's
    const RiverNetwork* net = f.rivers();
    ASSERT_NE(net, nullptr);
    int falls = 0, carved = 0, differ = 0;
    for (const RiverNetwork::Fall& fl : net->waterfalls()) {
        if (falls >= 200) break;
        if (fl.poolRadius <= 0.0f || fl.drop < 3.0f) continue;
        ++falls;
        const Vector3 up = Vector3Normalize(fl.lip);
        const Vector3 tg = Vector3Normalize(Vector3Subtract(fl.down, Vector3Scale(up, Vector3DotProduct(fl.down, up))));
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, tg));
        const float W = std::max(4.0f, 2.0f * fl.halfWidth + 0.5f * fl.poolRadius);
        // Through the recess (behind the lip, across it, under and over its water), keeping the samples in the ground:
        // open air reads the same either way. The single sample takes the block's own height and column
        // (densityInColumn), so only the cave segment list differs: at a fall the lattice is metres off the exact height.
        for (float u : { -0.9f, -0.5f, 0.0f, 0.5f, 0.9f })
            for (float along : { -7.0f, -4.0f, 0.0f, 4.0f, 7.0f })
                for (float h = -fl.drop + 3.0f; h <= 12.0f; h += 1.0f) {
                    const Vector3 p = Vector3Add(Vector3Add(Vector3Scale(up, f.radius + fl.top + h), Vector3Scale(side, u * W)), Vector3Scale(tg, along));
                    PlanetField::BlockGrid g;
                    float elev = 0.0f;
                    PlanetField::Column3D col;
                    const float d = Vector3Length(p);
                    if (!f.prepareBlock(p, 1.0f, 1, 1.0f, g) || !f.gridSurface(g, p, elev, col) || f.radius + elev - d < 3.0f) continue;
                    float block = 0.0f;
                    f.sampleBlock(p, 1.0f, 1, 1.0f, g, &block);
                    if (block >= ISO_LEVEL) continue;
                    ++carved;
                    const float point = f.densityInColumn(p, d, elev, 1.0f, &col);
                    if (point >= ISO_LEVEL) { ++differ; if (differ < 4) printf("alcove: block %.3f point %.3f at %.1f %.1f %.1f\n", block, point, p.x, p.y, p.z); }
                }
    }
    printf("alcove: %d falls, %d carved block samples, %d solid as single samples\n", falls, carved, differ);
    EXPECT_GT(carved, 0) << falls << " falls looked at";
    EXPECT_EQ(differ, 0) << differ << " of " << carved;
}

// (#5450) The dev-river alcove's gather box holds the meshing reach, like the river branch's: the record's box is the
// recess itself, so without the grow the samples within the reach outside a face are skipped by the box check.
TEST(Voxel, DevRiverAlcoveGatherBoxHoldsReach) {
    if (!PlanetField::CavesGraph()) GTEST_SKIP() << "no graph caves";
    const std::string path = (std::filesystem::temp_directory_path() / "alcove_devriver.patch").string();
    {
        std::ofstream out(path);
        out << "fall 20 10 undercut 70\n"
               "lip 0 -0.01 -0.5\n"
               "lip 0 0.01 -0.5\n"
               "pool 0 0 1 1 3\n";
    }
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_RIVER_SOLVE", path.c_str());
#else
    setenv("RAYLIBGAME_RIVER_SOLVE", path.c_str(), 1);
#endif
    struct Cleanup { const std::string& path; ~Cleanup() {
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_RIVER_SOLVE", ""); // an empty value removes it
#else
        unsetenv("RAYLIBGAME_RIVER_SOLVE");
#endif
        std::filesystem::remove(path); } };
    const Cleanup cleanup{ path };
    PlanetField f(42u, 16000.0f, false);
    f.bakeErosion("");
    auto Dir = [](float latDeg, float lonDeg) {
        const float la = latDeg * DEG2RAD, lo = lonDeg * DEG2RAD;
        return Vector3Normalize({ cosf(la) * cosf(lo), sinf(la), cosf(la) * sinf(lo) });
    };
    const Vector3 a = Dir(0.0f, -0.01f), b = Dir(0.0f, 0.01f);
    RiverNetwork::Fall fl;
    fl.lip = Vector3Normalize(Vector3Add(a, b));
    const Vector3 along = Vector3Scale(Vector3Subtract(b, a), f.radius);
    fl.down = Vector3Normalize(Vector3CrossProduct(along, fl.lip));
    fl.top = 18.2f; // (20 - 1.8 m: the dev branch's roof offset)
    fl.drop = fl.top - 10.0f;
    fl.halfWidth = 0.4f * Vector3Length(along);
    float expected[24];
    ASSERT_TRUE(AlcoveSegRecord(fl, 19.0f, 8.0f, f.radius, expected));
    const Vector3 lipW = Vector3Scale(fl.lip, f.radius + fl.top);
    std::vector<float> segs;
    ASSERT_TRUE(f.blockCaveSegs(Vector3Subtract(lipW, { 32.0f, 32.0f, 32.0f }), 32.0f, 3, 1.0f, segs, INT32_MAX));
    const float* rec = nullptr;
    for (size_t i = 0; i + 24 <= segs.size(); i += 24)
        if (segs[i + 15] == 8.0f) { rec = &segs[i]; break; }
    ASSERT_NE(rec, nullptr) << "no alcove record gathered at the dev-river fall";
    for (int k = 0; k < 3; ++k) { // (reach 4 m, so the box must grow by 2 * reach = 8 m)
        EXPECT_LE(rec[12 + k], expected[12 + k] - 8.0f + 1e-3f);
        EXPECT_GE(rec[16 + k], expected[16 + k] + 8.0f - 1e-3f);
    }
}

// (#5412) Collision reads the mesh's ground: a single sample at footprint 0 is the level-0 block's sample, bit for bit.
TEST(Voxel, SingleSamplesReadTheMeshLattice) {
    PlanetField::tIgnoreBake = true;
    PlanetField f(42u, 32000.0f, false);
    const float size = kVoxelSize * (float)CHUNK_SIZE;
    int compared = 0, differ = 0;
    for (const Vector3 v : { Vector3{ 0.9f, 0.3f, 0.2f }, Vector3{ -0.2f, 0.8f, 0.4f }, Vector3{ 0.3f, -0.4f, -0.85f }, Vector3{ -0.6f, -0.5f, 0.6f } }) {
        const Vector3 dir = Vector3Normalize(v);
        const Vector3 at = Vector3Scale(dir, f.radius + f.elevation(dir, 1.0f));
        const ChunkBlock b = ChunkBlockOf({ 0, (int)floorf(at.x / size), (int)floorf(at.y / size), (int)floorf(at.z / size) });
        std::vector<float> block((size_t)b.E * b.E * b.E);
        f.baseDensityBlock(b.origin, b.stride, b.E, b.footprint, block.data());
        // The chunk's own cells (the outer layers belong to the neighbours, which may sit on another cube face).
        for (int z = 1; z < b.E - 3; z += 3)
            for (int y = 1; y < b.E - 3; y += 3)
                for (int x = 1; x < b.E - 3; x += 3) {
                    const Vector3 p = { b.origin.x + x * b.stride, b.origin.y + y * b.stride, b.origin.z + z * b.stride };
                    const float one = f.baseDensity(p), many = block[((size_t)z * b.E + y) * b.E + x];
                    ++compared;
                    if (memcmp(&one, &many, sizeof(float)) != 0 && ++differ < 4) printf("lattice: block %.5f point %.5f\n", many, one);
                }
    }
    PlanetField::tIgnoreBake = false;
    EXPECT_GT(compared, 1000);
    EXPECT_EQ(differ, 0) << differ << " of " << compared;
}

// (#1276) A moon places pockets only of ores its world file's resources list names.
TEST(Voxel, MoonOreKindFollowsBodyResources) {
    PlanetField::tIgnoreBake = true;
    PlanetField m(42u, 10000.0f, true); // a 10 km moon (Luna's size)
    int anorthite = -1;
    for (int i = 0; i < Ores_Count(); ++i) if (Ores_Get(i)->item == "anorthite") anorthite = i;
    ASSERT_GE(anorthite, 0) << "ores.txt has no anorthite row (#1276)";
    auto at = [&](int i, int n) { // a Fibonacci sphere direction (the tests above' pattern), 10 m under the surface
        const float y = 1.0f - 2.0f * (i + 0.5f) / n, rr = sqrtf(std::max(0.0f, 1.0f - y * y)), a = 2.39996323f * (float)i;
        const Vector3 dir = { rr * det::Cosf(a), y, rr * det::Sinf(a) };
        return Vector3Scale(dir, m.radius + m.elevation(dir) - 10.0f);
    };
    m.setBodyResources({ "anorthite" });
    int hits = 0, wrong = 0;
    for (int i = 0; i < 10000; ++i) {
        const int k = m.oreKind(at(i, 10000), 10.0f);
        if (k == anorthite) ++hits; else if (k >= 0) ++wrong;
    }
    EXPECT_GT(hits, 0) << "no anorthite pocket in 10000 samples 10 m under a 10 km moon";
    EXPECT_EQ(wrong, 0) << "the moon placed an ore its list does not name";
    m.setBodyResources({}); // a body whose list names no ore places nothing
    for (int i = 0; i < 1000; ++i) EXPECT_EQ(m.oreKind(at(i, 1000), 10.0f), -1);
    PlanetField::tIgnoreBake = false;
}

// (#5242) fragOreKind is flat and read from the last corner: a triangle with an ore corner must end
// with an ore corner last, turned without copying vertices, keeping the same three vertices in the
// same winding. An all-rock triangle is untouched.
TEST(Voxel, OreCornerLast) {
    ChunkMeshData m;
    const auto vertex = [&](float z) { // positions/normals/colors/texcoords/texcoords2/tangents/occlusion/matIds, all zero but z
        m.positions.insert(m.positions.end(), { 0.0f, 0.0f, 0.0f });
        m.normals.insert(m.normals.end(), { 0.0f, 1.0f, 0.0f });
        m.colors.insert(m.colors.end(), { 0, 0, 0, 0 });
        m.texcoords.insert(m.texcoords.end(), { 0.0f, 0.0f });
        m.texcoords2.insert(m.texcoords2.end(), { 0.0f, 0.0f });
        m.tangents.insert(m.tangents.end(), { 0.0f, 0.0f, z, 0.0f });
        m.occlusion.push_back(0.0f);
        m.matIds.push_back(3);
    };
    vertex(4.0f / 256.0f); vertex(0.0f); vertex(1.0f / 256.0f); vertex(2.0f / 256.0f); vertex(0.0f); // 0: kind 3, 1: rock, 2: kind 0, 3: kind 1, 4: rock
    m.indices = { 0, 1, 2, 2, 1, 0, 0, 2, 3, 0, 1, 4, 1, 2, 4, 1, 1, 1 }; // border, border, ore/ore, ore-first, ore-second, all-rock
    OreCornerLast(m);
    const auto lastZ = [&](size_t t) { return m.tangents[m.indices[t + 2] * 4 + 2]; };
    const auto rotationOf = [&](size_t t, unsigned short a, unsigned short b, unsigned short c) { // same three, only turned
        const unsigned short got[3] = { m.indices[t], m.indices[t + 1], m.indices[t + 2] };
        return (got[0] == a && got[1] == b && got[2] == c) || (got[0] == b && got[1] == c && got[2] == a) || (got[0] == c && got[1] == a && got[2] == b);
    };
    EXPECT_GT(lastZ(0), 0.0f) << "ore corner last in the first border triangle";
    EXPECT_GT(lastZ(3), 0.0f) << "ore corner last in the second border triangle";
    EXPECT_GT(lastZ(6), 0.0f) << "ore/ore triangle shows one kind by itself";
    EXPECT_GT(lastZ(9), 0.0f) << "ore-first triangle turned once";
    EXPECT_EQ(m.indices[9], 1u); EXPECT_EQ(m.indices[10], 4u); EXPECT_EQ(m.indices[11], 0u) << "turned to (1, 4, 0)";
    EXPECT_GT(lastZ(12), 0.0f) << "ore-second triangle turned twice";
    EXPECT_EQ(m.indices[12], 4u); EXPECT_EQ(m.indices[13], 1u); EXPECT_EQ(m.indices[14], 2u) << "turned to (4, 1, 2)";
    EXPECT_EQ(lastZ(15), 0.0f) << "the all-rock triangle stays as built";
    EXPECT_EQ(m.indices[15], 1u); EXPECT_EQ(m.indices[16], 1u); EXPECT_EQ(m.indices[17], 1u);
    EXPECT_TRUE(rotationOf(0, 0, 1, 2)) << "first triangle only turned, winding kept";
    EXPECT_TRUE(rotationOf(3, 2, 1, 0)) << "second triangle only turned, winding kept";
    EXPECT_TRUE(rotationOf(6, 0, 2, 3)) << "ore/ore triangle only turned, winding kept";
    EXPECT_EQ(m.positions.size() / 3, 5u) << "vertex count unchanged";
    EXPECT_EQ(m.tangents[1 * 4 + 2], 0.0f) << "the shared rock vertex is left alone";
}

// (#1276) A moon whose resources list names two ores places both (the old (int) cast always picked kinds[0]).
TEST(Voxel, MoonOreKindSeesEveryListedOre) {
    PlanetField::tIgnoreBake = true;
    PlanetField m(42u, 10000.0f, true); // a 10 km moon (Luna's size)
    int anor = -1, copper = -1;
    for (int i = 0; i < Ores_Count(); ++i) {
        const std::string it = Ores_Get(i)->item;
        if (it == "anorthite") anor = i;
        if (it == "copper_ore") copper = i; // ores.txt row `copper`: item copper_ore, min_depth 4
    }
    ASSERT_GE(anor, 0) << "ores.txt has no anorthite row";
    ASSERT_GE(copper, 0) << "ores.txt has no copper row (item copper_ore)";
    m.setBodyResources({ "anorthite", "copper_ore" });
    auto at = [&](int i, int n) { // a Fibonacci sphere direction, 10 m under the surface (the test above's pattern)
        const float y = 1.0f - 2.0f * (i + 0.5f) / n, rr = sqrtf(std::max(0.0f, 1.0f - y * y)), a = 2.39996323f * (float)i;
        const Vector3 dir = { rr * det::Cosf(a), y, rr * det::Sinf(a) };
        return Vector3Scale(dir, m.radius + m.elevation(dir) - 10.0f);
    };
    int a = 0, c = 0, wrong = 0;
    for (int i = 0; i < 20000; ++i) {
        const int k = m.oreKind(at(i, 20000), 10.0f);
        if (k == anor) ++a; else if (k == copper) ++c; else if (k >= 0) ++wrong;
    }
    EXPECT_GT(a, 0) << "no anorthite pocket in 20000 samples";
    EXPECT_GT(c, 0) << "copper_ore never picked: the pocket hash always chose index 0";
    EXPECT_EQ(wrong, 0) << "the moon placed an ore its list does not name";
    PlanetField::tIgnoreBake = false;
}

namespace {
struct SeaOnlyField : DensityField {
    float sea = 0.0f;
    float baseDensity(Vector3) const override { return 0.0f; }
    VoxelMaterial material(Vector3, float) const override { return VoxelMaterial::Rock; }
    Vector3 fallbackUp(Vector3 p) const override { return Vector3Normalize(p); }
    float maxRadius() const override { return 1e6f; }
    float seaLevelRadius() const override { return sea; }
};
// Distance from p to triangle abc (Ericson, Real-Time Collision Detection 5.1.5).
float PointTriDist(Vector3 p, Vector3 a, Vector3 b, Vector3 c) {
    const Vector3 ab = Vector3Subtract(b, a), ac = Vector3Subtract(c, a), ap = Vector3Subtract(p, a);
    auto dot = [](Vector3 u, Vector3 v) { return Vector3DotProduct(u, v); };
    auto done = [&](Vector3 q) { return Vector3Distance(p, q); };
    const float d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) return done(a);
    const Vector3 bp = Vector3Subtract(p, b);
    const float d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return done(b);
    const float vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return done(Vector3Add(a, Vector3Scale(ab, d1 / (d1 - d3))));
    const Vector3 cp = Vector3Subtract(p, c);
    const float d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return done(c);
    const float vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return done(Vector3Add(a, Vector3Scale(ac, d2 / (d2 - d6))));
    const float va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) return done(Vector3Add(b, Vector3Scale(Vector3Subtract(c, b), (d4 - d3) / ((d4 - d3) + (d5 - d6)))));
    const float den = 1.0f / (va + vb + vc);
    return done(Vector3Add(a, Vector3Add(Vector3Scale(ab, vb * den), Vector3Scale(ac, vc * den))));
}
// One-sided distance: the largest distance from a vertex of `from` to the triangles of `to` (body-local metres).
float OneSidedHausdorff(const ChunkMeshData& from, const ChunkMeshData& to) {
    float worst = 0.0f;
    const size_t nt = to.waterIndices.size() / 3;
    auto P = [](const ChunkMeshData& m, size_t v) { return Vector3{ m.waterPositions[v * 3], m.waterPositions[v * 3 + 1], m.waterPositions[v * 3 + 2] }; };
    for (size_t v = 0; v < from.waterPositions.size() / 3; ++v) {
        const Vector3 p = P(from, v);
        float best = 1e30f;
        for (size_t t = 0; t < nt; ++t)
            best = std::min(best, PointTriDist(p, P(to, to.waterIndices[t * 3]), P(to, to.waterIndices[t * 3 + 1]), P(to, to.waterIndices[t * 3 + 2])));
        worst = std::max(worst, best);
    }
    return worst;
}
}

// (#4898) Coarse-first sampling of generated water at any level: its surface stays within one sample of the exact one, both ways,
// on a sloping shore, on a one-block step in the ground, over a narrow channel, and over walls one or two samples thick (the water is cut where the ground rises
// through it; the step and the channel are not linear, so the bound can fail), with fewer exact density samples taken.
TEST(Voxel, CoarseFirstGeneratedWaterStaysWithinOneBlockOfTheExact) {
    long long before[6], after[6];
    for (int shape = 0; shape < 5; ++shape) for (int level : { 1, 2, 3, 5 }) {
        NodeKey key{}; key.level = level;
        const float size = key.size(), stride = key.stride();
        key.x = (int)floorf(1000.0f / size); key.y = 0; key.z = 0;
        SeaOnlyField field;
        field.sea = (key.x + 0.5f) * size; // the sea's sphere runs through the chunk's middle
        const int S = CHUNK_SIZE + 2;
        ChunkWaterCache cache;
        cache.gen.seaSpan = true;
        cache.dens.resize((size_t)S * S * S);
        const Vector3 o = key.origin();
        for (int z = 0; z < S; ++z) for (int y = 0; y < S; ++y) for (int x = 0; x < S; ++x) {
            const Vector3 p = { o.x + x * stride, o.y + y * stride, o.z + z * stride };
            const float zr = z * stride - 0.5f * size; // along z, from the chunk's middle
            float ground = field.sea + 0.2f * zr; // shape 0: rises 0.2 m a metre along z: the shore runs across the middle
            if (shape == 1) ground = field.sea + (zr < 0.0f ? -2.0f * stride : 2.0f * stride); // a step of 4 blocks at the middle
            if (shape == 3) ground = field.sea + 0.2f * zr + (z == 9 ? 3.0f * stride : 0.0f); // a one-sample wall across the slope, narrower than a block
            if (shape == 4) ground = field.sea + 0.2f * zr + (z >= 9 && z <= 10 && x > 4 && x < 14 ? 3.0f * stride : 0.0f); // a short two-sample wall across part of the slope
            if (shape == 2) ground = field.sea + 0.2f * zr - (fabsf(zr) < 1.5f * stride ? 3.0f * stride : 0.0f); // a channel 3 blocks wide, 3 deep, in the slope
            cache.dens[((size_t)z * S + y) * S + x] = ISO_LEVEL + DENSITY_GRADIENT * (ground - Vector3Length(p));
        }
        ChunkMeshData exact, coarse;
        exact.key = coarse.key = key;
        gWaterCoarseForce = 0;
        ChunkWaterPhases(before);
        BuildChunkWater(field, cache, exact);
        ChunkWaterPhases(after);
        const long long exactSamples = after[4] - before[4];
        gWaterCoarseForce = 1;
        ChunkWaterPhases(before);
        BuildChunkWater(field, cache, coarse);
        ChunkWaterPhases(after);
        const long long coarseSamples = after[4] - before[4];
        gWaterCoarseForce = -1;
        ASSERT_FALSE(exact.waterIndices.empty()) << "shape " << shape << " level " << level << ": no water to compare";
        ASSERT_FALSE(coarse.waterIndices.empty()) << "shape " << shape << " level " << level << ": coarse-first dropped all the water";
        const float h = std::max(OneSidedHausdorff(exact, coarse), OneSidedHausdorff(coarse, exact));
        EXPECT_LE(h, stride) << "shape " << shape << " level " << level << ": the coarse-first surface is " << h << " m from the exact one";
        EXPECT_LT(coarseSamples, exactSamples) << "shape " << shape << " level " << level << ": coarse-first saved no density samples";
        printf("[coarse-water] shape %d level %d stride %.2f m: Hausdorff %.4f m, exact samples %lld -> %lld, tris %zu -> %zu\n", shape, level, stride, h,
               exactSamples, coarseSamples, exact.waterIndices.size() / 3, coarse.waterIndices.size() / 3);
    }
}

TEST(Voxel, StoneClassesAreDeterministic) {
    PlanetField::tIgnoreBake = true;
    PlanetField f1(42u, 32000.0f, false);
    PlanetField f2(42u, 32000.0f, false);
    auto bits = [](float v) { uint32_t u; memcpy(&u, &v, sizeof u); return u; };
    static const int kDirs[4][3] = { { 1, 0, 0 }, { 2, 1, 3 }, { -3, 1, 2 }, { 1, -2, -2 } };
    for (const auto& dv : kDirs) {
        const Vector3 dir = Vector3Normalize({ (float)dv[0], (float)dv[1], (float)dv[2] });
        const float surf = f1.radius + f1.elevation(dir);
        const Vector3 p = Vector3Scale(dir, surf + 0.5f);
        for (float offset : { -1.0f, 0.5f, 2.0f }) {
            const float sample = surf + offset;
            const float a = f1.stoneField(p, sample, surf, 1.0f);
            const float b = f2.stoneField(p, sample, surf, 1.0f);
            EXPECT_EQ(bits(a), bits(b));
        }
        EXPECT_EQ(bits(f1.stoneField(p, surf + 10.0f, surf, 1.0f)), bits(-1e9f));
        EXPECT_EQ(bits(f1.stoneField(p, surf - 10.0f, surf, 1.0f)), bits(-1e9f));
        EXPECT_EQ(bits(f2.stoneField(p, surf + 10.0f, surf, 1.0f)), bits(-1e9f));
        EXPECT_EQ(bits(f2.stoneField(p, surf - 10.0f, surf, 1.0f)), bits(-1e9f));
    }
    // (#4835 review) A constructed hit: replay the stone hash to find a cell that owns a stone, the same
    // scan StoneTermFadesWithFootprintAndStaysNearSurface uses, and check a sample inside that stone is
    // solid. Cell ownership (a stone is generated only from the cell holding its surface projection)
    // prunes generation; it is not observable through PlanetField::stoneField: any sample within a
    // stone's horizontal reach has the owner cell inside its scan box, so an ownership assert needs a
    // production-code change. Hence the test name.
    {
        PlanetField g(7u, 300.0f, false);
        bool solid = false;
        for (int cz = -40; cz <= 40 && !solid; ++cz)
            for (int cy = -40; cy <= 40 && !solid; ++cy)
                for (int cx = -40; cx <= 40 && !solid; ++cx)
                    for (int cls = 0; cls < 4 && !solid; ++cls) {
                        uint32_t hh = PondHash(cx, cy, cz, (uint32_t)(g.radius * 3.0f) ^ kStoneSeed[cls]);
                        if (PondUnit(hh) >= kStoneOcc[cls]) continue;
                        const Vector3 c = { (cx + PondUnit(hh)) * kStoneCell[cls], (cy + PondUnit(hh)) * kStoneCell[cls], (cz + PondUnit(hh)) * kStoneCell[cls] };
                        const float len = Vector3Length(c); if (len < 1.0f) continue;
                        const Vector3 bdir = Vector3Scale(c, 1.0f / len);
                        const Vector3 q = Vector3Scale(bdir, g.radius);
                        if ((int)floorf(q.x / kStoneCell[cls]) != cx || (int)floorf(q.y / kStoneCell[cls]) != cy || (int)floorf(q.z / kStoneCell[cls]) != cz) continue;
                        const float u = PondUnit(hh);
                        const float r = kStoneRMin[cls] + (kStoneRMax[cls] - kStoneRMin[cls]) * u * u;
                        const float lift = r * (0.1f + 0.3f * PondUnit(hh));
                        const float surface = g.radius + 10.0f;
                        const float d = surface + lift;
                        const Vector3 p = Vector3Scale(bdir, surface + lift);
                        EXPECT_GT(g.stoneField(p, d, surface, 1.0f), -1e9f) << "cls " << cls << " cell " << cx << "," << cy << "," << cz;
                        solid = true;
                    }
        EXPECT_TRUE(solid);
    }
    PlanetField::tIgnoreBake = false;
}

TEST(Voxel, StoneTermFadesWithFootprintAndStaysNearSurface) {
    PlanetField::tIgnoreBake = true;
    PlanetField f(42u, 32000.0f, false);
    {
        static const int kDirs[2][3] = { { 2, 1, 3 }, { -3, 1, 2 } };
        for (const auto& dv : kDirs) {
            const Vector3 dir = Vector3Normalize({ (float)dv[0], (float)dv[1], (float)dv[2] });
            const float surf = f.radius + f.elevation(dir);
            const Vector3 p = Vector3Scale(dir, surf + 0.5f);
            const float d = surf + 0.5f;
            EXPECT_FLOAT_EQ(f.stoneField(p, d, surf, 8.0f), -1e9f) << "footprint 8 m";
            EXPECT_FLOAT_EQ(f.stoneField(p, d, surf, 20.0f), -1e9f) << "footprint 20 m";
        }
    }
    {
        static const int kDirs[2][3] = { { 2, 1, 3 }, { -3, 1, 2 } };
        for (const auto& dv : kDirs) {
            const Vector3 dir = Vector3Normalize({ (float)dv[0], (float)dv[1], (float)dv[2] });
            const float surf = f.radius + f.elevation(dir);
            for (float offset : { -25.0f, -20.0f }) {
                const Vector3 p = Vector3Scale(dir, surf + offset);
                const float d = surf + offset;
                EXPECT_FLOAT_EQ(f.stoneField(p, d, surf, 1.0f), -1e9f) << "offset " << offset << " m";
            }
        }
    }
    {
        PlanetField g(7u, 300.0f, false);
        bool found = false;
        for (int cz = -40; cz <= 40 && !found; ++cz)
            for (int cy = -40; cy <= 40 && !found; ++cy)
                for (int cx = -40; cx <= 40 && !found; ++cx)
                    for (int cls = 0; cls < 4 && !found; ++cls) {
                        uint32_t hh = PondHash(cx, cy, cz, (uint32_t)(g.radius * 3.0f) ^ kStoneSeed[cls]);
                        if (PondUnit(hh) >= kStoneOcc[cls]) continue;
                        const Vector3 c = { (cx + PondUnit(hh)) * kStoneCell[cls], (cy + PondUnit(hh)) * kStoneCell[cls], (cz + PondUnit(hh)) * kStoneCell[cls] };
                        const float len = Vector3Length(c); if (len < 1.0f) continue;
                        const Vector3 bdir = Vector3Scale(c, 1.0f / len);
                        const Vector3 q = Vector3Scale(bdir, g.radius);
                        if ((int)floorf(q.x / kStoneCell[cls]) != cx || (int)floorf(q.y / kStoneCell[cls]) != cy || (int)floorf(q.z / kStoneCell[cls]) != cz) continue;
                        const float u = PondUnit(hh);
                        const float r = kStoneRMin[cls] + (kStoneRMax[cls] - kStoneRMin[cls]) * u * u;
                        const float lift = r * (0.1f + 0.3f * PondUnit(hh));
                        const float surface = g.radius + 10.0f;
                        const float d = surface + lift;
                        const Vector3 p = Vector3Scale(bdir, surface + lift);
                        const float m = g.stoneField(p, d, surface, 1.0f);
                        EXPECT_GT(m, 0.0f) << "stone cls " << cls << " at " << cx << "," << cy << "," << cz;
                        found = true;
                    }
        EXPECT_TRUE(found);
    }
    PlanetField::tIgnoreBake = false;
}

// #3678: cliffFace on a baked planet, switch off and on. At a marked cell on flat ground the slope rule makes no face and
// the field does; on any slope the field never weakens the face; a sequence column keeps the slope rule.
TEST(Voxel, CliffFieldAddsFacesAndNeverWeakens) {
    const bool wasField = gCliffField, wasSeq = gStrataSeq;
    gCliffField = false; gStrataSeq = false;
    PlanetField f(42u, 6000.0f, false);
    f.bakeErosion("");
    const PlanetErosion* e = f.testErosion();
    ASSERT_NE(e, nullptr);
    ASSERT_TRUE(e->hasCliffField());
    const float scale = e->heightScale > 0.0f ? e->heightScale : 1.0f;
    struct Probe { Vector3 s; float h; };
    // Per marked cell: a surface point over its centre, at a height a quarter up the marked bed (face - frac != 0).
    std::vector<Probe> probes;
    for (int g = 0; g < e->flowCells() && probes.size() < 200; ++g) {
        const PlanetErosion::CliffBand q = e->bandAt(e->flowDir(g));
        if (q.strength < 64) continue;
        const Vector3 s = Vector3Scale(e->flowDir(g), f.radius);
        const StrataColumn col = f.strataColumn(e->flowDir(g));
        if (col.province == 1) continue;
        for (float h = 2.0f; h < f.maxElevation; h += 1.0f) {
            const StrataBed bed = Strata_BedAt(col, h / scale, f.terrainSeed());
            if (bed.index != q.bed || bed.frac < 0.15f || bed.frac > 0.35f || Strata_RockAt(col, h / scale, f.terrainSeed()) == RockType::Soft) continue;
            probes.push_back({ s, h });
            break;
        }
    }
    ASSERT_GE(probes.size(), 8u);
    const float slopes[] = { 0.0f, 0.9f, 3.0f }; // flat, half and full strength of the slope rule
    auto read = [&](bool field, bool seq) {
        gCliffField = field; gStrataSeq = seq;
        std::vector<float> out;
        std::thread([&] {
            for (const Probe& p : probes)
                for (float g : slopes) out.push_back(f.cliffFace(p.s, p.h, { g, 0.0f, 0.0f }, 0.0f));
        }).join();
        return out;
    };
    const std::vector<float> off = read(false, false), on = read(true, false), seqOff = read(false, true), seqOn = read(true, true);
    int added = 0;
    for (size_t i = 0; i < probes.size(); ++i) {
        EXPECT_EQ(off[i * 3], 0.0f) << "probe " << i;
        added += fabsf(on[i * 3]) > 0.1f;
        EXPECT_EQ(seqOff[i * 3], 0.0f) << "probe " << i;
        EXPECT_EQ(seqOn[i * 3], 0.0f) << "probe " << i;
        for (int k = 0; k < 3; ++k) // (both <= 0 a quarter up a bed: the field's face is at least as deep)
            EXPECT_LE(on[i * 3 + k], off[i * 3 + k] + 0.01f) << "probe " << i << " slope " << slopes[k];
    }
    EXPECT_GT(added, (int)probes.size() / 2) << "faces the field adds on flat ground, of " << probes.size();
    gCliffField = wasField; gStrataSeq = wasSeq;
}

// (#6263) The ground must not depend on who asked first: the same points, on steep ground and across rock edges, forwards,
// backwards and split over 1, 4 and 16 threads (any per-thread memo then sees other points first). And no 16 m blocks:
// points 2 cm apart step no more often across a face of the 16 m lattice than inside one of its cells.
TEST(Voxel, GroundIgnoresWhoAskedFirst) {
    for (const unsigned seed : { 42u, 2554u }) {
        PlanetField f(seed, 6000.0f, false);
        f.bakeErosion("");
        const PlanetErosion* e = f.testErosion();
        ASSERT_NE(e, nullptr);
        ASSERT_NE(f.rivers(), nullptr);
        auto side = [&](Vector3 d) { return Vector3Normalize(Vector3CrossProduct(fabsf(d.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }, d)); };
        std::vector<Vector3> edge, plain; // four points near each steep drainage cell; "edge": their columns differ in province or hard share
        for (int g = 0; g < e->flowCells(); ++g) {
            const Vector3 d = e->flowDir(g);
            const PlanetErosion::Slope sl = e->slopeAt(d, 0.0f);
            if (sl.h < 2.0f || Vector3Length(sl.grad) < 0.9f) continue;
            const Vector3 t = side(d), u = Vector3CrossProduct(d, t);
            Vector3 q[4];
            StrataColumn c[4];
            bool isEdge = false;
            for (int k = 0; k < 4; ++k) {
                q[k] = Vector3Normalize(Vector3Add(d, Vector3Scale(k < 2 ? t : u, ((k & 1) ? 6.0f : -6.0f) / f.radius)));
                c[k] = f.strataColumn(q[k]);
                isEdge |= c[k].province != c[0].province || c[k].hardShare != c[0].hardShare;
            }
            std::vector<Vector3>& to = isEdge ? edge : plain;
            to.insert(to.end(), q, q + 4);
        }
        std::vector<Vector3> dirs = edge;
        if (dirs.size() > 20000) dirs.resize(20000);
        const size_t edges = dirs.size();
        for (size_t i = 0, step = std::max<size_t>(1, plain.size() / 20000); i < plain.size(); i += step) dirs.push_back(plain[i]);
        ASSERT_GE(dirs.size(), 1000u);
        const size_t n = dirs.size();
        struct Got { float ground; uint8_t rock; };
        auto ask = [&](int threads, bool backwards) {
            std::vector<Got> out(n);
            std::vector<std::thread> pool;
            for (int t = 0; t < threads; ++t)
                pool.emplace_back([&, t] {
                    for (size_t j = t; j < n; j += threads) {
                        const size_t i = backwards ? n - 1 - j : j;
                        out[i].ground = f.elevation(dirs[i]);
                        out[i].rock = (uint8_t)f.rockTypeAt(Vector3Scale(dirs[i], f.radius - 30.0f), 30.0f, false);
                    }
                });
            for (std::thread& t : pool) t.join();
            return out;
        };
        const std::vector<Got> first = ask(1, false);
        for (const auto& [threads, backwards] : { std::pair{ 1, true }, std::pair{ 4, false }, std::pair{ 16, false }, std::pair{ 16, true } }) {
            const std::vector<Got> got = ask(threads, backwards);
            size_t heights = 0, rocks = 0;
            float worst = 0.0f;
            for (size_t i = 0; i < n; ++i) {
                const float diff = fabsf(got[i].ground - first[i].ground);
                heights += diff != 0.0f;
                worst = std::max(worst, diff);
                rocks += got[i].rock != first[i].rock;
            }
            printf("order test, seed %u: %zu points (%zu at rock edges), %d thread(s)%s: %zu heights differ, largest %.6f m, %zu rock types differ\n",
                   seed, n, edges, threads, backwards ? " backwards" : "", heights, worst, rocks);
            EXPECT_EQ(heights, 0u) << "seed " << seed << ", " << threads << " threads, largest " << worst << " m";
            EXPECT_EQ(rocks, 0u) << "seed " << seed << ", " << threads << " threads";
        }
        auto cell = [&](Vector3 d) { return std::array<int, 3>{ (int)floorf(d.x * f.radius / 16.0f), (int)floorf(d.y * f.radius / 16.0f), (int)floorf(d.z * f.radius / 16.0f) }; };
        float worst[2] = { 0, 0 };
        int count[2] = { 0, 0 }, over[2][3] = {};
        for (size_t i = 0; i < edges; i += 4) {
            const Vector3 d = dirs[i], t = side(d);
            auto at = [&](float m) { return Vector3Normalize(Vector3Add(d, Vector3Scale(t, m / f.radius))); };
            for (float x = -8.0f; x < 8.0f; x += 1.0f) {
                float lo = x, hi = x + 1.0f;
                const bool crosses = cell(at(lo)) != cell(at(hi));
                if (crosses) { // bisect to the face
                    while (hi - lo > 0.02f) { const float mid = 0.5f * (lo + hi); (cell(at(mid)) == cell(at(x)) ? lo : hi) = mid; }
                    const float face = 0.5f * (lo + hi); // (2 cm exactly, as the pairs inside a cell)
                    lo = face - 0.01f; hi = face + 0.01f;
                } else {
                    hi = lo + 0.02f;
                }
                const float diff = fabsf(f.elevation(at(hi)) - f.elevation(at(lo)));
                worst[crosses] = std::max(worst[crosses], diff);
                ++count[crosses];
                over[crosses][0] += diff > 0.1f; over[crosses][1] += diff > 0.5f; over[crosses][2] += diff > 2.0f;
            }
        }
        for (int c = 1; c >= 0; --c)
            printf("step test, seed %u, %s: %d pairs 2 cm apart, over 0.1 m %d (%.3f%%), over 0.5 m %d (%.3f%%), over 2 m %d (%.3f%%), largest %.2f m\n",
                   seed, c ? "across a 16 m face" : "inside a cell", count[c], over[c][0], 100.0 * over[c][0] / std::max(1, count[c]),
                   over[c][1], 100.0 * over[c][1] / std::max(1, count[c]), over[c][2], 100.0 * over[c][2] / std::max(1, count[c]), worst[c]);
        ASSERT_GT(count[1], 100);
        // (a cached column per cell made about half the pairs across a face step over 0.5 m)
        EXPECT_LE((double)over[1][1] / count[1], 2.0 * over[0][1] / std::max(1, count[0]) + 0.005) << "seed " << seed;
    }
}

// #3678: host and client must agree on the switch.
TEST(Voxel, CliffFieldJoinRefusedWhenTheSwitchesDiffer) {
    const std::string off = "ocean 0\nmountains 1\n", on = off + kCliffFieldJoinLine;
    EXPECT_TRUE(CliffField_JoinRefusal(off, false).empty());
    EXPECT_TRUE(CliffField_JoinRefusal(on, true).empty());
    EXPECT_FALSE(CliffField_JoinRefusal(on, false).empty());
    EXPECT_FALSE(CliffField_JoinRefusal(off, true).empty());
    EXPECT_TRUE(CliffField_JoinRefusal(kCliffFieldJoinLine, true).empty());
}

// (#6097) A stone filled a 2 m river channel and dammed it: in a channel column (river 1) there is none, as with the
// boulders (#1438). Every sample is at a stone's own centre, so without a channel it is solid.
TEST(Voxel, NoStonesInARiverChannel) {
    PlanetField::tIgnoreBake = true;
    PlanetField g(7u, 300.0f, false);
    int stones = 0;
    for (int cz = -40; cz <= 40 && stones < 20; ++cz)
        for (int cy = -40; cy <= 40 && stones < 20; ++cy)
            for (int cx = -40; cx <= 40 && stones < 20; ++cx)
                for (int cls = 0; cls < 4; ++cls) {
                    uint32_t hh = PondHash(cx, cy, cz, (uint32_t)(g.radius * 3.0f) ^ kStoneSeed[cls]);
                    if (PondUnit(hh) >= kStoneOcc[cls]) continue;
                    const Vector3 c = { (cx + PondUnit(hh)) * kStoneCell[cls], (cy + PondUnit(hh)) * kStoneCell[cls], (cz + PondUnit(hh)) * kStoneCell[cls] };
                    const float len = Vector3Length(c); if (len < 1.0f) continue;
                    const Vector3 bdir = Vector3Scale(c, 1.0f / len);
                    const Vector3 q = Vector3Scale(bdir, g.radius);
                    if ((int)floorf(q.x / kStoneCell[cls]) != cx || (int)floorf(q.y / kStoneCell[cls]) != cy || (int)floorf(q.z / kStoneCell[cls]) != cz) continue;
                    const float u = PondUnit(hh);
                    const float r = kStoneRMin[cls] + (kStoneRMax[cls] - kStoneRMin[cls]) * u * u;
                    const float lift = r * (0.1f + 0.3f * PondUnit(hh));
                    const float d = g.radius + 10.0f + lift;
                    const Vector3 p = Vector3Scale(bdir, d);
                    PlanetField::Column3D land, channel;
                    channel.river = 1.0f;
                    EXPECT_GE(g.densityNoCaves(p, d, 10.0f, &land), ISO_LEVEL) << "cls " << cls << " cell " << cx << "," << cy << "," << cz;
                    EXPECT_LT(g.densityNoCaves(p, d, 10.0f, &channel), ISO_LEVEL) << "cls " << cls << " cell " << cx << "," << cy << "," << cz;
                    ++stones;
                }
    EXPECT_GE(stones, 20);
    PlanetField::tIgnoreBake = false;
}
#endif
