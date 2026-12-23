#ifndef RIVERCAVES_H
#define RIVERCAVES_H

// Caves meet rivers (#2516 step 5): an OFFLINE prototype of the underground record (contract v0: "sink, spring, discharge
// share, cave level, mouth") and where the records go. Nothing in the game calls it: no terrain, water, cave or save
// reads it, and the bake is not touched. Switch RAYLIBGAME_RIVER_CAVES (off by default): off, Build gives an empty set.
//
// Record contract (kRiverCaveVersion): written by RiverCaves_Build after the river network, from (seed, network, ground,
// strata); read by nobody yet. Units: directions body-local unit vectors, heights and levels m above sea level, areas m^2
// of drainage (the discharge measure the network uses), lengths m. RiverCaves_Hash covers every field below.

#include <raylib.h>
#include <cstdint>
#include <vector>

class PlanetField;

constexpr uint32_t kRiverCaveVersion = 1;

// Where a small stream on karst goes underground.
struct SinkRecord {
    int32_t node = -1;     // the river link it sinks at (piece id)
    int32_t spring = -1;   // index into springs: always set
    Vector3 dir{};
    float level = 0.0f;    // the stream's water level there
    float area = 0.0f;     // the surface drainage that goes under
    float share = 0.0f;    // its share of its spring's discharge (0..1)
    float path = 0.0f;     // m along the valley from the sink to the spring
};

enum class SpringSite : uint8_t {
    ContactWall = 0, // a valley wall where the karst ends or the stream has joined a river of 4 km^2 or more
    Wall = 1,        // a valley wall still in karst on a small stream
    Bank = 2,        // no wall found in reach: at the water's edge
    Outlet = 3,      // no drop found in reach: at the path's end (sea, lake or the search limit)
};

// Where the water comes back.
struct SpringRecord {
    int32_t node = -1;
    SpringSite site = SpringSite::Wall;
    Vector3 dir{};
    float level = 0.0f;    // the receiving river's level
    float height = 0.0f;   // the water's height at the mouth (level + 0.5; higher for a fall mouth)
    float area = 0.0f;     // the sum of its sinks' areas: the discharge it returns
};

// A level passage system behind a spring: the active one at the spring, dry ones at former river levels above it.
struct CaveLevelRecord {
    int32_t spring = -1;
    float height = 0.0f;
    bool active = false;
};

enum class MouthKind : uint8_t { Resurgence = 0, Dry = 1, Fall = 2 };

struct RiverMouthRecord {
    int32_t spring = -1;
    MouthKind kind = MouthKind::Resurgence;
    Vector3 dir{};
    float height = 0.0f;   // the ground the mouth opens in
};

struct RiverCaveSet {
    std::vector<SinkRecord> sinks;
    std::vector<SpringRecord> springs;
    std::vector<CaveLevelRecord> levels;
    std::vector<RiverMouthRecord> mouths;
    // Counts for the judge, not part of the record.
    int karstNodes = 0, headSinks = 0; // headSinks: of streams that rise on the karst
    double karstStreamKm = 0.0; // stream length on karst under 4 km^2, before any sinks
};

bool RiverCaves_Enabled();
RiverCaveSet RiverCaves_Build(const PlanetField& f);
uint64_t RiverCaves_Hash(const RiverCaveSet& set);

#endif
