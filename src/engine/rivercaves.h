#ifndef RIVERCAVES_H
#define RIVERCAVES_H

// Caves meet rivers (#2516 step 5, contract v1.2 record 5): an OFFLINE prototype of the underground record and its
// placement. No terrain, water or save reads it, and the bake is not touched; with the switch on, PlanetField::riverCaves()
// builds it before the first cave cell and its hash keys the cave cache. Switch
// RAYLIBGAME_RIVER_CAVES (off by default): off, Build gives an empty set. Placement runs on a finished network, as a second
// stage of S2.
//
// Written by RiverCaves_Build from (seed, network, ground, strata); the records are read by nobody yet. Units: points body-local m,
// directions unit vectors, levels and heights m above sea level, areas m^2 of drainage, shares Q10 (1024 = all the flow;
// the sink share, not the play flow share). Reach id = the bake cell of its upstream node. RiverCaves_Hash covers every
// record field.

#include <raylib.h>
#include <cstdint>
#include <vector>

class PlanetField;

constexpr uint32_t kRiverCaveVersion = 2;

// Where a small stream entering karst goes underground; its bed below is dry down to the spring.
struct SinkRecord {
    int32_t reach = -1;
    float t = 0.0f;        // along the reach, 0..1
    Vector3 point{};
    float level = 0.0f;    // the stream's water level there
    uint16_t share = 1024; // ruled: the sunk bed is fully dry
    int32_t spring = -1;   // index into springs: always set (no spring site, no sink)
    float radius = 0.0f;   // of the passage
    std::vector<Vector3> passage; // floor points, from under the sink to the spring (dry and walkable until #5335)
    // Not part of the record (counts).
    float area = 0.0f;     // the surface drainage that goes under
    float drop = 0.0f;     // river level at the sink less at the spring
};

// Where the water comes back, on a valley wall of a downstream river.
struct SpringRecord {
    int32_t reach = -1;
    float t = 0.0f;
    Vector3 point{};       // the passage floor at the wall
    float level = 0.0f;    // that floor
    Vector3 outward{};     // out of the wall, toward the river
    float river = 0.0f;    // the receiving river's level
    bool contact = false;  // where the karst ends or a river of 4 km^2 or more is
};

enum class CaveLevelClass : uint8_t { Live = 0, Dry15 = 1, Dry40 = 2 };
enum class MouthKind : uint8_t { Spring = 0, Dry = 1 };

struct RiverMouthRecord {
    int32_t spring = -1;
    MouthKind kind = MouthKind::Spring;
    CaveLevelClass level = CaveLevelClass::Live;
    bool fall = false;     // the water leaves the mouth as a fall (cause: spring)
    Vector3 point{};
    Vector3 outward{};
};

struct RiverCaveSet {
    std::vector<SinkRecord> sinks;
    std::vector<SpringRecord> springs;
    std::vector<RiverMouthRecord> mouths;
    // Counts for the judge, not part of the record. An entry: a stream under 4 km^2 that comes onto karst and runs far
    // enough on it to sink. Rejected entries by the furthest any of its tries got.
    int entries = 0, noDrop = 0, noWall = 0, noPassage = 0;
    int headStreams = 0;   // streams that rise on karst and run as far: not "entering", not sunk
};

bool RiverCaves_Enabled();
RiverCaveSet RiverCaves_Build(const PlanetField& f);
uint64_t RiverCaves_Hash(const RiverCaveSet& set);

#endif
