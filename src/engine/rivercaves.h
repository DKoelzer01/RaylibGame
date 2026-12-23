#ifndef RIVERCAVES_H
#define RIVERCAVES_H

// Caves meet rivers (#2516 step 5, contract v1.2 record 5): an OFFLINE prototype of the underground record and its
// placement. No terrain or save reads it (water reads the dry parts of reaches), and the bake is not touched; with the switch on, PlanetField::riverCaves()
// builds it before the first cave cell and its hash keys the cave cache. Switch
// RAYLIBGAME_RIVER_CAVES (off by default): off, Build gives an empty set. Placement runs on a finished network, as a second
// stage of S2.
//
// Written by RiverCaves_Build from (seed, network, ground, strata); water queries leave out the parts with surface share 0
// (RiverCaves_DryFrom); the channel is cut as before, and nothing else reads the records yet. After
// placement, RiverCaves_Finish derives, in the contract's order, the surface share of each reach and then the spring falls
// (record 2); RiverNetwork::waterfalls() does not list the spring falls. With the switch on the records are appended to the
// .rivers file (RiverCaves_Store), continue its content hash, and that hash is compared at join. Units: points body-local m,
// directions unit vectors, levels and heights m above sea level, areas m^2 of drainage, shares Q10 (1024 = all the flow;
// the sink share, not the play flow share). Reach id = the bake cell of its upstream node. RiverCaves_Hash covers every
// record field.

#include "rivers.h"
#include <raylib.h>
#include <cstdint>
#include <string>
#include <vector>

class PlanetField;

constexpr uint32_t kRiverCaveVersion = 3;
// A mouth this far over its river is a fall (contract: 5 m; 1 cm of float rounding).
constexpr float kSpringFallDrop = 4.99f;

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

// Record 2's fields for a reach the sinks take water from; a reach without one has surface share 1024 and is not dry.
struct ReachFlowRecord {
    int32_t reach = -1;
    uint16_t surface = 1024; // Q10: the part of the natural discharge still on the surface
    float dryFrom = 1.0f;    // 0..1 along the reach; 1 = not dry (only a surface share of 0 is dry)
};

// Record 2's fall of cause "spring": lip the mouth, down the mouth's outward direction, half width the passage radius (of
// the spring's first sink), depth 0 (not fixed yet), a plunge pool sized as a river fall's.
struct SpringFallRecord {
    int32_t spring = -1;
    int32_t reach = -1; // the receiving river's
    RiverNetwork::Fall fall{};
};

// What RiverCaves_Finish reads of a network node (RiverNetwork::Node).
struct CaveFlowNode { int parent = -1; float area = 0.0f; int cell = -1; };

struct RiverCaveSet {
    std::vector<SinkRecord> sinks;
    std::vector<SpringRecord> springs;
    std::vector<RiverMouthRecord> mouths;
    std::vector<ReachFlowRecord> reaches;
    std::vector<SpringFallRecord> springFalls; // counted apart from the river's falls
    // Spring-fall funnel, not part of the record: of all springs, those whose wall reaches a fall mouth's height, of
    // those on limestone, of those with a passage that fits; and those the 1 in 20 draw picked (fitting or not).
    int fallWall = 0, fallRock = 0, fallRoom = 0, fallDrawn = 0;
    // Counts for the judge, not part of the record. An entry: a stream under 4 km^2 that comes onto karst and runs far
    // enough on it to sink. Rejected entries by the furthest any of its tries got.
    int entries = 0, noDrop = 0, noWall = 0, noPassage = 0;
    int headStreams = 0;   // streams that rise on karst and run as far: not "entering", not sunk
};

bool RiverCaves_Enabled();
RiverCaveSet RiverCaves_Build(const PlanetField& f);
// Fills reaches, then springFalls, from the set's sinks (sources first) and springs. Pure.
void RiverCaves_Finish(const std::vector<CaveFlowNode>& nodes, RiverCaveSet& set);
// Per node (= river piece), the fraction of its link from which it is dry (surface share 0); 2: wet.
std::vector<float> RiverCaves_DryFrom(const std::vector<CaveFlowNode>& nodes, const RiverCaveSet& set);
// The records' bytes (not the counts), appended to out; RiverCaves_Read takes exactly such bytes, else false.
void RiverCaves_Write(const RiverCaveSet& set, std::vector<unsigned char>& out);
bool RiverCaves_Read(const unsigned char* p, size_t n, RiverCaveSet& set);
// FNV-1a over the records' bytes, continued from h. From a network's contentHash() it is the river content hash with the
// records appended.
uint64_t RiverCaves_Hash(const RiverCaveSet& set, uint64_t h = 1469598103934665603ull);
// The records after the network in its .rivers file (RiverNetwork::Load does not read past the network), with a trailer:
// length, sum, this file's build stamp, "RCV1". Store replaces an earlier one. Load: false without a whole one of this build.
bool RiverCaves_Store(const std::string& path, const RiverCaveSet& set);
bool RiverCaves_Load(const std::string& path, RiverCaveSet& set);
// The join compare. A host with the switch on adds this line to the Welcome's worldgen text (WorldGenParams_FromText
// skips it); hash: its river content hash with the records, 0 with no bake-native network.
std::string RiverCaves_JoinLine(uint64_t hash);
// What a joining player reads when the host's text and this game differ; "" when they agree. on: this game's switch;
// ours: this game's hash, or null before its world is generated (then only the switches are compared).
std::string RiverCaves_JoinRefusal(const std::string& worldgen, bool on, const uint64_t* ours = nullptr);

#endif
