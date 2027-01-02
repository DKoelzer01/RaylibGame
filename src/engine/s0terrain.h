#ifndef S0TERRAIN_H
#define S0TERRAIN_H

// (#5655 step 2) The terrain side of the S0 water test spot: one river fall on the home planet of seed 42 (census link
// 331417), with a lake basin cut at its foot. Behind RAYLIBGAME_WATER_S0_SPOT=1, its own switch: without it the ground is
// unchanged, so the main S0 water switch (RAYLIBGAME_WATER_S0) runs on natural ground.
// The interface's table (rock, beds, lake fill, sources, outflow) is filled by Build; the S0 glue (s0spot, the game
// loop) owns the swe::Hybrid and feeds it from the Spot.
// Box axes: column (i, j) has i growing east and j growing north (tangent plane at the box centre), k growing up.
// The river flows west: in at the east edge, out at the west one.

#include "swe_tier.h"

#include <raylib.h>
#include <algorithm>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

class JobSystem;
class PlanetField;
class TerrainDeltas;

namespace s0terrain {

constexpr unsigned int kFieldSeed = 2571218620u; // the home planet of world seed 42
constexpr int kNx = 128, kNy = 128;
constexpr float kLakeLevelM = 623.8f;  // m above sea level: the outlet's sill
constexpr float kLakeDepthM = 10.0f;   // the basin's deepest point under it
constexpr float kBasinR = 18.0f;       // m: the basin's waterline radius
constexpr float kHalfM = 64.0f;        // m: the box's half width
constexpr int kNz = 32;                // the box's height, 1 m layers
constexpr float kPrepFadeM = 12.0f;    // m outside the box over which the crags and boulders come back

bool Enabled(); // the test spot: RAYLIBGAME_WATER_S0_SPOT, read once

// (#5827) The switch changes the ground, so host and client must match: a host with it on adds this line to the Welcome's
// worldgen text (WorldGenParams_FromText skips it).
constexpr const char* kJoinLine = "waterS0 1\n";
// What a joining player reads when the host's text and this game's switch differ; "" when they agree.
std::string JoinRefusal(const std::string& worldgen, bool on);

// The ground (m above sea level) at dir with the basin cut into h: never higher than h, h itself away from the spot.
// PlanetField::elevation calls it when Enabled(). Pure: needs no switch.
float Ground(Vector3 dir, float radius, float h);

// How prepared the ground at dir is: 1 over the box, fading to 0 by kPrepFadeM outside it. When Enabled(),
// PlanetField::riverChannel is at least this, so the density's crags, boulders and stones are left out there as in a
// river's channel (CPU and GPU read that one column weight). Pure: needs no switch.
float Prepared(Vector3 dir, float radius);

// The natural river at a column within its half width (RiverNetwork::nearest under NaturalScope; none on lake water):
// the flow direction in the frame's axes (the downstream unit vector's east and north parts), the channel's width,
// natural depth (not the carved ground's) and slope. widthM 0: no river there, all else 0. In a fall's plunge pool
// widthM is not the channel's width but the pool-rim width nearest() reports (twice the distance from the river out to
// the rim through that column).
struct RiverColumn { float east = 0.0f, north = 0.0f, widthM = 0.0f, depthM = 0.0f, slope = 0.0f; };

// A river's channel where it crosses a rectangle's edge, and the rule that gives its flow (coordinator-5's: the one
// here is a placeholder). depthM is the carved channel (the water level over the lowest carved ground), not the stored depth.
struct Channel { float widthM = 0.0f, depthM = 0.0f, slope = 0.0f; };
using SourceRule = std::function<double(const Channel&)>; // m^3/s
double PlaceholderDischarge(const Channel& c);            // 0.25 m^3/s per m of width, as a released reach is fed (#432)

// One river crossing an edge: an inflow gets sources, an outflow opens its side.
struct Reach {
    swe::Side side = swe::West;
    bool inflow = false;
    int piece = -1;           // the river link
    std::vector<int> columns; // j * nx + i, one in from the edge
    Channel channel;
    int64_t mm3s = 0;         // the inflow (0 for an outflow)
};

// The tangent plane at an anchor: every rectangle given in one Frame shares its columns, so neighbours line up.
struct Frame { Vector3 up{ 0, 1, 0 }, east{ 1, 0, 0 }, north{ 0, 0, 1 }; };
Frame FrameAt(Vector3 dir);

// Any rectangle: nx x ny columns of 1 m from column (i0, j0) of the frame (0, 0 is the anchor), i east, j north.
// nz > 0: the box floor and layer count as given (chunks of one window must share them); 0: both from the ground.
struct Rect {
    Frame frame{};
    int i0 = 0, j0 = 0, nx = kNx, ny = kNy;
    float floorM = 0.0f;
    int nz = 0;
    bool countVoids = false; // fill Table::filledColumns (16 more field probes a column)
};
Rect Centred(Vector3 dir, int nx, int ny); // anchored at dir, with dir in the middle

struct Table {
    // The frame (body-local): the corner of column (0, 0) at the box floor, and the frame's axes (the tangent plane's at its
    // anchor). origin + i east + j north is exact at the box's middle on the floor; away from it a column is off columnDir
    // by up to floorM / radius of that distance (1 % at 600 m on the home planet) plus that distance times the box's
    // offset from the anchor / radius (the plane's tilt there).
    Vector3 origin{}, east{}, north{}, up{};
    int nx = kNx, ny = kNy, nz = 0; // 1 m columns and layers (nz: kNz once built)
    float floorM = 0.0f;            // the box floor, m above sea level
    Vector3 lip{}, lakeCentre{}, bank{}; // body-local: the fall's lip, the lake's middle (on its surface), a dry spot on the shore
    float fallDropM = 0.0f;         // the generated fall's own drop (before the basin)
    swe::Terrain3 rock;             // solid: every layer wholly under the bed, and any generated or placed rock above it
                                    // (SampleGround also sets the true bed in it, setBedUm; Build does not)
    std::vector<int64_t> bedUm;     // nx * ny: the true bed, um above the floor, through SnapBedUm
    std::vector<int64_t> naturalUm; // (#6008) nx * ny: bedUm as generated, no edits (SampleGround only)
    std::vector<int32_t> naturalDepthUm; // and the generated river's or lake's depth over that
    std::vector<int64_t> groundUm;  // nx * ny: the drawn surface (bedUm before SnapBedUm), um above the floor
    std::vector<int32_t> lakeUm;    // nx * ny: the lake's (or the sea's) starting depth, um (setDepthUm)
    std::vector<int64_t> sourceMm3s; // nx * ny: the river in (setSourceMm3s)
    int64_t dischargeMm3s = 0;      // their sum
    swe::Edge edge[4] = { swe::Edge::Wall, swe::Edge::Wall, swe::Edge::Wall, swe::Edge::Wall }; // by swe::Side (Config::edge)
    int edgeSlopeE6[4] = { 0, 0, 0, 0 };

    int i0 = 0, j0 = 0;              // the frame column of column (0, 0)
    std::vector<uint8_t> underSea;   // (#5854) nx * ny (SampleGround only): the meshed ground, before the snap, is under sea level
    std::vector<int32_t> riverUm;    // nx * ny: the generated river's starting depth, um (its level over the carved bed)
    std::vector<uint8_t> pond;       // nx * ny (SampleGround only): kind-3 water (a pond), not a held lake
    std::vector<RiverColumn> river;  // nx * ny (SampleGround; Build does not). A column with facts may start dry.
    std::vector<Reach> reaches;      // AddRivers only
    int filledColumns = 0;           // columns where generator voids (caves, shafts, undercuts) were filled as rock
    int walledColumns = 0;           // edge columns of an opened side raised to the top so only the river leaves

    Vector3 columnDir(int i, int j, float radius) const; // body-local unit direction of the column's middle
};
using Spot = Table; // the test spot's table

// The body-local direction of box coordinates (x east, y north, m from the box centre).
Vector3 DirAt(float x, float y, float radius);

// Both calls below read the generated water (RiverNetwork::NaturalScope), not the live flow under a dam or a release, so
// chunks sampled at different ticks match.
// The ground of any rectangle: rock (the generator's voids below the top ground filled, in this input only; player
// edits stay as they are), true bed, lakes and ponds, the rivers' starting depth and facts. False (with why) on a moon or the
// sandbox plane, or a rectangle under 4 x 4. deltas may be null. Only reads the field and the deltas snapshot, so it
// runs on a job while the caller keeps the snapshot alive. The rows run on js and the caller as Build's columns do (js,
// threads: see there); the Table is the same whatever their number.
bool SampleGround(const PlanetField& field, const TerrainDeltas* deltas, const Rect& rect, Table& out, std::string* why,
                  JobSystem* js = nullptr, int threads = 0);
// Once per window: the rivers crossing its edges become sources (by rule; null: PlaceholderDischarge) and outlets.
void AddRivers(const PlanetField& field, const SourceRule& rule, Table& window);
// Both.
bool Sample(const PlanetField& field, const TerrainDeltas* deltas, const Rect& rect, const SourceRule& rule, Table& out, std::string* why);

// One column of the box, Build's own scan: everything solid from the floor (floorM, m above sea level) to nz m over it,
// as swe::ColumnRock::solid. [0] is the ground { 0, the true bed, um above the floor, NOT through SnapBedUm: it is what is drawn };
// then one span per solid 1 m layer over the snapped bed's (roofs, overhangs; RoofSpan). A cave under dry ground that the bed scan does not meet stays solid.
// Pure; deltas may be null.
std::vector<swe::SolidSpan> ScanColumn(const PlanetField& field, const TerrainDeltas* deltas, Vector3 dir, float floorM, int nz);
// The first layer a scan for rock over a bed of bedUm looks at: the one over the bed's own, and layer 1 for a bed under
// the box floor (negative).
inline int FirstRoofK(int64_t bedUm) { return std::max(0, (int)(bedUm / 1000000)) + 1; }
// Column (i, j) of a SampleGround table as swe::ColumnRock::solid: the ground { 0, its true bed }, then a span per solid
// layer over it.
std::vector<swe::SolidSpan> ColumnSpans(const Table& t, int i, int j);
// ScanColumn's span for solid layer k over a ground of um: it starts a quarter cell over um at least, so it stays a roof.
swe::SolidSpan RoofSpan(int k, int64_t um);

// False (with why) when the field is not the spot's planet or has no fall there. deltas may be null. Needs the field's
// river network. Does not check the switch: without it the ground it reads has no basin.
// The columns run on js (null: WorldJobs()) and the caller, on `threads` threads at most (0: all; 1: the caller alone), never above 8;
// the Spot is the same whatever their number. Safe to call from a job of js.
bool Build(const PlanetField& field, const TerrainDeltas* deltas, Spot& out, std::string* why, JobSystem* js = nullptr, int threads = 0);

} // namespace s0terrain

#endif
