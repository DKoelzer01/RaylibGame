#ifndef S0TERRAIN_H
#define S0TERRAIN_H

// (#5655 step 2) The terrain side of the S0 water test spot: one river fall on the home planet of seed 42 (census link
// 331417), with a lake basin cut at its foot. Behind RAYLIBGAME_WATER_S0=1; without it the ground is unchanged.
// The interface's table (rock, beds, lake fill, sources, outflow) is filled by Build; the S0 glue (s0spot, the game
// loop) owns the swe::Hybrid and feeds it from the Spot.
// Box axes: column (i, j) has i growing east and j growing north (tangent plane at the box centre), k growing up.
// The river flows west: in at the east edge, out at the west one.

#include "swe_tier.h"

#include <raylib.h>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

class PlanetField;
class TerrainDeltas;

namespace s0terrain {

constexpr unsigned int kFieldSeed = 2571218620u; // the home planet of world seed 42
constexpr int kNx = 128, kNy = 128;
constexpr float kLakeLevelM = 623.8f;  // m above sea level: the outlet's sill
constexpr float kLakeDepthM = 10.0f;   // the basin's deepest point under it
constexpr float kBasinR = 18.0f;       // m: the basin's waterline radius

bool Enabled(); // RAYLIBGAME_WATER_S0, read once

// The ground (m above sea level) at dir with the basin cut into h: never higher than h, h itself away from the spot.
// PlanetField::elevation calls it when Enabled(). Pure: needs no switch.
float Ground(Vector3 dir, float radius, float h);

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

// Any rectangle on the planet: nx x ny columns of 1 m round the direction centre, i east, j north.
struct Rect { Vector3 centre{}; int nx = kNx, ny = kNy; };

struct Table {
    // The frame (body-local): the corner of column (0, 0) at the box floor, and the axes at the box centre.
    Vector3 origin{}, east{}, north{}, up{};
    int nx = kNx, ny = kNy, nz = 0; // 1 m columns and layers
    float floorM = 0.0f;            // the box floor, m above sea level
    Vector3 lip{}, lakeCentre{}, bank{}; // body-local: the fall's lip, the lake's middle (on its surface), a dry spot on the shore
    float fallDropM = 0.0f;         // the generated fall's own drop (before the basin)
    swe::Terrain3 rock;             // solid: every layer wholly under the bed, and any generated or placed rock above it
    std::vector<int64_t> bedUm;     // nx * ny: the true bed, um above the floor, through SnapBedUm
    std::vector<int32_t> lakeUm;    // nx * ny: the lake's starting depth, um (setDepthUm)
    std::vector<int64_t> sourceMm3s; // nx * ny: the river in (setSourceMm3s)
    int64_t dischargeMm3s = 0;      // their sum
    swe::Edge edge[4] = { swe::Edge::Wall, swe::Edge::Wall, swe::Edge::Wall, swe::Edge::Wall }; // by swe::Side (Config::edge)
    int edgeSlopeE6[4] = { 0, 0, 0, 0 };

    std::vector<Reach> reaches;      // Sample only
    int filledColumns = 0;           // columns where generator voids (caves, shafts, undercuts) were filled as rock
    int walledColumns = 0;           // edge columns of an opened side raised to the top so only the river leaves

    Vector3 columnDir(int i, int j, float radius) const; // body-local unit direction of the column's middle
};
using Spot = Table; // the test spot's table

// The body-local direction of box coordinates (x east, y north, m from the box centre).
Vector3 DirAt(float x, float y, float radius);

// The table for any rectangle: rock (the generator's voids below the top ground filled, in this input only; player
// edits stay as they are), true bed, lakes and ponds, river sources (by rule; null: PlaceholderDischarge) and outlets.
// False (with why) on a moon or the sandbox plane, or a rectangle under 4 x 4. deltas may be null.
bool Sample(const PlanetField& field, const TerrainDeltas* deltas, const Rect& rect, const SourceRule& rule, Table& out, std::string* why);

// False (with why) when the field is not the spot's planet or has no fall there. deltas may be null. Needs the field's
// river network. Does not check the switch: without it the ground it reads has no basin.
bool Build(const PlanetField& field, const TerrainDeltas* deltas, Spot& out, std::string* why);

} // namespace s0terrain

#endif
