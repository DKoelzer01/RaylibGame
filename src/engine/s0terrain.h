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
constexpr float kHalfM = 64.0f;        // m: the box's half width
constexpr int kNz = 32;                // the box's height, 1 m layers
constexpr float kPrepFadeM = 12.0f;    // m outside the box over which the crags and boulders come back

bool Enabled(); // RAYLIBGAME_WATER_S0, read once

// (#5827) The switch changes the ground, so host and client must match: a host with it on adds this line to the Welcome's
// worldgen text (WorldGenParams_FromText skips it).
constexpr const char* kJoinLine = "waterS0 1\n";
// What a joining player reads when the host's text and this game's switch differ; "" when they agree.
std::string JoinRefusal(const std::string& worldgen, bool on);

// The ground (m above sea level) at dir with the basin cut into h: never higher than h, h itself away from the spot.
// PlanetField::elevation calls it when Enabled(). Pure: needs no switch.
float Ground(Vector3 dir, float radius, float h);

// How prepared the ground at dir is: 1 over the box, fading to 0 by kPrepFadeM outside it. When Enabled(),
// PlanetField::riverChannel is at least this, so the density's crags and boulders are left out there as in a river's
// channel (CPU and GPU read that one column weight). Where it is 1 the column weight is 2, which leaves out the stones
// too (#5827). Only outside the box does a river channel keep its stones. Pure: needs no switch.
float Prepared(Vector3 dir, float radius);

struct Spot {
    // The frame (body-local): the corner of column (0, 0) at the box floor, and the axes at the box centre.
    Vector3 origin{}, east{}, north{}, up{};
    int nx = kNx, ny = kNy, nz = 0; // 1 m columns and layers (nz: kNz once built)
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

    Vector3 columnDir(int i, int j, float radius) const; // body-local unit direction of the column's middle
};

// The body-local direction of box coordinates (x east, y north, m from the box centre).
Vector3 DirAt(float x, float y, float radius);

// False (with why) when the field is not the spot's planet or has no fall there. deltas may be null. Needs the field's
// river network. Does not check the switch: without it the ground it reads has no basin.
bool Build(const PlanetField& field, const TerrainDeltas* deltas, Spot& out, std::string* why);

} // namespace s0terrain

#endif
