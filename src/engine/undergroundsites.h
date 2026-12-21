#ifndef UNDERGROUNDSITES_H
#define UNDERGROUNDSITES_H

// (#1468, the underground plan #1465) The underground site layer: where underground structures (lost-colony mineshafts
// and facilities, native crypts and sanctums) stand. A second site layer beside the surface sites (structures.cpp), per
// 256 m cell of the body and a pure function of the seed: a cell has at most one site, anchored on a natural cave
// passage of the cave graph - its entrance leaves the passage's wall level, into solid rock clear of every cave, where
// its rooms are carved (as terrain edits, by the structure builder; this file only places).
// Step 1 of the design on #1468: placement, the join to a passage and the no-overlap rules. All numbers are GUESSES.

#include "underground.h"
#include <raylib.h>
#include <cstdint>
#include <vector>

class PlanetField;

constexpr float kUndergroundSiteCell = 256.0f; // m: the site layer's cell (the cave graph's cell size)
// The room box a site may fill: half-sizes along its entrance direction, its side and up (m). The builder's rooms stay
// inside it; placement keeps it in solid rock.
constexpr float kUndergroundSiteHalfLong = 14.0f, kUndergroundSiteHalfSide = 10.0f, kUndergroundSiteHalfUp = 5.0f;
constexpr float kUndergroundSiteEntry = 4.0f;  // m of entrance corridor between the passage's wall and the room box

enum class UndergroundEra : uint8_t { Colony = 0, Native };

struct UndergroundSite {
    bool exists = false;
    int cx = 0, cy = 0, cz = 0;      // its cell
    uint32_t seed = 0;               // the site's own seed (the builder rolls its kind and rooms from it)
    bool ruin = false;      // (#3772) shallow ruin: a Native-era site in the shallow band (built later, by #3563)
    Vector3 cacheLocal{};   // (#3772) loot marker: cache place, metres from s.centre in the box frame (0 dir, 1 side, 2 up)
    int cacheKind = 0;      // (#3772) cache kind: 0 small, 1 vault
    UndergroundEra era = UndergroundEra::Colony;
    UndergroundRegion region = UndergroundRegion::None;
    float depth = 0.0f;              // m under the ground, at the room box's centre
    Vector3 anchor{};                // on the passage's axis, where the entrance leaves it (open cave)
    float anchorRadius = 0.0f;       // the passage's radius there
    Vector3 dir{}, side{}, up{};     // the box's frame: dir is level, from the anchor into the rock
    Vector3 centre{};                // the room box's centre
};

// The chance of a site in a cell whose centre lies `depth` m under the ground (0 above the first caves and under the
// mantle clearance).
float UndergroundSites_Chance(float depth, float toMantle);
// The site of cell (cx, cy, cz), if it has one (exists).
UndergroundSite UndergroundSites_Of(const PlanetField& pf, int cx, int cy, int cz);
// The sites whose room box centre lies within `radius` of body-local p.
void UndergroundSites_Near(const PlanetField& pf, Vector3 p, float radius, std::vector<UndergroundSite>& out);
// The eight corners of a site's room box.
void UndergroundSites_Corners(const UndergroundSite& s, Vector3 out[8]);
// The distance from p to the box (0 inside).
float UndergroundSites_BoxDistance(const UndergroundSite& s, Vector3 p);

#endif
