#ifndef S0SNAPSHOT_H
#define S0SNAPSHOT_H

// (#5655 step 3) Layout of S0's per-tick snapshot: the read-only copy of one S0 box that drawing, particles and queries
// read. Nothing fills it from the solver yet; BuildMockSnapshot() gives a hand-made one (lake, river, one fall) so that
// drawing can start before the game loop exists. A view, not simulation state: floats, never read back into S0, not
// hashed.
//
// Frame: box-local. i grows east, j north, k up, in columns and cells of cellM metres; column (i, j) covers
// x = [i, i + 1) * cellM, y = [j, j + 1) * cellM. Heights (every ...M named bed, surf, top, bottom, floor, land) are
// metres above the floor of the box, up. The box's place on the planet (origin, east, north, up) is not in here: the
// game glue owns it. Velocities are m/s along +i (X), +j (Y) and up (Z).
//
// Water is in a column in two parts that do not overlap: supported water (Column: it rests on the bed or on full cells
// under it) and falling water (Air, and the cells of a 3D box that are not supported).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace s0snap {

constexpr float kTickS = 0.025f; // one S0 tick, seconds; drawing blends the last two snapshots

struct Column {
    float bedM = 0;          // the solver's bed
    float surfM = NAN;       // top of the supported water; NaN = dry. Over a 3D box a column may hold water in several
                             // layers (caves, overhangs) that one surfM and depthM cannot describe: read the cells
    float depthM = 0;        // supported water on the bed, m (0 when dry); in a cut column too: surfM - bedM, over its open part only
    float velX = 0, velY = 0; // depth mean of the supported water, m/s
    float lidM = INFINITY;    // (#2089) the underside of the first rock over the open run on the bed; INFINITY: open sky
    // (#6561) over a 3D box, a column that is no cellar and has open cells over that rock: where they begin, and the top of
    // the supported water under the rock (NaN: none). Under roofTopM that is the water; surfM may be what stands on the roof
    float roofTopM = INFINITY, lowSurfM = NAN;
    int16_t box = -1;        // index in Snapshot::box of the 3D box over this column; -1 = 2D
};

enum CellFlag : uint8_t { kCellSolid = 1, kCellSupported = 2 }; // neither: open; with fill > 0 it is falling

struct Cell {
    float fillM = 0;                    // water depth over the cell's footprint, m (full: cellM - shareM; more under pressure)
    float shareM = 0;                   // solid layer at the cell's bottom (true bed), m; its water lies on top of it
    float velX = 0, velY = 0, velZ = 0; // m/s
    uint8_t flags = 0;                  // CellFlag
};

// (#6092) A 2D column that placed parts cross: under topM only its open part holds water, seen from above in 16 x 16 samples (row y,
// bit x). The rest is the parts, or the far side of a wall, where the column's water is not.
struct CutColumn {
    uint16_t i = 0, j = 0;
    float topM = 0;                      // the parts' top; over it the column is whole
    std::array<uint16_t, 16> open{};
    // Is the column's water, its surface at surfM, at (x, y) of the column, 0 to 1? The parts' edge is known to a sample
    bool wet(float x, float y, float surfM) const {
        if (surfM > topM) return true;
        const int a = std::clamp((int)(x * 16), 0, 15), b = std::clamp((int)(y * 16), 0, 15);
        uint32_t rows = 0;
        for (int k = std::max(0, b - 1); k <= std::min(15, b + 1); ++k) rows |= open[(size_t)k];
        return ((rows << 1) >> a & 7) != 0;
    }
};

// One 3D box: columns [x0, x0 + nx) x [y0, y0 + ny) of the domain, nz cells from the floor of the box up.
struct Box3 {
    int x0 = 0, y0 = 0, nx = 0, ny = 0, nz = 0;
    std::vector<Cell> cells; // nx * ny * nz, index (k * ny + j - y0) * nx + i - x0
    const Cell& at(int i, int j, int k) const { return cells[((size_t)k * ny + (j - y0)) * nx + (i - x0)]; }
};

// Falling water of one column, one entry per unbroken stretch.
struct Air {
    uint16_t i = 0, j = 0;
    float topM = 0, bottomM = 0;
    float waterM = 0;    // water volume in the stretch over the column's footprint, m (times cellM^2 = m^3)
    float speedDown = 0; // at the bottom, m/s, positive downward
};

// The face of the lip column the water leaves by.
enum Face : uint8_t { kWest, kEast, kSouth, kNorth };

enum DropFlag : uint8_t {
    kDropFrom3D = 1,        // from a 3D box: the foot values come from simulated falling water
    kDropOnWater = 2,       // lands on water (else on rock or the bed)
    kDropFootEstimated = 4, // the foot values are computed from the heights (2D has no falling state)
};

// One column face with water going over a step: the particle feed. The id (i, j, face) is stable from tick to tick.
struct Drop {
    uint16_t i = 0, j = 0; // the lip (upstream) column
    uint8_t face = kWest;  // Face
    uint8_t flags = 0;     // DropFlag
    // lip
    // (#6092) At a column that placed parts cross the lip is the face's sill, the parts' top where they shut it. lipBedM + lipDepthM
    // is the lip column's surface everywhere.
    float lipBedM = 0;     // the solver's bed under the lip water
    float lipDepthM = 0;   // depth over it, m
    float widthM = 0;      // open width of the face, m: cellM but at a gap between parts
    float offsetM = 0;     // from the face's middle to the open part's, m, positive toward +i or +j along the face
    float q = 0;           // flow through the face, m^2/s (times widthM = m^3/s); the last substep's, not smoothed
    float lipSpeed = 0;    // across the lip, m/s
    // foot
    uint16_t li = 0, lj = 0; // landing column (the column beyond the face: S0 has no arc)
    float landM = 0;         // height it lands at: the water surface there, or the bed
    float footSpeed = 0;     // at impact, m/s (downward and sideways together)
};

// (#6427) A cellar column: rock under a roof, with water apart from the column's own (Column is what stands on the roof).
struct CellarColumn {
    uint16_t i = 0, j = 0;
    float bedM = 0;           // the cellar's floor
    float surfM = NAN;        // top of its supported water; NaN = dry
    float depthM = 0;         // that water, m (0 when dry)
    float velX = 0, velY = 0; // its depth mean, m/s
    float roofM = NAN;        // the roof's drawn top (s0surface::RoofTops); NaN = the column's bedM
};

struct Snapshot {
    int64_t tick = 0;
    int nx = 0, ny = 0, nz = 0; // box bounds: columns east and north, cells up
    float cellM = 1;            // column and cell edge, m
    std::vector<Column> col;    // nx * ny, index j * nx + i
    std::vector<CutColumn> cut; // (#6092) by j, then i
    std::vector<CellarColumn> cellar; // (#6427) every cellar column, dry ones too, by j, then i
    std::vector<Box3> box;
    std::vector<Air> air;       // by j, then i
    std::vector<Drop> drop;     // by j, then i, then face
    std::vector<Drop> trickle;  // (#6033) the lips under drop's flow limit, never one of drop's; same order and fields
    const Column& at(int i, int j) const { return col[(size_t)j * nx + i]; }
    // (#6647) A body's band [zLo, zHi] in a box column: the mean of the supported cells whose water it overlaps,
    // weighted by the overlap length alone (the overlap already ends at the water's surface in the cell, so the fill
    // is not counted again), so the mean moves with the band, not in cell steps. False without a box, without cells
    // in the snapshot, or without supported water in the band: the column mean stands.
    bool BodyBandVelocity(int i, int j, float zLo, float zHi, float& vx, float& vy) const;
    const CutColumn* cutAt(int i, int j) const { // null: a whole column
        const auto it = std::lower_bound(cut.begin(), cut.end(), std::pair<int, int>{ j, i },
                                         [](const CutColumn& c, const std::pair<int, int>& at) { return c.j != at.first ? c.j < at.first : c.i < at.second; });
        return it != cut.end() && it->i == i && it->j == j ? &*it : nullptr;
    }
};

// (#6008) The river's section at a point: what flows through it and how high the water stands on either side.
struct Section {
    bool s0 = false;          // the point is in the box: S0 answers (over a dry column: no discharge)
    float dischargeM3s = 0;   // through the section, positive along the direction asked for
    float upSurfM = 0;        // the surface backM upstream and downstream (by the way the water goes), m on the snapshot's
    float downSurfM = 0;      // heights; both 0 where one of the two is dry or outside
    float dropM() const { return upSurfM > downSurfM ? upSurfM - downSurfM : 0.0f; }
};
constexpr int kMaxHalfM = 64; // the section is walked at most this far to each side, a metre a step: from one bank of the widest
                              // rivers (57 m drawn) to the other

// At (x, y) of the box, (dx, dy) the direction (any length over 0). The section is the unbroken water square to it. The up and down
// surfaces are linear in between the columns' middles where the two columns are wet.
Section SectionAt(const Snapshot& s, float x, float y, float dx, float dy, float backM);

// A hand-made snapshot (not a simulation): 128 x 128 x 32 as at the #5655 test spot, the river flowing west. A river
// 13 columns wide (rows 58..70) at 3.3 m^3/s, its bed at 19 m, goes over a lip at the west face of column 80 into a
// lake 10 m deep (level 12.8 m), and leaves the lake westward to the edge of the box. One 3D box of 32 x 32 columns
// holds the fall. The same snapshot for every tick but the tick number.
Snapshot BuildMockSnapshot(int64_t tick = 0);

} // namespace s0snap

#endif
