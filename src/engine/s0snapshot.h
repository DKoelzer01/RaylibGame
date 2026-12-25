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

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace s0snap {

constexpr float kTickS = 0.025f; // one S0 tick, seconds; drawing blends the last two snapshots

struct Column {
    float bedM = 0;          // the solver's bed
    float surfM = NAN;       // top of the supported water; NaN = dry. Over a 3D box a column may hold water in several
                             // layers (caves, overhangs) that one surfM and depthM cannot describe: read the cells
    float depthM = 0;        // supported water on the bed, m (0 when dry)
    float velX = 0, velY = 0; // depth mean of the supported water, m/s
    int16_t box = -1;        // index in Snapshot::box of the 3D box over this column; -1 = 2D
};

enum CellFlag : uint8_t { kCellSolid = 1, kCellSupported = 2 }; // neither: open; with fill > 0 it is falling

struct Cell {
    float fillM = 0;                    // water depth over the cell's footprint, m (full: cellM - shareM; more under pressure)
    float shareM = 0;                   // solid layer at the cell's bottom (true bed), m; its water lies on top of it
    float velX = 0, velY = 0, velZ = 0; // m/s
    uint8_t flags = 0;                  // CellFlag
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
    float lipBedM = 0;     // the solver's bed under the lip water
    float lipDepthM = 0;   // depth in the lip column, m
    float q = 0;           // flow through the face, m^2/s (times cellM = m^3/s); the last substep's, not smoothed
    float lipSpeed = 0;    // across the lip, m/s
    // foot
    uint16_t li = 0, lj = 0; // landing column (the column beyond the face: S0 has no arc)
    float landM = 0;         // height it lands at: the water surface there, or the bed
    float footSpeed = 0;     // at impact, m/s (downward and sideways together)
};

struct Snapshot {
    int64_t tick = 0;
    int nx = 0, ny = 0, nz = 0; // box bounds: columns east and north, cells up
    float cellM = 1;            // column and cell edge, m
    std::vector<Column> col;    // nx * ny, index j * nx + i
    std::vector<Box3> box;
    std::vector<Air> air;       // by j, then i
    std::vector<Drop> drop;     // by j, then i, then face
    std::vector<Drop> trickle;  // (#6033) the lips under drop's flow limit, never one of drop's; same order and fields
    const Column& at(int i, int j) const { return col[(size_t)j * nx + i]; }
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
