#ifndef SWEDBG_H
#define SWEDBG_H

// (#4339) rendered debug view of the S0 prototype (swe.h, swe3d.h). The 2D half: one water-material quad per wet column
// and the bed under it. The 3D half: the box's water cells (supported water from its floor, falling water from its
// roof, coloured by speed), its rock as wire cubes, and the seam overlay: one face per port, green while water enters
// the box, orange while it leaves, faint grey wires when idle. Never writes the grid or the box.

#include <cstdint>
#include <vector>
#include <raylib.h>

namespace swe { class Grid; class Cells; }
class Scene;

namespace swedbg {

bool Active(); // EnvFlag("RAYLIBGAME_SWE_DEBUG") (src/engine/envflag.h:7)

struct SurfaceQuads { std::vector<float> pos, nrm, uv; std::vector<unsigned char> col; std::vector<uint16_t> idx; int wet = 0; };

// An axis-aligned box in grid-local metres (x, y across the grid, z up on the 2D height datum).
struct Box { float x0, y0, z0, x1, y1, z1; Color col; };
struct CellView {
    std::vector<Box> water;   // one per open 3D cell holding water
    std::vector<Box> rock;    // one per solid 3D cell (drawn as wires)
    std::vector<Box> bed;     // one per 2D column outside the box: a column from the lowest bed - 0.5 m to its bed
    std::vector<Box> seam;    // one per port (the seam overlay), a 5 cm slab on its face
    int wetCells = 0, portsIn = 0, portsOut = 0;
};

void BuildSurfaceQuads(const swe::Grid& g, SurfaceQuads* out);
// cells may be null (2D only); the box sits over 2D columns (ox + i, oy + j); seam: build the port faces too
void BuildCellView(const swe::Grid& g, const swe::Cells* cells, int ox, int oy, bool seam, CellView* out);
void Load(const swe::Grid* grid); // read-only handle for Step/Draw3D; nullptr clears (the box too)
void Load3D(const swe::Cells* cells, int ox, int oy); // the 3D box joined to the loaded grid; nullptr clears
void Step(int64_t dtUs); // per frame: rebuild quads and boxes from the loaded grid and box; never steps them
// grid-local -> planet-local placement (the scenario's body frame): local x, y across the grid, z along up; out may be
// null. Draw3D maps it to render space through the planet (Planetoid::localModel).
void Place(Vector3 origin, Vector3 up, Matrix* out);
int WetCount();  // 2D quads the last Step built
int CellCount(); // 3D water boxes the last Step built
const CellView& View(); // what the last Step built
void SetSeamOverlay(bool on);
void Draw3D(Scene& world); // no-op unless Active() and something is loaded and placed

} // namespace swedbg

#endif // SWEDBG_H
