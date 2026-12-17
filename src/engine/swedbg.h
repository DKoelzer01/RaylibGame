#ifndef SWEDBG_H
#define SWEDBG_H

// (#4339) rendered debug view of the S0 prototype (swe.h, swe3d.h). The 2D half: one water-material quad per wet column
// and the bed under it. The 3D half: the box's water cells (supported water from its floor, falling water over its
// whole cell with alpha by fill, coloured by speed; or by level deviation, ViewOpts), its rock as wire cubes, and the seam overlay: one face per port, green while water enters
// the box, orange while it leaves, faint grey wires when idle. Never writes the grid or the box.

#include <cstdint>
#include <vector>
#include <raylib.h>

namespace swe { class Grid; class Cells; }
namespace Ipbf { class Solver; }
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
    std::vector<Box> dev2d;   // deviation mode: one per wet 2D column outside the box, bed to surface, coloured by DevCol
    std::vector<Box> particles; // (pass e, #4210) IPBF particles (LoadParticles): a 0.2 m cube each
    int wetCells = 0, portsIn = 0, portsOut = 0;
};

// (#4176 pass c) How the cells are drawn.
// fallingSheet: a falling (unsupported) cell fills its whole cell height with alpha scaled by its fill fraction, so a
//   continuous jet reads as one sheet (off: the old roof-hung slab fill * dx high, at least 2 mm: a ladder of stripes).
//   The speed tint stays either way.
// deviation: every wet 2D column (bed to surface) and every supported cell of a box column is coloured by its level's
//   deviation from the running time mean (LevelMeans): blue low, red high, saturated at devScaleM (exaggerated: a few
//   mm shows), near white on the mean. The 2D water shader quads are not drawn then. Falling cells keep the speed tint.
struct ViewOpts {
    bool seam = true;
    bool fallingSheet = true;
    bool deviation = false;
    float devScaleM = 0.02f; // |deviation| that saturates the colour, m
    float devTauS = 30.0f;   // the running mean's time constant, s (exponential; the slosh of interest is ~4 s)
};
// Running time means of the levels, m: the 2D surface per column (nx * ny), the box per column (cell nx * ny: the top
// of its highest supported water). NaN until a column is first wet.
struct LevelMeans { std::vector<double> col2d, col3d; double seconds = 0; };
// The level a box column (i, j) shows: the top of its highest supported wet cell, m; NaN when it holds none.
double BoxColumnLevelM(const swe::Cells& c, int i, int j);
// Folds the current levels into the means over dtUs (the first call takes them as they are).
void TrackLevels(const swe::Grid& g, const swe::Cells* c, int64_t dtUs, float tauS, LevelMeans* m);
Color DevCol(double devM, double scaleM); // blue (-scale) .. near white (0) .. red (+scale)

void BuildSurfaceQuads(const swe::Grid& g, SurfaceQuads* out);
// cells may be null (2D only); the box sits over 2D columns (ox + i, oy + j); seam: build the port faces too
void BuildCellView(const swe::Grid& g, const swe::Cells* cells, int ox, int oy, bool seam, CellView* out);
// means: needed for opts.deviation (null: the deviation colouring is skipped)
void BuildCellView(const swe::Grid& g, const swe::Cells* cells, int ox, int oy, const ViewOpts& opts,
                   const LevelMeans* means, CellView* out);
void Load(const swe::Grid* grid); // read-only handle for Step/Draw3D; nullptr clears (the box too)
void Load3D(const swe::Cells* cells, int ox, int oy); // the 3D box joined to the loaded grid; nullptr clears
// per frame: rebuild quads and boxes from the loaded grid and box; never steps them. dtUs: the sim time since the last
// Step or Track, folded into the level means while the deviation mode is on.
void Step(int64_t dtUs);
void Track(int64_t dtUs); // the means alone (cheap; a scenario fast-forwarding calls it per tick); no-op unless deviation
// grid-local -> planet-local placement (the scenario's body frame): local x, y across the grid, z along up; out may be
// null. Draw3D maps it to render space through the planet (Planetoid::localModel).
void Place(Vector3 origin, Vector3 up, Matrix* out);
// (pass e, #4210) IPBF particles drawn in a box's place: particle metres from the corner of 2D column (ox, oy), z from
// floorZ m on the 2D height datum; a 0.2 m cube each, blue at rest to white at 12 m/s. nullptr clears. Drawn with the
// grid (Load) and, usually, no 3D box (Load3D(nullptr)) for a side-by-side with the S0 cells' view of the same scene.
void LoadParticles(const Ipbf::Solver* s, int ox, int oy, float floorZ);
void BuildParticleBoxes(const Ipbf::Solver& s, int ox, int oy, float dx, float floorZ, std::vector<Box>* out);
int WetCount();  // 2D quads the last Step built
int CellCount(); // 3D water boxes the last Step built
const CellView& View(); // what the last Step built
void SetSeamOverlay(bool on);
void SetFallingSheet(bool on); // default on
void SetDeviation(bool on, float scaleM = 0.02f, float tauS = 30.0f); // turning it on restarts the means
void Draw3D(Scene& world); // no-op unless Active() and something is loaded and placed
int DrawCount(); // Draw3D calls that drew (a scenario steps its sim once per rendered frame by it)

} // namespace swedbg

#endif // SWEDBG_H
