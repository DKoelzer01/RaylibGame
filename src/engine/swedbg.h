#ifndef SWEDBG_H
#define SWEDBG_H

// (#4339) rendered debug view of the S0 prototype (swe.h): one water-material quad per wet column; slice 1 = the 2D surface half; 3D cells and the seam overlay (branch swe-s0-3d) are stub hooks; never writes the grid.

#include <cstdint>
#include <vector>
#include <raylib.h>

namespace swe { class Grid; }
class Scene;

namespace swedbg {

bool Active(); // EnvFlag("RAYLIBGAME_SWE_DEBUG") (src/engine/envflag.h:7)

struct SurfaceQuads { std::vector<float> pos, nrm, uv; std::vector<unsigned char> col; std::vector<uint16_t> idx; int wet = 0; };

void BuildSurfaceQuads(const swe::Grid& g, SurfaceQuads* out);
void Load(const swe::Grid* grid); // read-only handle for Step/Draw3D; nullptr clears
void Step(int64_t dtUs); // per frame: rebuild quads from the loaded grid; never steps the grid
void Place(Vector3 origin, Vector3 up, Matrix* out); // grid-local -> world placement for Draw3D; out may be null
int WetCount(); // quads the last Step built
void SetSeamOverlay(bool on); // stub hook (#4339 slice 2): stores the flag, draws nothing
void Draw3D(Scene& world); // stub here (empty body); a later chunk of this batch fills it

} // namespace swedbg

#endif // SWEDBG_H
