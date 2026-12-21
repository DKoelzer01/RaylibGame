#ifndef SWE_SCENES_H
#define SWE_SCENES_H

// (#4176, #4339) The S0 seam scenes E-H (swe_scenes.cpp) as plain set-ups: a 2D grid and a 3D box joined by Coupled.
// The unit tests (SweScenes.*) run and gate them; the game's debug view (swedbg.h, scenarios water/swe-debug-e..h)
// steps and draws the same set-ups.

#include "swe3d.h"
#include "swe_tier.h"

#include <cstdint>
#include <memory>
#include <string>

namespace swe {

struct SceneRig {
    std::string name;
    Grid g;
    Cells c;
    Coupled s;
    int ox, oy;     // box cell (i, j, *) sits over 2D column (ox + i, oy + j)
    double seconds; // the unit test's run length, s (sim time)
    SceneRig(const char* n, const Config& c2, const Config3& c3, int ox_, int oy_, double secs)
        : name(n), g(c2), c(c3), s(g, c, ox_, oy_), ox(ox_), oy(oy_), seconds(secs) {}
};

// 'E' waterfall into a pool, 'F' river into a cave, 'G' two-storey flood, 'H' U-bend; nullptr for any other letter.
std::unique_ptr<SceneRig> MakeScene(char id);
// The scene's events before tick t (25 ms ticks from 0), as its unit test runs them (G stops its flood at 200 s).
void SceneEvents(SceneRig& sc, char id, int tick);

// (#4176 l) The same scenes with the 3D box placed by the tier mask (swe_tier.h Hybrid) instead of by hand: the rock as
// voxels over the whole domain (the hand-placed box's rock where it was), the box the bounding rectangle of the D3
// tiles. 8 x 8 tiles (G: 4 x 4): the scenes are 40-70 m wide, and at 16 the halo makes all of them 3D. 'E', 'G', 'H'; nullptr
// for any other letter (F's chamber lies under the river bed, where a 2D column cannot see it: layered 2D or slice B).
std::unique_ptr<Hybrid> MakeAutoScene(char id);
void AutoSceneEvents(Hybrid& h, char id, int tick);

} // namespace swe

#endif
