#ifndef STACK_STACKS_H
#define STACK_STACKS_H

// (#2516 new stack) The layer lists the tool can run. A list is the whole definition of a stack: switch off, swap, reorder.
#include <cstdlib>
#include <string>
#include "fine_erosion.h"
#include "layers_basins.h"
#include "layers_demo.h"
#include "layers_extra.h"
#include "layers_mesh.h"
#include "layers_plates.h"
#include "layers_rivers.h"
#include "layers_slopes.h"

namespace stack {

inline bool UseBasins() { static bool on = [] { const char* v = getenv("RAYLIBGAME_STACK_BASINS_LAYER"); return v && v[0] != '0'; }(); return on; }

// Layer 1 is plates400. rock400 stays as the reference: stacksim --rock400, or RAYLIBGAME_STACK_PLATES=0.
inline bool& UsePlates() { static bool on = [] { const char* v = getenv("RAYLIBGAME_STACK_PLATES"); return !(v && v[0] == '0'); }(); return on; }
inline std::string BaseLayer() { return UsePlates() ? "plates400" : "rock400"; }

// The coarse river layers, on the irregular mesh by UseMesh() (layers_mesh.h).
// The last value of the three finer ones is `drop` (there): without it a fall's cut left nodes up to 62 m under their points.
inline Layer CoarseRivers() { return UseMesh() ? MeshLayer("rivers200", MeshOut(), 200, 12, 500, 100, 1) : RiversLayer("rivers200", 200, 12, 500, 100, 1); }
inline Layer Rivers100() { return UseMesh() > 1 ? MeshLayer("rivers100", 50, 100, 4, 250, 30, 1, 10, 0, 1, 20) : RiversLayer("rivers100", 100, 4, 250, 30, 1); }

// 6 steps: with 3 the ground kept the round divides it got from the 100 m run (board 12508). No run from 200 to 25 m has any creep; what
// sharpens a divide there is the cut on both its sides. 9 steps: crests as real ones over 50 m, but 46 dry hollows over 1 m on seed 7, not 18.
inline Layer Rivers50() { return UseMesh() > 2 ? MeshLayer("rivers50", 25, 50, 6, 150, 20, 1, 1, 0, 1, 20) : RiversLayer("rivers50", 50, 3, 150, 20, 1); }

inline Layer Rivers25() { return UseMesh() > 3 ? MeshLayer("rivers25", 25, 25, 2, 100, 10, 2, 1, 1, 1, 20) : RiversLayer("rivers25", 25, 2, 100, 10, 2); }

// Stage A, the whole world: layers 1 and 2.
inline std::vector<Layer> SkeletonStack() {
    std::vector<Layer> l = { UsePlates() ? PlatesLayer() : RockClimateLayer(), CoarseRivers() };
    if (ExtraOn().ice) l.push_back(IceLayer(l.back().cell));
    return l;
}

// The skeleton with layer 4 down to 100 or 50 m also built for the whole world.
inline std::vector<Layer> WideStack(int cell) {
    std::vector<Layer> l = SkeletonStack();
    l.push_back(Rivers100());
    if (cell <= 50) l.push_back(RiversLayer("rivers50", 50, 3, 150, 20, 1));
    return l;
}

// S2: layers 1, 2, 4, 6 end to end.
inline std::vector<Layer> ThinStack() {
    std::vector<Layer> l = SkeletonStack();
    if (UseBasins()) l.push_back(BasinsLayer());
    else {
        l.push_back(Rivers100()); if (UseMesh() > 1) l.back().smooth = 5;
        l.push_back(Rivers50()); if (UseMesh() > 2) l.back().smooth = 5;
        l.push_back(Rivers25()); l.back().smooth = 5; // the crests are lost at this hand-down with a B-spline
    }
    if (ExtraOn().under) l.push_back(UnderLayer());
    l.push_back(SlopesLayer());
    if (ExtraOn().course) l.push_back(CourseLayer());
    if (ExtraOn().erode && ExtraOn().course) { l.push_back(FineLayer()); if (ExtraOn().weather) l.push_back(WeatherLayer()); if (ExtraOn().rock3d) l.push_back(Rock3dLayer()); if (ExtraOn().detail) l.push_back(DetailMaskLayer()); if (ExtraOn().surf) l.push_back(SurfLayer(true, true, ExtraOn().rock3d, false)); return l; }
    // the drawn draws, benches and ledges (--drawn)
    if (ExtraOn().valley) l.push_back(ValleyLayer("gully10", 10, ExtraOn().course));
    if (ExtraOn().weather) l.push_back(WeatherLayer());
    if (ExtraOn().fine) l.push_back(ValleyLayer("gully2", 2, ExtraOn().course));
    if (ExtraOn().fine) l.push_back(LedgeLayer());
    if (ExtraOn().creek) l.push_back(CreekLayer(ExtraOn().fine ? 2 : 5));
    if (ExtraOn().rock3d) l.push_back(Rock3dLayer());
    if (ExtraOn().detail) l.push_back(DetailMaskLayer());
    if (ExtraOn().surf) l.push_back(SurfLayer(ExtraOn().course, false, ExtraOn().rock3d, ExtraOn().creek));
    return l;
}

// Board 11353: the best start relief measured (not the default: the ruler's mark is not met): the 400 m relief read at
// places warped by up to 400 m, and a cubic B-spline into the 200 m layer. rock400 only: the "warp" of plates400 is another
// thing (how much the plate borders bend), so this changes nothing there.
inline void BestStart(std::vector<Layer>& list) {
    for (Layer& l : list) {
        if (l.name == "rock400") l.settings[0].value = 400;
    }
}

} // namespace stack

#endif // STACK_STACKS_H
