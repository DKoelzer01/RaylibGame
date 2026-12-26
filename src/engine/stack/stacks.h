#ifndef STACK_STACKS_H
#define STACK_STACKS_H

// (#2516 new stack) The layer lists the tool can run. A list is the whole definition of a stack: switch off, swap, reorder.
#include <cstdlib>
#include <string>
#include "layers_demo.h"
#include "layers_mesh.h"
#include "layers_plates.h"
#include "layers_rivers.h"
#include "layers_slopes.h"

namespace stack {

// Layer 1 is plates400. rock400 stays as the reference: stacksim --rock400, or RAYLIBGAME_STACK_PLATES=0.
inline bool& UsePlates() { static bool on = [] { const char* v = getenv("RAYLIBGAME_STACK_PLATES"); return !(v && v[0] == '0'); }(); return on; }
inline std::string BaseLayer() { return UsePlates() ? "plates400" : "rock400"; }

// The irregular mesh for the coarse river solves (board 11626): 0 off, 1 layer 2 (200 m), 2 also the 100 m rivers, 3 also the 50 m ones.
// stacksim --mesh N, or RAYLIBGAME_STACK_MESH=N. Its grid is finer than its points: MeshOut().
inline int& UseMesh() { static int n = [] { const char* v = getenv("RAYLIBGAME_STACK_MESH"); return v ? atoi(v) : 0; }(); return n; }
inline int& MeshOut() { static int c = 100; return c; }
inline Layer CoarseRivers() { return UseMesh() ? MeshLayer("rivers200", MeshOut(), 200, 12, 500, 100, 1) : RiversLayer("rivers200", 200, 12, 500, 100, 1); }
inline Layer Rivers100() { return UseMesh() > 1 ? MeshLayer("rivers100", 50, 100, 4, 250, 30, 1) : RiversLayer("rivers100", 100, 4, 250, 30, 1); }

inline Layer Rivers50() { return UseMesh() > 2 ? MeshLayer("rivers50", 25, 50, 3, 150, 20, 1) : RiversLayer("rivers50", 50, 3, 150, 20, 1); }

// Stage A, the whole world: layers 1 and 2.
inline std::vector<Layer> SkeletonStack() { return { UsePlates() ? PlatesLayer() : RockClimateLayer(),CoarseRivers() }; }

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
    l.push_back(Rivers100());
    l.push_back(Rivers50());
    l.push_back(RiversLayer("rivers25", 25, 2, 100, 10, 2));
    l.push_back(SlopesLayer());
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
