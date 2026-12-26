#ifndef STACK_STACKS_H
#define STACK_STACKS_H

// (#2516 new stack) The layer lists the tool can run. A list is the whole definition of a stack: switch off, swap, reorder.
#include <cstdlib>
#include "layers_demo.h"
#include "layers_plates.h"
#include "layers_rivers.h"
#include "layers_slopes.h"

namespace stack {

// Layer 1 from plates (plates400) instead of rock400: stacksim --plates, or RAYLIBGAME_STACK_PLATES=1.
inline bool& UsePlates() { static bool on = [] { const char* v = getenv("RAYLIBGAME_STACK_PLATES"); return v && v[0] == '1'; }(); return on; }

// Stage A, the whole world: layers 1 and 2.
inline std::vector<Layer> SkeletonStack() { return { UsePlates() ? PlatesLayer() : RockClimateLayer(),RiversLayer("rivers200", 200, 12, 500, 100, 1) }; }

// The skeleton with layer 4 down to 100 or 50 m also built for the whole world.
inline std::vector<Layer> WideStack(int cell) {
    std::vector<Layer> l = SkeletonStack();
    l.push_back(RiversLayer("rivers100", 100, 4, 250, 30, 1));
    if (cell <= 50) l.push_back(RiversLayer("rivers50", 50, 3, 150, 20, 1));
    return l;
}

// S2: layers 1, 2, 4, 6 end to end.
inline std::vector<Layer> ThinStack() {
    std::vector<Layer> l = SkeletonStack();
    l.push_back(RiversLayer("rivers100", 100, 4, 250, 30, 1));
    l.push_back(RiversLayer("rivers50", 50, 3, 150, 20, 1));
    l.push_back(RiversLayer("rivers25", 25, 2, 100, 10, 2));
    l.push_back(SlopesLayer());
    return l;
}

// Board 11353: the best start relief measured (not the default: the ruler's mark is not met): the 400 m relief read at
// places warped by up to 400 m, and a cubic B-spline into the 200 m layer.
inline void BestStart(std::vector<Layer>& list) {
    for (Layer& l : list) {
        if (l.name == "rock400") l.settings[0].value = 400;
    }
}

} // namespace stack

#endif // STACK_STACKS_H
