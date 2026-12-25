#ifndef STACK_STACKS_H
#define STACK_STACKS_H

// (#2516 new stack) The layer lists the tool can run. A list is the whole definition of a stack: switch off, swap, reorder.
#include "layers_demo.h"
#include "layers_rivers.h"
#include "layers_slopes.h"

namespace stack {

// Stage A, the whole world: layers 1 and 2.
inline std::vector<Layer> SkeletonStack() { return { RockClimateLayer(), RiversLayer("rivers200", 200, 12, 500, 100, 1) }; }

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

} // namespace stack

#endif // STACK_STACKS_H
