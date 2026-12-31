#ifndef STACK_MOVED_REACH_H
#define STACK_MOVED_REACH_H

// (#2516) One reach of river=1 (moving_river.h), worked beforehand over a box that holds its whole ground, for the layers from fine10 on.
// fine10 puts out these nodes in place of its own. weather5 cuts the river's bed along the river that moved, and on the rest of the
// ground the pass worked only at its side streams: the 25 m `area` still runs down the old line, and its trench beside the new river
// left dry pits under the river's level (board 14135). Empty (always, but in an export with a moving river): nothing changes.
#include <vector>
#include "layer.h"

namespace stack {

struct MovedReach {
    int64_t i0 = 0, j0 = 0; int w = 0, h = 0;                   // the box, 10 m nodes
    std::vector<int32_t> height, sed, flow, water, level;       // water: mm to the water's edge; level: of the river's water, INT32_MIN: none
    std::vector<int32_t> stream;                                // level of the other water in the box: drawn channels and side rivers; INT32_MIN: none
    std::vector<int64_t> lineX, lineY; std::vector<int32_t> lineZ; // the river's line, m and mm: the level at the nearest point of it (CountUpright)
    std::vector<uint8_t> worn;                                  // 1 where the corner rule wore the node down (fine_erosion.h)
    std::vector<int64_t> cornerC, cornerR;                      // of a worn node: the 10 m node coords of the step's c and r, -1 where not worn
    int64_t find(int64_t i, int64_t j) const { return i < i0 || j < j0 || i >= i0 + w || j >= j0 + h ? -1 : (j - j0) * w + i - i0; }

    // The same box on 5 m nodes, for weather5 (CutReachBed, fine_erosion.h).
    enum : uint8_t { kElsewhere = 0, kGround = 1, kStream = 2, kRiver = 3 }; // not the pass's ground; its ground; at a side stream's bed; the river's water
    std::vector<uint8_t> kind;
    std::vector<int32_t> cut;                                   // mm the river's bed goes down here (kRiver)
    std::vector<int32_t> near;                                  // the level the cut keeps the ground over: the river's within kBeside of its water, a side stream's
                                                                // on the dry nodes within 20 m; INT32_MIN: neither
    static constexpr int kBeside = 300;                         // dm
    int64_t find5(int64_t i, int64_t j) const { return kind.empty() || i < 2 * i0 || j < 2 * j0 || i >= 2 * (i0 + w) || j >= 2 * (j0 + h) ? -1 : (j - 2 * j0) * 2 * w + i - 2 * i0; }
};
inline MovedReach& Moved() { static MovedReach m; return m; }

// weather5's river bed, mm: by the flow (area, 1000 m2), at most `most`; with pools and shallows.
inline int64_t BedDepth(int64_t area, int64_t most) { return std::min<int64_t>(most, (int64_t)Isqrt((uint64_t)std::max<int64_t>(0, area)) * 20); }
inline int64_t PooledBed(int64_t area, int64_t most, int64_t x, int64_t y, uint64_t seed) {
    const int64_t depth = BedDepth(area, most);
    return depth + (int64_t)TurnedNoise(x, y, 60, seed + 81, 2) * depth / 3 / 32768;
}

} // namespace stack

#endif // STACK_MOVED_REACH_H
