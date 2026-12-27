#ifndef STACK_RIVER_WIDTH_H
#define STACK_RIVER_WIDTH_H

// (#2516 new stack, board 12613) How wide and deep a river runs: one rule for course10 and the moving river.
//
// Width: Finnegan, Roe, Montgomery and Hallet 2005, "Controls on the channel width of rivers", Geology 33(3), 229-232,
// doi 10.1130/G21171.1: from Manning's flow law and a channel that keeps its shape, width ~ flow^(3/8) * fall^(-3/16). Narrow
// where the river runs steeply (so also where hard rock made it steep: the rock comes in through the fall and in no other way),
// wide where it runs flat. Written anew in integers. Flow: 1 m3/s from every km2 (rain-weighted), a bankfull flood.
// The constant, 25 m at 45 km2 and 6 permille, is the middle one of five real places (USGS 3DEP; West Virginia, Ohio, Arkansas,
// Pennsylvania, Oregon; streams of 20 to 90 km2), from the flat beside and under the river less 5 m: 23, 25, 25, 39 and 51 m. The powers
// are the source's; those places do not show them clearly, as that flat is often floodplain and not channel.
//
// Depth: what Manning's law (n 0.035) needs to carry that flow at this fall in the width the channel HAS, so every cross
// section carries the same flow, also where the width lags or is held up. A parabola: its middle is 3/2 of the mean depth.
#include <algorithm>
#include <cstdlib>
#include "layer.h"

namespace stack {

// 1 (default): this rule. 0: the old one (half a width = the root of the area, whatever the fall). stacksim --width, RAYLIBGAME_STACK_WIDTH.
inline int& RiverWidth() { static int v = [] { const char* e = getenv("RAYLIBGAME_STACK_WIDTH"); return e ? atoi(e) : 1; }(); return v; }

struct RiverShape {
    static constexpr int64_t kLeastHalf = 70;   // dm: narrower, and the 10 m ground breaks the channel up
    static constexpr int64_t kLeastDepth = 300; // mm: where the grid holds a brook at 14 m its flow alone would be a film
    // half the width (dm) this flow and fall ask for; area: 1000 m2, rain-weighted; fall: mm per km
    static int64_t Asks(int64_t area, int64_t fall) {
        auto root = [](int64_t v) { return (int64_t)Isqrt((uint64_t)v << 16); }; // of 1/65536
        const int64_t a4 = root(root(std::clamp<int64_t>(area, 1, 100000000) << 16)), a8 = root(a4);
        const int64_t s8 = root(root(root(std::clamp<int64_t>(fall, 300, 50000) << 16))), s16 = root(s8);
        return std::max<int64_t>(1, (a4 * a8 >> 16) * 11766 / (s8 * s16 >> 16) >> 10);
    }
    static int64_t Half(int64_t asks) { return std::max(kLeastHalf, asks); }
    // mm in the middle of a channel of this half width, for the flow and fall that ask for `asks`
    static int64_t Depth(int64_t half, int64_t asks) {
        const int64_t r = std::clamp<int64_t>(asks * 1024 / std::max<int64_t>(1, half), 16, 4096), r3 = r * r * r << 20;
        int64_t lo = 0, hi = 4096; // r^(3/5) of 1024
        while (lo + 1 < hi) { const int64_t m = (lo + hi) / 2; (m * m * m * m * m <= r3 ? lo : hi) = m; }
        return std::max(kLeastDepth, asks * 1060 * lo / (100 * 1024));
    }
    static int64_t OldHalf(int64_t area) { return std::max<int64_t>(70, (int64_t)Isqrt((uint64_t)area)); }
    static int64_t OldDepth(int64_t half) { return 600 + half * 10; }
};

} // namespace stack

#endif // STACK_RIVER_WIDTH_H
