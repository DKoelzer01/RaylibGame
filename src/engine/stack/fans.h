// (#2516 new stack) Side streams lay down load on old valley floor (proposal C, notes 2026-12-27-side-deposit-limit.md).
#pragma once
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include "layers_rivers.h"

namespace stack {

// One step's deposit, upstream first, after the cut. `order`: the flood's, downstream first. r1, r2, part: where a node drains
// (part: r1's share of 1024). power: the cut's f, 1/65536; 0 under water. flux: what each node's own cut took, mm over one node;
// on return what passed it. A node `floor(c)` accepts keeps what the stream cannot carry (Silt's rule, carry as RiverGrid::capRef
// counts it) and so never rises over the lowest bed or water that drains into it. Every other node passes its load on.
template <class Floor>
inline void LayFans(size_t n, const int32_t* order, const int32_t* r1, const int32_t* r2, const int32_t* part, const int64_t* area, const int32_t* power,
                    const int32_t* fill, int capRef, int64_t cellArea, int64_t* flux, int32_t* feeds, int32_t* z, int32_t* loose, int32_t* top, Floor&& floor) {
    for (size_t i = 0; i < n; ++i) feeds[order[i]] = INT32_MAX;
    for (size_t i = n; i-- > 0;) {
        const int32_t c = order[i], a = r1[c], b = r2[c];
        if (a < 0) continue;
        if (power[c] > 0 && floor(c)) {
            const int64_t fall = std::max<int64_t>(0, (int64_t)z[c] - z[a]);
            const int64_t carry = fall * (int64_t)Isqrt((uint64_t)(area[c] / cellArea) + 1) * capRef * capRef / cellArea;
            if (flux[c] > carry) {
                const int32_t drop = (int32_t)Silt(flux[c], carry, fall, power[c], area[c], cellArea, (int64_t)feeds[c] - z[c]);
                z[c] += drop; loose[c] += drop; flux[c] -= drop; top[c] = std::max(top[c], z[c]);
            }
        }
        const int32_t level = fill[c] > z[c] + 1 ? fill[c] : z[c]; // the bed, or the water standing on it
        const int64_t first = b < 0 ? flux[c] : flux[c] * part[c] / 1024;
        flux[a] += first; feeds[a] = std::min(feeds[a], level);
        if (b >= 0) { flux[b] += flux[c] - first; feeds[b] = std::min(feeds[b], level); }
    }
}

}
