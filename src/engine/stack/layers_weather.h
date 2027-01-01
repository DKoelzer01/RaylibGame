#ifndef STACK_LAYERS_WEATHER_H
#define STACK_LAYERS_WEATHER_H

// (#2516 new stack) Layer 8, simple: the small relief, at 5 m per tile, each node from its near surroundings only.
//   BEDS     on steep faces hard beds stand out and soft ones lie back (strata show as ledges).
//   FROST    high steep rock is broken up.
//   WIND     dry flat ground carries low dunes drawn across one direction.
//   CHANNEL  river nodes get a bed cut into the ground, with pools and shallows. On the ground of a reach that moved (moved_reach.h)
//            only that river's own water and the side streams' beds are cut, and nothing beside it goes under its level.
#include <cstdlib>
#include "layers_valley.h"
#include "moved_reach.h"

namespace stack {

// Inputs: height, area, rain, the rock column. Settings: ledge_mm, frost_mm, frost_m (from this height), dune_mm, dry (rain
// permille below which there are dunes), bed_mm (deepest channel). Outputs: height mm, wear mm (signed change).
inline void Weather(const Tile& t) {
    const int H = t.halo, S = t.stride;
    const int32_t *h = t.inputs[0], *area = t.inputs[1], *rain = t.inputs[2];
    Columns rock;
    for (int k = 0; k < kColumnFields; ++k) rock.f[k] = t.inputs[3 + k];
    const char* v = getenv("RAYLIBGAME_STACK_LEVEL"); // (#6809) follow the laid course only under the switch
    const int32_t* courseWater = v && v[0] == '1' && t.inputs.size() > 3 + (size_t)kColumnFields ? t.inputs[3 + kColumnFields] : nullptr;
    for (int y = 0; y < t.h; ++y)
        for (int x = 0; x < t.w; ++x) {
            const size_t c = (size_t)(y + H) * S + x + H, o = (size_t)y * t.w + x;
            const int64_t px = (t.i0 + x) * t.cell, py = (t.j0 + y) * t.cell;
            int32_t d = 0;
            const int64_t q = t.cell == 5 ? Moved().find5(t.i0 + x, t.j0 + y) : -1;
            const uint8_t kind = q < 0 ? (uint8_t)MovedReach::kElsewhere : Moved().kind[q];
            if (kind == MovedReach::kRiver) d = std::max(-Moved().cut[q], std::min(0, 100 - h[c])); // (not cut under 0: that is the sea)
            else if (h[c] > 0 && (kind != MovedReach::kStream || area[c] >= 500 || (courseWater && courseWater[c] < 0))) { // (a side stream keeps its bed, and gets no ledge or dune in it)
                const int64_t gx = h[c + 2] - h[c - 2], gy = h[c + 2 * S] - h[c - 2 * S];
                const int64_t slope = (int64_t)Isqrt((uint64_t)(gx * gx + gy * gy)) / (4 * t.cell); // permille
                const int64_t face = std::clamp<int64_t>((slope - 360) * 1024 / 480, 0, 1024);
                if ((courseWater ? courseWater[c] < 0 : area[c] >= 500) && kind != MovedReach::kGround) {
                    d = -(int32_t)PooledBed(courseWater ? std::max<int32_t>(area[c], 1000) : area[c], t.set[5], px, py, t.seed);
                    if (kind == MovedReach::kStream || (kind == MovedReach::kElsewhere && q >= 0)) d = std::max(d, std::min(0, 100 - h[c])); // (not under 0: there the stream's water was gone; same floor inside the moved box, where a kElsewhere node can sit beside the moved river)
                } else if (face) {
                    // BedHard: the ledges are no contour stripes, their beds wander and come and go (board 11821 item 4)
                    d = (int32_t)((int64_t)(BedHard(rock.at(c), h[c], t.cell, BedAt(px, py, t.seed)) - 550) * t.set[0] / 450 * face / 1024);
                    if (h[c] > t.set[2] * 1000) d += (int32_t)((int64_t)TurnedNoise(px, py, 18, t.seed + 82, 6) * t.set[1] / 32768 * face / 1024);
                } else if (slope < 90 && rain[c] < t.set[4]) {
                    const int64_t wave = TurnedNoise(px * 3, py, 180, t.seed + 83, 3);
                    d = (int32_t)(std::max<int64_t>(0, 9000 - std::abs(wave)) * t.set[3] / 9000 * (t.set[4] - rain[c]) / std::max(1, t.set[4]) * (90 - slope) / 90);
                }
                if (const int32_t level = q < 0 ? INT32_MIN : Moved().near[q]; level != INT32_MIN && d < 0) d = std::min(0, std::max(d, level + (kind == MovedReach::kGround ? 200 : 0) - h[c])); // the river's bank, or a side stream's
            }
            t.out(0)[o] = h[c] + d;
            t.out(1)[o] = d;
        }
}

inline Layer WeatherLayer() {
    Layer l; l.name = "weather5"; l.version = 2; l.smooth = 4; l.cell = 5; l.halo = 2; l.cpu = Weather;
    l.in = { "height", "area", "rain" };
    for (const char* n : kColumnName) l.in.push_back(n);
    if (const char* v = getenv("RAYLIBGAME_STACK_LEVEL"); v && v[0] == '1') { l.in.push_back("water"); l.nearest = { "water" }; } // (#6809) the laid course, only under the switch
    l.out = { { "height", "mm" }, { "wear", "mm change" } };
    l.settings = { { "ledge_mm", 2000 }, { "frost_mm", 1500 }, { "frost_m", 500 }, { "dune_mm", 2500 }, { "dry", 800 }, { "bed_mm", 3000 } };
    return l;
}

// The bed ledges once more on the 2 m ground (--fine): sharper steps where hard beds meet soft ones, nothing else.
inline Layer LedgeLayer() {
    Layer l = WeatherLayer(); l.name = "ledge2"; l.cell = 2;
    l.settings = { { "ledge_mm", 900 }, { "frost_mm", 0 }, { "frost_m", 500 }, { "dune_mm", 0 }, { "dry", 800 }, { "bed_mm", 0 } };
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_WEATHER_H
