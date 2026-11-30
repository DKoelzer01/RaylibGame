// worldgen/metrics-8 (#1882): worldgen/metrics-1 over 8 planets (the scenario world's own, then terrain seeds 1-7): ~8
// erosion bakes (~160 s each), so it runs weekly: the nightly of Wednesday night (05:00 UTC Thursday; #2694, user 2026-11-30),
// or on request (a dispatch's extra_scenarios). Report-only; fails only if a
// land biome appears on none of them. See worldgen_metrics.h.
#include "worldgen_metrics.h"

SCENARIO("worldgen/metrics-8") {
    s.tags = { "worldgen", "bakes" }; // (#2694) it bakes every planet cold on purpose (bakeErosion("")): the #2434 warm-bake judge skips it
    worldgen_metrics::Define(s, 8);
}
