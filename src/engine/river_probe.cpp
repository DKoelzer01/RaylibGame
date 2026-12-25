#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <cstdio>
#include <cstdlib>
#include "erosion.h"
#include "rivers.h"
#include "voxel.h"

TEST(RiverProbe, Threads) {
    for (unsigned seed : { 42u }) {
        PlanetField f(seed, 60000.0f, false);
        f.bakeErosion("");
        for (const char* t : { "8", "6", "3", "16", "8" }) {
            setenv("RAYLIBGAME_CPU_THREADS", t, 1);
            auto net = f.buildRivers();
            printf("probe seed %u threads %s rivers %016llx falls %zu\n", seed, t, (unsigned long long)net->contentHash(), net->waterfalls().size());
            fflush(stdout);
        }
    }
}
#endif
