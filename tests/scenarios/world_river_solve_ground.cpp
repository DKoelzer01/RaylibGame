// world/river-solve-ground (#2516 step 2): one hash over the ground and water heights at fixed places (the planet at large
// and the three highest falls near the start at 1.5 m), and the bake's hash. Run on two builds, or with and without
// RAYLIBGAME_RIVER_SOLVE or RAYLIBGAME_RIVER_FLOOR: with the switches off both hashes equal staging's.
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

SCENARIO("world/river-solve-ground") {
    s.tags = { "scratch", "local" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_LOAD_TIMEOUT_S", "20" } };
    s.timeout = 800.0;
    s.record = false;
    s.step("hash", 800.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const RiverNetwork* net = f.rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        uint64_t h = 1469598103934665603ull;
        long samples = 0, wet = 0;
        auto add = [&](Vector3 d) {
            const float v[2] = { f.elevation(d, 0.0f), f.waterElevation(d, 0.0f) };
            unsigned char b[sizeof v];
            std::memcpy(b, v, sizeof v);
            for (unsigned char x : b) { h ^= x; h *= 1099511628211ull; }
            ++samples;
            wet += v[1] != PlanetField::kNoWater;
        };
        for (int i = 0; i < 4000; ++i) { // a golden-angle spiral over the planet
            const float y = 1.0f - 2.0f * (i + 0.5f) / 4000.0f, r = std::sqrt(1.0f - y * y), a = 2.399963f * i;
            add({ r * std::cos(a), y, r * std::sin(a) });
        }
        const Vector3 home = c.spawnDirLocal();
        std::vector<RiverNetwork::Fall> falls = net->waterfalls();
        falls.erase(std::remove_if(falls.begin(), falls.end(), [&](const RiverNetwork::Fall& x) { return Vector3Distance(x.lip, home) * f.radius > 6000.0f; }), falls.end());
        std::stable_sort(falls.begin(), falls.end(), [](const RiverNetwork::Fall& a, const RiverNetwork::Fall& b) { return a.drop > b.drop; });
        for (size_t k = 0; k < falls.size() && k < 3; ++k) {
            const Vector3 up = falls[k].lip, e = Vector3Normalize(Vector3CrossProduct(up, falls[k].down)), n = Vector3CrossProduct(e, up);
            for (int i = -40; i <= 40; ++i)
                for (int j = -40; j <= 40; ++j) add(Vector3Normalize(up + e * (1.5f * i / f.radius) + n * (1.5f * j / f.radius)));
        }
        printf("river-solve: bake hash %016llx\n", (unsigned long long)f.erosionHash());
        printf("river-solve: ground hash %016llx over %ld samples (%ld wet)\n", (unsigned long long)h, samples, wet);
        fflush(stdout);
        c.gt("samples", (double)samples, 4000.0);
        return true;
    });
}
