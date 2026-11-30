// world/rivers-stored (#2523, surface model step 1): the bake-native river network is built once and stored beside the bake
// (<bake>.rivers); later starts and clients load it. Checked: the world's network (loaded or built) equals one built afresh
// from the same inputs (content hash), a save and load gives the same network back, another key or a damaged file is
// refused (the world builds instead), and the world's own file was written. Metrics: build and load times.
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include "world.h"
#include <chrono>
#include <cstdio>
#include <filesystem>

SCENARIO("world/rivers-stored") {
    s.tags = { "world", "water", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 240.0;
    s.step("compare the stored network with a fresh build", 200.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const PlanetField* pf = c.field;
        if (!pf) { c.fail("no planet field"); return true; }
        const RiverNetwork* net = pf->rivers();
        if (!net || !net->bakeNative()) { c.fail("no bake-native river network"); return true; }
        const uint64_t key = pf->riverCacheKey();
        c.check("the network has a cache key", key != 0);
        c.note(TextFormat("the world's network was %s", pf->riversStored() ? "loaded from its stored file" : "built (no stored file yet)"));
        std::error_code ec;
        const std::string own = ErosionCachePath() + ".rivers";
        c.check("the world's network file exists", std::filesystem::exists(own, ec), own);

        using Clock = std::chrono::steady_clock;
        const auto t0 = Clock::now(); // wall-clock: a timing metric
        const std::unique_ptr<RiverNetwork> fresh = pf->buildRivers();
        const double buildS = std::chrono::duration<double>(Clock::now() - t0).count(); // wall-clock: a timing metric
        const uint64_t hWorld = net->contentHash(), hFresh = fresh->contentHash();
        c.note(TextFormat("content: world %016llx, fresh build %016llx", (unsigned long long)hWorld, (unsigned long long)hFresh));
        c.check("the world's network equals a fresh build", hWorld == hFresh);

        const std::string tmp = ErosionCachePath() + ".rivers-test";
        c.check("a fresh build saves", fresh->save(tmp, key));
        const auto t1 = Clock::now(); // wall-clock: a timing metric
        const std::unique_ptr<RiverNetwork> back = pf->loadRivers(tmp, key);
        const double loadS = std::chrono::duration<double>(Clock::now() - t1).count(); // wall-clock: a timing metric
        c.check("it loads back", back != nullptr);
        if (back) c.check("the loaded network equals the saved one", back->contentHash() == hFresh);
        c.check("another key is refused", pf->loadRivers(tmp, key ^ 1) == nullptr);
        { // a damaged file: one byte of the body changed
            FILE* f = fopen(tmp.c_str(), "r+b");
            if (f) { fseek(f, 64, SEEK_SET); const int b = fgetc(f); fseek(f, 64, SEEK_SET); fputc(b ^ 0x5a, f); fclose(f); }
            c.check("a damaged file is refused", pf->loadRivers(tmp, key) == nullptr);
        }
        std::filesystem::remove(tmp, ec);
        c.metric("river network build", buildS, "s", true);
        c.metric("river network load", loadS, "s", true);
        c.metric("river network file", std::filesystem::exists(own, ec) ? (double)std::filesystem::file_size(own, ec) / 1e6 : 0.0, "MB", true);
        c.lt("load is faster than the build", loadS, buildS);
        return true;
    });
}
