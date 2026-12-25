// diag, not for merge: S0 window ground sampling time on the real planet, 1 thread against the default, idle and loaded.
#include "scenario.h"
#include "jobsystem.h"
#include "s0sites.h"
#include "s0source.h"
#include "s0terrain.h"
#include "voxel.h"
#include <atomic>
#include <chrono>
#include <functional>
#include <thread>

SCENARIO("world/s0-parsample-bench") {
    s.tags = { "bench-only" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 3000.0;
    s.record = false;
    s.step("sample", 2900.0, [](ScenarioCtx& c) {
        const std::shared_ptr<const PlanetField> field(std::shared_ptr<const PlanetField>(), c.field);
        const PlanetField& f = *field;
        const Vector3 spot = s0terrain::DirAt(0.0f, 0.0f, f.radius);
        const s0source::Region reg = s0source::FitRegion(f, spot, 1024, 1024);
        int px = 0, py = 0;
        s0source::ColumnOf(reg, spot, f.radius, px, py);
        uint64_t first = 0;
        for (int run = 0; run < 8; ++run) {
            const bool loaded = run >= 4;
            const int threads = run % 2 ? 1 : 0;
            JobSystem js;
            std::atomic<bool> quit{ false };
            // load: a queue of 5 ms jobs behind the build, as world generation
            std::function<void()> busy = [&] {
                const auto t = std::chrono::steady_clock::now();
                while (std::chrono::steady_clock::now() - t < std::chrono::milliseconds(5)) {}
                if (!quit.load()) js.submit(100.0f, busy);
            };
            if (loaded)
                for (unsigned k = 0; k < 4 * js.threadCount(); ++k) js.submit(100.0f, busy);
            const auto src = s0source::Make(field, nullptr, reg, nullptr);
            s0sites::Config cfg = reg.config();
            cfg.settleMaxTicks = 0;
            cfg.sampleThreads = threads;
            uint64_t h = 1469598103934665603ull;
            {
                s0sites::Site site(cfg, src, &js);
                while (!site.window()) {
                    site.update(px, py);
                    std::this_thread::sleep_for(std::chrono::milliseconds(20));
                }
                for (int j = 0; j < cfg.window; ++j)
                    for (int i = 0; i < cfg.window; ++i) {
                        h = (h ^ (uint64_t)site.window()->bedUm(i, j)) * 1099511628211ull;
                        h = (h ^ (uint64_t)site.waterUm(site.originX() + i, site.originY() + j)) * 1099511628211ull;
                        for (int k = 0; k < cfg.layers; ++k) h = (h ^ (uint64_t)site.window()->terrain().solid(i, j, k)) * 1099511628211ull;
                    }
                printf("PARSAMPLE run %d threads %d (workers %u) loaded %d build %.0f ms hash %llu\n", run, threads, js.threadCount(), (int)loaded,
                       site.lastBuildMs(), (unsigned long long)h);
                fflush(stdout);
                quit.store(true);
            }
            if (run == 0) first = h;
            c.check("same window", h == first, std::to_string(run));
        }
        return true;
    });
}
