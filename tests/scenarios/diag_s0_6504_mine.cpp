// (#6504) DIAG, never merged: step 2a of cure C. Dumps seed 42's real rock and water round the headless mine probe's dig
// (diag/s0-real-lake-6504: three sealed r 3 m rooms under the deep lake, then the roof broken open with r 2 m), for the
// closed box in swe3d_cproto.cpp (Swe3C.Mine42). Nothing is judged here. Output: /cache/6504mine/mine42.txt
#include "scenario.h"
#include "s0sites.h"
#include "s0source.h"
#include "s0world.h"
#include "terraindeltas.h"
#include "voxel.h"
#include "worldtypes.h"
#include "world.h"
#include "rivers.h"
#include "swe_tier.h"
#include "raymath.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <string>
#include <thread>
#include <vector>

namespace {

Vector3 Offset(Vector3 d, float ex, float ny, float R) {
    const s0world::Anchor a = s0world::AnchorAt(Vector3Scale(d, R), R);
    return Vector3Normalize(Vector3Add(Vector3Scale(d, R), Vector3Add(Vector3Scale(a.east, ex), Vector3Scale(a.north, ny))));
}

bool PickLake(const PlanetField& f, float lo, float hi, Vector3& out) {
    const RiverNetwork* net = f.rivers();
    for (int id = 0; id < net->lakeCount(); ++id) {
        const RiverNetwork::LakeInfo& L = net->lakeInfo(id);
        if (L.r < 20.0f || L.r > 90.0f || L.level < 3.0f || L.depth < lo) continue;
        const float step = std::max(3.0f, L.r / 12.0f);
        float best = 0.0f;
        Vector3 at{};
        for (float y = -L.r; y <= L.r; y += step)
            for (float x = -L.r; x <= L.r; x += step) {
                const Vector3 d = Offset(L.dir, x, y, f.radius);
                float level = 0, outside = 1;
                int got = -1;
                if (!net->lakeAt(d, level, outside, got) || got != id || outside > 0.0f) continue;
                const float depth = level - f.elevation(d, 0.0f);
                if (depth > best) best = depth, at = d;
            }
        if (best < lo || best > hi) continue;
        out = at;
        printf("D6504N lake %d r %.0f level %.2f depth at site %.2f\n", id, L.r, L.level, best);
        return true;
    }
    return false;
}

constexpr int kHalf = 32; // columns dumped each way from the hole

void DumpRock(std::FILE* o, const swe::Hybrid& h, int x, int y) {
    const swe::RockRuns r = h.terrain().column(x, y);
    std::fprintf(o, " %d %zu", r.share, r.runs.size());
    for (int32_t k : r.runs) std::fprintf(o, " %d", k);
}

} // namespace

SCENARIO("diag/s0-6504-mine") {
    s.tags = { "diag6504mine" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 900.0;
    s.record = false;
    s.step("dump", 850.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        Vector3 dir{};
        if (!c.check("a deep lake", PickLake(f, 10.0f, 30.0f, dir))) return true;
        s0world::World w{ s0world::PlanetMaker() };
        Planetoid a("d6504", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, c.body->seed, f.radius);
        a.field = std::shared_ptr<PlanetField>(std::shared_ptr<PlanetField>(), const_cast<PlanetField*>(&f));
        const Vector3 player = Vector3Scale(dir, f.radius + std::max(f.elevation(dir, 0.0f), 0.0f) + 20.0f);
        for (int n = 0; n < 200000 && !w.view().now; ++n) {
            w.Step(a, player, 0.0);
            w.Wait();
            std::this_thread::sleep_for(std::chrono::milliseconds(2));
        }
        if (!c.check("a window", (bool)w.view().now)) return true;
        const s0source::Region reg = s0source::FitRegion(f, w.view().anchor.up, s0world::kPlanetRegion, s0world::kPlanetRegion);
        int kI = 0, kJ = 0;
        if (!c.check("the hole column", s0source::ColumnOf(reg, dir, f.radius, kI, kJ))) return true;
        const double floorM = (double)w.view().floorRadius - f.radius;
        auto step = [&] { w.Step(a, player, 0.025); w.Wait(); };
        for (int n = 0; n < 40; ++n) step();
        int64_t um0 = 0, bed0 = 0;
        w.site()->columnWater(kI, kJ, um0, bed0);
        const double bed = floorM + bed0 * 1e-6, level = floorM + (bed0 + um0) * 1e-6;
        auto carve = [&](float depth, float ex, float radius) {
            const Vector3 d = Offset(s0source::ColumnDir(reg, kI, kJ, f.radius), ex, 0.0f, f.radius);
            const Vector3 at = Vector3Scale(d, f.radius + (float)bed - depth);
            TerrainDeltasBuilder b(a.edits ? *a.edits : TerrainDeltas{});
            TerrainEdit e{ at, radius, 0.0f };
            e.carve = true;
            b.apply(e, *a.field);
            a.edits = b.finish();
            w.TerrainEdited(a, at, radius);
        };
        for (float ex : { 0.0f, 4.0f, 8.0f }) carve(5.0f, ex, 3.0f); // the sealed rooms
        for (int n = 0; n < 200 || (n < 800 && w.waitingBlocks() > 0); ++n) step();

        std::filesystem::create_directories("/cache/6504mine");
        std::FILE* o = std::fopen("/cache/6504mine/mine42.tmp", "w");
        if (!c.check("the dump file", o != nullptr)) return true;
        const int W = w.view().window;
        const int ox = w.site()->originX(), oy = w.site()->originY(), hx = kI - ox, hy = kJ - oy;
        std::fprintf(o, "%u %d %d %.6f %.6f %.6f %d\n", c.body->seed, kHalf, reg.layers, floorM, bed, level, (int)w.site()->window()->boxCount());
        // per column: dx dy (from the hole), simulated um, counted um, cellar um, rock before (share, n, runs)
        {
            const swe::Hybrid& h = *w.site()->window();
            for (int y = -kHalf; y < kHalf; ++y)
                for (int x = -kHalf; x < kHalf; ++x) {
                    std::fprintf(o, "%d %d %lld %lld %lld", x, y, (long long)h.columnWaterUm(hx + x, hy + y), (long long)w.site()->countedUm(kI + x, kJ + y),
                                 (long long)h.cellarUm(hx + x, hy + y));
                    DumpRock(o, h, hx + x, hy + y);
                    std::fprintf(o, "\n");
                }
        }
        carve(1.0f, 0.0f, 2.0f); // the roof broken open
        // the window takes the edit on a job: step until the hole column's rock changes (the sealed rooms, buried as ground
        // until now, #6427, open with it)
        {
            const std::vector<int32_t> was = w.site()->window()->terrain().column(hx, hy).runs;
            int n = 0;
            while (n < 400 && w.site()->window()->terrain().column(hx, hy).runs == was) step(), ++n;
            printf("D6504N the roof break reached the window after %d ticks, waiting blocks %d\n", n, (int)w.waitingBlocks());
            for (int k = 0; k < 4; ++k) step();
        }
        if (!c.check("the window did not move", w.site()->originX() == ox && w.site()->originY() == oy)) return true;
        {
            const swe::Hybrid& h = *w.site()->window();
            for (int y = -kHalf; y < kHalf; ++y)
                for (int x = -kHalf; x < kHalf; ++x) {
                    std::fprintf(o, "%d %d", x, y);
                    DumpRock(o, h, hx + x, hy + y);
                    std::fprintf(o, "\n");
                }
        }
        std::fclose(o);
        std::filesystem::rename("/cache/6504mine/mine42.tmp", "/cache/6504mine/mine42.txt");
        printf("D6504N dumped: hole bed %.2f level %.2f depth %.2f, floor %.2f, layers %d\n", bed, level, level - bed, floorM, reg.layers);
        return true;
    });
}
