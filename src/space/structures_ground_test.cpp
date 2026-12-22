// (#3979) Built sites against the ground: no post of a building may hang over air.
#ifdef RAYLIBGAME_UNIT_TESTS
#include "structures.h"
#include "plots.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include "unit_helpers.h"
#include <gtest/gtest.h>
#include <raymath.h>
#include <memory>

TEST(StructuresGround, ColumnsReachTheGround) {
    UnitTest::EnsureItemDB();
    int columns = 0, hanging = 0;
    for (unsigned seed = 7; seed < 11; ++seed) {
        Planetoid body("groundfix", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, seed, 60000.0f);
        auto pf = std::make_shared<PlanetField>(seed, 60000.0f, false);
        pf->foliageSeed = 4242u;
        body.field = pf;
        const Vector3 home = pf->findSpawnDir(seed);
        const Vector3 near = Vector3Scale(home, pf->radius + pf->elevation(home));
        Structures_Reset();
        const std::vector<StructurePlanResult> built = Structures_TestGalleryV2(UnitTest::FieldOnlyScene(), body, near, 14);
        for (const StructurePlanResult& r : built) {
            const Plot* plot = body.plots->byId(r.plot);
            ASSERT_NE(plot, nullptr);
            for (const Part& p : plot->parts) {
                if (p.type != PartType::Column) continue;
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(p, fp);
                int lo = fp[0].first.y;
                for (const auto& c : fp) lo = std::min(lo, c.first.y);
                for (const auto& c : fp) {
                    if (c.first.y != lo || plot->partAt({ c.first.x, lo - 1, c.first.z }) >= 0) continue;
                    const Vector3 below = plot->toBody({ (c.first.x + 0.5f) * kCellSize, (lo - 0.5f) * kCellSize, (c.first.z + 0.5f) * kCellSize });
                    ++columns;
                    if (body.densityAt(below) < ISO_LEVEL) { ++hanging; printf("hanging %s cell %d,%d,%d\n", r.set.c_str(), c.first.x, lo, c.first.z); }
                }
            }
        }
    }
    Structures_Reset();
    printf("columns cells %d hanging %d\n", columns, hanging);
    EXPECT_GT(columns, 0);
    EXPECT_EQ(hanging, 0);
}
#endif
