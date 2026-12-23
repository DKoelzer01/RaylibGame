// PROBE for #3859 (throwaway, not for merge): quartz and amethyst minable near each rift end.
#include "scenario.h"
#include "orefamilies.h"
#include "oreveins.h"
#include "ores.h"
#include "structures.h"
#include "tools.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>

SCENARIO("worldgen/probe-rift-reach") {
    s.tags = { "probe" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 800.0;
    s.record = false;
    s.step("an idle world", 300.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && WorldIdle();
    });
    s.step("count", 700.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const unsigned seed = f.terrainSeed();
        const float R = f.radius, top = R + f.maxElevation;
        int gem[2] = { -1, -1 };
        float yield[2] = { 0, 0 };
        const char* names[2] = { "quartz", "amethyst" };
        for (int i = 0; i < Ores_Count(); ++i)
            for (int g = 0; g < 2; ++g)
                if (Ores_Get(i)->item == names[g]) { gem[g] = i; yield[g] = Ores_Get(i)->yield; }
        printf("REACHINFO,%u,radius %.0f,mantle %.0f,yield %.3f %.3f,pick tier %d %d\n", seed, R, f.mantleRadius, yield[0], yield[1],
               PickTierFor(VoxelMaterial::Ore, "quartz"), PickTierFor(VoxelMaterial::Ore, "amethyst"));
        for (const auto& fam : GemFormations_All())
            if (fam.id == "pegmatite") printf("REACHINFO,%u,pegmatite size %.2f %.2f\n", seed, fam.minSize, fam.maxSize);
        for (int end = 0; end < 2; ++end) {
            Vector3 at{}, start{};
            if (!Structures_TestRiftEnd(*c.body, end, at, start)) { printf("REACH,%u,%d,no end\n", seed, end); continue; }
            const Vector3 up = Vector3Normalize(at);
            const float fromStart = R * acosf(std::clamp(Vector3DotProduct(up, Vector3Normalize(start)), -1.0f, 1.0f));
            printf("REACHINFO,%u,end %d,from start %.0f m,biome %d,elev %.0f\n", seed, end, fromStart, (int)f.biomeAt(up, f.elevation(up)), f.elevation(up));
            constexpr float kFar = 2000.0f;
            const float radii[2] = { 500.0f, 2000.0f }, depths[3] = { 50.0f, 150.0f, 1e9f };
            double vox[2][2][3] = {}; // gem, radius, depth
            float nd[2] = { 1e30f, 1e30f }, ndDepth[2] = {}, shallow[2] = { 1e30f, 1e30f }, shallowDepth[2] = {};
            const float box = kFar + (top - f.mantleRadius);
            const int lo[3] = { (int)floorf((at.x - box) / kVeinCell), (int)floorf((at.y - box) / kVeinCell), (int)floorf((at.z - box) / kVeinCell) };
            const int hi[3] = { (int)floorf((at.x + box) / kVeinCell), (int)floorf((at.y + box) / kVeinCell), (int)floorf((at.z + box) / kVeinCell) };
            int sampled = 0;
            for (int z = lo[2]; z <= hi[2]; ++z) for (int y = lo[1]; y <= hi[1]; ++y) for (int x = lo[0]; x <= hi[0]; ++x) {
                const Vector3 m = { (x + 0.5f) * kVeinCell, (y + 0.5f) * kVeinCell, (z + 0.5f) * kVeinCell };
                const float mr = Vector3Length(m);
                if (mr < f.mantleRadius - 90.0f || mr > top + 90.0f) continue;
                if (R * acosf(std::clamp(Vector3DotProduct(Vector3Scale(m, 1.0f / mr), up), -1.0f, 1.0f)) > kFar + 100.0f) continue;
                const VeinDeposit d = f.gemFormationOf(x, y, z);
                if (!d.exists) continue;
                bool has = false;
                for (const auto& mem : GemFormations_All()[d.family].members) has = has || mem.kind == gem[0] || mem.kind == gem[1];
                if (!has) continue;
                ++sampled;
                const Vector3 cd = Vector3Normalize(d.centre);
                const float surf = R + f.elevation(cd);
                const int e = (int)ceilf(d.envelope) + 1;
                for (int k = -e; k <= e; ++k) for (int j = -e; j <= e; ++j) for (int i = -e; i <= e; ++i) {
                    const Vector3 o = { (float)i, (float)j, (float)k };
                    if (Vector3Length(o) >= d.envelope + 1.0f) continue;
                    if (d.shape == VeinShape::Sheet && fabsf(Vector3DotProduct(o, d.axis)) > d.size + 2.0f) continue;
                    const Vector3 p = Vector3Add(d.centre, o);
                    const float depth = surf - Vector3Length(p);
                    const int kind = f.oreKind(p, depth);
                    const int g = kind == gem[0] ? 0 : kind == gem[1] ? 1 : -1;
                    if (g < 0 || f.baseDensity(p) < ISO_LEVEL) continue;
                    const float ground = R * acosf(std::clamp(Vector3DotProduct(Vector3Normalize(p), up), -1.0f, 1.0f));
                    // (acosf is coarse near 0; the chord is exact enough there)
                    const float arc = std::min(ground, R * Vector3Distance(Vector3Normalize(p), up));
                    if (arc > kFar) continue;
                    const float dist = Vector3Distance(p, at);
                    if (dist < nd[g]) { nd[g] = dist; ndDepth[g] = depth; }
                    if (depth <= 150.0f && dist < shallow[g]) { shallow[g] = dist; shallowDepth[g] = depth; }
                    for (int r = 0; r < 2; ++r)
                        for (int b = 0; b < 3; ++b)
                            if (arc <= radii[r] && depth <= depths[b]) vox[g][r][b] += 1.0;
                }
            }
            for (int g = 0; g < 2; ++g) {
                printf("REACH,%u,%d,%s,nearest %.0f m depth %.0f,nearest<=150deep %.0f m depth %.0f", seed, end, names[g],
                       nd[g] < 1e29f ? nd[g] : -1.0f, ndDepth[g], shallow[g] < 1e29f ? shallow[g] : -1.0f, shallowDepth[g]);
                for (int r = 0; r < 2; ++r)
                    printf(",r%.0f items d50 %.0f d150 %.0f all %.0f", radii[r], vox[g][r][0] * yield[g], vox[g][r][1] * yield[g], vox[g][r][2] * yield[g]);
                printf("\n");
            }
            Vector3 wall{}; int kind = -1;
            const bool cave = f.crystalCaveNear(at, 500.0f, wall, kind);
            printf("REACHINFO,%u,end %d,deposits sampled %d,crystal cave within 500 m: %.0f\n", seed, end, sampled, cave ? Vector3Distance(wall, at) : -1.0f);
            fflush(stdout);
        }
        return true;
    });
}
