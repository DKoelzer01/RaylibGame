// Temporary probe for #1937 (not for merge): is nearestBiomeDir's pick dry, and what would the pre-fix search pick?
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include <cmath>
#include <random>

SCENARIO("probe/biome-dir-1937") {
    s.tags = { "probe" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 400.0;
    s.record = false;
    s.step("probe", 300.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const PlanetField& f = *c.field;
        const Vector3 home = f.findSpawnDir(c.body->seed);
        auto describe = [&](const char* tag, Vector3 d, Biome b) {
            const float e = f.elevation(d), w = f.waterElevation(d);
            const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(d, { 0, 1, 0 })), t2 = Vector3CrossProduct(t1, d);
            int wetSides = 0;
            for (int k = 0; k < 4; ++k)
                if (f.inlandWaterNear(Vector3Normalize(Vector3Add(d, Vector3Scale(k < 2 ? t1 : t2, (k & 1 ? 200.0f : -200.0f) / f.radius))), 0.0f)) ++wetSides;
            c.note(TextFormat("%s %s: found=%d elev=%.1f water=%.1f sourceKind=%d inlandNear=%d wetSides200m=%d km=%.2f dir=%.5f,%.5f,%.5f",
                tag, BiomeName(b), (int)(f.biomeAt(d, e) == b), e, w == PlanetField::kNoWater ? -9999.0f : w, f.waterSourceAt(d).kind,
                (int)f.inlandWaterNear(d, 0.0f), wetSides, acosf(fminf(1.0f, Vector3DotProduct(d, home))) * f.radius / 1000.0f, d.x, d.y, d.z));
        };
        for (int n = (int)Biome::Jungle; n <= (int)Biome::Alpine; ++n) {
            const Biome b = (Biome)n;
            describe("NOW", f.nearestBiomeDir(home, b), b);
            std::mt19937 rng(11); // the search as it was before 98cdbfa81 (no water check)
            std::uniform_real_distribution<float> u(-1.0f, 1.0f);
            float best = -2.0f; Vector3 out = home;
            for (int i = 0; i < 60000; ++i) {
                Vector3 d = { u(rng), u(rng), u(rng) };
                if (Vector3LengthSqr(d) > 1.0f || Vector3LengthSqr(d) < 1e-4f) continue;
                d = Vector3Normalize(d);
                const float close = Vector3DotProduct(d, home);
                if (close <= best) continue;
                const float e = f.elevation(d, 32.0f);
                if (e < 6.0f || f.biomeAt(d, e) != b) continue;
                const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(d, { 0, 1, 0 })), t2 = Vector3CrossProduct(t1, d);
                bool deep = true;
                for (int k = 0; k < 4 && deep; ++k) {
                    const Vector3 q = Vector3Normalize(Vector3Add(d, Vector3Scale(k < 2 ? t1 : t2, (k & 1 ? 200.0f : -200.0f) / f.radius)));
                    deep = f.biomeAt(q, f.elevation(q, 32.0f)) == b;
                }
                if (deep) { best = close; out = d; }
            }
            describe("OLD", out, b);
        }
        return true;
    });
}
