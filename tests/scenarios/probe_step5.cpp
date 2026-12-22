// PROBE for #2516 step 5 (throwaway, not for merge): streams crossing limestone and cave mouths near valley walls.
#include "scenario.h"
#include "rivers.h"
#include "strata.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

SCENARIO("worldgen/probe-step5") {
    s.tags = { "probe" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 850.0;
    s.record = false;
    s.step("an idle world", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && WorldIdle();
    });
    s.step("probe", 800.0, [](ScenarioCtx& c) {
        const RiverNetwork* net = c.field->rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        const PlanetField& f = *c.field;
        const float R = f.radius;
        const unsigned seed = f.terrainSeed();
        // ---- streams over limestone ----
        struct N { int parent; float area, len; bool lake, lime, karst; };
        std::vector<N> n;
        net->probeNodes([&](int, int parent, float area, Vector3 a, Vector3 b, float ba, float bb, bool lake) {
            const Vector3 d = Vector3Normalize(Vector3Lerp(a, b, 0.5f));
            const Vector3 p = Vector3Scale(d, R + 0.5f * (ba + bb));
            const bool lime = !lake && f.rockTypeAt(p, 0.0f) == RockType::Limestone;
            n.push_back({ parent, area, Vector3Distance(a, b), lake, lime, lime && f.strataColumn(d).province == 3 });
        });
        const int M = (int)n.size();
        std::vector<int> kids(M, 0), mainKid(M, -1);
        for (int k = 0; k < M; ++k) {
            const int p = n[k].parent;
            if (p < 0) continue;
            ++kids[p];
            if (mainKid[p] < 0 || n[k].area > n[mainKid[p]].area) mainKid[p] = k;
        }
        printf("PROBE nodes %d\n", M);
        for (float minA : { 1.0e6f, 2.0e6f }) { // flowArea is a class middle: 1.13, 2.26, 4.5 km2 ...
            std::vector<int> big(M, 0);
            for (int k = 0; k < M; ++k) if (n[k].parent >= 0 && n[k].area >= minA) ++big[n[k].parent];
            long reaches = 0, limeReaches = 0, limeReaches100 = 0, karstReaches = 0;
            double km = 0, limeKm = 0, karstKm = 0;
            for (int k = 0; k < M; ++k) {
                if (n[k].area < minA) continue;
                km += n[k].len / 1000.0;
                if (n[k].lime) limeKm += n[k].len / 1000.0;
                if (n[k].karst) karstKm += n[k].len / 1000.0;
                if (big[k] == 1) continue; // not the head of a reach
                float run = 0, best = 0; bool any = false, karst = false;
                for (int x = k;;) {
                    any = any || n[x].lime; karst = karst || n[x].karst;
                    run = n[x].lime ? run + n[x].len : 0.0f; best = std::max(best, run);
                    const int p = n[x].parent;
                    if (p < 0 || big[p] != 1) break;
                    x = p;
                }
                ++reaches; limeReaches += any; limeReaches100 += best >= 100.0f; karstReaches += karst;
            }
            long entries = 0, entries100 = 0, entries300 = 0, small100 = 0, karstEntries100 = 0, headLime = 0;
            for (int k = 0; k < M; ++k) {
                if (n[k].area < minA || !n[k].lime) continue;
                const int up = mainKid[k];
                const bool head = up < 0 || n[up].area < minA;
                if (!head && n[up].lime) continue;
                float run = 0;
                for (int x = k; x >= 0 && n[x].lime && run < 300.0f; x = n[x].parent) run += n[x].len;
                if (head) { ++headLime; continue; }
                ++entries;
                if (run >= 100.0f) { ++entries100; small100 += n[k].area < 4.0e6f; karstEntries100 += n[k].karst; }
                entries300 += run >= 300.0f;
            }
            printf("PROBE streams minArea %.0f km2class: length %.0f km, limestone %.0f km (karst province %.0f km); reaches %ld, touching limestone %ld, >=100 m run %ld, karst %ld\n",
                   minA / 1e6, km, limeKm, karstKm, reaches, limeReaches, limeReaches100, karstReaches);
            printf("PROBE entries (upstream not limestone) %ld, run>=100m %ld, run>=300m %ld, run>=100m area<4km2 %ld, run>=100m karst %ld; heads in limestone %ld\n",
                   entries, entries100, entries300, small100, karstEntries100, headLime);
        }
        fflush(stdout);
        // ---- cave mouths near valley walls (sampled discs) ----
        auto at = [&](Vector3 d, float x, float y) {
            const Vector3 a1 = Vector3Normalize(Vector3CrossProduct(d, fabsf(d.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
            const Vector3 a2 = Vector3CrossProduct(d, a1);
            return Vector3Normalize(Vector3Add(Vector3Scale(d, R), Vector3Add(Vector3Scale(a1, x), Vector3Scale(a2, y))));
        };
        // bit 0: within 100 m of a wall band [floorShare*rim, rim] of a river valley; bit 1: with ground there 5 m+ over the river;
        // bit 2: a centreline within 100 m.
        auto wall = [&](Vector3 d) {
            int got = 0;
            for (int ring = 0; ring <= 4 && (got & 3) != 3; ++ring)
                for (int a = 0; a < (ring ? 16 : 1) && (got & 3) != 3; ++a) {
                    const float ang = a * 2.0f * PI / 16.0f, r = 25.0f * ring;
                    const Vector3 q = at(d, r * cosf(ang), r * sinf(ang));
                    float ground = -1e30f;
                    net->forEachPieceNearId(q, 180.0f, [&](int k, float dist, float level, float t) {
                        if (ring == 0 && dist <= 100.0f) got |= 4;
                        float rim, fs; net->probeShape(k, t, rim, fs);
                        if (dist < fs * rim || dist > rim) return;
                        got |= 1;
                        if (ground < -1e29f) ground = f.elevation(q);
                        if (ground - level >= 5.0f) got |= 2;
                    });
                }
            return got;
        };
        constexpr int kDiscs = 40;
        constexpr float kDisc = 1500.0f;
        std::mt19937 g(2516u);
        std::uniform_real_distribution<float> U(0.0f, 1.0f);
        std::vector<Vector3> centres;
        while ((int)centres.size() < kDiscs) {
            const float y = 2.0f * U(g) - 1.0f, a = 2.0f * PI * U(g), r = sqrtf(1.0f - y * y);
            const Vector3 d = { r * cosf(a), y, r * sinf(a) };
            if (f.elevation(d) < 5.0f) continue;
            bool overlap = false;
            for (const Vector3& o : centres) overlap = overlap || Vector3Distance(o, d) * R < 2.0f * kDisc;
            if (!overlap) centres.push_back(d);
        }
        long total[4] = {}, wA[4] = {}, wB[4] = {}, ax[4] = {}, water[4] = {}, karstSinks = 0, karstOff = 0;
        long base = 0, baseA = 0, baseB = 0, baseAx = 0, oreDiff = 0;
        for (const Vector3& d0 : centres) {
            for (int kind = 0; kind < 3; ++kind) {
                std::vector<Vector3> ms;
                f.caveMouthsList(d0, kDisc, kind, ms);
                for (const Vector3& m : ms) {
                    const Vector3 d = Vector3Normalize(m);
                    const bool karst = f.karstWeight(Vector3Scale(d, R)) >= 0.3f;
                    const int cls = kind == 0 ? 0 : kind == 2 ? 3 : karst ? 1 : 2;
                    const int w = wall(d);
                    ++total[cls]; wA[cls] += w & 1; wB[cls] += (w >> 1) & 1; ax[cls] += (w >> 2) & 1;
                    water[cls] += f.inlandWaterNear(d, 20.0f);
                    if (cls == 1) { ++karstSinks; karstOff += f.strataColumn(d).province != 3; }
                }
            }
            for (int i = 0; i < 100;) {
                const float x = (2.0f * U(g) - 1.0f) * kDisc, y = (2.0f * U(g) - 1.0f) * kDisc;
                if (x * x + y * y > kDisc * kDisc) continue;
                ++i;
                const Vector3 d = at(d0, x, y);
                if (f.elevation(d) < 2.0f) continue;
                const int w = wall(d);
                ++base; baseA += w & 1; baseB += (w >> 1) & 1; baseAx += (w >> 2) & 1;
                oreDiff += (int)Strata_RockProvince(d, seed, 0.0f) != (int)f.strataColumn(d).province;
            }
            fflush(stdout);
        }
        const char* names[4] = { "hillside", "karst sink", "other shaft", "resurgence" };
        printf("PROBE discs %d x %.0f m = %.0f km2\n", kDiscs, kDisc, kDiscs * PI * kDisc * kDisc / 1e6);
        for (int k = 0; k < 4; ++k)
            printf("PROBE mouths %-11s n %ld: wallA %ld, wallB %ld, centreline<=100m %ld, inland water<=20m %ld\n", names[k], total[k], wA[k], wB[k], ax[k], water[k]);
        printf("PROBE baseline land points %ld: wallA %ld, wallB %ld, centreline<=100m %ld; ore province != strata province %ld\n", base, baseA, baseB, baseAx, oreDiff);
        printf("PROBE karst sinks %ld, column province != 3 at %ld\n", karstSinks, karstOff);
        fflush(stdout);
        return true;
    });
}
