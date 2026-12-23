// PROBE for #3678 (throwaway, not for merge): ore census, today's host field (Strata_RockProvince) vs the one rock column.
#include "scenario.h"
#include "orefamilies.h"
#include "oreveins.h"
#include "ores.h"
#include "strata.h"
#include "underground.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <thread>
#include <vector>

namespace {
constexpr int kFam = 32, kOre = 64;
struct Tally {
    double n[2][3][kFam] = {};   // [old|new][depth band][family]: deposits (gem families after the ore families)
    double vol[2][3][kFam] = {}; // m^3 of the deposit's shape
    double ore[2][3][kOre] = {}; // m^3 by member share
    void add(const Tally& o) {
        for (int v = 0; v < 2; ++v) for (int b = 0; b < 3; ++b) {
            for (int f = 0; f < kFam; ++f) { n[v][b][f] += o.n[v][b][f]; vol[v][b][f] += o.vol[v][b][f]; }
            for (int k = 0; k < kOre; ++k) ore[v][b][k] += o.ore[v][b][k];
        }
    }
};
struct Near { float d[2][kOre]; Near() { for (auto& a : d) for (float& x : a) x = 1e30f; } };

const char* HostName(RockType r) {
    static const char* n[] = { "rock", "granite", "basalt", "sandstone", "limestone", "marble" };
    return (int)r < 6 ? n[(int)r] : "rock";
}
float Volume(const OreFamily& f, float s) {
    switch (f.shape) {
        case VeinShape::Blob: return 4.19f * s * s * s;
        case VeinShape::Sheet: return s * PI * 400.0f;
        case VeinShape::Seam: return s * PI * 441.0f;
        case VeinShape::Pipe: return PI * s * s * 44.0f * 0.72f;
        case VeinShape::Stockwork: return 4.19f * 8000.0f * 0.15f; // GUESS fill, the same under both hosts
        case VeinShape::Geode: { const float l = OreVeins_GeodeLining(s); return 4.19f * (l * l * l - s * s * s); }
    }
    return 0.0f;
}

// Both layers of one 96 m cell; keep(centre) filters before the site lookups.
template <class Keep, class Emit> void Cell(const PlanetField& f, int cx, int cy, int cz, Keep&& keep, Emit&& emit) {
    for (int gem = 0; gem < 2; ++gem) {
        uint32_t h = OreVeins_Hash(cx, cy, cz, gem ? f.oreSeed ^ 0x6e3a1474u : f.oreSeed);
        if (OreVeins_Unit(h) > (gem ? 0.12f : 0.35f)) continue;
        Vector3 c;
        c.x = (cx + 0.25f + 0.5f * OreVeins_Unit(h)) * kVeinCell;
        c.y = (cy + 0.25f + 0.5f * OreVeins_Unit(h)) * kVeinCell;
        c.z = (cz + 0.25f + 0.5f * OreVeins_Unit(h)) * kVeinCell;
        const float sizeRoll = OreVeins_Unit(h), familyRoll = OreVeins_Unit(h);
        const float r = Vector3Length(c);
        if (r < f.mantleRadius || r > f.radius + f.maxElevation || !keep(c)) continue;
        const Vector3 dir = Vector3Scale(c, 1.0f / r);
        const float elev = f.elevation(dir, 8.0f);
        VeinSite s;
        s.depth = f.radius + elev - r;
        if (s.depth < 4.0f) continue; // no family starts shallower
        s.biome = BiomeName(f.biomeAt(dir, elev));
        s.region = UndergroundRegion_Name(Underground_RegionAt(f, c));
        const auto& fams = gem ? GemFormations_All() : OreFamilies_All();
        const uint8_t prov = Strata_RockProvince(dir, f.terrainSeed(), s.depth);
        for (int v = 0; v < 2; ++v) {
            if (v == 0) s.rock = prov == 1 ? "granite" : prov == 2 ? "basalt" : prov == 3 ? "limestone" : HostName(f.rockTypeAt(c));
            else s.rock = HostName(f.rockTypeAt(c, s.depth));
            const int fi = OreVeins_PickFamily(fams, s, familyRoll);
            if (fi < 0) continue;
            const OreFamily& fam = fams[fi];
            const float size = fam.minSize + (fam.maxSize - fam.minSize) * sizeRoll;
            if (fam.shape == VeinShape::Geode && r - OreVeins_GeodeLining(size) < f.mantleRadius + 20.0f) continue; // depthtable.h mantleClearance
            emit(v, gem, fi, fam, c, s.depth, Volume(fam, size));
        }
    }
}
void Count(Tally& t, int oreFams, int v, int gem, int fi, const OreFamily& fam, float depth, float vol) {
    const int b = depth < 250.0f ? 0 : depth < 500.0f ? 1 : 2, F = gem ? oreFams + fi : fi;
    if (F >= kFam) return;
    t.n[v][b][F] += 1; t.vol[v][b][F] += vol;
    for (const auto& m : fam.members) {
        const OreDef* o = Ores_Get(m.kind);
        if (o && depth >= o->minDepth) t.ore[v][b][m.kind] += vol * m.weight / fam.totalWeight;
    }
}
void Print(const char* area, const Tally& t, unsigned seed) {
    const int oreFams = (int)OreFamilies_All().size();
    const int fams = oreFams + (int)GemFormations_All().size();
    for (int f = 0; f < fams && f < kFam; ++f) {
        const std::string& id = f < oreFams ? OreFamilies_All()[f].id : GemFormations_All()[f - oreFams].id;
        for (int v = 0; v < 2; ++v)
            printf("CENSUS,%u,%s,fam,%s,%s,%.0f,%.0f,%.0f,%.6g,%.6g,%.6g\n", seed, area, id.c_str(), v ? "new" : "old",
                   t.n[v][0][f], t.n[v][1][f], t.n[v][2][f], t.vol[v][0][f], t.vol[v][1][f], t.vol[v][2][f]);
    }
    for (int k = 0; k < Ores_Count() && k < kOre; ++k) {
        if (t.ore[0][0][k] + t.ore[0][1][k] + t.ore[0][2][k] + t.ore[1][0][k] + t.ore[1][1][k] + t.ore[1][2][k] <= 0) continue;
        for (int v = 0; v < 2; ++v)
            printf("CENSUS,%u,%s,ore,%s,%s,%.6g,%.6g,%.6g\n", seed, area, Ores_Get(k)->id.c_str(), v ? "new" : "old", t.ore[v][0][k], t.ore[v][1][k], t.ore[v][2][k]);
    }
    fflush(stdout);
}
uint64_t Mix(uint64_t x) { x += 0x9e3779b97f4a7c15ull; x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull; x = (x ^ (x >> 27)) * 0x94d049bb133111ebull; return x ^ (x >> 31); }
}

SCENARIO("worldgen/probe-ore-census") {
    s.tags = { "probe" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 850.0;
    s.record = false;
    s.step("an idle world", 300.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && WorldIdle();
    });
    s.step("census", 800.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const unsigned seed = f.terrainSeed();
        const int oreFams = (int)OreFamilies_All().size();
        const auto t0 = std::chrono::steady_clock::now();
        auto secs = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
        const float R = f.radius, top = R + f.maxElevation;
        const Vector3 d0 = f.findSpawnDir(seed);
        const Vector3 start = Vector3Scale(d0, R + f.elevation(d0));
        printf("CENSUSINFO,%u,radius %.0f,mantle %.0f,maxElev %.0f,startElev %.1f,oreSeed %u\n", seed, R, f.mantleRadius, f.maxElevation, f.elevation(d0), f.oreSeed);
        fflush(stdout);

        auto box = [&](float reach, auto&& fn) {
            const int x0 = (int)floorf((start.x - reach) / kVeinCell), x1 = (int)floorf((start.x + reach) / kVeinCell);
            const int y0 = (int)floorf((start.y - reach) / kVeinCell), y1 = (int)floorf((start.y + reach) / kVeinCell);
            const int z0 = (int)floorf((start.z - reach) / kVeinCell), z1 = (int)floorf((start.z + reach) / kVeinCell);
            for (int z = z0; z <= z1; ++z) for (int y = y0; y <= y1; ++y) for (int x = x0; x <= x1; ++x) {
                const Vector3 m = { (x + 0.5f) * kVeinCell, (y + 0.5f) * kVeinCell, (z + 0.5f) * kVeinCell };
                const float r = Vector3Length(m);
                if (r < f.mantleRadius - 90.0f || r > top + 90.0f) continue;
                fn(x, y, z, m);
            }
        };
        // ---- nearest deposit holding each ore (3D, start surface point to deposit centre) ----
        Near nr;
        float done = -1.0f;
        for (float reach : { 1000.0f, 2000.0f, 4000.0f, 8000.0f, 16000.0f }) {
            box(reach, [&](int x, int y, int z, Vector3) {
                Cell(f, x, y, z, [&](Vector3 p) { const float d = Vector3Distance(p, start); return d <= reach && d > done; },
                     [&](int v, int, int, const OreFamily& fam, Vector3 p, float depth, float) {
                         for (const auto& m : fam.members) {
                             const OreDef* o = Ores_Get(m.kind);
                             if (o && m.kind < kOre && depth >= o->minDepth) nr.d[v][m.kind] = std::min(nr.d[v][m.kind], Vector3Distance(p, start));
                         }
                     });
            });
            done = reach;
            bool all = true;
            for (const auto* table : { &OreFamilies_All(), &GemFormations_All() })
                for (const auto& fam : *table) for (const auto& m : fam.members)
                    if (m.kind >= 0 && m.kind < kOre) all = all && nr.d[0][m.kind] <= reach && nr.d[1][m.kind] <= reach;
            printf("CENSUSINFO,%u,nearest searched to %.0f m at %.0f s, complete %d\n", seed, reach, secs(), (int)all);
            for (int k = 0; k < Ores_Count() && k < kOre; ++k)
                if (nr.d[0][k] < 1e29f || nr.d[1][k] < 1e29f)
                    printf("CENSUS,%u,%.0f,near,%s,%.0f,%.0f\n", seed, reach, Ores_Get(k)->id.c_str(), nr.d[0][k] < 1e29f ? nr.d[0][k] : -1.0f, nr.d[1][k] < 1e29f ? nr.d[1][k] : -1.0f);
            fflush(stdout);
            if (all || secs() > 150.0) break;
        }
        // ---- within 2 km of the start (horizontal), every depth, exhaustive ----
        {
            Tally t;
            const float cosA = cosf(2000.0f / R);
            box(2000.0f + (top - f.mantleRadius), [&](int x, int y, int z, Vector3 m) {
                if (Vector3DotProduct(Vector3Normalize(m), d0) < cosf(2200.0f / R)) return;
                Cell(f, x, y, z, [&](Vector3 p) { return Vector3DotProduct(Vector3Normalize(p), d0) >= cosA; },
                     [&](int v, int gem, int fi, const OreFamily& fam, Vector3, float depth, float vol) { Count(t, oreFams, v, gem, fi, fam, depth, vol); });
            });
            printf("CENSUSINFO,%u,2km done at %.0f s\n", seed, secs());
            Print("2km", t, seed);
        }
        // ---- whole planet: cells sampled uniformly in the shell, the same cells for both hosts ----
        const int kThreads = 3;
        const double shellCells = 4.0 * PI * (double)R * R * (top - f.mantleRadius) / (96.0 * 96.0 * 96.0);
        Tally total;
        uint64_t sampled = 0;
        const double until = secs() + 220.0;
        for (int round = 0; secs() < until && sampled < 40000000ull; ++round) {
            constexpr uint64_t kBatch = 100000;
            std::vector<Tally> part(kThreads);
            std::vector<std::thread> th;
            for (int w = 0; w < kThreads; ++w)
                th.emplace_back([&, w] {
                    for (uint64_t i = 0; i < kBatch; ++i) {
                        const uint64_t a = Mix((uint64_t)seed << 40 ^ (sampled + w * kBatch + i)), b = Mix(a), e = Mix(b);
                        const double u = (a >> 11) * 0x1.0p-53, v2 = (b >> 11) * 0x1.0p-53, w2 = (e >> 11) * 0x1.0p-53;
                        const double yy = 2 * u - 1, ang = 2 * PI * v2, q = sqrt(1 - yy * yy);
                        const double rr = f.mantleRadius + w2 * (top - f.mantleRadius);
                        Cell(f, (int)floor(rr * q * cos(ang) / 96.0), (int)floor(rr * yy / 96.0), (int)floor(rr * q * sin(ang) / 96.0),
                             [](Vector3) { return true; },
                             [&](int v, int gem, int fi, const OreFamily& fam, Vector3, float depth, float vol) { Count(part[w], oreFams, v, gem, fi, fam, depth, vol); });
                    }
                });
            for (auto& t : th) t.join();
            for (const Tally& t : part) total.add(t);
            sampled += kThreads * kBatch;
            if (round % 2 == 1 || secs() >= until || sampled >= 40000000ull) {
                printf("CENSUSINFO,%u,planet sample %llu of %.4g shell cells at %.0f s\n", seed, (unsigned long long)sampled, shellCells, secs());
                Print("planet", total, seed); // cumulative: the last block counts
            }
        }
        return true;
    });
}
