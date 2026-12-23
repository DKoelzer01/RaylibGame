// temporary probe: s0terrain::SampleGround phase times and output hash
#include "scenario.h"
#include "s0terrain.h"
#include "terraindeltas.h"
#include "voxel.h"
#include <raymath.h>
#include <chrono>
#include <cstdio>
#include <string>
#include <vector>


namespace {
template <class T> void Mix(uint64_t& h, const T* p, size_t n) {
    const unsigned char* b = (const unsigned char*)p;
    for (size_t i = 0; i < n * sizeof(T); ++i) h = (h ^ b[i]) * 1099511628211ull;
}
void HashTable(uint64_t& h, const s0terrain::Table& t) {
    Mix(h, &t.floorM, 1); Mix(h, &t.nz, 1); Mix(h, &t.origin, 1);
    Mix(h, t.bedUm.data(), t.bedUm.size()); Mix(h, t.lakeUm.data(), t.lakeUm.size()); Mix(h, t.riverUm.data(), t.riverUm.size());
    Mix(h, &t.filledColumns, 1);
    for (int k = 0; k < t.nz; ++k) for (int j = 0; j < t.ny; ++j) for (int i = 0; i < t.nx; ++i) { const uint8_t s = t.rock.solid(i, j, k); Mix(h, &s, 1); }
}
}

SCENARIO("world/s0-prof") {
    s.tags = { "world" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 900.0;
    s.record = false;
    s.step("chunks", 800.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const float R = f.radius;
        uint64_t all = 14695981039346656037ull;
        // 0: the river spot, 1..3: other places on the planet (mountains, coast, high latitude)
        const Vector3 at[4] = { s0terrain::DirAt(0.0f, 0.0f, R), Vector3Normalize({ 0.3f, 0.5f, 0.81f }),
                                Vector3Normalize({ -0.7f, 0.2f, -0.68f }), Vector3Normalize({ 0.1f, -0.9f, 0.42f }) };
        for (int site = 0; site < 4; ++site) {
            uint64_t h = 14695981039346656037ull;
            double total = 0.0, worst = 0.0;
            const int side = site == 0 ? 3 : 2;
            const float floorM = std::floor(f.elevation(at[site], 0.0f) - 96.0f);
            for (int cy = 0; cy < side; ++cy)
                for (int cx = 0; cx < side; ++cx) {
                    s0terrain::Rect r;
                    r.frame = s0terrain::FrameAt(at[site]);
                    r.i0 = (cx - 1) * 64 - (site == 0 ? 32 : 0); r.j0 = (cy - 1) * 64 - (site == 0 ? 32 : 0); r.nx = r.ny = 64;
                    r.floorM = floorM; r.nz = 256;
                    s0terrain::Table t;
                    std::string why;
                    const auto t0 = std::chrono::steady_clock::now(); // wall-clock: a metric
                    if (!c.check("samples", s0terrain::SampleGround(f, nullptr, r, t, &why), why)) return true;
                    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); // wall-clock: a metric
                    total += ms; worst = std::max(worst, ms);
                    HashTable(h, t);
                    HashTable(all, t);
                }
            const int n = side * side;
            char b[200];
            std::snprintf(b, sizeof b, "site %d: %d chunks mean %.1f worst %.1f ms | hash %016llx", site, n, total / n, worst, (unsigned long long)h);
            c.note(b);
        }
        { // a dug pit and a built roof by the river, voids counted
            s0terrain::Rect r = s0terrain::Centred(at[0], 64, 64);
            r.countVoids = true;
            s0terrain::Table nat, t;
            std::string why;
            if (!c.check("natural", s0terrain::SampleGround(f, nullptr, r, nat, &why), why)) return true;
            TerrainDeltasBuilder bl{ TerrainDeltas{} };
            const float bed = nat.floorM + (float)((double)nat.bedUm[(size_t)50 * 64 + 32] * 1e-6);
            TerrainEdit roof{ Vector3Scale(nat.columnDir(32, 50, R), R + bed + 8.0f), 2.5f, 1.0f };
            roof.fill = true;
            bl.apply(roof, f);
            const float low = nat.floorM + (float)((double)nat.bedUm[(size_t)10 * 64 + 32] * 1e-6);
            bl.apply(TerrainEdit{ Vector3Scale(nat.columnDir(32, 10, R), R + low), 3.0f, -1.0f, true }, f);
            if (!c.check("edited", s0terrain::SampleGround(f, bl.finish().get(), r, t, &why), why)) return true;
            uint64_t h = 14695981039346656037ull;
            HashTable(h, nat);
            HashTable(h, t);
            char m[96];
            std::snprintf(m, sizeof m, "dug hash %016llx filled %d", (unsigned long long)h, t.filledColumns);
            c.note(m);
        }
        char b[64];
        std::snprintf(b, sizeof b, "all hash %016llx", (unsigned long long)all);
        c.note(b);
        return true;
    });
}
