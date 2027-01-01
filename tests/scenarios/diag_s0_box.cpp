// diag/s0-box (#6503, temporary, never merge): S0 region boxes over the home planet (--seed): the deepest ground, 300 ocean
// points' sea level, and the floor / layers / stamp of ocean and coast regions (compare before and after).
#include "scenario.h"
#include "rivers.h"
#include "s0source.h"
#include "voxel.h"
#include "bodies.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace {
constexpr int K = s0sites::kChunk, kR1 = 1024;

void Diag(ScenarioCtx& sc) {
    const PlanetField& f = *sc.field;
    const std::shared_ptr<const PlanetField> pf = std::dynamic_pointer_cast<const PlanetField>(sc.body->field);
    const unsigned seed = sc.body->seed;
    // the deepest ground: a spiral of 3,000,000 points, then a walk down from the deepest
    constexpr int N = 1000; // the deepest-ground search is not needed here
    Vector3 low{ 0, 1, 0 };
    float lowE = 1e9f, highE = -1e9f;
    for (int n = 0; n < N; ++n) {
        const float y = 1.0f - 2.0f * ((float)n + 0.5f) / N, r = std::sqrt(std::max(0.0f, 1.0f - y * y)), t = 2.399963f * (float)n;
        const Vector3 d{ r * std::cos(t), y, r * std::sin(t) };
        const float e = f.elevation(d, 0.0f);
        if (e < lowE) { lowE = e; low = d; }
        highE = std::max(highE, e);
    }
    for (float step = 64.0f; step >= 1.0f; step *= 0.5f)
        for (bool moved = true; moved;) {
            moved = false;
            const s0terrain::Frame fr = s0terrain::FrameAt(low);
            for (const Vector3& o : { fr.east, Vector3Negate(fr.east), fr.north, Vector3Negate(fr.north) }) {
                const Vector3 d = Vector3Normalize(Vector3Add(low, Vector3Scale(o, step / f.radius)));
                const float e = f.elevation(d, 0.0f);
                if (e < lowE) { lowE = e; low = d; moved = true; }
            }
        }
    {
        const s0source::Region r = s0source::FitRegion(f, low, kR1, kR1);
        printf("BOX %u DEEPEST %.1f m at %.6f,%.6f,%.6f; its region floor %.0f layers %d top %.0f clipped %d; highest ground %.1f\n",
               seed, lowE, low.x, low.y, low.z, r.floorM, r.layers, r.floorM + (float)r.layers, (int)r.clipped, highE);
    }
    uint64_t x = 0x9e3779b97f4a7c15ull ^ seed;
    auto rnd = [&x] { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return (float)((x >> 11) % 2000001) / 1000000.0f - 1.0f; };
    int ocean = 0, coast = 0, under = 0, wrongPts = 0, noWet = 0, clippedN = 0, maxLayers = 0;
    int64_t wrongCols = 0, cols = 0;
    float deepSpot = 0;
    int64_t hist[3][3] = {};
    int shown[3] = {}, atPoint = 0, atPointWrong = 0;
    for (int n = 0; n < 2000000 && (ocean < 300 || coast < 300); ++n) {
        Vector3 d{ rnd(), rnd(), rnd() };
        const float len = Vector3Length(d);
        if (len < 0.1f || len > 1.0f) continue;
        d = Vector3Scale(d, 1.0f / len);
        const float e = f.elevation(d, 0.0f);
        const bool isOcean = e <= -1.0f && ocean < 300;
        const bool isCoast = !isOcean && std::fabs(e) < 4.0f && coast < 300;
        if (!isOcean && !isCoast) continue;
        const s0source::Region r = s0source::FitRegion(f, d, kR1, kR1);
        const float top = r.floorM + (float)r.layers;
        clippedN += r.clipped;
        maxLayers = std::max(maxLayers, r.layers);
        float hi = -1e9f;
        for (int j = 0; j <= r.ny; j += 32)
            for (int i = 0; i <= r.nx; i += 32) hi = std::max(hi, f.elevation(s0source::ColumnDir(r, i, j, f.radius), 0.0f));
        printf("ST %u %c %d hi %.0f floor %.0f layers %d stamp %016llx\n", seed, isOcean ? 'o' : 'c', isOcean ? ocean : coast, hi, r.floorM,
               r.layers, (unsigned long long)s0source::Stamp(pf, r));
        if (isCoast) { ++coast; continue; }
        ++ocean;
        under += top < 0;
        if (hi < -40.0f && e < deepSpot) {
            deepSpot = e;
            printf("BOX %u SPOT %.6f,%.6f,%.6f ground %.1f hi %.0f\n", seed, d.x, d.y, d.z, e, hi);
        }
        // the sea in the middle chunk and four round the region: every column whose ground is under the sea stands at 0
        std::string why;
        const auto src = s0source::Make(pf, nullptr, r, &why);
        if (!src) { printf("BOX %u no source: %s\n", seed, why.c_str()); continue; }
        std::vector<s0sites::Column> c((size_t)K * K);
        const int m = r.nx / (2 * K), far = r.nx / K - 1;
        int64_t wrong = 0, wet = 0;
        for (const auto& [cx, cy] : { std::pair{ m, m }, std::pair{ 0, 0 }, std::pair{ far, 0 }, std::pair{ 0, far }, std::pair{ far, far } }) {
            src->chunk(cx, cy, c.data());
            for (const s0sites::Column& q : c) {
                const double bed = (double)r.floorM + (double)q.bedUm * 1e-6;
                if (bed > -0.05 || q.flow != s0sites::Flow::None) continue;
                ++wet;
                const bool bad = std::fabs(bed + (double)q.depthUm * 1e-6) > 0.01;
                wrong += bad;
                const size_t at = (size_t)(&q - c.data());
                if (bad) {
                    const Vector3 cd = s0source::ColumnDir(r, cx * K + (int)(at % K), cy * K + (int)(at / K), f.radius);
                    const PlanetField::WaterSource ws = f.waterSourceAt(cd);
                    const int kind = q.depthUm == 0 ? 0 : bed + (double)q.depthUm * 1e-6 > 0.0 ? 2 : 1;
                    ++hist[kind][ws.kind ? (ws.level < 0.0f ? 1 : 2) : 0];
                    if (shown[kind] < 6) {
                        ++shown[kind];
                        printf("BOX %u BAD kind %d col %d,%d bed %.2f depth %.2f elev %.2f source %d level %.2f\n", seed, kind, cx, cy, bed,
                               (double)q.depthUm * 1e-6, f.elevation(cd, 0.0f), (int)ws.kind, ws.level);
                    }
                }
                if (cx == m && cy == m && at == 0) { ++atPoint; atPointWrong += bad; } // the column at the point
            }
        }
        cols += wet;
        wrongCols += wrong;
        wrongPts += wrong > 0;
        noWet += wet == 0;
    }
    printf("BOX %u ocean points %d: box ends under sea level %d, points with a wrong sea level %d (columns %lld of %lld sea columns), "
           "no sea column %d; coast points %d; clipped %d, most layers %d\n",
           seed, ocean, under, wrongPts, (long long)wrongCols, (long long)cols, noWet, coast, clippedN, maxLayers);
    printf("BOX %u at the point: %d of %d wrong; wrong columns by kind (dry, under, over) x source (none, level<0, level>=0):", seed,
           atPointWrong, atPoint);
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) printf(" %lld", (long long)hist[a][b]);
    printf("\n");
    fflush(stdout);
}
} // namespace

SCENARIO("diag/s0-box") {
    s.tags = { "water" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 850.0;
    s.record = false;
    s.step("boxes", 800.0, [](ScenarioCtx& c) {
        Diag(c);
        return true;
    });
}
