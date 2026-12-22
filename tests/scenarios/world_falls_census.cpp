// SCRATCH (board #7068 A, not for staging): prints every river link and every waterfall of the planet with the raw measures
// the cause tests need; thresholds are applied offline. No terrain change.
#include "scenario.h"
#include "rivers.h"
#include "erosion.h"
#include "strata.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <string>
#include <thread>
#include <vector>

namespace {
using CP = RiverNetwork::CensusPiece;

// Column B (column-b-parameters.md in the census folder; offline only): per-bed hardness and sub-beds.
float Uni(uint64_t key) { // 0..1
    key += 0x9E3779B97F4A7C15ull;
    key = (key ^ (key >> 30)) * 0xBF58476D1CE4E5B9ull;
    key = (key ^ (key >> 27)) * 0x94D049BB133111EBull;
    return (float)((key ^ (key >> 31)) >> 40) / 16777216.0f;
}
float HardB(const StrataColumn& c, float h, float scl, unsigned seed, bool canyon) {
    const float sim = h / scl;
    const float base = Strata_Hardness(Strata_RockAt(c, sim, seed));
    if (c.province == 1) return base;
    const StrataBed bd = Strata_BedAt(c, sim, seed);
    const uint64_t bk = ((uint64_t)seed << 32) ^ ((uint64_t)c.province << 56) ^ ((uint64_t)(uint32_t)bd.index * 1000003ull);
    const float bed = std::clamp(base + 0.4f * Uni(bk) - 0.2f, 0.0f, 1.0f);
    if (canyon) return bed;
    const float pos = bd.frac * bd.thick * scl, median = c.province == 2 ? 10.0f : 8.0f;
    float top = 0.0f;
    uint64_t sk = bk;
    for (int i = 1; i < 400; ++i) {
        sk = bk ^ ((uint64_t)i * 0xD1B54A32D192ED03ull);
        const float n = sqrtf(-2.0f * logf(std::max(1e-6f, Uni(sk ^ 1)))) * cosf(2.0f * PI * Uni(sk ^ 2));
        top += std::clamp(median * expf(0.8f * n), 1.0f, 30.0f);
        if (top > pos) break;
    }
    const float chance = c.province == 2 ? 0.2f : c.province == 3 ? 0.15f : 0.3f;
    if (Uni(sk ^ 3) < chance) return c.province != 0 ? 0.2f : base >= 0.5f ? 0.1f : 0.65f;
    return std::clamp(bed + 0.2f * Uni(sk ^ 4) - 0.1f, 0.0f, 1.0f);
}
// A resistant cap (>= 0.5, at least `need` m) over rock softer by >= 0.3, the contact between lo and hi.
template <class H> bool Contact(H hard, float lo, float hi, float need) {
    float run = 0.0f, prev = 0.0f;
    for (float h = hi + 30.0f; h >= lo - 0.5f; h -= 0.25f) {
        const float v = hard(h);
        if (run >= need && v <= prev - 0.3f && h <= hi && h >= lo - 0.25f) return true;
        run = v >= 0.5f ? run + 0.25f : 0.0f;
        prev = v;
    }
    return false;
}
template <class H> bool Cap(H hard, float lo, float hi, float need) {
    float run = 0.0f;
    for (float h = hi + 10.0f; h >= lo; h -= 0.25f) {
        run = hard(h) >= 0.5f ? run + 0.25f : 0.0f;
        if (run >= need) return true;
    }
    return false;
}

void Census(const PlanetField& f) {
    const RiverNetwork* net = f.rivers();
    const std::vector<CP> P = net->censusPieces();
    const int N = (int)P.size();
    const float R = f.radius, scl = f.strataHeightScale();
    const unsigned seed = f.terrainSeed();
    std::vector<int> mainUp(N, -1);
    for (int k = 0; k < N; ++k) {
        const int d = P[k].down;
        if (d >= 0 && d != k && (mainUp[d] < 0 || P[k].q > P[mainUp[d]].q)) mainUp[d] = k;
    }
    auto len = [&](int k) { return Vector3Distance(P[k].a, P[k].b); };
    auto column = [&](Vector3 dir) { return f.strataColumn(dir); };
    auto hardAt = [&](const StrataColumn& c, float h) { return Strata_Hardness(Strata_RockAt(c, h / scl, seed)); };
    // The point `s` m along the river from the fall of link k (s < 0: upstream, up the main tributary; ends clamp).
    auto along = [&](int k, float s) {
        float x = P[k].fallT * len(k) + s;
        while (x < 0.0f && mainUp[k] >= 0) { k = mainUp[k]; x += len(k); }
        while (x > len(k) && P[k].down >= 0) { x -= len(k); k = P[k].down; }
        return Vector3Normalize(Vector3Lerp(P[k].a, P[k].b, std::clamp(x / std::max(0.01f, len(k)), 0.0f, 1.0f)));
    };
    const int T = 6;
    std::vector<std::string> rows(N), falls(N);
    std::vector<std::thread> pool;
    for (int t = 0; t < T; ++t) pool.emplace_back([&, t] {
        char buf[900];
        for (int k = t; k < N; k += T) {
            const CP& p = P[k];
            const Vector3 A = Vector3Normalize(p.a), B = Vector3Normalize(p.b);
            const float bed = p.la - p.da;
            float ra = 0, rb = 0;
            const float fa = Strata_FaultValue(Vector3Scale(A, R), seed, &ra), fb = Strata_FaultValue(Vector3Scale(B, R), seed, &rb);
            const float ca = f.canyonFault(A.x * R, A.y * R, A.z * R), cb = f.canyonFault(B.x * R, B.y * R, B.z * R);
            snprintf(buf, sizeof buf, "CP,%d,%d,%.6f,%.6f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%.3f,%.0f,%d,%.2f,%.2f,%.6f,%.6f,%.2f,%.2f,%.2f,%.2f\n",
                     k, p.down, asinf(A.y) * RAD2DEG, atan2f(A.z, A.x) * RAD2DEG, len(k), p.la, p.lb, p.wa * 2, p.wb * 2, p.da, p.fallT, p.q,
                     (int)p.inLake, hardAt(column(A), bed), hardAt(column(B), bed), ra >= 0.5f ? fa : 0.0f, rb >= 0.5f ? fb : 0.0f, ca, cb, p.poolR, hardAt(column(B), p.lb - p.db));
            rows[k] = buf;
            const StrataColumn cc = column(A); // the node's column and position, exact, for the offline re-solve
            char cbuf[300];
            snprintf(cbuf, sizeof cbuf, "CC,%d,%.9g,%.9g,%.9g,%d,%d,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g\n", k, A.x, A.y, A.z, (int)cc.province, (int)cc.hardShare,
                     cc.offset, cc.thick, cc.pinch, cc.caprock, ca, fa);
            rows[k] += cbuf;
            if (p.fallT < 0.0f) continue;
            const float drop = p.la - p.lb, half = p.wa + (p.wb - p.wa) * p.fallT, depth = p.da + (p.db - p.da) * p.fallT;
            const Vector3 lip = Vector3Normalize(Vector3Lerp(p.a, p.b, p.fallT));
            const Vector3 down = Vector3Normalize(Vector3Subtract(p.b, p.a));
            const StrataColumn col = column(lip);
            // Down the face, lip bed to foot bed every 0.25 m: the most a rock is softer than a resistant (>= 0.5) one over it.
            float capHard = -1.0f, contrast = 0.0f;
            for (float h = p.la - depth - 0.25f; h >= p.lb - depth - 0.25f; h -= 0.25f) {
                const float v = hardAt(col, h);
                if (v >= 0.5f) capHard = std::max(capHard, v);
                if (capHard >= 0.0f) contrast = std::max(contrast, capHard - v);
            }
            const RockType lipRock = Strata_RockAt(col, (p.la - depth - 0.25f) / scl, seed), footRock = Strata_RockAt(col, (p.lb - depth - 0.25f) / scl, seed);
            // The alcove record's own conditions (voxel.cpp GatherCaveSegs + AlcoveSegRecord).
            int alcove = 0;
            if (p.poolR > 0.0f && drop > 0.0f) {
                float h = (p.la + 12.0f) / scl;
                for (int i = 0; i < 8; ++i) {
                    const StrataBed bd = Strata_BedAt(col, h, seed);
                    if (bd.hard) { alcove = (h - bd.frac * bd.thick) * scl - p.la >= 0.5f && p.la - (p.lb + 2.0f) >= 0.5f; break; }
                    h += (1.0f - bd.frac) * bd.thick;
                }
            }
            // Cross-section 12 m below the lip: each side, the first ground 8 m over the lower water, and at the lip's level.
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(lip, down)), c = Vector3Normalize(lip + down * (12.0f / R));
            float wall[2] = { -1, -1 }, rim[2] = { -1, -1 };
            for (int s = 0; s < 2; ++s)
                for (float x = half; x <= half + 80.0f && (wall[s] < 0 || rim[s] < 0); x += 2.0f) {
                    const float g = f.elevation(Vector3Normalize(c + side * ((s ? x : -x) / R)), 0.0f);
                    if (wall[s] < 0 && g >= p.lb + 8.0f) wall[s] = x;
                    if (rim[s] < 0 && g >= p.la) rim[s] = x;
                }
            std::string r;
            snprintf(buf, sizeof buf, "CF,%d,%.6f,%.6f,%.2f,%.2f,%.2f,%.2f,%s,%s,%.2f,%d,%.1f,%.1f,%.1f,%.1f", k,
                     asinf(lip.y) * RAD2DEG, atan2f(lip.z, lip.x) * RAD2DEG, drop, p.la, 2 * half, contrast,
                     Strata_Item(lipRock), Strata_Item(footRock), p.poolR, alcove, wall[0], wall[1], rim[0], rim[1]);
            r = buf;
            const float at[6] = { -300, -200, -100, 100, 200, 300 };
            for (float s : at) { // fault value (region >= 0.5, else 0) and canyon weight along the river
                const Vector3 d = along(k, s);
                float reg = 0;
                const float v = Strata_FaultValue(Vector3Scale(d, R), seed, &reg);
                snprintf(buf, sizeof buf, ",%.6f,%.2f", reg >= 0.5f ? v : 0.0f, f.canyonFault(d.x * R, d.y * R, d.z * R));
                r += buf;
            }
            falls[k] = r + "\n";
        }
    });
    for (auto& th : pool) th.join();
    // Column A/B cause sites on every link of 4 km^2 and more: the drop above the graded profile, window w = 100 and 200 m.
    std::vector<std::string> sites(N);
    std::vector<std::thread> pool2;
    for (int t = 0; t < T; ++t) pool2.emplace_back([&, t] {
        struct At { int k; float x, got; };
        auto go = [&](int k, float x0, float d) { // d m along the river from x0 on link k
            float x = x0 + d;
            while (x < 0.0f && mainUp[k] >= 0) { k = mainUp[k]; x += len(k); }
            while (x > len(k) && P[k].down >= 0 && P[k].down != k) { x -= len(k); k = P[k].down; }
            const float cx = std::clamp(x, 0.0f, len(k));
            return At{ k, cx, fabsf(d - (x - cx)) };
        };
        auto level = [&](const At& a) {
            const CP& p = P[a.k];
            const float u = a.x / std::max(0.01f, len(a.k));
            return p.fallT >= 0.0f ? (u < p.fallT ? p.la : p.lb) : p.la + (p.lb - p.la) * u;
        };
        auto dirOf = [&](const At& a) { return Vector3Normalize(Vector3Lerp(P[a.k].a, P[a.k].b, a.x / std::max(0.01f, len(a.k)))); };
        char buf[300];
        // out: drop over the window and the part above the graded profile fitted over 200 m above and below.
        auto excess = [&](int k, float x, float w, float& drop) {
            const At u = go(k, x, -0.5f * w), d = go(k, x, 0.5f * w), uu = go(k, x, -0.5f * w - 200.0f), dd = go(k, x, 0.5f * w + 200.0f);
            drop = level(u) - level(d);
            const float g1 = uu.got - u.got, g2 = dd.got - d.got;
            float sum = 0.0f;
            int n = 0;
            if (g1 >= 20.0f) { sum += (level(uu) - level(u)) / g1; ++n; }
            if (g2 >= 20.0f) { sum += (level(d) - level(dd)) / g2; ++n; }
            return drop - w * (n ? sum / n : 0.0f);
        };
        auto canyonAt = [&](Vector3 d) { return f.canyonFault(d.x * R, d.y * R, d.z * R) > 0.3f; };
        for (int k = t; k < N; k += T) {
            const CP& p = P[k];
            if (p.inLake || p.q < 4e6f) continue;
            std::string r;
            for (int w : { 100, 200 }) {
                float drop = 0;
                const float x = 0.5f * len(k), ex = excess(k, x, (float)w, drop);
                if (ex > 5.0f) {
                    const At m{ k, x, 0 }, u = go(k, x, -0.5f * w), d = go(k, x, 0.5f * w), up = go(k, x, -100.0f);
                    const Vector3 dm = dirOf(m), du = dirOf(u), dd = dirOf(d), dc = dirOf(up);
                    const float hi = level(u) - p.da, lo = level(d) - p.da, need = std::max(2.0f, 0.2f * ex);
                    const StrataColumn col = column(dm), cap = column(dc);
                    const bool soft = canyonAt(dm), capSoft = canyonAt(dc);
                    const bool hosA = Contact([&](float h) { return hardAt(col, h); }, lo, hi, need);
                    const bool hosB = Contact([&](float h) { return HardB(col, h, scl, seed, soft); }, lo, hi, need);
                    float r1 = 0, r2 = 0;
                    const float v1 = Strata_FaultValue(Vector3Scale(du, R), seed, &r1), v2 = Strata_FaultValue(Vector3Scale(dd, R), seed, &r2);
                    const bool fault = r1 >= 0.5f && r2 >= 0.5f && v1 > 0.0f && v2 < 0.0f;
                    const bool enters = !canyonAt(du) && canyonAt(dd);
                    const bool canA = enters && Cap([&](float h) { return hardAt(cap, h); }, lo, hi, need);
                    const bool canB = enters && Cap([&](float h) { return HardB(cap, h, scl, seed, capSoft); }, lo, hi, need);
                    snprintf(buf, sizeof buf, "CS,%d,%d,%.2f,%.2f,%d,%d,%d,%d,%d\n", k, w, drop, ex, (int)hosA, (int)hosB, (int)fault, (int)canA, (int)canB);
                    r += buf;
                }
                // A tributary's junction inside the ice-age glaciers (erosion.cpp's rule): the window ends at the junction.
                if (p.down >= 0 && p.down != k && mainUp[p.down] != k) {
                    const At at = go(k, len(k), -0.5f * w);
                    float dropj = 0;
                    const float exj = excess(at.k, at.x, (float)w, dropj);
                    if (exj > 5.0f) {
                        const Vector3 j = Vector3Normalize(p.b);
                        PlanetField::tBakeInput = true;
                        const float h0 = f.profileLandHeight(j, 100.0f);
                        PlanetField::tBakeInput = false;
                        const float line = 900.0f * (1.0f - std::clamp((fabsf(j.y) - 0.3f) / 0.5f, 0.0f, 1.0f));
                        if (h0 > line) {
                            snprintf(buf, sizeof buf, "CH,%d,%d,%.2f,%.2f\n", k, w, dropj, exj);
                            r += buf;
                        }
                    }
                }
            }
            sites[k] = r;
        }
    });
    for (auto& th : pool2) th.join();
    for (const auto& r : sites) fputs(r.c_str(), stdout);
    printf("CMETA,radius %.9g,seed %u,pieces %d,strata scale %.9g\n", R, seed, N, scl);
    for (const auto& r : falls) fputs(r.c_str(), stdout);
    fflush(stdout);
    for (const auto& r : rows) fputs(r.c_str(), stdout);
    printf("CEND,%d\n", N);
    fflush(stdout);
}
}

SCENARIO("world/falls-census") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_LOAD_TIMEOUT_S", "20" } };
    s.timeout = 800.0;
    s.record = false;
    s.step("census", 800.0, [](ScenarioCtx& c) {
        if (!c.check("a river network", c.field->rivers() != nullptr)) return true;
        std::error_code ec; // keep the bake for the next run (the sandbox's checkout wipes saves/)
        std::filesystem::create_directories("/cache/census", ec);
        std::filesystem::copy_file(ErosionCachePath(), "/cache/census/" + std::to_string(c.field->terrainSeed()) + ".erosion", std::filesystem::copy_options::overwrite_existing, ec);
        printf("CMETA,bake %s copied %s\n", ErosionCachePath().c_str(), ec ? ec.message().c_str() : "ok");
        fflush(stdout);
        Census(*c.field);
        return true;
    });
}
