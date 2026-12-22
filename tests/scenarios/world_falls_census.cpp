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
#include <cstdio>
#include <filesystem>
#include <string>
#include <thread>
#include <vector>

namespace {
using CP = RiverNetwork::CensusPiece;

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
    printf("CMETA,radius %.0f,seed %u,pieces %d,strata scale %.4f\n", R, seed, N, scl);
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
