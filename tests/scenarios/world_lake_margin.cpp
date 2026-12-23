// tmp (#5828): dry channel samples and standing water in every lake margin, with each part of the fix.
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include <raymath.h>
#include <algorithm>
#include <cstdio>
#include <vector>

extern int gTmpLakeRiver;

SCENARIO("world/lake-margin") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_LOAD_TIMEOUT_S", "20" } };
    s.timeout = 900.0;
    s.record = false;
    s.step("measure", 900.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const RiverNetwork* net = f.rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        constexpr float kNone = PlanetField::kNoWater;
        auto margin = [&](Vector3 d) { float lv = 0, lo = 0; return net->lakeAt(d, lv, lo) && lo > 0.0f && lo < RiverNetwork::kLakeMargin; };
        std::vector<RiverNetwork::Link> all;
        net->forEachLink([&](const RiverNetwork::Link& l) {
            if (l.inLake) return;
            if (margin(Vector3Normalize(l.a)) || margin(Vector3Normalize(l.b)) || margin(Vector3Normalize(Vector3Lerp(l.a, l.b, 0.5f)))) all.push_back(l);
        });
        const size_t stride = std::max<size_t>(1, all.size() / 600);
        printf("margin: %zu links touch a lake margin, every %zu measured\n", all.size(), stride);
        for (int mode : { 0, 1, 2, 3, 7 }) {
            gTmpLakeRiver = mode;
            long n[3] = {}, dry[3] = {}, pts = 0, wet = 0, toDry = 0, toWet = 0, sect = 0, sectBad = 0;
            float worst = 0.0f;
            for (size_t k = 0; k < all.size(); k += stride) {
                const RiverNetwork::Link& l = all[k];
                const Vector3 a = Vector3Normalize(l.a), b = Vector3Normalize(l.b);
                const float len = Vector3Distance(a, b) * f.radius;
                if (len < 0.5f) continue;
                const float slope = (l.la - l.lb) / len;
                const int cls = slope < 0.03f ? 0 : slope < 0.10f ? 1 : 2;
                const Vector3 along = Vector3Normalize(b - a);
                const int steps = std::max(1, (int)(len / 3.0f));
                for (int i = 0; i < steps; ++i) {
                    const float u = (i + 0.5f) / steps;
                    const Vector3 m = Vector3Normalize(Vector3Lerp(a, b, u));
                    if (!margin(m)) continue;
                    const Vector3 side = Vector3Normalize(Vector3CrossProduct(m, along));
                    const float half = 0.5f * (l.wa + (l.wb - l.wa) * u);
                    for (float off : { -0.5f, 0.0f, 0.5f }) {
                        const Vector3 d = Vector3Normalize(m + side * (off * half / f.radius));
                        const float w = f.waterElevation(d, 1.0f);
                        ++n[cls];
                        dry[cls] += w == kNone || f.elevation(d, 1.0f) >= w;
                    }
                    if (i % 4) continue;
                    // A patch across the channel and both banks: water over 1 m deep beside a surface over 1 m lower.
                    ++sect;
                    bool bad = false;
                    const int R = (int)half + 16;
                    for (int x = -R; x <= R; ++x) {
                        auto at = [&](int ax, int ay, float& w, float& h) {
                            const Vector3 d = Vector3Normalize(m + side * ((float)ax / f.radius) + along * ((float)ay / f.radius));
                            w = f.waterElevation(d, 1.0f);
                            h = f.elevation(d, 1.0f);
                        };
                        float w, h;
                        at(x, 0, w, h);
                        ++pts;
                        if (w == kNone || w - h <= 1.0f) continue;
                        ++wet;
                        float open = 0.0f;
                        bool openWet = false;
                        const int nb[4][2] = { { x + 1, 0 }, { x - 1, 0 }, { x, 1 }, { x, -1 } };
                        for (auto& q : nb) {
                            float w2, h2;
                            at(q[0], q[1], w2, h2);
                            const bool isWet = w2 != kNone && w2 > h2;
                            const float top = isWet ? w2 : h2;
                            if (w - top > open) { open = w - top; openWet = isWet; }
                        }
                        if (open <= 1.0f) continue;
                        (openWet ? toWet : toDry) += 1;
                        worst = std::max(worst, open);
                        bad = true;
                    }
                    sectBad += bad;
                }
            }
            for (int k = 0; k < 3; ++k)
                printf("margin: mode %d slope %d: n %ld dry %ld (%.1f%%)\n", mode, k, n[k], dry[k], n[k] ? 100.0 * dry[k] / n[k] : 0.0);
            printf("margin: mode %d sheets: cross-sections %ld with a step %ld | points %ld wet %ld, step to dry %ld, step to lower water %ld, worst %.1f m\n",
                   mode, sect, sectBad, pts, wet, toDry, toWet, worst);
            fflush(stdout);
        }
        gTmpLakeRiver = 0;
        return true;
    });
}
