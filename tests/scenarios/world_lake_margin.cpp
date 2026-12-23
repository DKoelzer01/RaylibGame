// tmp (#5828): dry channel samples and standing water in every lake margin, with each part of the fix.
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include <raymath.h>
#include <algorithm>
#include <cstdio>
#include <vector>

extern int gTmpLakeRiver;
extern float kLakeRiverStep, kLakeRiverFade;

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
        struct Cfg { int on; float step, fade; };
        const Cfg cfgs[] = { { 0, 1, 4 }, { 1, 1000, 0.01f }, { 1, 1000, 4 }, { 1, 1, 4 }, { 1, 2, 4 }, { 1, 4, 4 } };
        std::vector<float> off0;
        std::vector<float> offJump;
        for (int mode = 0; mode < 6; ++mode) {
            gTmpLakeRiver = cfgs[mode].on; kLakeRiverStep = cfgs[mode].step; kLakeRiverFade = cfgs[mode].fade;
            long n[3] = {}, dry[3] = {}, pts = 0, steps1 = 0, at = 0, ja = 0;
            long hist[6] = {}, jh[5] = {};
            float worstNew = 0.0f, worstJump = 0.0f;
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
                    for (float o : { -0.5f, 0.0f, 0.5f }) {
                        const Vector3 d = Vector3Normalize(m + side * (o * half / f.radius));
                        const float w = f.waterElevation(d, 1.0f);
                        ++n[cls];
                        dry[cls] += w == kNone || f.elevation(d, 1.0f) >= w;
                    }
                    if (i % 4) continue;
                    const int R = (int)half + 16;
                    for (int x = -R; x <= R; ++x) {
                        auto get = [&](int ax, int ay, float& w, float& h) {
                            const Vector3 d = Vector3Normalize(m + side * ((float)ax / f.radius) + along * ((float)ay / f.radius));
                            w = f.waterElevation(d, 1.0f);
                            h = f.elevation(d, 1.0f);
                        };
                        float w, h;
                        get(x, 0, w, h);
                        ++pts;
                        const bool deep = w != kNone && w > h;
                        float open = 0.0f, jump = 0.0f;
                        const int nb[4][2] = { { x + 1, 0 }, { x - 1, 0 }, { x, 1 }, { x, -1 } };
                        for (auto& q : nb) {
                            float w2, h2;
                            get(q[0], q[1], w2, h2);
                            jump = std::max(jump, std::fabs(h2 - h));
                            if (!deep) continue;
                            const float top = w2 != kNone && w2 > h2 ? w2 : h2;
                            open = std::max(open, w - top);
                        }
                        // as before: water over 1 m deep beside a surface over 1 m lower
                        steps1 += deep && w - h > 1.0f && open > 1.0f;
                        if (mode == 0) { off0.push_back(open); offJump.push_back(jump); }
                        else {
                            const float o0 = off0[at], j0 = offJump[ja];
                            if (open > o0 + 0.25f && open > 0.5f) {
                                ++hist[open <= 1.0f ? 0 : open <= 2.0f ? 1 : open <= 4.0f ? 2 : open <= 8.0f ? 3 : open <= 16.0f ? 4 : 5];
                                worstNew = std::max(worstNew, open);
                            }
                            if (jump > j0 + 0.5f) {
                                ++jh[jump <= 1.0f ? 0 : jump <= 2.0f ? 1 : jump <= 4.0f ? 2 : jump <= 8.0f ? 3 : 4];
                                worstJump = std::max(worstJump, jump);
                            }
                        }
                        ++at; ++ja;
                    }
                }
            }
            printf("margin: cfg %d (on %d step %.0f fade %.0f) dry %% %.1f / %.1f / %.1f | points %ld, 1 m steps %ld | new or grown water steps m <=1 %ld, 1-2 %ld, 2-4 %ld, 4-8 %ld, 8-16 %ld, >16 %ld, worst %.1f | grown ground jumps m <=1 %ld, 1-2 %ld, 2-4 %ld, 4-8 %ld, >8 %ld, worst %.1f\n",
                   mode, cfgs[mode].on, cfgs[mode].step, cfgs[mode].fade, 100.0 * dry[0] / n[0], 100.0 * dry[1] / n[1], 100.0 * dry[2] / n[2], pts, steps1,
                   hist[0], hist[1], hist[2], hist[3], hist[4], hist[5], worstNew, jh[0], jh[1], jh[2], jh[3], jh[4], worstJump);
            fflush(stdout);
        }
        gTmpLakeRiver = 0;
        return true;
    });
}
