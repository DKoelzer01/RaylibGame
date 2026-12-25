// world/s0-first-window-* (#5854): the first S0 window that goes live after its tick budget, at three sites, without the game
// loop: s0sites::Site on a job system, built with the budget and, to compare, without one (today's settled window). Logged
// (stdout, "S0FIRST"): how far the two are apart column by column, the fastest column level change over the first 60 s live
// (inside and outside 3D boxes), the columns that differ by more than 5 cm as they go on, the live tick from which the river
// is steady by the settle's own test (at most 20000) and the mass error. A measurement; "local": it settles for minutes.
#include "scenario.h"
#include "jobsystem.h"
#include "rivers.h"
#include "s0source.h"
#include "s0terrain.h"
#include "swe_tier.h"
#include "voxel.h"
#include "bodies.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <thread>
#include <vector>

namespace {

struct Surface { std::vector<int64_t> um; std::vector<uint8_t> wet, box; };

Surface Read(const swe::Hybrid& w, int W) {
    Surface s{ std::vector<int64_t>((size_t)W * W, 0), std::vector<uint8_t>((size_t)W * W, 0), std::vector<uint8_t>((size_t)W * W, 0) };
    for (int j = 0; j < W; ++j)
        for (int i = 0; i < W; ++i) {
            const size_t q = (size_t)j * W + i;
            const int64_t d = w.columnWaterUm(i, j);
            s.um[q] = w.bedUm(i, j) + d;
            s.wet[q] = d > 20000;
            s.box[q] = w.boxAt(i, j) >= 0;
        }
    return s;
}

void Measure(ScenarioCtx& c, const std::string& name, Vector3 dir) {
    const std::shared_ptr<const PlanetField> field(std::shared_ptr<const PlanetField>(), c.field);
    const s0source::Region reg = s0source::FitRegion(*field, dir, 1024, 1024);
    std::string why;
    const auto src = s0source::Make(field, nullptr, reg, &why);
    if (!c.check(name + ": a source", src != nullptr, why)) return;
    int px = 0, py = 0;
    if (!c.check(name + ": in the region", s0source::ColumnOf(reg, dir, field->radius, px, py))) return;
    JobSystem js;
    s0sites::Config cfg = reg.config();
    const int W = cfg.window;
    auto build = [&](s0sites::Site& s) {
        const double start = GetTime(); // wall-clock: a metric and a hang guard
        do {
            s.update(px, py);
            if (!s.building()) break;
            std::this_thread::sleep_for(std::chrono::milliseconds(20));
        } while (GetTime() - start < 1500.0); // wall-clock: a hang guard
        return s.window() != nullptr;
    };
    s0sites::Site site(cfg, src, &js);
    if (!c.check(name + ": the budget window builds", build(site))) return;
    const int settle = site.lastSettleTicks();
    std::printf("S0FIRST %s: budget window after %d settle ticks\n", name.c_str(), settle);
    s0sites::Config full = cfg;
    full.budget2D = 0;
    Surface settled;
    {
        s0sites::Site ref(full, src, &js);
        if (!c.check(name + ": the settled window builds", build(ref))) return;
        std::printf("S0FIRST %s: settled window after %d settle ticks\n", name.c_str(), ref.lastSettleTicks());
        settled = Read(*ref.window(), W);
    }
    std::vector<uint8_t> river((size_t)W * W, 0);
    {
        constexpr int K = s0sites::kChunk;
        const int ox = site.originX(), oy = site.originY();
        std::vector<s0sites::Column> ch((size_t)K * K);
        for (int cy = oy / K; cy <= (oy + W - 1) / K; ++cy)
            for (int cx = ox / K; cx <= (ox + W - 1) / K; ++cx) {
                src->chunk(cx, cy, ch.data());
                for (int j = std::max(oy, cy * K); j < std::min(oy + W, (cy + 1) * K); ++j)
                    for (int i = std::max(ox, cx * K); i < std::min(ox + W, (cx + 1) * K); ++i)
                        river[(size_t)(j - oy) * W + (i - ox)] = ch[(size_t)(j - cy * K) * K + (i - cx * K)].flow != s0sites::Flow::None;
            }
    }
    const Surface first = Read(*site.window(), W);
    std::vector<size_t> far; // over 5 cm from the settled window at the swap
    auto compare = [&](int tick, const Surface& now) {
        std::vector<int64_t> d;
        int64_t over2 = 0, over5 = 0, over20 = 0, inBox = 0;
        for (int j = 1; j < W - 1; ++j)
            for (int i = 1; i < W - 1; ++i) {
                const size_t q = (size_t)j * W + i;
                if (!now.wet[q] || !settled.wet[q]) continue;
                const int64_t x = std::llabs(now.um[q] - settled.um[q]);
                d.push_back(x);
                over2 += x > 20000;
                over5 += x > 50000;
                over20 += x > 200000;
                inBox += x > 50000 && now.box[q];
                if (tick == 0 && x > 50000) far.push_back(q);
            }
        if (d.empty()) return;
        std::sort(d.begin(), d.end());
        std::printf("S0FIRST %s: live tick %d against settled: %zu columns, p95 %.2f cm, max %.1f cm, over 2/5/20 cm %lld/%lld/%lld (%lld of the over-5 in a box)\n",
                    name.c_str(), tick, d.size(), d[d.size() * 95 / 100] * 1e-4, d.back() * 1e-4, (long long)over2, (long long)over5,
                    (long long)over20, (long long)inBox);
    };
    compare(0, first);
    auto printFar = [&](int tick, const Surface& now) {
        int n = 0;
        for (const size_t q : far) {
            if (++n > 12) break;
            std::printf("S0FIRST %s: live tick %d column (%d, %d) box %d wet %d: %.1f cm from settled\n", name.c_str(), tick,
                        (int)(q % W), (int)(q / W), (int)now.box[q], (int)now.wet[q], (now.um[q] - settled.um[q]) * 1e-4);
        }
    };
    printFar(0, first);
    // near: a box within 4 columns (the box, a fall and what spills from it)
    auto nearBox = [&](const Surface& s, int i, int j) {
        for (int y = std::max(0, j - 4); y <= std::min(W - 1, j + 4); ++y)
            for (int x = std::max(0, i - 4); x <= std::min(W - 1, i + 4); ++x)
                if (s.box[(size_t)y * W + x]) return true;
        return false;
    };
    Surface last = first;
    std::vector<float> open, boxed;    // cm/s, one a column: its fastest second in the 60
    std::vector<float> most((size_t)W * W, 0.0f);
    int64_t blockSum = 0, prev = -1, change = -1;
    int calm = 0, steadyAt = -1;
    int64_t worstMass = 0;
    for (int t = 1; t <= 20000; ++t) {
        site.update(px, py);
        if (!site.tick()) { std::this_thread::sleep_for(std::chrono::milliseconds(5)); --t; continue; }
        if (t % 40) continue;
        const swe::Hybrid& w = *site.window();
        worstMass = std::max(worstMass, (int64_t)std::llabs(site.massErrorUm()));
        for (size_t q = 0; q < river.size(); ++q)
            if (river[q]) blockSum += w.columnWaterUm((int)(q % W), (int)(q / W));
        if (t <= 2400) {
            const Surface now = Read(w, W);
            for (size_t q = 0; q < most.size(); ++q)
                if (now.wet[q] && last.wet[q]) most[q] = std::max(most[q], (float)(std::llabs(now.um[q] - last.um[q]) * 1e-4));
            last = now;
            if (t == 200 || t == 400 || t == 1200 || t == 2400) { compare(t, now); printFar(t, now); }
            if (t == 2400) {
                for (int j = 1; j < W - 1; ++j)
                    for (int i = 1; i < W - 1; ++i)
                        if (now.wet[(size_t)j * W + i]) (nearBox(now, i, j) ? boxed : open).push_back(most[(size_t)j * W + i]);
                for (auto* v : { &open, &boxed }) {
                    std::sort(v->begin(), v->end());
                    const char* what = v == &open ? "away from boxes" : "at boxes";
                    if (v->empty()) { std::printf("S0FIRST %s: speed %s: no columns\n", name.c_str(), what); continue; }
                    std::printf("S0FIRST %s: fastest 1 s level change in 60 s, %s: %zu columns, p95 %.2f, p99.9 %.2f, max %.2f cm/s, over 5 cm/s %lld\n",
                                name.c_str(), what, v->size(), (*v)[v->size() * 95 / 100], (*v)[v->size() * 999 / 1000], v->back(),
                                (long long)std::count_if(v->begin(), v->end(), [](float x) { return x > 5.0f; }));
                }
            }
        }
        if (t % 1200) continue;
        // s0sites' Steady test, on the live river's water
        const int64_t d = prev >= 0 ? std::llabs(blockSum - prev) : -1;
        const bool near = d >= 0 && change >= 0 && (d <= blockSum / 100000 || (d < change && (__int128)d * d * 200 <= (__int128)blockSum * (change - d)));
        calm = near ? calm + 1 : 0;
        std::printf("S0FIRST %s: live tick %d river water %lld um, block change %lld, calm %d, mass error %lld\n", name.c_str(), t,
                    (long long)blockSum, (long long)d, calm, (long long)worstMass);
        std::fflush(stdout);
        change = d;
        prev = blockSum;
        blockSum = 0;
        if (calm >= 2) { steadyAt = t; break; }
    }
    std::printf("S0FIRST %s: steady while live at tick %d (settled %d before the swap); worst mass error %lld um\n", name.c_str(),
                steadyAt, settle, (long long)worstMass);
    c.check(name + ": exact mass", worstMass == 0, std::to_string(worstMass));
    c.check(name + ": steady within 20000 live ticks", steadyAt > 0, std::to_string(steadyAt));
}

// the site of fluid/flow (seed 42): the nearest inland water 1.5 m+ deep, flat and wide, with a low shore
bool FlowSite(ScenarioCtx& c, Vector3& dir) {
    const PlanetField* pf = c.field;
    const Vector3 home = pf->findSpawnDir(c.body->seed);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), t2 = Vector3CrossProduct(t1, home);
    float best = 1e30f;
    for (float span = 3000.0f; span <= 12000.0f && best > 1e29f; span *= 2.0f)
        for (float e = -span; e <= span; e += 16.0f * span / 3000.0f)
            for (float n = -span; n <= span; n += 16.0f * span / 3000.0f) {
                const float dist = sqrtf(e * e + n * n);
                if (dist >= best) continue;
                const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Add(Vector3Scale(t1, e / pf->radius), Vector3Scale(t2, n / pf->radius))));
                const PlanetField::WaterSource ws = pf->waterSourceAt(d);
                if (!ws.kind || ws.kind == 3 || ws.level <= 2.0f || pf->elevation(d) > ws.level - 1.5f) continue;
                int wide = 0;
                bool flat = true;
                for (const Vector3& o : { t1, Vector3Negate(t1), t2, Vector3Negate(t2) }) {
                    const PlanetField::WaterSource wn = pf->waterSourceAt(Vector3Normalize(Vector3Add(d, Vector3Scale(o, 6.0f / pf->radius))));
                    if (!wn.kind) continue;
                    ++wide;
                    flat = flat && fabsf(wn.level - ws.level) < 0.3f;
                }
                if (wide < 2 || !flat) continue;
                for (const Vector3& o : { t1, Vector3Negate(t1), t2, Vector3Negate(t2) })
                    for (float sh = 2.0f; sh <= 25.0f; sh += 1.0f) {
                        const Vector3 q = Vector3Normalize(Vector3Add(d, Vector3Scale(o, sh / pf->radius)));
                        const float eq = pf->elevation(q);
                        if (pf->waterSourceAt(q).kind) continue;
                        if (eq > ws.level + 0.3f && eq < ws.level + 4.0f) { best = dist; dir = d; }
                        break;
                    }
            }
    return best < 1e29f;
}

void Scenario(ScenarioDef& s, const char* name, bool flow) {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.timeout = 3000.0;
    s.record = false;
    s.step("measure", 2900.0, [name, flow](ScenarioCtx& c) {
        Vector3 dir = s0terrain::DirAt(0.0f, 0.0f, c.field->radius);
        if (flow && !c.check("the fluid/flow site", FlowSite(c, dir))) return true;
        Measure(c, name, dir);
        return true;
    });
}

} // namespace

SCENARIO("world/s0-first-window-census") { Scenario(s, "census", false); }
SCENARIO("world/s0-first-window-flow") { Scenario(s, "flow", true); }
