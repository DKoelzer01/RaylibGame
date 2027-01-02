// diag/s0-nosink-count (#6916, diagnostic only, never merged): of river mouths, in how many does the 256x256 window
// centred on the mouth have a river column leaving by an edge (major or minor direction), which makes `toSea` empty in
// Site::Build and so `b.sea` empty -- the first settle then has no sea sink. No water run: only source chunk sampling.
// A mouth: the first point along a river's centreline, at a river level of at most 0.5 m, where the generated ground
// under the channel AND 15 m outside both its banks is under sea level (the link ends are offshore sea-cell centres).
#include "scenario.h"
#include "rivers.h"
#include "s0sites.h"
#include "s0source.h"
#include "voxel.h"
#include <raymath.h>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <thread>
#include <string>
#include <vector>

SCENARIO("diag/s0-nosink-count") {
    s.world = ScenarioWorld::Planet;
    s.record = false;
    s.timeout = 900.0;
    s.step("count", 900.0, [](ScenarioCtx& c) {
        // the field lives as long as the scenario: an alias with no owner
        const std::shared_ptr<const PlanetField> field(std::shared_ptr<const PlanetField>(), c.field);
        const PlanetField& f = *field;
        const RiverNetwork* net = f.rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        const float R = f.radius;

        std::vector<Vector3> mouths;
        int links = 0;
        net->forEachLink([&](const RiverNetwork::Link& l) {
            if (l.inLake || std::min(l.la, l.lb) > 0.5f) return;
            ++links;
            const Vector3 run = Vector3Subtract(l.b, l.a);
            const float len = Vector3Length(run);
            if (len < 1.0f) return;
            auto inSea = [&](float t) {
                const Vector3 at = Vector3Lerp(l.a, l.b, t);
                if (f.elevation(Vector3Normalize(at), 0.0f) >= 0.0f) return false;
                const float off = 0.5f * (l.wa + (l.wb - l.wa) * t) + 15.0f;
                const Vector3 side = Vector3Scale(Vector3Normalize(Vector3CrossProduct(run, at)), off);
                return f.elevation(Vector3Normalize(Vector3Add(at, side)), 0.0f) < 0.0f
                       && f.elevation(Vector3Normalize(Vector3Subtract(at, side)), 0.0f) < 0.0f;
            };
            const float step = 4.0f / len;
            bool was = inSea(-step);
            for (float t = 0.0f; t < 1.0f; t += step) {
                const bool is = inSea(t);
                const float level = l.la + (l.lb - l.la) * t;
                if (is && !was && level <= 0.5f) {
                    const Vector3 dir = Vector3Normalize(Vector3Lerp(l.a, l.b, t));
                    bool near = false;
                    for (const Vector3& m : mouths) near |= Vector3Distance(m, dir) * R < 256.0f;
                    if (!near) mouths.push_back(dir);
                }
                was = is;
            }
        });
        const int total = (int)mouths.size();
        printf("nosink: %d links at sea level, %d mouths\n", links, total);
        // A fixed shuffle, so a run cut off by the time budget is still a sample of the whole planet
        uint32_t x = 12345u;
        for (int m = total - 1; m > 0; --m) {
            x = x * 1664525u + 1013904223u;
            std::swap(mouths[(size_t)m], mouths[(size_t)((x >> 8) % (uint32_t)(m + 1))]);
        }
        const double budget = getenv("DIAG_BUDGET_S") ? atof(getenv("DIAG_BUDGET_S")) : 600.0;
        const auto start = std::chrono::steady_clock::now();

        static const s0sites::Flow out[4] = { s0sites::Flow::West, s0sites::Flow::East, s0sites::Flow::South, s0sites::Flow::North };
        int sampled = 0, skipped = 0, withSea = 0, noSink = 0, noSinkMajor = 0, noRiver = 0, noSea = 0;
        int sideCross[4] = {}; // mouths with sea and a crossing on each side (West, East, South, North)
        for (int m = 0; m < total; ++m) {
            if (std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() > budget) break;
            const s0source::Region reg = s0source::FitRegion(f, mouths[(size_t)m], 256, 256);
            std::string why;
            const auto src = s0source::Make(field, nullptr, reg, &why);
            if (!src) { ++skipped; continue; }

            // The 16 chunks of the 256x256 window, indexed j*256+i.
            std::vector<s0sites::Column> col(256 * 256);
            std::atomic<int> next{ 0 };
            auto pull = [&] {
                std::vector<s0sites::Column> buf(64 * 64);
                for (int k; (k = next.fetch_add(1)) < 16;) {
                    const int cx = k % 4, cy = k / 4;
                    src->chunk(cx, cy, buf.data());
                    for (int y = 0; y < 64; ++y)
                        for (int x2 = 0; x2 < 64; ++x2) col[(size_t)(cy * 64 + y) * 256 + (cx * 64 + x2)] = buf[(size_t)y * 64 + x2];
                }
            };
            std::vector<std::thread> pool;
            for (int t = 0; t < 5; ++t) pool.emplace_back(pull);
            pull();
            for (std::thread& t : pool) t.join();
            ++sampled;

            const int64_t seaUm = -(int64_t)std::llround((double)reg.floorM * 1e6); // as s0world.cpp
            int sea = 0, river = 0;
            for (s0sites::Column& cc : col) {
                // Site::Build's OffBox: outside the box no river facts
                if (cc.bedUm + cc.cutUm >= reg.layers * 1000000ll || (cc.bedUm + cc.cutUm < 0 && cc.bedUm + cc.depthUm <= 0)) {
                    cc.flow = cc.cross = s0sites::Flow::None;
                    continue;
                }
                sea += cc.flow == s0sites::Flow::None && cc.depthUm > 0 && std::llabs(cc.bedUm + cc.depthUm - seaUm) <= 10000;
                river += cc.flow != s0sites::Flow::None;
            }
            // The anyCrossOut test of Site::Build, replicated: non-corner edge columns only, major or minor direction.
            int mask = 0;
            bool major = false;
            for (int s = 0; s < 4; ++s)
                for (int p = 1; p < 255; ++p) {
                    const int i = s == 0 ? 0 : s == 1 ? 255 : p;
                    const int j = s == 2 ? 0 : s == 3 ? 255 : p;
                    const s0sites::Column& cc = col[(size_t)j * 256 + i];
                    if (cc.flow == out[s] || cc.cross == out[s]) mask |= 1 << s;
                    major |= cc.flow == out[s];
                }
            noRiver += river == 0;
            if (sea == 0) ++noSea;
            else {
                ++withSea;
                noSink += mask != 0;
                noSinkMajor += major;
                for (int s = 0; s < 4; ++s) sideCross[s] += (mask >> s) & 1;
            }
            printf("nosink: mouth %d: sea %d river %d mask %d major %d\n", m, sea, river, mask, major ? 1 : 0);
            fflush(stdout);
        }

        printf("nosink: RESULT mouths %d sampled %d skipped %d nosea %d noriver %d withsea %d nosink %d nosinkmajor %d sides W %d E %d S %d N %d\n",
               total, sampled, skipped, noSea, noRiver, withSea, noSink, noSinkMajor, sideCross[0], sideCross[1], sideCross[2], sideCross[3]);
        c.metric("mouths found", (double)total);
        c.metric("mouths sampled", (double)sampled);
        c.metric("windows with sea", (double)withSea);
        c.metric("no-sink mouths", (double)noSink);
        c.check("at least 30 mouths sampled or all mouths taken", sampled >= 30 || sampled == total,
                "sampled " + std::to_string(sampled) + " of " + std::to_string(total));
        return true;
    });
}
