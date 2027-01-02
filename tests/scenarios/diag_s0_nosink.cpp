// diag/s0-nosink-count (#6916, diagnostic only, never merged): of river mouths, in how many does the 256x256 window
// centred on the mouth have a river column leaving by an edge (major or minor direction), which makes `toSea` empty in
// Site::Build and so `b.sea` empty -- the first settle then has no sea sink. No water run: only source chunk sampling.
#include "scenario.h"
#include "rivers.h"
#include "s0sites.h"
#include "s0source.h"
#include "voxel.h"
#include <raymath.h>
#include <algorithm>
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

        // Mouths in forEachLink order: upstream end above sea level, downstream end under it, not in a lake.
        std::vector<RiverNetwork::Link> mouths;
        net->forEachLink([&](const RiverNetwork::Link& l) {
            if (!l.inLake && l.la > 0.1f && l.lb < -0.3f) mouths.push_back(l); // levels in m above sea level
        });
        const int total = (int)mouths.size();
        const int take = std::min(total, 40); // a sample of at least 30 per seed if all is too slow

        static const s0sites::Flow out[4] = { s0sites::Flow::West, s0sites::Flow::East, s0sites::Flow::South, s0sites::Flow::North };
        int sampled = 0, skipped = 0, noSink = 0;
        int sideCross[4] = {}; // mouths with a crossing on each side (West, East, South, North)
        for (int m = 0; m < take; ++m) {
            const RiverNetwork::Link& l = mouths[(size_t)m];
            const Vector3 dir = Vector3Normalize(l.b); // b: the downstream (mouth) end
            const s0source::Region reg = s0source::FitRegion(f, dir, 256, 256);
            std::string why;
            const auto src = s0source::Make(field, nullptr, reg, &why);
            if (!src) { ++skipped; continue; } // count it, do not sample it

            // The 16 chunks of the 256x256 window, indexed j*256+i.
            std::vector<s0sites::Column> col(256 * 256);
            std::vector<s0sites::Column> buf(64 * 64);
            for (int cy = 0; cy < 4; ++cy)
                for (int cx = 0; cx < 4; ++cx) {
                    src->chunk(cx, cy, buf.data());
                    for (int y = 0; y < 64; ++y)
                        for (int x = 0; x < 64; ++x)
                            col[(size_t)(cy * 64 + y) * 256 + (cx * 64 + x)] = buf[(size_t)y * 64 + x];
                }
            ++sampled;

            // The anyCrossOut test of Site::Build, replicated: non-corner edge columns only, major or minor direction.
            int mask = 0;
            for (int s = 0; s < 4; ++s) {
                bool crosses = false;
                for (int p = 1; p < 255; ++p) {
                    const int i = s == 0 ? 0 : s == 1 ? 255 : p;
                    const int j = s == 2 ? 0 : s == 3 ? 255 : p;
                    const s0sites::Column& cc = col[(size_t)j * 256 + i];
                    crosses |= cc.flow == out[s] || cc.cross == out[s];
                }
                if (crosses) { mask |= 1 << s; ++sideCross[s]; }
            }
            noSink += mask != 0; // any crossing on any side: toSea stays empty
        }

        c.note("mouths found " + std::to_string(total) + ", sampled " + std::to_string(sampled) + ", skipped "
               + std::to_string(skipped) + ", no-sink " + std::to_string(noSink));
        c.note("per-side crossings W " + std::to_string(sideCross[0]) + " E " + std::to_string(sideCross[1]) + " S "
               + std::to_string(sideCross[2]) + " N " + std::to_string(sideCross[3]));
        c.metric("mouths found", (double)total);
        c.metric("mouths sampled", (double)sampled);
        c.metric("mouths skipped", (double)skipped);
        c.metric("no-sink mouths", (double)noSink);
        c.metric("crossings west", (double)sideCross[0]);
        c.metric("crossings east", (double)sideCross[1]);
        c.metric("crossings south", (double)sideCross[2]);
        c.metric("crossings north", (double)sideCross[3]);
        c.check("at least 30 mouths sampled or all mouths taken", sampled >= 30 || sampled == total,
                "sampled " + std::to_string(sampled) + " of " + std::to_string(total));
        c.check("no-sink count within sampled", noSink <= sampled,
                std::to_string(noSink) + " of " + std::to_string(sampled));
        return true;
    });
}
