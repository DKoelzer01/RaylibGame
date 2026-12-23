// temporary count (wip only, Planner 8269): on three rivers, dry ground inside the inner 60% of the width and dry bars.
#include "scenario.h"
#include "rivers.h"
#include "s0terrain.h"
#include "voxel.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

SCENARIO("world/s0-drycount") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 900.0;
    s.record = false;
    s.step("count", 800.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const float R = f.radius;
        const RiverNetwork* net = f.rivers();
        std::vector<Vector3> pts;
        net->forEachCentrePoint(40.0f, [&](Vector3 d, float level, float) { if (level > 20.0f) pts.push_back(d); });
        const float lo[3] = { 2.0f, 7.0f, 16.0f }, hi[3] = { 4.0f, 10.0f, 45.0f };
        for (int cls = 0; cls < 3; ++cls) {
            // the first point of the size, from a different part of the list for each
            Vector3 at{};
            bool found = false;
            for (size_t k = pts.size() * cls / 5; k < pts.size() && !found; ++k) {
                float lv, out;
                if (net->lakeAt(pts[k], lv, out) && out < 300.0f) continue;
                const RiverNetwork::Hit h = net->nearest(pts[k], 60.0f);
                if (h.found && h.halfWidth >= lo[cls] && h.halfWidth <= hi[cls]) { at = pts[k]; found = true; }
            }
            if (!found) { printf("DRY class %d: no river\n", cls); continue; }
            int sections = 0, inner = 0, innerDry = 0, innerRock = 0, bars = 0, barLen = 0, innerBars = 0;
            bool wasBar = false, wasInner = false;
            float hwMin = 1e9f, hwMax = 0.0f;
            for (int seg = 0; seg < 6; ++seg) {
                s0terrain::Table t;
                std::string why;
                if (!s0terrain::SampleGround(f, nullptr, s0terrain::Centred(at, 192, 192), t, &why)) break;
                for (int m = 0; m < 80; ++m) {
                    const RiverNetwork::Hit h = net->nearest(at, 60.0f);
                    if (!h.found) break;
                    float lv, out;
                    const bool lake = net->lakeAt(at, lv, out) && out < RiverNetwork::kLakeMargin;
                    const Vector3 side = Vector3Normalize(Vector3CrossProduct(at, h.down));
                    if (!lake) {
                        ++sections;
                        hwMin = std::min(hwMin, h.halfWidth); hwMax = std::max(hwMax, h.halfWidth);
                        bool anyWet = false, anyInnerWet = false;
                        for (float o = -h.halfWidth; o <= h.halfWidth; o += 1.0f) {
                            const Vector3 d = Vector3Normalize(Vector3Add(at, Vector3Scale(side, o / R)));
                            const float up = Vector3DotProduct(d, t.up);
                            const int i = (int)std::floor(Vector3DotProduct(d, t.east) / up * R) - t.i0;
                            const int j = (int)std::floor(Vector3DotProduct(d, t.north) / up * R) - t.j0;
                            if (i < 0 || j < 0 || i >= t.nx || j >= t.ny) continue;
                            const size_t q = (size_t)j * t.nx + i;
                            const bool wet = t.riverUm[q] + t.lakeUm[q] > 0;
                            anyWet |= wet;
                            if (std::fabs(o) > 0.6f * h.halfWidth) continue;
                            ++inner;
                            anyInnerWet |= wet;
                            if (wet) continue;
                            ++innerDry;
                            const Vector3 cd = t.columnDir(i, j, R);
                            const RiverNetwork::Hit ch = net->nearest(cd, 60.0f);
                            innerRock += f.elevation(cd, 0.0f) < ch.level - 0.05f; // the height map is under water: rock on it
                        }
                        if (!anyWet) { ++barLen; if (!wasBar) { ++bars; printf("DRY bar: class %d seg %d m %d half %.2f level %.2f\n", cls, seg, m, h.halfWidth, h.level); } }
                        if (!anyInnerWet && !wasInner) ++innerBars;
                        wasBar = !anyWet;
                        wasInner = !anyInnerWet;
                    }
                    at = Vector3Normalize(Vector3Add(at, Vector3Scale(h.down, 1.0f / R)));
                }
            }
            printf("DRY class %d: half width %.2f..%.2f, %d sections (1 m apart), inner-60%% samples %d, dry %d (rock on a submerged height map %d), full-width bars %d (%d m), inner-60%%-all-dry stretches %d\n",
                   cls, hwMin, hwMax, sections, inner, innerDry, innerRock, bars, barLen, innerBars);
        }
        c.check("counted", true);
        return true;
    });
}
