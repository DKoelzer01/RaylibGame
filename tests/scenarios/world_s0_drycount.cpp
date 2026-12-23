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
            // [0] open river, [1] a lake's margin (outside its cells, under kLakeMargin): counted apart
            int sections[2] = {}, inner[2] = {}, dry[2][3] = {}, bars[2] = {}, barM[2] = {};
            float hwMin = 1e9f, hwMax = 0.0f, rockMax = 0.0f, groundMax = 0.0f;
            bool wasBar = false;
            int shown = 0, seen = 0, shownG = 0;
            // the point moved across onto the centreline (the walk drifts off it on bends)
            auto centre = [&](Vector3 p) {
                for (int it = 0; it < 4; ++it) {
                    const RiverNetwork::Hit h = net->nearest(p, 60.0f);
                    if (!h.found || h.dist < 0.25f) break;
                    const Vector3 sd = Vector3Normalize(Vector3CrossProduct(p, h.down));
                    const Vector3 a = Vector3Normalize(Vector3Add(p, Vector3Scale(sd, h.dist / R)));
                    const Vector3 b = Vector3Normalize(Vector3Subtract(p, Vector3Scale(sd, h.dist / R)));
                    p = net->nearest(a, 60.0f).dist < net->nearest(b, 60.0f).dist ? a : b;
                }
                return p;
            };
            for (int seg = 0; seg < 10; ++seg) {
                s0terrain::Table t;
                std::string why;
                if (!s0terrain::SampleGround(f, nullptr, s0terrain::Centred(at, 192, 192), t, &why)) break;
                for (int m = 0; m < 80; ++m) {
                    at = centre(at);
                    const RiverNetwork::Hit h = net->nearest(at, 60.0f);
                    if (!h.found) break;
                    float lv, out;
                    const bool near = net->lakeAt(at, lv, out) && out < RiverNetwork::kLakeMargin;
                    const bool inLake = near && out <= 0.0f;
                    const int z = near ? 1 : 0;
                    const Vector3 side = Vector3Normalize(Vector3CrossProduct(at, h.down));
                    if (!inLake) {
                        ++sections[z];
                        hwMin = std::min(hwMin, h.halfWidth); hwMax = std::max(hwMax, h.halfWidth);
                        bool anyWet = false;
                        int why3[3] = {}, cols = 0;
                        for (float o = -h.halfWidth; o <= h.halfWidth; o += 1.0f) {
                            const Vector3 d = Vector3Normalize(Vector3Add(at, Vector3Scale(side, o / R)));
                            const float up = Vector3DotProduct(d, t.up);
                            const int i = (int)std::floor(Vector3DotProduct(d, t.east) / up * R) - t.i0;
                            const int j = (int)std::floor(Vector3DotProduct(d, t.north) / up * R) - t.j0;
                            if (i < 0 || j < 0 || i >= t.nx || j >= t.ny) continue;
                            const size_t q = (size_t)j * t.nx + i;
                            const bool wet = t.riverUm[q] + t.lakeUm[q] > 0;
                            anyWet |= wet;
                            ++cols;
                            const bool in = std::fabs(o) <= 0.6f * h.halfWidth;
                            inner[z] += in;
                            if (wet) continue;
                            // why dry: 0 no water source here, 1 rock over a height map under water, 2 the ground itself
                            const Vector3 cd = t.columnDir(i, j, R);
                            const PlanetField::WaterSource ws = f.waterSourceAt(cd);
                            const float level = ws.kind ? ws.level : h.level;
                            const float bed = t.floorM + (float)((double)t.bedUm[q] * 1e-6);
                            const float ground = f.elevation(cd, 0.0f);
                            const int k = !ws.kind ? 0 : ground < level - 0.05f ? 1 : 2;
                            ++why3[k];
                            // diagnostics: what nearest() says at a sourceless inner column, and at the bar's columns
                            const bool barHere = cls == 2 && seg == 3 && m >= 40 && m <= 43;
                            if (barHere || (in && k == 0 && shown < 60 && ((++seen) % 5 == 1)) || (in && k == 2 && shownG < 20)) {
                                const RiverNetwork::Hit ch = net->nearest(cd, 60.0f);
                                float fallM = -1.0f, fallD = -1.0f;
                                net->forEachFallNear(cd, 60.0f, [&](const RiverNetwork::Fall& fl) {
                                    if (fl.drop <= fallM) return;
                                    fallM = fl.drop;
                                    fallD = Vector3Distance(Vector3Normalize(fl.lip), cd) * R;
                                });
                                printf("DRY col: class %d seg %d m %d k %d o %.1f | at half %.2f level %.2f piece %d | col dist %.2f half %.2f level %.2f piece %d bed %.2f ground %.2f | fall %.1f at %.1f m\n",
                                       cls, seg, m, k, o, h.halfWidth, h.level, h.piece, ch.dist, ch.halfWidth, ch.level, ch.piece, bed, ground, fallM, fallD);
                                k == 2 ? ++shownG : ++shown;
                            }
                            if (in) {
                                ++dry[z][k];
                                if (k == 1) rockMax = std::max(rockMax, bed - level);
                                if (k == 2) groundMax = std::max(groundMax, bed - level);
                            }
                        }
                        if (!anyWet && cols) {
                            ++barM[z];
                            if (!wasBar) {
                                ++bars[z];
                                float fallM = -1.0f;
                                net->forEachFallNear(at, 40.0f, [&](const RiverNetwork::Fall& fl) { fallM = std::max(fallM, fl.drop); });
                                printf("DRY bar: class %d zone %d seg %d m %d lat %.6f lon %.6f half %.2f level %.2f cols %d nosource %d rock %d ground %d fall %.1f\n",
                                       cls, z, seg, m, std::asin(at.y) * RAD2DEG, std::atan2(at.z, at.x) * RAD2DEG, h.halfWidth, h.level,
                                       cols, why3[0], why3[1], why3[2], fallM);
                            }
                        }
                        wasBar = !anyWet && cols;
                    }
                    at = Vector3Normalize(Vector3Add(at, Vector3Scale(h.down, 1.0f / R)));
                }
            }
            for (int z = 0; z < 2; ++z)
                printf("DRY class %d zone %s: half width %.2f..%.2f, sections %d, inner-60%% samples %d, dry nosource %d rock %d ground %d, full-width bars %d (%d m)\n",
                       cls, z ? "lake-margin" : "river", hwMin, hwMax, sections[z], inner[z], dry[z][0], dry[z][1], dry[z][2], bars[z], barM[z]);
            printf("DRY class %d: max above level: rock %.2f m, ground %.2f m\n", cls, rockMax, groundMax);
        }
        c.check("counted", true);
        return true;
    });
}
