// temporary count (wip only, Planner 8269): on three rivers, dry ground inside the inner 60% of the width and dry bars.
// Columns are judged by their own distance to the centreline; a bar splits the wet channel into pieces.
#include "scenario.h"
#include "rivers.h"
#include "s0terrain.h"
#include "voxel.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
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
        for (int cls = 2; cls >= 0; --cls) {
            Vector3 at{};
            bool found = false;
            for (size_t k = pts.size() * cls / 5; k < pts.size() && !found; ++k) {
                float lv, out;
                if (net->lakeAt(pts[k], lv, out) && out < 300.0f) continue;
                const RiverNetwork::Hit h = net->nearest(pts[k], 60.0f);
                if (h.found && h.halfWidth >= lo[cls] && h.halfWidth <= hi[cls]) { at = pts[k]; found = true; }
            }
            if (!found) { printf("DRY class %d: no river\n", cls); continue; }
            // the walk: 800 m downstream, its points and links
            std::vector<Vector3> path;
            std::set<int> pieces;
            float hwMin = 1e9f, hwMax = 0.0f;
            for (int m = 0; m < 480; ++m) {
                const RiverNetwork::Hit h = net->nearest(at, 60.0f);
                if (!h.found) break;
                path.push_back(at);
                pieces.insert(h.piece);
                hwMin = std::min(hwMin, h.halfWidth); hwMax = std::max(hwMax, h.halfWidth);
                at = Vector3Normalize(Vector3Add(at, Vector3Scale(h.down, 1.0f / R)));
            }
            const s0terrain::Frame frame = s0terrain::FrameAt(path[0]);
            struct Cell { bool wet, inner; };
            std::map<std::pair<int, int>, Cell> cells; // channel columns of the walked links, by frame column
            std::set<std::pair<int, int>> seen;
            int inner = 0, dry[3] = {}, shown = 0;
            float rockMax = 0.0f, groundMax = 0.0f;
            auto frameCol = [&](Vector3 d) {
                const float up = Vector3DotProduct(d, frame.up);
                return std::make_pair((int)std::floor(Vector3DotProduct(d, frame.east) / up * R), (int)std::floor(Vector3DotProduct(d, frame.north) / up * R));
            };
            for (size_t a = 0; a < path.size(); a += 80) {
                const size_t end = std::min(path.size(), a + 80);
                const auto mid = frameCol(path[(a + end) / 2]);
                s0terrain::Rect rect;
                rect.frame = frame;
                rect.nx = rect.ny = 192;
                rect.i0 = mid.first - 96; rect.j0 = mid.second - 96;
                s0terrain::Table t;
                std::string why;
                if (!s0terrain::SampleGround(f, nullptr, rect, t, &why)) break;
                for (size_t p = a; p < end; p += 4) {
                    const auto pc = frameCol(path[p]);
                    const RiverNetwork::Hit ph = net->nearest(path[p], 60.0f);
                    const int rad = std::min(45, (int)(1.3f * ph.halfWidth) + 12);
                    for (int dj = -rad; dj <= rad; ++dj)
                        for (int di = -rad; di <= rad; ++di) {
                            const std::pair<int, int> key{ pc.first + di, pc.second + dj };
                            const int i = key.first - rect.i0, j = key.second - rect.j0;
                            if (i < 0 || j < 0 || i >= t.nx || j >= t.ny || !seen.insert(key).second) continue;
                            const Vector3 cd = t.columnDir(i, j, R);
                            const RiverNetwork::Hit ch = net->nearest(cd, 60.0f);
                            if (!ch.found || ch.dist > ch.halfWidth || !pieces.count(ch.piece)) continue;
                            float lv, out;
                            if (net->lakeAt(cd, lv, out) && out <= 0.0f) continue;
                            const size_t q = (size_t)j * t.nx + i;
                            const bool wet = t.riverUm[q] + t.lakeUm[q] > 0;
                            const bool in = ch.dist <= 0.6f * ch.halfWidth;
                            cells[key] = { wet, in };
                            inner += in;
                            if (wet || !in) continue;
                            const PlanetField::WaterSource ws = f.waterSourceAt(cd);
                            const float level = ws.kind ? ws.level : ch.level;
                            const float bed = t.floorM + (float)((double)t.bedUm[q] * 1e-6);
                            const float ground = f.elevation(cd, 0.0f);
                            const int k = !ws.kind ? 0 : ground < level - 0.05f ? 1 : 2;
                            ++dry[k];
                            if (k == 1) rockMax = std::max(rockMax, bed - level);
                            else groundMax = std::max(groundMax, bed - level);
                            if (k != 1 && shown++ < 10)
                                printf("DRY col: class %d m %zu k %d dist %.2f half %.2f level %.2f bed %.2f ground %.2f\n", cls, p, k, ch.dist, ch.halfWidth, level, bed, ground);
                        }
                }
            }
            // the wet channel's connected pieces (8 neighbours)
            std::set<std::pair<int, int>> done;
            std::vector<int> sizes;
            int wetCols = 0;
            for (const auto& [key, cell] : cells) {
                if (!cell.wet) continue;
                ++wetCols;
                if (done.count(key)) continue;
                std::vector<std::pair<int, int>> open{ key };
                done.insert(key);
                int n = 0;
                while (!open.empty()) {
                    const auto q = open.back(); open.pop_back();
                    ++n;
                    for (int dj = -1; dj <= 1; ++dj)
                        for (int di = -1; di <= 1; ++di) {
                            const std::pair<int, int> nb{ q.first + di, q.second + dj };
                            const auto it = cells.find(nb);
                            if (it != cells.end() && it->second.wet && done.insert(nb).second) open.push_back(nb);
                        }
                }
                sizes.push_back(n);
                if (n >= 1) {
                    const Vector3 d = Vector3Normalize(Vector3Add(frame.up, Vector3Add(Vector3Scale(frame.east, (key.first + 0.5f) / R), Vector3Scale(frame.north, (key.second + 0.5f) / R))));
                    const RiverNetwork::Hit ch = net->nearest(d, 60.0f);
                    float fallM = -1.0f;
                    net->forEachFallNear(d, 40.0f, [&](const RiverNetwork::Fall& fl) { fallM = std::max(fallM, fl.drop); });
                    printf("DRY wet piece: class %d, %d columns, at lat %.6f lon %.6f half %.2f level %.2f fall %.1f\n", cls, n,
                           std::asin(d.y) * RAD2DEG, std::atan2(d.z, d.x) * RAD2DEG, ch.halfWidth, ch.level, fallM);
                }
            }
            printf("DRY class %d: half width %.2f..%.2f, walk %zu m, channel columns %zu (wet %d), inner-60%% %d, inner dry nosource %d rock %d ground %d, wet pieces %zu\n",
                   cls, hwMin, hwMax, path.size(), cells.size(), wetCols, inner, dry[0], dry[1], dry[2], sizes.size());
            fflush(stdout);
            printf("DRY class %d: max above level: rock %.2f m, ground %.2f m\n", cls, rockMax, groundMax);
        }
        c.check("counted", true);
        return true;
    });
}
