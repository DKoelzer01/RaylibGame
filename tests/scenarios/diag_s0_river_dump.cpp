// diag/s0-river-dump (#6008, scratch): the columns round three rivers of the seed, for a harness outside the game.
#include "scenario.h"
#include "rivers.h"
#include "s0source.h"
#include "voxel.h"
#include "bodies.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
namespace {
struct River { const char* size = ""; Vector3 dir{}, down{}, cross{}; float width = 0, depth = 0, slope = 0, level = 0; };
River rivers[3];
bool Pick(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    const RiverNetwork* net = f.rivers();
    if (!net) return false;
    std::vector<RiverNetwork::Link> links;
    net->forEachLink([&](const RiverNetwork::Link& l) { if (!l.inLake && l.la > 5.0f) links.push_back(l); });
    std::sort(links.begin(), links.end(), [](const RiverNetwork::Link& a, const RiverNetwork::Link& b) { return a.wa + a.wb < b.wa + b.wb; });
    if (links.size() < 100) return false;
    const Vector3 spawn = c.spawnDirLocal();
    const float q[3] = { 0.10f, 0.50f, 0.95f };
    const char* names[3] = { "small", "normal", "large" };
    for (int k = 0; k < 3; ++k) {
        const size_t lo = (size_t)((q[k] - 0.04f) * links.size()), hi = (size_t)((q[k] + 0.04f) * links.size());
        std::vector<RiverNetwork::Link> band(links.begin() + lo, links.begin() + hi);
        auto mid = [](const RiverNetwork::Link& l) { return Vector3Normalize(Vector3Add(l.a, l.b)); };
        std::sort(band.begin(), band.end(), [&](const RiverNetwork::Link& a, const RiverNetwork::Link& b) { return Vector3DotProduct(mid(a), spawn) > Vector3DotProduct(mid(b), spawn); });
        bool got = false;
        for (const RiverNetwork::Link& l : band) {
            const Vector3 d0 = mid(l);
            const RiverNetwork::Hit h0 = net->nearest(d0, 250.0f);
            if (!h0.found) continue;
            const Vector3 across = Vector3Normalize(Vector3CrossProduct(d0, h0.down));
            Vector3 best = d0;
            float bd = h0.dist;
            for (float t = -90.0f; t <= 90.0f; t += 0.5f) {
                const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(d0, f.radius), Vector3Scale(across, t)));
                const RiverNetwork::Hit h = net->nearest(d, 250.0f);
                if (h.found && h.dist < bd) { bd = h.dist; best = d; }
            }
            const RiverNetwork::Hit h = net->nearest(best, 250.0f);
            const float w = f.waterElevation(best), e = f.elevation(best);
            float lake = 0.0f;
            bool fall = false, near = false;
            net->forEachFallNear(best, 60.0f, [&](const RiverNetwork::Fall&) { fall = true; });
            for (int j = 0; j < k; ++j) near |= Vector3Distance(rivers[j].dir, best) * f.radius < 2500.0f;
            if (bd > 2.0f || w == PlanetField::kNoWater || w < 5.0f || w - e < 0.25f || net->lakeAt(best, lake) || fall || near) continue;
            River& r = rivers[k];
            r = River{};
            r.size = names[k];
            r.dir = best;
            r.down = Vector3Normalize(h.down);
            r.cross = Vector3Normalize(Vector3CrossProduct(best, r.down));
            r.width = 2.0f * h.halfWidth;
            r.depth = w - e;
            r.slope = h.slope;
            r.level = w;
            got = true;
            break;
        }
        if (!got) return false;
    }
    return true;
}

}
SCENARIO("diag/s0-river-dump") {
    s.tags = { "local" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 800.0;
    s.record = false;
    s.step("dump", 790.0, [](ScenarioCtx& c) {
        if (!c.check("three rivers", Pick(c))) return true;
        const std::shared_ptr<const PlanetField> field(std::shared_ptr<const PlanetField>(), c.field);
        const float R = field->radius;
        for (const River& r : rivers) {
            const s0source::Region reg = s0source::FitRegion(*field, r.dir, 1024, 1024);
            std::string why;
            const auto src = s0source::Make(field, nullptr, reg, &why);
            int px = 0, py = 0;
            if (!c.check(std::string(r.size) + " source", src && s0source::ColumnOf(reg, r.dir, R, px, py), why)) continue;
            printf("DUMP %s width %.1f depth %.2f slope %.4f level %.2f dir %.6f,%.6f,%.6f layers %d floor %.0f relief %.0f clipped %d\n", r.size, r.width, r.depth, r.slope, r.level,
                   r.dir.x, r.dir.y, r.dir.z, reg.layers, reg.floorM, reg.reliefM, reg.clipped);
            FILE* f = fopen((std::string(getenv("DUMP_DIR")) + "/" + r.size + ".bin").c_str(), "wb");
            if (!c.check("file", f != nullptr)) return true;
            const int n = 7, head[8] = { px, py, px / 64 - 3, py / 64 - 3, n, n, reg.layers, (int)sizeof(s0sites::Column) };
            fwrite(head, sizeof(head), 1, f);
            for (int cy = 0; cy < n; ++cy)
                for (int cx = 0; cx < n; ++cx) {
                    std::vector<s0sites::Column> col(4096);
                    src->chunk(head[2] + cx, head[3] + cy, col.data());
                    std::vector<float> x(4096 * 4, 0.0f); // generated ground, water level (over the region's floor), distance from the centreline, network level
                    for (int q = 0; q < 4096; ++q) {
                        const Vector3 d = s0source::ColumnDir(reg, (head[2] + cx) * 64 + q % 64, (head[3] + cy) * 64 + q / 64, R);
                        const RiverNetwork::Hit h = field->rivers()->nearest(d, 60.0f);
                        x[q * 4] = field->elevation(d, 0.0f) - reg.floorM;
                        x[q * 4 + 1] = field->waterElevation(d) - reg.floorM;
                        x[q * 4 + 2] = h.found ? h.dist : 1e9f;
                        x[q * 4 + 3] = h.found ? h.level - reg.floorM : -1e9f;
                    }
                    fwrite(col.data(), sizeof(s0sites::Column), 4096, f);
                    fwrite(x.data(), 4, x.size(), f);
                }
            fclose(f);
        }
        return true;
    });
}
