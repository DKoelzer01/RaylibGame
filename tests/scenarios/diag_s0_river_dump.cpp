// diag/s0-river-dump (#5655, scratch): the columns round the three rivers of PR #6153's table, for the strip rule comparison
// (S0Sites.DISABLED_RealRiverStrips). After diag/s0-river-level-6008's scenario.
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
struct River { const char* size = ""; Vector3 dir{}, down{}; float width = 0, slope = 0; };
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
            rivers[k] = River{ names[k], best, Vector3Normalize(h.down), 2.0f * h.halfWidth, h.slope };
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
            int px = 0, py = 0, qx = 0, qy = 0;
            if (!c.check(std::string(r.size) + " source", src && s0source::ColumnOf(reg, r.dir, R, px, py), why)) continue;
            s0source::ColumnOf(reg, Vector3Normalize(Vector3Add(Vector3Scale(r.dir, R), Vector3Scale(r.down, 60.0f))), R, qx, qy);
            const int n = 13;
            const int head[10] = { px, py, px / 64 - 6, py / 64 - 6, n, reg.layers, (int)sizeof(s0sites::Column), qx - px, qy - py, (int)std::lround(reg.floorM * 1000.0f) };
            printf("DUMP %s width %.1f slope %.4f at %d,%d down %d,%d layers %d floor %.0f clipped %d\n", r.size, r.width, r.slope, px, py, qx - px, qy - py, reg.layers, reg.floorM, reg.clipped);
            FILE* out = fopen((std::string(getenv("DUMP_DIR")) + "/" + r.size + ".bin").c_str(), "wb");
            if (!c.check("file", out != nullptr)) return true;
            fwrite(head, sizeof(head), 1, out);
            for (int cy = 0; cy < n; ++cy)
                for (int cx = 0; cx < n; ++cx) {
                    std::vector<s0sites::Column> col(4096);
                    src->chunk(head[2] + cx, head[3] + cy, col.data());
                    fwrite(col.data(), sizeof(s0sites::Column), 4096, out);
                }
            fclose(out);
        }
        return true;
    });
}
