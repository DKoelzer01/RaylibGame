// TEMPORARY diagnostic (#5756), not for merging: prints the test spot's columns.
#include "scenario.h"
#include "fallstrands.h"
#include "s0spot.h"
#include "s0surface.h"
#include "s0terrain.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <cmath>
#include <cstdio>
#include <set>
#include <string>

static std::vector<float> gOld; // the old water's level, m over the box floor
static void Dump(const s0spot::Spot& spot, const s0terrain::Spot& t, const std::vector<int64_t>& ground) {
    const s0snap::Snapshot& s = spot.snapshot();
    const s0surface::Mesh m = s0surface::Build(s, ground);
    printf("DIAG ==== tick %lld drops %zu walls %d hash %016llx\n", (long long)s.tick, s.drop.size(), m.walls, (unsigned long long)spot.water().stateHash());
    for (const auto& b : s.box) printf("DIAG box x0 %d y0 %d %dx%dx%d\n", b.x0, b.y0, b.nx, b.ny, b.nz);
    for (const auto& d : s.drop)
        printf("DIAG drop %d,%d face %d flags %d lipbed %.3f depth %.3f q %.3f land %.3f\n", d.i, d.j, d.face, d.flags, d.lipBedM, d.lipDepthM, d.q, d.landM);
    auto cells = [&](int i, int j) {
        const auto& c = s.at(i, j);
        printf("DIAG col %d,%d box %d bed %.3f ground %.3f surf %.3f depth %.4f gap %.3f drawn %d |", i, j, c.box, c.bedM, ground[(size_t)j * s.nx + i] * 1e-6, c.surfM, c.depthM, c.surfM - c.bedM - c.depthM, m.drawn[(size_t)j * s.nx + i]);
        if (c.box >= 0) for (int k = 0; k < s.box[c.box].nz; ++k) {
            const auto& e = s.box[c.box].at(i, j, k);
            if (e.flags & s0snap::kCellSolid) continue;
            if (e.fillM > 0) printf(" %d%s%.3f+%.2f", k, e.flags & s0snap::kCellSupported ? "S" : "a", e.fillM, e.shareM);
        }
        printf("\n");
    };
    int layered = 0;
    for (int j = 0; j < s.ny; ++j) for (int i = 0; i < s.nx; ++i) {
        const auto& c = s.at(i, j);
        if (c.depthM > 0 && c.surfM - c.bedM - c.depthM > 0.05f) { ++layered; cells(i, j); }
    }
    printf("DIAG layered columns %d\n", layered);
    std::set<std::pair<int, int>> near;
    for (const auto& d : s.drop) for (int di = -2; di <= 1; ++di) near.insert({ d.j, d.li + di });
    for (auto [j, i] : near) { printf("DIAG near "); cells(i, j); }
    for (const auto& tl : m.tiles)
        for (int w = 0; w < tl.walls; ++w) {
            const s0surface::Vertex* v = &m.verts[tl.first + tl.quads * 6 + w * 6];
            float lo = 1e9f, hi = -1e9f;
            for (int k = 0; k < 6; ++k) { lo = std::min(lo, v[k].z); hi = std::max(hi, v[k].z); }
            if (hi - lo > 0.3f) printf("DIAG wall x %.0f..%.0f y %.0f..%.0f n %.0f,%.0f z %.2f..%.2f\n", v[0].x, v[1].x, v[0].y, v[1].y, v[0].nx, v[0].ny, lo, hi);
        }
    int mid = 0;
    for (const auto& v : m.verts) mid += v.x >= 79 && v.z > 12.9f && v.z < 21.2f;
    printf("DIAG vertices between pool and lip at the fall: %d\n", mid);
    int lip = 0;
    for (const auto& d : s.drop) lip = std::max(lip, (int)d.i);
    if (!lip) return;
    printf("DIAG map, rows j (north up), i from %d: # drawn wet, t under 0.02 m, b dry bank drawn, . dry; second: old river\n", lip - 3);
    for (int j = 80; j >= 48; --j) {
        std::string a, b;
        for (int i = lip - 3; i < s.nx; ++i) {
            const size_t q = (size_t)j * s.nx + i;
            const auto& c = s.at(i, j);
            a += c.depthM >= 0.02f ? '#' : c.depthM > 0 ? 't' : m.drawn[q] ? 'b' : '.';
            b += gOld[q] > ground[q] * 1e-6 ? 'O' : '.';
        }
        printf("DIAG %2d %s  %s\n", j, a.c_str(), b.c_str());
    }
    for (int di : { 0, 3, 10, 20, 30, 40, 43, 44, 45, 46 })
        for (int j = 52; j <= 76; ++j) {
            const int i = lip + di;
            if (i >= s.nx) continue;
            const size_t q = (size_t)j * s.nx + i;
            const auto& c = s.at(i, j);
            printf("DIAG row i %d j %d bed %.3f ground %.3f depth %.4f old %.3f v %.2f\n", i, j, c.bedM, ground[q] * 1e-6, c.depthM, gOld[q] - ground[q] * 1e-6, std::hypot(c.velX, c.velY));
        }
}

SCENARIO("world/s0-diag") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    s.timeout = 800.0;
    s.record = false;
    s.step("dump", 700.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        s0terrain::Spot t;
        std::string why;
        if (!c.check("the spot builds", s0terrain::Build(f, c.body->edits.get(), t, &why), why)) return true;
        s0spot::Inputs in;
        in.radius = f.radius;
        in.floorRadius = f.radius + t.floorM;
        in.east = t.east; in.north = t.north; in.up = t.up;
        in.rock = t.rock; in.bedUm = t.bedUm; in.groundUm = t.groundUm; in.lakeUm = t.lakeUm; in.sourceMm3s = t.sourceMm3s;
        for (int s = 0; s < 4; ++s) { in.edge[s] = t.edge[s]; in.edgeSlopeE6[s] = t.edgeSlopeE6[s]; }
        s0spot::Spot spot(std::move(in));
        for (int j = 0; j < t.ny; ++j) for (int i = 0; i < t.nx; ++i) {
            const PlanetField::WaterSource ws = f.waterSourceAt(t.columnDir(i, j, f.radius));
            gOld.push_back(ws.kind ? ws.level - t.floorM : -1.0f);
        }
        printf("DIAG discharge %lld mm3/s floor %.2f\n", (long long)t.dischargeMm3s, t.floorM);
        for (int k = 1; k <= 1400; ++k) {
            spot.Tick();
            if (k == 400 || k == 800) printf("DIAG tick %d hash %016llx\n", k, (unsigned long long)spot.water().stateHash());
            if (k == 1010 || k == 1026 || k == 1200 || k == 1400) Dump(spot, t, t.groundUm);
        }
        fflush(stdout);
        return true;
    });
}
