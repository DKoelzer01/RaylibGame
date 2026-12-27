// world/s0-source (#4176, #5655): s0source::Source (the S0 window's ground from the planet) on the seed 42 home planet's
// river at census link 331417: chunks match the sampler, the cache, a job thread and an edit; then s0sites::Site runs a
// 256 m window on it, settled, for 120 s (the river stays as deep as it opened); a second one walks downstream: exact mass, no blow-up. Field queries and the sim only: no chunks needed.
#include "scenario.h"
#include "jobsystem.h"
#include "rivers.h"
#include "s0source.h"
#include "terraindeltas.h"
#include "voxel.h"
#include "bodies.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <map>
#include <string>
#include <thread>
#include <vector>

namespace {

using s0sites::Column;
using s0sites::kChunk;

std::vector<Column> Chunk(const s0source::Source& s, int cx, int cy) {
    std::vector<Column> c((size_t)kChunk * kChunk);
    s.chunk(cx, cy, c.data());
    return c;
}

int Differ(const std::vector<Column>& a, const std::vector<Column>& b) {
    int n = 0;
    for (size_t q = 0; q < a.size(); ++q) {
        const Column &x = a[q], &y = b[q];
        n += x.bedUm != y.bedUm || x.depthUm != y.depthUm || x.roofK0 != y.roofK0 || x.roofK1 != y.roofK1 || x.flow != y.flow || x.cross != y.cross
             || x.widthMm != y.widthMm || x.carvedUm != y.carvedUm || x.slopeE6 != y.slopeE6
             || x.riverMm3s != y.riverMm3s;
    }
    return n;
}

// The fastest column and the deepest water in the window.
void Extremes(const swe::Hybrid& h, int window, int& speedMmS, int64_t& depthUm) {
    speedMmS = 0;
    depthUm = 0;
    for (int j = 0; j < window; ++j)
        for (int i = 0; i < window; ++i) {
            const swe::ColumnProbe p = h.probe(i, j);
            if (p.depthUm > 10000) speedMmS = std::max({ speedMmS, std::abs(p.uMmS), std::abs(p.vMmS), std::abs(p.vzMaxMmS) });
            depthUm = std::max(depthUm, h.columnWaterUm(i, j));
        }
}

// Lid and dry-column counts over the whole window: metrics only, so a run that gains lids or dry spots shows up
// against the base run without a hard threshold.
void LidsAndDry(const s0sites::Site& site, const std::string& what, ScenarioCtx& c) {
    const swe::Hybrid* w = site.window();
    if (!w) return;
    const swe::RockColumns& t = w->terrain();
    int lids = 0, dry = 0;
    for (int j = 0; j < t.ny; ++j)
        for (int i = 0; i < t.nx; ++i) {
            if (t.lidK(i, j) < t.nz) ++lids; // a rock layer above groundK (nz: none)
            if (w->columnWaterUm(i, j) == 0) ++dry;
        }
    c.metric(what + ": lid columns", (float)lids);
    c.metric(what + ": dry columns", (float)dry);
}

// Diagnostic only: lids the quarter-point (0.25/0.75) probes make on the natural river that a centre probe (0.5)
// would miss, measured on the lid layer alone before any edit. No hard check on the numbers.
void NewLidSlabs(const PlanetField& f, const s0source::Region& reg, const s0sites::Site& site, ScenarioCtx& c) {
    const swe::Hybrid* w = site.window();
    if (!w) return;
    const swe::RockColumns& terrain = w->terrain();
    const float R = f.radius;
    const int ox = site.originX(), oy = site.originY();
    int totalLids = 0, qualifying = 0;
    int thickHist[4] = {}, heightHist[6] = {};
    for (int j = 0; j < terrain.ny; ++j)
        for (int i = 0; i < terrain.nx; ++i) {
            const int k = terrain.lidK(i, j);
            if (k >= terrain.nz) continue;
            ++totalLids;
            const int gx = ox + i, gy = oy + j;
            const Vector3 d = s0source::ColumnDir(reg, gx, gy, R);
            const float elev = f.elevation(d, 0.0f);
            auto solidAt = [&](float alt) {
                return f.densityInColumn(Vector3Scale(d, R + alt), R + alt, elev, 0.0f, nullptr) >= ISO_LEVEL;
            };
            bool solid[21];
            for (int s = 0; s <= 20; ++s) solid[s] = solidAt(reg.floorM + (float)k + (float)s * 0.05f);
            if (solid[10] || (!solid[5] && !solid[15])) continue; // centre solid, or neither quarter: not new-only
            struct Run { double first, thickness, height; };
            std::vector<Run> runs;
            for (int s = 0; s <= 20; ) {
                if (!solid[s]) { ++s; continue; }
                const int first = s;
                while (s <= 20 && solid[s]) ++s;
                const double ft = first * 0.05;
                const double thick = std::min(1.0, ((s - 1) * 0.05 + 0.05) - ft);
                const double height = (reg.floorM + (double)k + ft) - (reg.floorM + w->bedUm(i, j) * 1e-6);
                runs.push_back({ ft, thick, height });
            }
            if (runs.empty()) continue;
            ++qualifying;
            std::string note = "thin-roof diagnostic: new-only lid at " + std::to_string(gx) + "," + std::to_string(gy)
                             + " layer " + std::to_string(k) + " runs:";
            const Run* thickest = &runs[0];
            for (const Run& r : runs) {
                note += " " + std::to_string(r.first) + ".." + std::to_string(r.first + r.thickness)
                      + " rel floorM, thickness " + std::to_string(r.thickness) + " m, height "
                      + std::to_string(r.height) + " m over bed";
                if (r.thickness > thickest->thickness) thickest = &r;
            }
            c.note(note);
            thickHist[thickest->thickness < 0.25 ? 0 : thickest->thickness < 0.5 ? 1 : thickest->thickness < 0.75 ? 2 : 3]++;
            heightHist[thickest->height < 1.0 ? 0 : thickest->height < 2.0 ? 1 : thickest->height < 3.0 ? 2
                      : thickest->height < 5.0 ? 3 : thickest->height < 10.0 ? 4 : 5]++;
        }
    c.metric("thin-roof diagnostic: new-only lid columns", (float)qualifying);
    const char* thickBins[4] = { "[0,0.25)", "[0.25,0.5)", "[0.5,0.75)", "[0.75,1.0]" };
    for (int b = 0; b < 4; ++b)
        c.note(std::string("thin-roof diagnostic: thickest-run thickness ") + thickBins[b] + ": " + std::to_string(thickHist[b]));
    const char* heightBins[6] = { "[0,1)", "[1,2)", "[2,3)", "[3,5)", "[5,10)", "[10,inf)" };
    for (int b = 0; b < 6; ++b)
        c.note(std::string("thin-roof diagnostic: thickest-run height over bed ") + heightBins[b] + " m: " + std::to_string(heightHist[b]));
    c.note("thin-roof diagnostic: total lid columns seen " + std::to_string(totalLids));
}

// Diagnostic only: for every lid column, the solid run through each probe hit (exact probe heights +0.25/+0.75/+0.5,
// walked in 0.05 m steps up and down, not clipped to the layer, 3 m each way at most). "new" = a quarter probe hits and
// the centre does not. "attached" = the run reaches down to the window's bed (no air under it).
void FullThickness(const s0sites::Site& site, const PlanetField& f, const s0source::Region& reg, const std::string& what,
                   ScenarioCtx& c) {
    const swe::Hybrid* w = site.window();
    if (!w) return;
    const swe::RockColumns& t = w->terrain();
    int tab[2][2][3][3] = {}; // [new|centre][attached|floating][<0.25, <0.5, >=0.5][dry, over water, on/inside water]
    int missed = 0;
    for (int j = 0; j < t.ny; ++j)
        for (int i = 0; i < t.nx; ++i) {
            const int k = t.lidK(i, j);
            if (k >= t.nz) continue;
            const Vector3 d = s0source::ColumnDir(reg, site.originX() + i, site.originY() + j, f.radius);
            const float elev = f.elevation(d, 0.0f);
            auto solidAt = [&](float alt) {
                return f.densityInColumn(Vector3Scale(d, f.radius + alt), f.radius + alt, elev, 0.0f, nullptr) >= ISO_LEVEL;
            };
            const float base = reg.floorM + (float)k;
            const float bedAlt = reg.floorM + (float)(w->bedUm(i, j) * 1e-6);
            float len = -1.0f; bool attached = false;
            auto hit = [&](float alt) {
                if (!solidAt(alt)) return false;
                int dn = 0, up = 0;
                while (dn < 60 && solidAt(alt - 0.05f * (float)(dn + 1))) ++dn;
                while (up < 60 && solidAt(alt + 0.05f * (float)(up + 1))) ++up;
                const float l = 0.05f * (float)(dn + up + 1);
                if (l > len) { len = l; attached = alt - 0.05f * (float)dn <= bedAlt + 0.05f; }
                return true;
            };
            const bool q1 = hit(base + 0.25f), q2 = hit(base + 0.75f), mid = hit(base + 0.5f);
            if (len < 0.0f) { ++missed; continue; }
            const int isNew = (q1 || q2) && !mid ? 0 : 1;
            const int tb = len < 0.249f ? 0 : len < 0.499f ? 1 : 2;
            const int64_t water = w->columnWaterUm(i, j);
            const int lb = water == 0 ? 0 : w->bedUm(i, j) + water >= (int64_t)k * 1000000 ? 2 : 1;
            ++tab[isNew][attached ? 0 : 1][tb][lb];
        }
    const char* kind[2] = { "new", "centre" };
    const char* att[2] = { "attached", "floating" };
    const char* bins[3] = { "<0.25", "0.25-0.5", ">=0.5" };
    for (int n = 0; n < 2; ++n)
        for (int g = 0; g < 2; ++g)
            for (int b = 0; b < 3; ++b)
                c.note(what + ": exact " + kind[n] + " " + att[g] + " " + bins[b] + " dry/over/inside " + std::to_string(tab[n][g][b][0])
                       + "/" + std::to_string(tab[n][g][b][1]) + "/" + std::to_string(tab[n][g][b][2]));
    c.note(what + ": exact lid columns with no probe hit " + std::to_string(missed));
}

// The window's river columns that generate water: their mean depth now (dry ones count as 0), m; and the generated mean, the
// mean generated-to-carved ratio and the mean slope.
struct Depths { double now = 0.0, generated = 0.0, overCarved = 0.0, slope = 0.0; int columns = 0; };
Depths RiverDepths(const swe::Hybrid& h, const s0source::Source& src, int ox, int oy, int window) {
    Depths d;
    for (int cy = oy / kChunk; cy <= (oy + window - 1) / kChunk; ++cy)
        for (int cx = ox / kChunk; cx <= (ox + window - 1) / kChunk; ++cx) {
            const std::vector<Column> ch = Chunk(src, cx, cy);
            for (int y = 0; y < kChunk; ++y)
                for (int x = 0; x < kChunk; ++x) {
                    const Column& col = ch[(size_t)y * kChunk + x];
                    const int i = cx * kChunk + x - ox, j = cy * kChunk + y - oy;
                    if (col.flow == s0sites::Flow::None || col.depthUm == 0 || i < 0 || j < 0 || i >= window || j >= window) continue;
                    ++d.columns;
                    d.now += h.columnWaterUm(i, j) * 1e-6;
                    d.generated += col.depthUm * 1e-6;
                    d.overCarved += col.depthUm > col.carvedUm;
                    d.slope += col.slopeE6 * 1e-6;
                }
        }
    const double n = std::max(1, d.columns);
    d.now /= n; d.generated /= n; d.overCarved /= n; d.slope /= n;
    return d;
}

// The window's river columns (the source's flow facts): how many hold water over 1 cm, their mean depth, how many move;
// and along each side the edge columns s0sites counts as flowing in or out, and those of a river running along the side.
void River(const swe::Hybrid& h, const s0source::Source& src, const PlanetField& f, int ox, int oy, int window,
           const std::string& what, ScenarioCtx& c) {
    using s0sites::Flow;
    int river = 0, wet = 0, moving = 0, dryAbove = 0, in[4] = {}, out[4] = {}, along[4] = {};
    double depth = 0.0, want = 0.0, high = 0.0, highest = 0.0, out01 = 0.0;
    static const Flow outOf[4] = { Flow::West, Flow::East, Flow::South, Flow::North }, into[4] = { Flow::East, Flow::West, Flow::North, Flow::South };
    for (int cy = oy / kChunk; cy <= (oy + window - 1) / kChunk; ++cy)
        for (int cx = ox / kChunk; cx <= (ox + window - 1) / kChunk; ++cx) {
            const std::vector<Column> ch = Chunk(src, cx, cy);
            for (int y = 0; y < kChunk; ++y)
                for (int x = 0; x < kChunk; ++x) {
                    const Column& col = ch[(size_t)y * kChunk + x];
                    const int i = cx * kChunk + x - ox, j = cy * kChunk + y - oy;
                    if (col.flow == Flow::None || i < 0 || j < 0 || i >= window || j >= window) continue;
                    const bool on[4] = { i == 0, i == window - 1, j == 0, j == window - 1 };
                    for (int s = 0; s < 4; ++s)
                        if (on[s]) ++(col.flow == into[s] ? in[s] : col.flow == outOf[s] ? out[s] : along[s]);
                    ++river;
                    const int64_t um = h.columnWaterUm(i, j);
                    want += col.depthUm * 1e-6;
                    if (col.depthUm == 0) { // how far its bed stands over the river's level, and how far out it lies
                        const s0source::Region& r = src.region();
                        const RiverNetwork::Hit hit = f.rivers()->nearest(s0source::ColumnDir(r, cx * kChunk + x, cy * kChunk + y, f.radius), 60.0f);
                        const double over = r.floorM + col.bedUm * 1e-6 - hit.level;
                        ++dryAbove;
                        high += over;
                        highest = std::max(highest, over);
                        out01 += hit.dist / std::max(0.1f, hit.halfWidth);
                    }
                    if (um <= 10000) continue;
                    ++wet;
                    depth += um * 1e-6;
                    const swe::ColumnProbe p = h.probe(i, j);
                    moving += std::max(std::abs(p.uMmS), std::abs(p.vMmS)) > 50;
                }
        }
    c.note(what + ": river columns " + std::to_string(river) + ", wet " + std::to_string(wet) + ", moving " + std::to_string(moving)
           + ", bed at or over the level " + std::to_string(dryAbove) + ", mean depth of the wet " + std::to_string(depth / std::max(1, wet))
           + " m, mean generated " + std::to_string(want / std::max(1, river)) + " m");
    c.note(what + ": dry river columns' bed over the level: mean " + std::to_string(high / std::max(1, dryAbove)) + " m, highest "
           + std::to_string(highest) + " m, mean distance out " + std::to_string(out01 / std::max(1, dryAbove)) + " half widths");
    std::string e = what + ": edges W E S N, in/out/along:";
    for (int s = 0; s < 4; ++s) e += " " + std::to_string(in[s]) + "/" + std::to_string(out[s]) + "/" + std::to_string(along[s]);
    c.note(e);
}

// Diagnostic only: lids the two-probe (0.25/0.75) scan makes that a centre probe (0.5) would not, on the natural river.
// Prints only; no hard check. The centre test is a density-probe approximation: no centre-probe run is built, and no
// production switch exists to build one with.
void NewLidsDiagnostic(s0sites::Site& site, const s0source::Source& src, const PlanetField& f, const s0source::Region& reg,
                       const std::string& what, ScenarioCtx& c) {
    const swe::Hybrid* w = site.window();
    if (!w) return;
    const swe::RockColumns& t = w->terrain();
    const int nx = t.nx, ny = t.ny;
    std::vector<char> isNew((size_t)nx * ny, 0);
    int thickBin[3] = {}, insideBin[3] = {}, locBin[3][3] = {}; // thickness: <0.25, [0.25,0.5), >=0.5 m; location: dry, river, wet-other
    int total = 0;
    std::map<std::pair<int, int>, std::vector<Column>> chunkCache;
    auto columnFlow = [&](int i, int j) -> s0sites::Flow {
        const int gx = site.originX() + i, gy = site.originY() + j;
        const int cx = gx / kChunk, cy = gy / kChunk;
        auto it = chunkCache.find({cx, cy});
        if (it == chunkCache.end()) it = chunkCache.emplace(std::make_pair(cx, cy), Chunk(src, cx, cy)).first;
        return it->second[(size_t)(gy - cy * kChunk) * kChunk + (gx - cx * kChunk)].flow;
    };
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const int k = t.lidK(i, j);
            if (k >= t.nz) continue; // no lid: nothing for a probe to add
            const Vector3 d = s0source::ColumnDir(reg, site.originX() + i, site.originY() + j, f.radius);
            const float elev = f.elevation(d, 0.0f);
            auto solidAt = [&](float alt) {
                return f.densityInColumn(Vector3Scale(d, f.radius + alt), f.radius + alt, elev, 0.0f, nullptr) >= ISO_LEVEL;
            };
            const float base = reg.floorM + (float)k;
            if (!(solidAt(base + 0.25f) || solidAt(base + 0.75f)) || solidAt(base + 0.5f)) continue; // not new: two-probe and centre agree
            isNew[(size_t)j * nx + i] = 1;
            ++total;
            int run = 0, longest = 0; // thickness: longest contiguous solid run of 0.05 m samples from +0.025 to +0.975 m
            for (int s = 0; s < 20; ++s) {
                if (solidAt(base + 0.025f + 0.05f * s)) { ++run; longest = std::max(longest, run); }
                else run = 0;
            }
            const double thickness = longest * 0.05; // m
            const int tb = thickness < 0.25 ? 0 : thickness < 0.5 ? 1 : 2;
            ++thickBin[tb];
            const int64_t waterUm = w->columnWaterUm(i, j);
            const int lb = waterUm == 0 ? 0 : columnFlow(i, j) != s0sites::Flow::None ? 1 : 2;
            ++locBin[tb][lb];
            if (waterUm > 0 && w->bedUm(i, j) + waterUm > (int64_t)k * 1000000) ++insideBin[tb]; // water top above lid bottom
        }
    // Components: 4-neighbour BFS over the new-lid grid; histogram bins 1, 2, 3, 4, 5-9, 10-19, 20+.
    int compHist[7] = {};
    std::vector<char> seen((size_t)nx * ny, 0);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            if (!isNew[(size_t)j * nx + i] || seen[(size_t)j * nx + i]) continue;
            int size = 0;
            std::vector<std::pair<int, int>> stack{{i, j}};
            seen[(size_t)j * nx + i] = 1;
            while (!stack.empty()) {
                const auto [ci, cj] = stack.back(); stack.pop_back(); ++size;
                for (const auto [di, dj] : {std::pair{1, 0}, {-1, 0}, {0, 1}, {0, -1}}) {
                    const int ni = ci + di, nj = cj + dj;
                    if (ni < 0 || nj < 0 || ni >= nx || nj >= ny || !isNew[(size_t)nj * nx + ni] || seen[(size_t)nj * nx + ni]) continue;
                    seen[(size_t)nj * nx + ni] = 1; stack.emplace_back(ni, nj);
                }
            }
            ++compHist[size == 1 ? 0 : size == 2 ? 1 : size == 3 ? 2 : size == 4 ? 3 : size <= 9 ? 4 : size <= 19 ? 5 : 6];
        }
    c.note(what + ": new lids (two-probe, not centre) " + std::to_string(total));
    c.note(what + ": thickness bins <0.25 / [0.25,0.5) / >=0.5 m: " + std::to_string(thickBin[0]) + " / " + std::to_string(thickBin[1])
           + " / " + std::to_string(thickBin[2]));
    for (int tb = 0; tb < 3; ++tb)
        c.note(what + ": thickness bin " + std::to_string(tb) + " by location dry/river/wet-other: " + std::to_string(locBin[tb][0]) + "/"
               + std::to_string(locBin[tb][1]) + "/" + std::to_string(locBin[tb][2]) + ", insideWater " + std::to_string(insideBin[tb]));
    c.note(what + ": component sizes 1/2/3/4/5-9/10-19/20+: " + std::to_string(compHist[0]) + "/" + std::to_string(compHist[1]) + "/"
           + std::to_string(compHist[2]) + "/" + std::to_string(compHist[3]) + "/" + std::to_string(compHist[4]) + "/"
           + std::to_string(compHist[5]) + "/" + std::to_string(compHist[6]));
    c.note("no centre-probe run is built (no production switch exists); the centre test above is a density-probe approximation");
    const Depths depths = RiverDepths(*w, src, site.originX(), site.originY(), reg.config().window);
    int speed = 0; int64_t deep = 0;
    Extremes(*w, reg.config().window, speed, deep);
    c.note(what + ": mean river depth " + std::to_string(depths.now) + " m, boxCount " + std::to_string(w->boxCount())
           + ", fastest " + std::to_string(speed * 1e-3) + " m/s, deepest " + std::to_string(deep * 1e-6) + " m");
    const double t0 = GetTime(); // wall-clock: a metric
    for (int q = 0; q < 10; ++q) site.tick();
    c.metric(what + ": 10 ticks (ms, -O1)", (float)(1000.0 * (GetTime() - t0)), "ms"); // wall-clock: a metric
}

} // namespace

SCENARIO("world/s0-source") {
    s.tags = { "world", "water", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 2800.0;
    s.record = false;
    s.step("river", 2700.0, [](ScenarioCtx& c) {
        // the field lives as long as the scenario: an alias with no owner
        const std::shared_ptr<const PlanetField> field(std::shared_ptr<const PlanetField>(), c.field);
        const PlanetField& f = *field;
        const float R = f.radius;
        const RiverNetwork* net = f.rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        const Vector3 spot = s0terrain::DirAt(0.0f, 0.0f, R);
        const double t0 = GetTime(); // wall-clock: a metric
        const s0source::Region reg = s0source::FitRegion(f, spot, 1024, 1024);
        c.metric("fit a 1024 m region (ms)", (float)(1000.0 * (GetTime() - t0)), "ms"); // wall-clock: a metric
        c.note("region floor " + std::to_string(reg.floorM) + " layers " + std::to_string(reg.layers) + " relief "
               + std::to_string(reg.reliefM) + " clipped " + std::to_string((int)reg.clipped));
        std::string why;
        const auto src = s0source::Make(field, nullptr, reg, &why);
        if (!c.check("a source", src != nullptr, why)) return true;

        int px = 0, py = 0;
        if (!c.check("the spot is in the region", s0source::ColumnOf(reg, spot, R, px, py))) return true;
        const int cx = px / kChunk, cy = py / kChunk;

        // A chunk is the sampler's own rectangle, on a job too, and from the cache.
        const std::vector<Column> mid = Chunk(*src, cx, cy);
        {
            s0terrain::Rect r;
            r.frame = reg.frame;
            r.i0 = cx * kChunk - reg.nx / 2 - 16; // across the chunk's own edges
            r.j0 = cy * kChunk - reg.ny / 2 - 16;
            r.nx = r.ny = kChunk + 32;
            r.floorM = reg.floorM;
            r.nz = reg.layers;
            s0terrain::Table t;
            s0terrain::SampleGround(f, nullptr, r, t, &why);
            int beds = 0, water = 0;
            for (int j = 0; j < kChunk; ++j)
                for (int i = 0; i < kChunk; ++i) {
                    const size_t q = (size_t)j * kChunk + i, w = (size_t)(j + 16) * t.nx + (i + 16);
                    beds += mid[q].bedUm != t.bedUm[w];
                    water += mid[q].depthUm < t.riverUm[w] + t.lakeUm[w]; // the pools only add
                }
            c.check("the chunk is the sampler's ground", beds == 0 && water == 0, std::to_string(beds) + " beds, " + std::to_string(water) + " depths");
            const int hits = src->stats().hits;
            c.check("a second read comes from the cache", Differ(mid, Chunk(*src, cx, cy)) == 0 && src->stats().hits == hits + 1);
            const auto other = s0source::Make(field, nullptr, reg, &why);
            std::vector<Column> onJob;
            std::thread job([&] { onJob = Chunk(*other, cx, cy); });
            const std::vector<Column> beside = Chunk(*other, cx + 1, cy);
            job.join();
            c.check("a job thread samples the same chunk", Differ(mid, onJob) == 0, std::to_string(Differ(mid, onJob)));
        }

        // The 256 m window's chunks: build time and the river facts.
        int river = 0, rateOff = 0;
        double natural = 0.0;
        for (int y = cy - 2; y <= cy + 1; ++y)
            for (int x = cx - 2; x <= cx + 1; ++x) {
                const std::vector<Column> ch = Chunk(*src, x, y);
                for (int j = 0; j < kChunk; j += 4)
                    for (int i = 0; i < kChunk; i += 4) {
                        const Column& col = ch[(size_t)j * kChunk + i];
                        if (col.flow == s0sites::Flow::None) continue;
                        ++river;
                        const double q = s0source::NaturalDischargeM3s(f, s0source::ColumnDir(reg, x * kChunk + i, y * kChunk + j, R));
                        const double mine = 1e-9 * (double)col.riverMm3s;
                        rateOff += std::fabs(q - mine) > 1e-6;
                        natural = std::max(natural, q);
                    }
            }
        const s0source::Stats st = src->stats();
        c.metric("chunks sampled", (float)st.built);
        c.metric("chunk sample, mean (ms, -O1)", (float)(st.buildMs / std::max(1, st.built)), "ms"); // wall-clock: a metric
        c.metric("chunk sample, worst (ms, -O1)", (float)st.maxMs, "ms");                             // wall-clock: a metric
        c.metric("plunge-pool columns filled from the fall record", (float)st.poolColumns);
        c.metric("columns held to the floor or top", (float)st.clippedColumns);
        c.metric("natural discharge, largest (m^3/s)", (float)natural);
        c.check("river columns carry facts", river > 0 && natural > 0.0, std::to_string(river));
        c.check("the column facts give the natural discharge", rateOff == 0, std::to_string(rateOff));

        // The window on it, opened settled: 120 s of ticks. Then a second one that does not settle (a build of minutes at
        // -O1 each) makes four moves downstream.
        JobSystem js;
        s0sites::Config walking = reg.config();
        walking.settleMaxTicks = 0;
        walking.swapTicks = 0; // move() waits for the build without ticking
        s0sites::Site settled(reg.config(), src, &js), walker(walking, src, &js);
        s0sites::Site* now = &settled;
        auto move = [&](int x, int y) {
            s0sites::Site& site = *now;
            const double start = GetTime(); // wall-clock: a metric and a hang guard
            do {
                site.update(x, y);
                if (!site.building()) return true;
                std::this_thread::sleep_for(std::chrono::milliseconds(20));
            } while (GetTime() - start < 1500.0); // wall-clock: a hang guard
            return false;
        };
        auto run = [&](const std::string& what, int ticks) {
            s0sites::Site& site = *now;
            for (int k = 0; k < ticks; ++k) site.tick();
            int speed = 0;
            int64_t deep = 0;
            Extremes(*site.window(), reg.config().window, speed, deep);
            const s0sites::Ledger l = site.ledger();
            c.note(what + ": generated " + std::to_string(l.generated * 1e-6) + " m^3, sourced " + std::to_string(l.sourced * 1e-6) + ", left "
                   + std::to_string(l.leftEdges * 1e-6) + ", evaporated " + std::to_string(l.evaporated * 1e-6) + ", total "
                   + std::to_string(site.totalUm() * 1e-6) + "; inflow " + std::to_string(site.sourceRateMm3s() * 1e-9) + " m^3/s; fastest "
                   + std::to_string(speed * 1e-3) + " m/s, deepest " + std::to_string(deep * 1e-6) + " m, boxes " + std::to_string(site.window()->boxCount()));
            c.check((what + ": exact mass").c_str(), site.massErrorUm() == 0 && site.worstMoveErrorUm() == 0, std::to_string(site.massErrorUm()));
            c.check((what + ": no blow-up").c_str(), speed < 20000 && deep < 40000000,
                    std::to_string(speed) + " mm/s, " + std::to_string(deep) + " um");
        };
        {
        s0sites::Site& site = settled;
        if (!c.check("the window builds", move(px, py) && site.window() != nullptr)) return true;
        LidsAndDry(site, "at open", c);
        NewLidSlabs(f, reg, site, c);
        FullThickness(site, f, reg, "at open", c);
        NewLidsDiagnostic(site, *src, f, reg, "at open", c);
        c.metric("settled for (simulated s)", (float)site.lastSettleTicks() / 40.0f, "s");
        c.metric("first window build (ms, -O1)", (float)site.lastBuildMs(), "ms"); // wall-clock: a metric
        c.check("the river flows into the window", site.sourceRateMm3s() > 0, std::to_string(site.sourceRateMm3s()));
        site.tick(); // the grid's column speeds come from a step's discharges
        River(*site.window(), *src, f, site.originX(), site.originY(), reg.config().window, "at open (one tick)", c);
        // 120 s at the fall: the mean depth every 10 s against the opening's
        const Depths open = RiverDepths(*site.window(), *src, site.originX(), site.originY(), reg.config().window);
        c.note("at open: " + std::to_string(open.columns) + " river columns with water, mean " + std::to_string(open.now) + " m (generated "
               + std::to_string(open.generated) + "), over the carved depth " + std::to_string(open.overCarved) + " of them, mean slope "
               + std::to_string(open.slope));
        double lowest = open.now, highest = open.now;
        for (int tens = 1; tens <= 12; ++tens) {
            run(std::to_string(10 * tens) + " s at the fall", 400);
            const Depths d = RiverDepths(*site.window(), *src, site.originX(), site.originY(), reg.config().window);
            c.note(std::to_string(10 * tens) + " s: mean river depth " + std::to_string(d.now) + " m");
            lowest = std::min(lowest, d.now);
            highest = std::max(highest, d.now);
        }
        c.metric("river mean depth at open (m)", (float)open.now);
        c.metric("river mean depth, lowest in 120 s (m)", (float)lowest);
        c.metric("river mean depth, highest in 120 s (m)", (float)highest);
        c.check("the river stays as deep as it opened (10%)", lowest > 0.9 * open.now && highest < 1.1 * open.now,
                std::to_string(lowest) + " .. " + std::to_string(highest) + " of " + std::to_string(open.now));
        River(*site.window(), *src, f, site.originX(), site.originY(), reg.config().window, "after 120 s", c);
        }
        // downstream: follow the network from the spot, 80 m a step
        now = &walker;
        s0sites::Site& site = walker;
        if (!c.check("the walking window builds", move(px, py) && site.window() != nullptr)) return true;
        Vector3 at = spot;
        for (int step = 1; step <= 4; ++step) {
            for (int m = 0; m < 80; m += 4) {
                const RiverNetwork::Hit hit = net->nearest(at, 60.0f);
                if (!hit.found) break;
                at = Vector3Normalize(Vector3Add(at, Vector3Scale(hit.down, 4.0f / R)));
            }
            int x = 0, y = 0;
            if (!s0source::ColumnOf(reg, at, R, x, y)) break;
            const int before = site.moves();
            if (!c.check("the window follows", move(x, y) && site.covers(x, y))) break;
            c.metric(("window build after step " + std::to_string(step) + " (ms, -O1)").c_str(), (float)site.lastBuildMs(), "ms"); // wall-clock: a metric
            c.metric(("window swap after step " + std::to_string(step) + " (ms, -O1)").c_str(), (float)site.lastSwapMs(), "ms");   // wall-clock: a metric
            run("step " + std::to_string(step) + (site.moves() > before ? " moved" : " stayed"), 800);
            LidsAndDry(site, "step " + std::to_string(step), c);
            FullThickness(site, f, reg, "step " + std::to_string(step), c);
            NewLidsDiagnostic(site, *src, f, reg, "step " + std::to_string(step), c);
            River(*site.window(), *src, f, site.originX(), site.originY(), reg.config().window, "step " + std::to_string(step), c);
            c.check(("step " + std::to_string(step) + ": the river flows in").c_str(), site.sourceRateMm3s() > 0);
        }
        c.check("the window moved", site.moves() >= 2, std::to_string(site.moves()));

        // An edit: only the chunks it reaches are sampled again.
        {
            const std::vector<Column> near = Chunk(*src, cx, cy), far = Chunk(*src, cx - 2, cy - 2);
            const int i = 32, j = 32;
            const Column& col = near[(size_t)j * kChunk + i];
            const Vector3 d = s0source::ColumnDir(reg, cx * kChunk + i, cy * kChunk + j, R);
            TerrainDeltasBuilder b{ TerrainDeltas{} };
            const TerrainEdit pit{ Vector3Scale(d, R + reg.floorM + (float)((double)col.bedUm * 1e-6)), 3.0f, -1.0f, true };
            b.apply(pit, f);
            src->setDeltas(b.finish());
            const int built = src->stats().built;
            const std::vector<Column> dug = Chunk(*src, cx, cy);
            const Column& now = dug[(size_t)j * kChunk + i];
            c.check("a dig lowers the bed", col.bedUm - now.bedUm >= 1000000, std::to_string(col.bedUm - now.bedUm));
            c.check("a dig leaves the river facts", now.widthMm == col.widthMm && now.carvedUm == col.carvedUm && now.slopeE6 == col.slopeE6);
            int natural = 0; // (#6008) the generated ground and water, which the river's friction is made from
            for (size_t q = 0; q < dug.size(); ++q) {
                const Column &x = near[q], &y = dug[q];
                natural += x.bedUm != y.bedUm + y.cutUm || x.depthUm != (y.naturalDepthUm >= 0 ? y.naturalDepthUm : y.depthUm);
            }
            c.check("a dig leaves the generated ground and water", natural == 0, std::to_string(natural));
            c.check("a far chunk stays cached", Differ(far, Chunk(*src, cx - 2, cy - 2)) == 0 && src->stats().built == built + 1,
                    std::to_string(src->stats().built - built));
            src->setDeltas(nullptr);
            c.check("the edit taken back gives the old chunk", Differ(near, Chunk(*src, cx, cy)) == 0);
        }
        return true;
    });
}
