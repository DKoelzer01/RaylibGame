// world/s0-source-tunnel (#5863): ground dug and built beside the seed 42 home planet's river at census link 331417 reads
// the same through s0source::Source (the moving S0 window's ground) as through the test spot's column scan: a single
// tunnel, and two tunnels under a built slab (stacked roofs), after live digging and after a save and load of the edits.
// Field queries only: no chunks needed.
#include "scenario.h"
#include "bodies.h"
#include "rivers.h"
#include "s0sites.h"
#include "s0source.h"
#include "s0terrain.h"
#include "terraindeltas.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <unordered_set>
#include <vector>

namespace {

using s0sites::kChunk;

// A column as the window gets it: its bed and which layers over the bed's own are rock.
struct Got { int64_t bedUm = 0; std::vector<uint8_t> rock; };

Got FromSource(const s0source::Source& src, int i, int j, int layers) {
    std::vector<s0sites::Column> ch((size_t)kChunk * kChunk);
    std::vector<s0sites::ExtraRock> more;
    src.chunkRock(i / kChunk, j / kChunk, ch.data(), more);
    const s0sites::Column& col = ch[(size_t)(j % kChunk) * kChunk + i % kChunk];
    Got g{ col.bedUm, std::vector<uint8_t>((size_t)layers, 0) };
    for (int k = std::max<int>(col.roofK0, 0); k < std::min<int>(col.roofK1, layers); ++k) g.rock[(size_t)k] = 1;
    for (const s0sites::ExtraRock& r : more)
        if (r.q == (j % kChunk) * kChunk + i % kChunk)
            for (int k = r.k0; k < std::min<int>(r.k1, layers); ++k) g.rock[(size_t)k] = 1;
    return g;
}

// The layers over the bed's own that are solid somewhere: "a-b" runs.
std::string Runs(const std::vector<uint8_t>& rock) {
    std::string s;
    for (size_t k = 0; k < rock.size(); ++k) {
        if (!rock[k]) continue;
        size_t e = k;
        while (e < rock.size() && rock[e]) ++e;
        s += " " + std::to_string(k) + "-" + std::to_string(e);
        k = e;
    }
    return s.empty() ? " none" : s;
}

struct Site { const char* name; std::vector<std::pair<int, int>> cols; bool wantStacked = false; };

// Every edited column of the site, source against scan.
void Compare(ScenarioCtx& c, const s0source::Source& src, const TerrainDeltas* deltas, const std::vector<Site>& sites,
             const std::string& when) {
    const PlanetField& f = *c.field;
    const s0source::Region& r = src.region();
    for (const Site& site : sites) {
        int edited = 0, bed = 0, rock = 0, stacked = 0;
        double worstBed = 0.0; // m
        std::string first;
        for (const auto& [i, j] : site.cols) {
            const Vector3 d = s0source::ColumnDir(r, i, j, f.radius);
            const auto scan = s0terrain::ScanColumn(f, deltas, d, r.floorM, r.layers);
            bool touched = false;
            for (int k = 0; k < r.layers && !touched; ++k)
                touched = deltas->sample(Vector3Scale(d, f.radius + r.floorM + (float)k + 0.5f)) != 0.0f;
            if (!touched) continue;
            ++edited;
            std::vector<uint8_t> want((size_t)r.layers, 0);
            for (size_t s = 1; s < scan.size(); ++s) want[(size_t)(scan[s].z0Um / 1000000)] = 1;
            int runs = 0;
            for (size_t k = 0; k < want.size(); ++k) runs += want[k] && (k == 0 || !want[k - 1]);
            stacked += runs > 1;
            const Got got = FromSource(src, i, j, r.layers);
            // ScanColumn's bed is the true (unsnapped) height; the source keeps SnapBedUm of it, as the scan's own
            // roof layers are taken over the snapped bed.
            const int64_t scanBed = swe::SnapBedUm(scan[0].z1Um, 1000000);
            // The sampler fills the generator's voids (denser under the top ground), the scan does not: its dug surfaces
            // stand up to 0.52 m inside the scan's (measured here). So: beds to 0.6 m, and a run's edge may be a layer off.
            worstBed = std::max(worstBed, std::llabs(got.bedUm - scanBed) * 1e-6);
            const bool badBed = std::llabs(got.bedUm - scanBed) > 600000;
            // over both beds' layers: the layer a bed is in belongs to the bed
            bool badRock = false;
            for (int k = (int)(std::max(got.bedUm, scanBed) / 1000000) + 1; k < r.layers; ++k)
            {
                auto nextTo = [&](const std::vector<uint8_t>& v) { return v[(size_t)k - 1] || v[(size_t)k] || (k + 1 < r.layers && v[(size_t)k + 1]); };
                badRock = badRock || (got.rock[(size_t)k] && !nextTo(want)) || (want[(size_t)k] && !nextTo(got.rock));
            }
            bed += badBed;
            rock += badRock;
            if ((badBed || badRock) && first.empty())
                first = " first at " + std::to_string(i) + "," + std::to_string(j) + ": bed " + std::to_string(got.bedUm * 1e-6) + " against "
                        + std::to_string(scanBed * 1e-6) + ", rock" + Runs(got.rock) + " against" + Runs(want);
        }
        const std::string what = when + ", " + site.name;
        c.note(what + ": " + std::to_string(edited) + " edited columns, " + std::to_string(stacked) + " with stacked roofs, "
               + std::to_string(bed) + " beds and " + std::to_string(rock) + " rock columns differ, largest bed difference " + std::to_string(worstBed)
               + " m." + first);
        c.check((what + ": edited columns read").c_str(), edited > 0, std::to_string(edited));
        if (site.wantStacked) c.check((what + ": some columns have stacked roofs").c_str(), stacked > 0, std::to_string(stacked));
        c.check((what + ": the source's columns are the scan's").c_str(), bed == 0 && rock == 0,
                std::to_string(bed) + " beds, " + std::to_string(rock) + " rock" + first);
    }
}

// The cost of sampling the region's chunks: each chunk's fastest of five fresh sources, summed (ms).
double SampleMs(const std::shared_ptr<const PlanetField>& field, std::shared_ptr<const TerrainDeltas> deltas, const s0source::Region& r) {
    const int nx = r.nx / kChunk, ny = r.ny / kChunk;
    std::vector<double> best((size_t)nx * ny, 1e30);
    std::vector<s0sites::Column> ch((size_t)kChunk * kChunk);
    for (int rep = 0; rep < 5; ++rep) {
        std::string why;
        const auto src = s0source::Make(field, deltas, r, &why);
        if (!src) return 0.0;
        for (int y = 0; y < ny; ++y)
            for (int x = 0; x < nx; ++x) {
                const auto start = std::chrono::steady_clock::now(); // wall-clock: a metric
                src->chunk(x, y, ch.data());
                const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count(); // wall-clock: a metric
                double& b = best[(size_t)y * nx + x];
                b = std::min(b, ms);
            }
    }
    double sum = 0.0;
    for (double b : best) sum += b;
    return sum;
}

} // namespace

SCENARIO("world/s0-source-tunnel") {
    s.tags = { "world", "water", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 600.0;
    s.record = false;
    s.step("dig, read, save, load, read", 500.0, [](ScenarioCtx& c) {
        const std::shared_ptr<const PlanetField> field(std::shared_ptr<const PlanetField>(), c.field);
        const PlanetField& f = *field;
        const float R = f.radius;
        if (!c.check("a river network", f.rivers() != nullptr)) return true;
        const Vector3 spot = s0terrain::DirAt(0.0f, 0.0f, R);
        s0source::Region reg = s0source::FitRegion(f, spot, 256, 256);
        reg.floorM -= 16.0f; // room under the banks for the tunnels
        reg.layers = std::min(reg.layers + 16, s0source::kMaxLayers);
        std::string why;
        const auto src = s0source::Make(field, c.body->edits, reg, &why);
        if (!c.check("a source", src != nullptr, why)) return true;
        int px = 0, py = 0;
        if (!c.check("the spot is in the region", s0source::ColumnOf(reg, spot, R, px, py))) return true;

        // the first river column near the spot, then out of the river across its flow, and 10 m on into the bank
        auto column = [&](int i, int j) {
            std::vector<s0sites::Column> ch((size_t)kChunk * kChunk);
            src->chunk(i / kChunk, j / kChunk, ch.data());
            return ch[(size_t)(j % kChunk) * kChunk + i % kChunk];
        };
        int ri = -1, rj = -1;
        for (int d = 0; d < 48 && ri < 0; ++d)
            for (int i = px - d; i <= px + d && ri < 0; ++i)
                if (column(i, py).flow != s0sites::Flow::None) { ri = i; rj = py; }
        if (!c.check("a river column", ri >= 0)) return true;
        const s0sites::Flow flow = column(ri, rj).flow;
        const bool eastWest = flow == s0sites::Flow::East || flow == s0sites::Flow::West;
        const int sx = eastWest ? 0 : 1, sy = eastWest ? 1 : 0; // across the river
        int bi = ri, bj = rj;
        while (column(bi, bj).flow != s0sites::Flow::None && bj + sy < reg.ny && bi + sx < reg.nx) { bi += sx; bj += sy; }
        bi += 10 * sx;
        bj += 10 * sy;
        c.note("river at " + std::to_string(ri) + "," + std::to_string(rj) + ", bank at " + std::to_string(bi) + "," + std::to_string(bj));

        // two sites on the bank, 16 m apart along the river
        const int ax = sy, ay = sx;
        std::vector<TerrainEdit> edits;
        std::vector<Site> sites{ { "tunnel", {} }, { "stacked roofs", {}, true } };
        for (int n = 0; n < 2; ++n) {
            const int ci = bi + 16 * n * ax, cj = bj + 16 * n * ay;
            const float ground = reg.floorM + (float)((double)column(ci, cj).bedUm * 1e-6);
            c.note(std::string(sites[(size_t)n].name) + ": ground " + std::to_string(ground - reg.floorM) + " m over the floor");
            // strokes along the line away from the river, under or over the ground of the site's middle
            auto line = [&](float over, bool carve) {
                for (int m = -4; m <= 4; m += 1) {
                    TerrainEdit e{};
                    const Vector3 d = s0source::ColumnDir(reg, ci + m * sx, cj + m * sy, R);
                    e.center = Vector3Scale(d, R + ground + over);
                    e.radius = 2.0f;
                    e.carve = carve;
                    e.fill = !carve;
                    edits.push_back(e);
                }
            };
            line(-6.0f, true);
            if (n == 1) {
                line(-12.0f, true);
                line(5.0f, false);
            }
            for (int m = -4; m <= 4; ++m)
                for (int w = -1; w <= 1; ++w) sites[(size_t)n].cols.push_back({ ci + m * sx + w * ax, cj + m * sy + w * ay });
        }
        ApplyTerrainEdits(*c.body, edits.data(), edits.size());

        // live: the window's source takes the new snapshot
        src->setDeltas(c.body->edits);
        Compare(c, *src, c.body->edits.get(), sites, "live");

        // diagnostic probe (#6970): the densities deciding the live stacked-roofs mismatch at 143,140
        {
            bool found = false;
            for (const Site& site : sites)
                for (const auto& [i, j] : site.cols)
                    if (i == 143 && j == 140) found = true;
            if (found) {
                const Vector3 d = s0source::ColumnDir(reg, 143, 140, R);
                const float elev = f.elevation(d, 0.0f);
                const auto scan = s0terrain::ScanColumn(f, c.body->edits.get(), d, reg.floorM, reg.layers);
                const Got got = FromSource(*src, 143, 140, reg.layers);
                std::string spans;
                for (size_t s = 0; s < scan.size(); ++s) {
                    if (s) spans += ",";
                    spans += std::to_string(scan[s].z0Um) + "," + std::to_string(scan[s].z1Um);
                }
                c.note("density probe 143,140: scan spans " + spans + " source bed " + std::to_string((double)got.bedUm * 1e-6) + " rock" + Runs(got.rock) + " elev " + std::to_string(elev) + " floorM " + std::to_string(reg.floorM));
                for (float alt = reg.floorM + 44.0f; alt < reg.floorM + 68.0f; alt += 0.25f) {
                    const Vector3 p = Vector3Scale(d, R + alt);
                    c.note("density probe 143,140 alt " + std::to_string(alt) + " raw " + std::to_string(f.densityInColumn(p, R + alt, elev, 0.0f, nullptr)) + " meshCaves " + std::to_string(f.densityOnMesh(p, R + alt, true)) + " meshNoCaves " + std::to_string(f.densityOnMesh(p, R + alt, false)) + " delta " + std::to_string(c.body->edits->sample(p)) + " (ISO_LEVEL " + std::to_string(ISO_LEVEL) + ")");
                }
            }
        }

        // after a load: the edits through region files, a new source
        const std::filesystem::path tmp = std::filesystem::temp_directory_path()
            / ("s0tunnel-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())); // wall-clock: a unique name
        std::filesystem::create_directories(tmp);
        std::unordered_set<TerrainDeltas::Key> dirty;
        bool allDirty = true;
        std::string savedTo;
        c.check("the edits save", SaveRegionsFor(*c.body->edits, dirty, allDirty, savedTo, 0, tmp.string()) > 0);
        const auto loaded = LoadRegionsFor(0, tmp.string(), c.body->edits->strokes);
        std::filesystem::remove_all(tmp);
        if (!c.check("the edits load", loaded && !loaded->empty())) return true;
        const auto after = s0source::Make(field, loaded, reg, &why);
        if (!c.check("a source after the load", after != nullptr, why)) return true;
        Compare(c, *after, loaded.get(), sites, "after a load");

        // the window built on it holds the same rock (Site::Build takes the further runs)
        s0sites::Site win(reg.config(), after);
        win.update(px, py);
        if (!c.check("a window", win.window() != nullptr)) return true;
        const auto& rock = win.window()->terrain();
        int roofs = 0, missing = 0;
        for (const Site& site : sites)
            for (const auto& [i, j] : site.cols) {
                const Got got = FromSource(*after, i, j, reg.layers);
                const int x = i - win.originX(), y = j - win.originY();
                if (x < 0 || y < 0 || x >= rock.nx || y >= rock.ny) continue;
                for (int k = (int)(got.bedUm / 1000000) + 1; k < reg.layers; ++k)
                    if (got.rock[(size_t)k]) { ++roofs; missing += !rock.solid(x, y, k); }
            }
        c.check("the window has the source's roofs", roofs > 0 && missing == 0, std::to_string(missing) + " of " + std::to_string(roofs));
        c.metric("16 chunks, unedited, fastest of 5 (ms)", (float)SampleMs(field, nullptr, reg), "ms"); // wall-clock: a metric
        c.metric("16 chunks, edited, fastest of 5 (ms)", (float)SampleMs(field, loaded, reg), "ms");    // wall-clock: a metric
        return true;
    });
}
