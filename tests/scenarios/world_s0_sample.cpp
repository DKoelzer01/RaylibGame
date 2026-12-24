// world/s0-sample (#5655, slice 9): s0terrain::Sample on rectangles of the seed 42 home planet: a river crossing one (a
// source in, an outlet out), a lake, a cave shaft filled in S0's input only, a built roof kept and a dug pit followed,
// and swe::Hybrid taking the table with exact mass. Field queries and the sim only: no chunks needed.
#include "scenario.h"
#include "jobsystem.h"
#include "rivers.h"
#include "s0terrain.h"
#include "swe_tier.h"
#include "terraindeltas.h"
#include "voxel.h"
#include "bodies.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <thread>
#include <string>
#include <vector>

namespace {

// Every layer wholly under a column's bed is rock.
int HolesUnderBed(const s0terrain::Table& t) {
    int holes = 0;
    for (int j = 0; j < t.ny; ++j)
        for (int i = 0; i < t.nx; ++i)
            for (int k = 0; k < std::min<int>((int)(t.bedUm[(size_t)j * t.nx + i] / 1000000), t.nz); ++k) holes += !t.rock.solid(i, j, k);
    return holes;
}

// Columns of part (same frame, floor and layer count as whole, and inside it) that differ from it in bed, water or a layer.
int Differ(const s0terrain::Table& part, const s0terrain::Table& whole) {
    int differ = 0;
    for (int j = 0; j < part.ny; ++j)
        for (int i = 0; i < part.nx; ++i) {
            const int wi = part.i0 - whole.i0 + i, wj = part.j0 - whole.j0 + j;
            const size_t q = (size_t)j * part.nx + i, w = (size_t)wj * whole.nx + wi;
            bool same = part.bedUm[q] == whole.bedUm[w] && part.riverUm[q] == whole.riverUm[w] && part.lakeUm[q] == whole.lakeUm[w];
            for (int k = 0; same && k < part.nz; ++k) same = part.rock.solid(i, j, k) == whole.rock.solid(wi, wj, k);
            const s0terrain::RiverColumn &a = part.river[q], &b = whole.river[w];
            same = same && a.east == b.east && a.north == b.north && a.widthM == b.widthM && a.depthM == b.depthM && a.slope == b.slope;
            differ += !same;
        }
    return differ;
}

// Columns whose rock does not stand at the table's bed (setBedUm).
int BedsOff(const s0terrain::Table& t) {
    int off = 0;
    for (int j = 0; j < t.ny; ++j)
        for (int i = 0; i < t.nx; ++i) off += t.rock.bedUm(i, j) != t.bedUm[(size_t)j * t.nx + i];
    return off;
}

float BedM(const s0terrain::Table& t, int i, int j) { return t.floorM + (float)((double)t.bedUm[(size_t)j * t.nx + i] * 1e-6); }

// The table into swe::Hybrid for `ticks`: the mass error.
int64_t Run(const s0terrain::Table& t, int ticks) {
    swe::Config c;
    c.nx = t.nx; c.ny = t.ny;
    for (int k = 0; k < 4; ++k) { c.edge[k] = t.edge[k]; c.edgeSlopeE6[k] = t.edgeSlopeE6[k]; }
    swe::Hybrid h(c, swe::Config3{}, t.rock, swe::TierConfig{});
    JobSystem js;
    h.setJobs(&js);
    for (int j = 0; j < t.ny; ++j)
        for (int i = 0; i < t.nx; ++i) {
            const size_t q = (size_t)j * t.nx + i;
            if (t.lakeUm[q] + t.riverUm[q]) h.setDepthUm(i, j, t.lakeUm[q] + t.riverUm[q]);
            if (t.sourceMm3s[q]) h.setSourceMm3s(i, j, t.sourceMm3s[q]);
        }
    h.evaluate();
    for (int k = 0; k < ticks; ++k) h.tick();
    return h.massErrorUm();
}

// Columns whose river facts are not RiverNetwork::nearest's (natural water, within the half width, no lake water).
// facts: how many columns have them.
int FactsOff(const RiverNetwork& net, const s0terrain::Table& t, float radius, int& facts) {
    const RiverNetwork::NaturalScope natural;
    int off = 0;
    facts = 0;
    for (int j = 0; j < t.ny; ++j)
        for (int i = 0; i < t.nx; ++i) {
            const Vector3 d = t.columnDir(i, j, radius);
            float level, outside;
            const bool lake = net.lakeAt(d, level, outside) && outside < RiverNetwork::kLakeMargin;
            const RiverNetwork::Hit hit = net.nearest(d, 60.0f);
            const bool in = !lake && hit.found && hit.dist <= hit.halfWidth;
            const s0terrain::RiverColumn& rc = t.river[(size_t)j * t.nx + i];
            facts += rc.widthM > 0.0f;
            if (!in) { off += rc.widthM != 0.0f || rc.depthM != 0.0f || rc.slope != 0.0f || rc.east != 0.0f || rc.north != 0.0f; continue; }
            off += rc.widthM != 2.0f * hit.halfWidth || rc.depthM != hit.depth || rc.slope != hit.slope
                   || rc.east != Vector3DotProduct(hit.down, t.east) || rc.north != Vector3DotProduct(hit.down, t.north);
        }
    return off;
}

// FNV-1a over everything of the table's ground and water: a change that must leave it alone prints the same number.
std::string GroundHash(const s0terrain::Table& t) {
    uint64_t h = 1469598103934665603ull;
    auto mix = [&h](const void* p, size_t n) { for (size_t i = 0; i < n; ++i) { h ^= ((const unsigned char*)p)[i]; h *= 1099511628211ull; } };
    auto all = [&](const auto& v) { if (!v.empty()) mix(v.data(), v.size() * sizeof v[0]); };
    mix(&t.nx, sizeof t.nx); mix(&t.ny, sizeof t.ny); mix(&t.nz, sizeof t.nz); mix(&t.floorM, sizeof t.floorM);
    all(t.rock.rock); all(t.bedUm); all(t.groundUm); all(t.riverUm); all(t.lakeUm); all(t.sourceMm3s);
    for (int j = 0; j < t.ny; ++j)
        for (int i = 0; i < t.nx; ++i) { const int64_t bed = t.rock.bedUm(i, j); mix(&bed, sizeof bed); }
    mix(&t.filledColumns, sizeof t.filledColumns); mix(&t.walledColumns, sizeof t.walledColumns);
    return std::to_string(h);
}

} // namespace

SCENARIO("world/s0-sample") {
    s.tags = { "world", "water", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 900.0;
    s.record = false;
    s.step("rectangles", 500.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const float R = f.radius;
        const RiverNetwork* net = f.rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        std::string why;
        auto sample = [&](Vector3 at, int n, const TerrainDeltas* d, s0terrain::Table& t) {
            s0terrain::Rect r = s0terrain::Centred(at, n, n);
            r.countVoids = true;
            return s0terrain::Sample(f, d, r, nullptr, t, &why);
        };

        // A river: the test spot's fall, 128 m round it.
        const Vector3 spot = s0terrain::DirAt(0.0f, 0.0f, R);
        s0terrain::Table river;
        const double t0 = GetTime(); // wall-clock: a metric
        if (!c.check("the river rectangle samples", sample(spot, 128, nullptr, river), why)) return true;
        c.metric("128x128 sample (s)", (float)(GetTime() - t0), "s"); // wall-clock: a metric
        int in = 0, out = 0;
        for (const s0terrain::Reach& r : river.reaches) {
            (r.inflow ? in : out)++;
            c.note(std::string(r.inflow ? "in" : "out") + " side " + std::to_string((int)r.side) + ": width " + std::to_string(r.channel.widthM)
                   + " depth " + std::to_string(r.channel.depthM) + " slope " + std::to_string(r.channel.slope) + " columns " + std::to_string(r.columns.size()));
        }
        c.check("the river flows in and out", in >= 1 && out >= 1 && river.dischargeMm3s > 0, std::to_string(in) + " in, " + std::to_string(out) + " out");
        c.check("no hole under the bed", HolesUnderBed(river) == 0);
        c.note("ground hash, river 128x128: " + GroundHash(river));
        {
            int facts = 0;
            const int off = FactsOff(*net, river, R, facts);
            c.metric("river columns with facts", (float)facts);
            c.check("river facts match the network", facts > 0 && off == 0, std::to_string(off) + " off, " + std::to_string(facts) + " with facts");
        }
        c.metric("discharge (m^3/s)", (float)((double)river.dischargeMm3s * 1e-9));
        c.metric("walled edge columns", (float)river.walledColumns);
        c.check("river: the rock stands at the bed", BedsOff(river) == 0, std::to_string(BedsOff(river)));

        // The bowl of the fall's plunge pool (0.7 of the fall record's radius) starts wet. Dry columns out to the full
        // radius are only noted.
        {
            const float floorM = river.floorM;
            int inPool = 0, dry = 0, rimDry = 0;
            net->forEachFallNear(s0terrain::DirAt(16.0f, 0.0f, R), 30.0f, [&](const RiverNetwork::Fall& fl) {
                if (fl.poolRadius <= 0.0f) return;
                const Vector3 lip = Vector3Scale(fl.lip, R), centre = Vector3Add(lip, Vector3Scale(fl.down, 0.6f * fl.poolRadius));
                for (int j = 1; j < river.ny - 1; ++j)
                    for (int i = 1; i < river.nx - 1; ++i) {
                        const Vector3 p = Vector3Scale(river.columnDir(i, j, R), R);
                        if (Vector3Distance(p, centre) >= fl.poolRadius || Vector3DotProduct(Vector3Subtract(p, lip), fl.down) < 0.0f) continue;
                        if (floorM + (float)((double)river.bedUm[(size_t)j * river.nx + i] * 1e-6) >= fl.top - fl.drop - 0.05f) continue;
                        const size_t q = (size_t)j * river.nx + i;
                        const bool isDry = river.riverUm[q] + river.lakeUm[q] == 0;
                        if (Vector3Distance(p, centre) < 0.7f * fl.poolRadius) { ++inPool; dry += isDry; continue; }
                        if (!isDry) continue;
                        ++rimDry;
                        const Vector3 d = river.columnDir(i, j, R);
                        const PlanetField::WaterSource ws = f.waterSourceAt(d);
                        const RiverNetwork::Hit hit = net->nearest(d, 60.0f);
                        c.note("dry rim column " + std::to_string(i) + "," + std::to_string(j) + ": from centre " + std::to_string(Vector3Distance(p, centre))
                               + " source kind " + std::to_string((int)ws.kind) + " level " + std::to_string(ws.level) + " bed " + std::to_string(BedM(river, i, j))
                               + " lower water " + std::to_string(fl.top - fl.drop) + " river dist " + std::to_string(hit.found ? hit.dist : -1.0f)
                               + " half width " + std::to_string(hit.found ? hit.halfWidth : 0.0f) + " hit level " + std::to_string(hit.found ? hit.level : 0.0f));
                    }
                c.note("pool radius " + std::to_string(fl.poolRadius) + " half width " + std::to_string(fl.halfWidth));
            });
            c.metric("plunge-pool columns under the lower water", (float)inPool);
            c.metric("dry plunge-pool rim columns", (float)rimDry);
            c.check("the plunge pool starts wet", inPool > 0 && dry == 0, std::to_string(dry) + " dry of " + std::to_string(inPool));
        }
        const int64_t err = Run(river, 400);
        c.check("river: exact mass", err == 0, std::to_string(err));

        // A built roof stays a roof, a dug pit moves the bed: at a dry column north of the middle.
        {
            const int i = 64, j = 100;
            const Vector3 d = river.columnDir(i, j, R);
            const float bed = BedM(river, i, j);
            TerrainDeltasBuilder b{ TerrainDeltas{} };
            TerrainEdit roof{ Vector3Scale(d, R + bed + 8.0f), 2.5f, 1.0f };
            roof.fill = true;
            b.apply(roof, f);
            const TerrainEdit pit{ Vector3Scale(river.columnDir(i, 20, R), R + BedM(river, i, 20)), 3.0f, -1.0f, true };
            b.apply(pit, f);
            s0terrain::Table edited;
            const auto edits = b.finish();
            if (c.check("the edited rectangle samples", sample(spot, 128, edits.get(), edited), why)) {
                s0terrain::Rect r = s0terrain::Centred(spot, 128, 128);
                r.countVoids = true;
                // the rows on the caller alone: the same table as on the pool (SampleGround: AddRivers walls edge columns)
                s0terrain::Table one, many;
                const bool ok = s0terrain::SampleGround(f, edits.get(), r, one, &why, nullptr, 1)
                                && s0terrain::SampleGround(f, edits.get(), r, many, &why);
                int cells = 0;
                for (int k = 0; ok && one.nz == many.nz && k < one.nz; ++k)
                    for (int y = 0; y < one.ny; ++y)
                        for (int x = 0; x < one.nx; ++x) cells += one.rock.solid(x, y, k) != many.rock.solid(x, y, k);
                c.check("one thread gives the same table", ok && one.floorM == many.floorM && one.nz == many.nz && cells == 0
                        && one.bedUm == many.bedUm && one.riverUm == many.riverUm && one.lakeUm == many.lakeUm
                        && one.filledColumns == many.filledColumns, std::to_string(cells) + " cells differ");
                const float roofBed = BedM(edited, i, j), pitBed = BedM(edited, i, 20), was = BedM(river, i, 20);
                const int lid = edited.rock.lidK(i, j);
                c.check("a built roof is not the bed", fabsf(roofBed - bed) <= 1.0f && lid < edited.nz, "bed " + std::to_string(roofBed - bed) + " m, lid layer " + std::to_string(lid));
                c.check("a dug pit lowers the bed", was - pitBed >= 2.0f, std::to_string(was - pitBed));
            }
        }

        // The generated water, not the live flow: the same table under a dammed river.
        if (!river.reaches.empty()) {
            std::vector<std::pair<int, float>> dam, undo;
            for (const s0terrain::Reach& r : river.reaches) { dam.push_back({ r.piece, 0.0f }); undo.push_back({ r.piece, net->flowOf(r.piece) }); }
            const int q = river.reaches[0].columns[0];
            const Vector3 d = river.columnDir(q % river.nx, q / river.nx, R);
            const float wide = net->nearest(d, 60.0f).halfWidth;
            net->setFlowState(dam, {});
            const float dammed = net->nearest(d, 60.0f).halfWidth;
            s0terrain::Table t;
            const bool ok = sample(spot, 128, nullptr, t);
            net->setFlowState(undo, {});
            c.check("the dam narrows the live river", dammed < wide, std::to_string(dammed) + " of " + std::to_string(wide));
            c.check("a dammed river samples as generated", ok && t.riverUm == river.riverUm && t.bedUm == river.bedUm
                    && t.sourceMm3s == river.sourceMm3s && t.reaches.size() == river.reaches.size());
        }

        // A river through a corner, diagonally (the frame turned 45 degrees, the south-east corner on the river upstream of
        // the fall): one inflow, and no source on the outer ring, which an opened side walls.
        {
            float best = 1e9f;
            Vector3 on{};
            for (float y = -20.0f; y <= 20.0f; y += 0.5f) {
                const Vector3 d = s0terrain::DirAt(40.0f, y, R);
                const RiverNetwork::Hit h = net->nearest(d, 60.0f);
                if (h.found && h.dist < best) { best = h.dist; on = d; }
            }
            s0terrain::Rect r = s0terrain::Centred(on, 48, 48);
            const Vector3 e = r.frame.east, n = r.frame.north;
            r.frame.east = Vector3Normalize(Vector3Add(e, n));
            r.frame.north = Vector3Normalize(Vector3Subtract(n, e));
            r.i0 = -(r.nx - 2); r.j0 = -1;
            s0terrain::Table t;
            if (c.check("the corner rectangle samples", s0terrain::Sample(f, nullptr, r, [](const s0terrain::Channel&) { return 1.0; }, t, &why), why)) {
                int in = 0, outer = 0;
                int64_t sum = 0;
                for (const s0terrain::Reach& reach : t.reaches) in += reach.inflow;
                for (int j = 0; j < t.ny; ++j)
                    for (int i = 0; i < t.nx; ++i) {
                        const int64_t v = t.sourceMm3s[(size_t)j * t.nx + i];
                        sum += v;
                        outer += v != 0 && (i == 0 || j == 0 || i == t.nx - 1 || j == t.ny - 1);
                    }
                auto wet = [&](int i, int j) { return t.riverUm[(size_t)j * t.nx + i] > 0; };
                c.check("the river covers both legs of the corner", wet(t.nx - 2, 3) && wet(t.nx - 4, 1) && wet(t.nx - 2, 0));
                c.check("a diagonal corner crossing flows in once", in == 1 && sum == t.dischargeMm3s && sum > 990000000 && sum <= 1000000000,
                        std::to_string(in) + " in, " + std::to_string((double)sum * 1e-9) + " m^3/s");
                c.check("no source on the outer ring", outer == 0, std::to_string(outer));
            }
        }

        // A rectangle far from its anchor sits where its columns are.
        {
            s0terrain::Rect r = s0terrain::Centred(spot, 64, 64);
            r.i0 = 500; r.floorM = river.floorM; r.nz = river.nz;
            s0terrain::Table t;
            if (c.check("the far rectangle samples", s0terrain::SampleGround(f, nullptr, r, t, &why), why)) {
                float off = 0.0f;
                for (int j = 0; j < t.ny; ++j)
                    for (int i = 0; i < t.nx; ++i) {
                        const Vector3 at = Vector3Add(t.origin, Vector3Add(Vector3Scale(t.east, (float)i + 0.5f), Vector3Scale(t.north, (float)j + 0.5f)));
                        off = std::max(off, Vector3Distance(at, Vector3Scale(t.columnDir(i, j, R), R + t.floorM)));
                    }
                c.check("origin agrees with columnDir", off < 1.0f, std::to_string(off) + " m"); // 0.55 expected; float positions at 60 km step 4 mm
            }
        }

        // What a column holds does not depend on the rectangle that asks: after a dig at the chunk seam and a block placed
        // beside it, chunks near to and far from the edits match one window, and columns away from them are unchanged.
        {
            s0terrain::Rect w = s0terrain::Centred(spot, 128, 128);
            w.floorM = river.floorM; w.nz = river.nz;
            s0terrain::Table before;
            s0terrain::SampleGround(f, nullptr, w, before, &why);
            TerrainDeltasBuilder b{ TerrainDeltas{} };
            const TerrainEdit dig{ Vector3Scale(before.columnDir(64, 64, R), R + BedM(before, 64, 64)), 3.0f, -1.0f, true };
            b.apply(dig, f);
            TerrainEdit block{ Vector3Scale(before.columnDir(120, 64, R), R + BedM(before, 120, 64) + 3.0f), 2.0f, 1.0f };
            block.fill = true;
            b.apply(block, f);
            const auto edits = b.finish();
            s0terrain::Table window;
            s0terrain::SampleGround(f, edits.get(), w, window, &why);
            const int at[][3] = { { -32, -16, 32 }, { 0, -16, 32 }, { 40, -16, 24 }, { -64, -64, 24 } }; // i0, j0, size: west and east of the seam, the block's, a far corner
            for (const auto& a : at) {
                s0terrain::Rect r = w;
                r.i0 = a[0]; r.j0 = a[1]; r.nx = r.ny = a[2];
                s0terrain::Table part;
                s0terrain::SampleGround(f, edits.get(), r, part, &why);
                const int differ = Differ(part, window);
                c.check(("edited chunk matches the edited window at " + std::to_string(a[0]) + "," + std::to_string(a[1])).c_str(), differ == 0, std::to_string(differ));
            }
            int moved = 0;
            for (int j = 0; j < 128; ++j)
                for (int i = 0; i < 128; ++i) {
                    if (std::hypot((float)(i - 64), (float)(j - 64)) < 8.0f || std::hypot((float)(i - 120), (float)(j - 64)) < 8.0f) continue;
                    const size_t q = (size_t)j * 128 + i;
                    bool same = window.bedUm[q] == before.bedUm[q];
                    for (int k = 0; same && k < window.nz; ++k) same = window.rock.solid(i, j, k) == before.rock.solid(i, j, k);
                    moved += !same;
                }
            c.check("an edit changes no column away from it", moved == 0, std::to_string(moved));
            c.check("the dig lowers the bed at the seam", before.bedUm[64 * 128 + 64] - window.bedUm[64 * 128 + 64] >= 1000000);
        }

        // 64 m chunks of one frame, floor and layer count: they match the rectangle column for column, on jobs too.
        {
            int riverWet = 0;
            for (int32_t v : river.riverUm) riverWet += v > 0;
            c.check("river columns start wet", riverWet > 0, std::to_string(riverWet));
            s0terrain::Rect r = s0terrain::Centred(spot, 64, 64);
            r.floorM = river.floorM; r.nz = river.nz;
            s0terrain::Rect west = r, east = r;
            west.i0 = -64; east.i0 = 0;
            s0terrain::Table a, b;
            const double t1 = GetTime(); // wall-clock: a metric
            std::string wa, wb;
            std::thread other([&] { s0terrain::SampleGround(f, nullptr, west, a, &wa); });
            s0terrain::SampleGround(f, nullptr, east, b, &wb);
            other.join();
            c.metric("two 64x64 chunks on two threads (s)", (float)(GetTime() - t1), "s"); // wall-clock: a metric
            s0terrain::Table one;
            const double t2 = GetTime(); // wall-clock: a metric
            s0terrain::SampleGround(f, nullptr, east, one, &why);
            c.metric("one 64x64 chunk fill (ms)", (float)(1000.0 * (GetTime() - t2)), "ms"); // wall-clock: a metric
            c.note("ground hash, chunk 64x64: " + GroundHash(one));
            {
                // What the facts add to that chunk: the second lakeAt and nearest() on its source columns, on one thread.
                const RiverNetwork::NaturalScope natural;
                std::vector<Vector3> wetDirs;
                for (int j = 0; j < one.ny; ++j)
                    for (int i = 0; i < one.nx; ++i)
                        if (f.waterSourceAt(one.columnDir(i, j, R)).kind) wetDirs.push_back(one.columnDir(i, j, R));
                float sum = 0.0f;
                const double t4 = GetTime(); // wall-clock: a metric
                for (const Vector3& d : wetDirs) {
                    float level, outside;
                    if (net->lakeAt(d, level, outside) && outside < RiverNetwork::kLakeMargin) continue;
                    sum += net->nearest(d, 60.0f).halfWidth;
                }
                const double ms = 1000.0 * (GetTime() - t4); // wall-clock: a metric
                c.metric("river facts, one thread (ms)", (float)ms, "ms");
                c.note("river facts queried on " + std::to_string(wetDirs.size()) + " of 4096 columns (half widths sum " + std::to_string(sum) + ")");
                int facts = 0;
                const int off = FactsOff(*net, one, R, facts);
                c.check("chunk facts match the network", off == 0, std::to_string(off) + " off, " + std::to_string(facts) + " with facts");
            }
            TerrainDeltasBuilder db{ TerrainDeltas{} };
            TerrainEdit dent{ Vector3Scale(one.columnDir(32, 32, R), R + BedM(one, 32, 32)), 3.0f, -1.0f, true };
            db.apply(dent, f);
            const auto edits = db.finish();
            s0terrain::Table dug;
            const double t3 = GetTime(); // wall-clock: a metric
            s0terrain::SampleGround(f, edits.get(), east, dug, &why);
            c.metric("one edited 64x64 chunk fill (ms)", (float)(1000.0 * (GetTime() - t3)), "ms"); // wall-clock: a metric
            s0terrain::Table dugJob;
            std::thread job([&] { s0terrain::SampleGround(f, edits.get(), east, dugJob, &wa); });
            s0terrain::SampleGround(f, edits.get(), east, dug, &why);
            job.join();
            c.check("an edited chunk on a job is the same", dugJob.bedUm == dug.bedUm && dugJob.rock.rock == dug.rock.rock);
            int differ = 0;
            if (a.bedUm.size() == 4096 && b.bedUm.size() == 4096)
                for (int j = 0; j < 64; ++j)
                    for (int i = 0; i < 64; ++i) {
                        const size_t q = (size_t)j * 64 + i, wq = (size_t)(j + 32) * 128 + i, eq = wq + 64;
                        const int64_t wall = (int64_t)river.nz * 1000000; // the window's walled edge columns are not ground
                        differ += river.bedUm[wq] != wall && a.bedUm[q] != river.bedUm[wq];
                        differ += river.bedUm[eq] != wall && b.bedUm[q] != river.bedUm[eq];
                    }
            c.check("chunks line up with the rectangle", a.bedUm.size() == 4096 && b.bedUm.size() == 4096 && differ == 0, std::to_string(differ));
            s0terrain::Table alone;
            s0terrain::SampleGround(f, nullptr, west, alone, &why);
            c.check("a job gives the same chunk", a.bedUm == alone.bedUm && a.rock.rock == alone.rock.rock);
        }

        // A lake: the first one found among the planet's directions.
        Vector3 lakeAt{};
        for (int k = 0; k < 20000; ++k) {
            const float y = 1.0f - 2.0f * ((float)k + 0.5f) / 20000.0f, a = 2.39996f * (float)k, r = sqrtf(1.0f - y * y);
            const Vector3 d = { r * cosf(a), y, r * sinf(a) };
            const PlanetField::WaterSource ws = f.waterSourceAt(d);
            if (ws.kind == 2 && f.elevation(d, 0.0f) < ws.level - 2.0f) { lakeAt = d; break; }
        }
        if (c.check("a lake found", Vector3Length(lakeAt) > 0.5f)) {
            s0terrain::Table lake;
            if (c.check("the lake rectangle samples", sample(lakeAt, 64, nullptr, lake), why)) {
                int wet = 0;
                for (int32_t v : lake.lakeUm) wet += v > 0;
                c.metric("lake columns of 4096", (float)wet);
                c.check("the lake is filled", wet > 0);
                c.note("ground hash, lake 64x64: " + GroundHash(lake));
                c.check("lake: no hole under the bed", HolesUnderBed(lake) == 0);
                const int64_t e = Run(lake, 100);
                c.check("lake: exact mass", e == 0, std::to_string(e));
            }
        }

        // A shaft: the field has air under the ground there, S0's input does not.
        std::vector<PlanetField::CaveShaft> shafts;
        for (int k = 0; k < 4000 && shafts.empty(); ++k) {
            const Vector3 d = s0terrain::DirAt((float)(k % 40) * 200.0f - 4000.0f, (float)(k / 40) * 80.0f - 4000.0f, R);
            const Vector3 p = Vector3Scale(d, R + f.elevation(d, 0.0f));
            f.shaftsNear(Vector3SubtractValue(p, 40.0f), Vector3AddValue(p, 40.0f), shafts);
        }
        if (c.check("a shaft found", !shafts.empty())) {
            s0terrain::Table cave;
            if (c.check("the shaft rectangle samples", sample(Vector3Normalize(shafts[0].top), 64, nullptr, cave), why)) {
                c.metric("columns with voids filled, of 4096", (float)cave.filledColumns);
                c.check("voids were filled", cave.filledColumns > 0);
                c.check("shaft: no hole under the bed", HolesUnderBed(cave) == 0);
            }
        }
        return true;
    });
}
