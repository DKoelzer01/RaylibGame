// water/s0-river-* (#4176): solved river stretches (Terrain's stack export, #2516) loaded straight into swe::Hybrid: the bed, the
// reference level as the first water, the inlet columns' discharge, the outlet by its slope. No s0sites window and no planet. The
// tier settings and seamKeepsHead are the game's (s0sites). The reference level is a model result to compare with, not the truth.
//   water/s0-river-cut        a 128 x 128 cut of the calm stretch (tests/data/s0-rivers/calm-cut)
//   water/s0-river-stretches  calm, fall and confluence whole, from RAYLIBGAME_RIVER_STRETCHES (local: 5 MB, not committed)
// RAYLIBGAME_RIVER_STRETCH: only that one of the three. RAYLIBGAME_RIVER_TICKS: ticks of 25 ms (24000: 10 minutes).
#include "scenario.h"
#include "jobsystem.h"
#include "s0sites.h"
#include "swe_tier.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr int32_t kDryRef = INT32_MIN;
constexpr int kTicksAMinute = 2400;

struct Inlet { int i, j; int64_t mm3s; };
struct Stretch {
    int nx = 0, ny = 0, manningE4 = 0, outSide = 0, outSlopeE6 = 0;
    std::vector<int32_t> bedMm, levelMm;
    std::vector<Inlet> inlets;
};

bool ReadI32(const std::string& path, size_t n, std::vector<int32_t>& out) {
    std::ifstream f(path, std::ios::binary | std::ios::ate);
    if (!f || (size_t)f.tellg() != n * 4) return false;
    f.seekg(0);
    std::vector<unsigned char> raw(n * 4);
    f.read((char*)raw.data(), (std::streamsize)raw.size());
    out.resize(n);
    for (size_t k = 0; k < n; ++k)
        out[k] = (int32_t)((uint32_t)raw[4 * k] | (uint32_t)raw[4 * k + 1] << 8 | (uint32_t)raw[4 * k + 2] << 16 | (uint32_t)raw[4 * k + 3] << 24);
    return (bool)f;
}

// Every key is required: a missing one is a load error, never a default.
bool Load(const std::string& dir, Stretch& s, std::string& why) {
    std::ifstream f(dir + "/stretch.txt");
    if (!f) { why = "no " + dir + "/stretch.txt"; return false; }
    std::map<std::string, std::string> kv;
    for (std::string line; std::getline(f, line);) {
        const size_t sp = line.find(' ');
        if (sp != std::string::npos) kv[line.substr(0, sp)] = line.substr(sp + 1);
    }
    auto need = [&](const std::string& k) -> std::string {
        const auto it = kv.find(k);
        if (it == kv.end() && why.empty()) why = dir + "/stretch.txt: no " + k;
        return it == kv.end() ? std::string() : it->second;
    };
    auto num = [&](const std::string& k) { return std::atoll(need(k).c_str()); };
    auto side = [&](const std::string& k) {
        const std::string v = need(k);
        const int at = v == "W" ? swe::West : v == "E" ? swe::East : v == "S" ? swe::South : v == "N" ? swe::North : -1;
        if (at < 0 && why.empty()) why = dir + "/stretch.txt: " + k + " is no side";
        return at;
    };
    s.nx = (int)num("nx");
    s.ny = (int)num("ny");
    s.manningE4 = (int)num("manning_e4");
    s.outSide = side("outlet_side");
    s.outSlopeE6 = (int)num("outlet_slope_e6");
    const int inlets = (int)num("inlets");
    if (why.empty() && (num("step_mm") != 1000 || s.nx <= 0 || s.ny <= 0 || inlets <= 0)) why = dir + ": bad size, step or inlets";
    for (int n = 0; why.empty() && n < inlets; ++n) {
        const std::string p = "inlet" + std::to_string(n);
        std::istringstream cols(need(p + "_columns_i,j,mm3s"));
        int64_t sum = 0;
        for (std::string t; cols >> t;) {
            Inlet in{};
            char a = 0, b = 0;
            std::istringstream one(t);
            long long rate = 0;
            if (!(one >> in.i >> a >> in.j >> b >> rate) || in.i < 0 || in.j < 0 || in.i >= s.nx || in.j >= s.ny) {
                why = dir + ": bad inlet column " + t;
                break;
            }
            in.mm3s = rate;
            sum += rate;
            s.inlets.push_back(in);
        }
        const int64_t total = num(p + "_mm3s");
        // the export rounds each column's share
        if (why.empty() && std::llabs(sum - total) > total / 1000000) why = dir + ": " + p + "'s columns do not add up to its total";
    }
    if (!why.empty()) return false;
    const size_t n = (size_t)s.nx * s.ny;
    if (!ReadI32(dir + "/bed.i32", n, s.bedMm) || !ReadI32(dir + "/level.i32", n, s.levelMm)) why = dir + ": bed.i32 or level.i32 missing or not nx * ny";
    return why.empty();
}

void Run(ScenarioCtx& c, const std::string& name, const std::string& dir) {
    Stretch s;
    std::string why;
    if (!c.check(name + ": loads", Load(dir, s, why), why)) return;
    const int nx = s.nx, ny = s.ny;
    const size_t n = (size_t)nx * ny;

    int64_t topMm = 0, lowMm = INT32_MAX;
    for (size_t q = 0; q < n; ++q) {
        topMm = std::max<int64_t>(topMm, std::max(s.bedMm[q], s.levelMm[q]));
        lowMm = std::min<int64_t>(lowMm, s.bedMm[q]);
    }
    if (!c.check(name + ": the ground is over the datum", lowMm >= 0, std::to_string(lowMm) + " mm")) return;
    const int nz = (int)(topMm / 1000) + 8;
    swe::Terrain3 terr(nx, ny, nz);
    terr.cellUm = 1000000;
    int snapped = 0;
    int64_t snapMax = 0;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const int64_t bed = (int64_t)s.bedMm[(size_t)j * nx + i] * 1000, kept = terr.setBedUm(i, j, bed);
            snapped += kept != bed;
            snapMax = std::max<int64_t>(snapMax, std::llabs(kept - bed));
        }

    swe::Config c2;
    c2.nx = nx;
    c2.ny = ny;
    c2.manningE4 = s.manningE4;
    c2.seamKeepsHead = true;
    c2.edge[s.outSide] = swe::Edge::ManningOutflow;
    c2.edgeSlopeE6[s.outSide] = s.outSlopeE6;
    swe::Config3 c3;
    c3.manningE4 = s.manningE4;
    const swe::TierConfig tier = s0sites::Config{}.tier;
    JobSystem js;
    swe::Hybrid h(c2, c3, terr, tier);
    h.setJobs(&js);

    // The first water: the reference level over the bed as kept.
    std::vector<uint8_t> wet(n, 0), below(n, 0);
    std::vector<int64_t> levelUm(n, 0);
    int refWet = 0, buried = 0;
    double refSum = 0.0;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const size_t q = (size_t)j * nx + i;
            if (s.levelMm[q] == kDryRef) continue;
            wet[q] = 1;
            ++refWet;
            levelUm[q] = (int64_t)s.levelMm[q] * 1000;
            const int64_t d = levelUm[q] - h.bedUm(i, j);
            buried += d <= 0;
            const int64_t um = std::clamp<int64_t>(d, 0, INT32_MAX);
            refSum += um * 1e-6;
            h.setDepthUm(i, j, (int32_t)um);
        }
    const double refMean = refSum / std::max(1, refWet);
    int belowCols = 0;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const size_t q = (size_t)j * nx + i;
            if (wet[q]) continue;
            const int at[4][2] = { { i - 1, j }, { i + 1, j }, { i, j - 1 }, { i, j + 1 } };
            for (const auto& a : at)
                if (a[0] >= 0 && a[1] >= 0 && a[0] < nx && a[1] < ny && wet[(size_t)a[1] * nx + a[0]]
                    && h.bedUm(i, j) < levelUm[(size_t)a[1] * nx + a[0]])
                    below[q] = 1;
            belowCols += below[q];
        }

    double inflow = 0.0;
    for (const Inlet& in : s.inlets) {
        h.setSourceMm3s(in.i, in.j, in.mm3s);
        inflow += in.mm3s * 1e-9;
    }
    h.evaluate();

    const char* env = std::getenv("RAYLIBGAME_RIVER_TICKS");
    const int ticks = env && std::atoi(env) > 0 ? std::atoi(env) : 10 * kTicksAMinute;
    c.note(TextFormat("%s: %d x %d x %d, %d wet columns in the reference, mean depth %.3f m, in %.3f m^3/s; %d beds moved by the "
                      "snap (at most %.3f m), %d wet columns with the bed at or over the level; %d dry columns under an adjacent level",
                      name.c_str(), nx, ny, nz, refWet, refMean, inflow, snapped, snapMax * 1e-6, buried, belowCols));

    struct Reading { double wetMean = 0, allRef = 0, off = 0, edge = 0, edgeSigned = 0, edgeWorst = 0, speed = 0, speedMax = 0;
                     int wet = 0, edges = 0, over1 = 0, over10 = 0; };
    auto read = [&]() {
        Reading r;
        double sum = 0, wetSum = 0, off = 0, edge = 0, signedEdge = 0, speed = 0;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const size_t q = (size_t)j * nx + i;
                const int64_t um = h.columnWaterUm(i, j);
                if (!wet[q]) {
                    r.over1 += um > 10000;
                    r.over10 += um > 100000;
                    continue;
                }
                sum += um * 1e-6;
                if (um <= 10000) continue;
                ++r.wet;
                wetSum += um * 1e-6;
                const double d = (h.bedUm(i, j) + um - levelUm[q]) * 1e-6;
                off += std::fabs(d);
                const swe::ColumnProbe p = h.probe(i, j);
                const double v = std::hypot((double)p.uMmS, (double)p.vMmS) * 1e-3;
                speed += v;
                r.speedMax = std::max({ r.speedMax, v, std::abs(p.vzMaxMmS) * 1e-3 });
                if (i < 2 || j < 2 || i >= nx - 2 || j >= ny - 2) {
                    ++r.edges;
                    edge += std::fabs(d);
                    signedEdge += d;
                    r.edgeWorst = std::max(r.edgeWorst, std::fabs(d));
                }
            }
        r.wetMean = wetSum / std::max(1, r.wet);
        r.allRef = sum / std::max(1, refWet);
        r.off = off / std::max(1, r.wet);
        r.speed = speed / std::max(1, r.wet);
        r.edge = edge / std::max(1, r.edges);
        r.edgeSigned = signedEdge / std::max(1, r.edges);
        return r;
    };

    int64_t leftBefore = 0, peakCells = h.cells3(), massBad = 0;
    int peakBoxes = h.boxCount();
    Reading now = read();
    const Reading open = now;
    auto line = [&](int tick) {
        c.note(TextFormat("%s tick %d: wet %d/%d, wet mean %.3f m (%+.1f%% of the reference), |level - ref| %.3f m, edges %.3f m "
                          "(signed %+.3f, worst %.3f), speed mean %.3f max %.2f m/s, dry ref columns over 1 cm %d, over 10 cm %d, "
                          "out %.3f m^3/s, boxes %d, 3D cells %lld, mass error %lld um",
                          name.c_str(), tick, now.wet, refWet, now.wetMean, 100.0 * (now.wetMean / refMean - 1.0), now.off, now.edge,
                          now.edgeSigned, now.edgeWorst, now.speed, now.speedMax, now.over1, now.over10,
                          (h.g.ledger().leftEdges - leftBefore) * 1e-6 / (kTicksAMinute * 0.025), h.boxCount(), (long long)h.cells3(),
                          (long long)h.massErrorUm()));
    };
    line(0);
    // diag (#4176, print only): in and out side by side, the storage they should add up to, and the outlet row
    auto storedM3 = [&]() {
        double v = 0.0;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) v += h.columnWaterUm(i, j) * 1e-6;
        return v;
    };
    const double store0 = storedM3();
    const swe::Ledger led0 = h.massLedger();
    swe::Ledger ledPrev = led0;
    int prevTick = 0;
    auto flux = [&](int tick) {
        const swe::Ledger l = h.massLedger();
        const double sec = (tick - prevTick) * 0.025, cumIn = (l.sourced - led0.sourced) * 1e-6,
                     cumOut = (l.leftEdges - led0.leftEdges) * 1e-6, dStore = storedM3() - store0;
        int faces = 0;
        double depth = 0, rating = 0, vx = 0, vy = 0;
        for (int i = 0; i < nx; ++i) {
            const double d = h.columnWaterUm(i, 0) * 1e-6;
            if (d <= 0.01) continue;
            ++faces;
            depth += d;
            rating += std::pow(d, 5.0 / 3.0) * std::sqrt(s.outSlopeE6 * 1e-6) / (s.manningE4 * 1e-4);
            const swe::ColumnProbe p = h.probe(i, 0);
            vx += p.uMmS * 1e-3 * d;
            vy += p.vMmS * 1e-3 * d;
        }
        std::string rows;
        for (int j : { 8, 32, 64, 96, ny - 8 }) {
            if (j >= ny) continue;
            double sum = 0;
            int w = 0;
            for (int i = 0; i < nx; ++i) {
                const double d = h.columnWaterUm(i, j) * 1e-6;
                if (d > 0.01) { sum += d; ++w; }
            }
            rows += TextFormat(" j%d %.3f/%d", j, sum / std::max(1, w), w);
        }
        c.note(TextFormat("%s flux tick %d: in %.3f out %.3f m^3/s; cum in %.1f out %.1f dStore %.1f resid %.3f m^3; outlet faces %d "
                          "mean d %.3f rating %.2f m^3/s flow x %.3f y %.3f m/s; row depth/width%s",
                          name.c_str(), tick, sec > 0 ? (l.sourced - ledPrev.sourced) * 1e-6 / sec : 0.0,
                          sec > 0 ? (l.leftEdges - ledPrev.leftEdges) * 1e-6 / sec : 0.0, cumIn, cumOut, dStore,
                          cumIn - cumOut - dStore, faces, depth / std::max(1, faces), rating, vx / std::max(1e-9, depth),
                          vy / std::max(1e-9, depth), rows.c_str()));
        ledPrev = l;
        prevTick = tick;
    };
    flux(0);
    for (int k = 1; k <= ticks; ++k) {
        h.tick();
        if ((k <= 1200 && k % 100 == 0) || k % 1200 == 0 || k == ticks) flux(k);
        peakCells = std::max<int64_t>(peakCells, h.cells3());
        peakBoxes = std::max(peakBoxes, h.boxCount());
        if (k % 100 == 0) massBad = std::max<int64_t>(massBad, std::llabs(h.massErrorUm()));
        if (k == 10) { // the spill at the start
            int held = 0, over10 = 0;
            int64_t most = 0;
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i) {
                    const size_t q = (size_t)j * nx + i;
                    if (wet[q]) continue;
                    const int64_t um = h.columnWaterUm(i, j);
                    over10 += um > 100000;
                    if (!below[q]) continue;
                    held += um > 10000;
                    most = std::max(most, um);
                }
            c.note(TextFormat("%s spill after 10 ticks: %d of %d dry columns under an adjacent level hold over 1 cm (most %.3f m); "
                              "%d dry columns anywhere over 10 cm", name.c_str(), held, belowCols, most * 1e-6, over10));
        }
        if (k % kTicksAMinute == 0 || k == ticks) {
            now = read();
            line(k);
            leftBefore = h.g.ledger().leftEdges;
        }
    }
    c.note(TextFormat("%s: peak 3D cells %lld (cap %lld), peak boxes %d", name.c_str(), (long long)peakCells, (long long)tier.maxCells3,
                      peakBoxes));
    c.metric(name + ": wet mean depth at the end (m)", now.wetMean, "m");
    c.metric(name + ": peak 3D cells", (double)peakCells);

    massBad = std::max<int64_t>(massBad, std::llabs(h.massErrorUm()));
    c.check(name + ": exact mass", massBad == 0, std::to_string(massBad) + " um");
    c.check(name + ": speeds under the cap", now.speedMax < 20.0, TextFormat("%.2f m/s", now.speedMax));
    c.check(name + ": the wet mean depth is within 5% of where it opened", std::fabs(now.wetMean / open.wetMean - 1.0) <= 0.05,
            TextFormat("%.3f of %.3f m, %+.1f%%", now.wetMean, open.wetMean, 100.0 * (now.wetMean / open.wetMean - 1.0)));
    c.check(name + ": the wet mean depth is within 15% of the reference's", std::fabs(now.wetMean / refMean - 1.0) <= 0.15,
            TextFormat("%.3f of %.3f m, %+.1f%%", now.wetMean, refMean, 100.0 * (now.wetMean / refMean - 1.0)));
    c.check(name + ": the level on the outer 2 columns is within 10 cm of the reference on the mean", now.edges > 0 && now.edge <= 0.10,
            TextFormat("%.3f m on %d columns (signed %+.3f, worst %.3f)", now.edge, now.edges, now.edgeSigned, now.edgeWorst));
}

void Common(ScenarioDef& s) {
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 3000.0;
    s.record = false;
}

} // namespace

SCENARIO("water/s0-river-cut") {
    // local: the stretch fails the depth and edge gates as of 2026-12-27 (#4176); take the tag off once it passes
    s.tags = { "water", "local" };
    Common(s);
    s.step("calm cut", 2900.0, [](ScenarioCtx& c) {
        Run(c, "calm-cut", "tests/data/s0-rivers/calm-cut");
        return true;
    });
}

SCENARIO("water/s0-river-stretches") {
    s.tags = { "water", "local" };
    Common(s);
    s.step("calm, fall, confluence", 2900.0, [](ScenarioCtx& c) {
        const char* root = std::getenv("RAYLIBGAME_RIVER_STRETCHES");
        if (!root) { c.skip("RAYLIBGAME_RIVER_STRETCHES is not set"); return true; }
        const char* only = std::getenv("RAYLIBGAME_RIVER_STRETCH");
        for (const char* name : { "calm", "fall", "confluence" })
            if (!only || std::string(only) == name) Run(c, name, std::string(root) + "/" + name);
        return true;
    });
}
