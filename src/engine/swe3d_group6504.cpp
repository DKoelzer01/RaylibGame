// (#6504) DIAG, never merged: the test round of way (a), "group levels" (rules: coordinator-7 note 2026-12-31-6504-group-rules).
// Harness: today's solver and the test switch (Config3::group6504) on the same cells.
#include "swe3d.h"

#ifdef RAYLIBGAME_UNIT_TESTS
#include "jobsystem.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <sys/stat.h>
#include <vector>

namespace {
using namespace swe;

constexpr double kTwoG = 19.62;

double Load() { double l = 0; if (FILE* f = std::fopen("/proc/loadavg", "r")) { if (std::fscanf(f, "%lf", &l) != 1) l = 0; std::fclose(f); } return l; }

// One scene: a box alone, or a box in a 2D grid (g and s set). Heights in metres on the box's datum.
struct Scene {
    std::unique_ptr<Grid> g;
    std::unique_ptr<Cells> c;
    std::unique_ptr<Coupled> s;
    int ox = 0, oy = 0;
    double lake = 0;                    // the lake's level at the start
    std::vector<uint8_t> room;          // per box cell: counts as the room
    double roomCap = 0;                 // m3
    int sliceJ = 0;                     // the row drawn
    void step() { if (s) s->step(25000); else c->step(25000); }
    int64_t massErr() const { return s ? std::max(std::llabs(s->massErrorUm()), std::llabs(s->seamErrorUm())) : std::llabs(c->massErrorUm()); }
    size_t at(int i, int j, int k) const { return ((size_t)k * c->ny() + j) * c->nx() + i; }
};

struct Sample {
    double top = -1e9, top50 = -1e9;    // highest water over the lake, m: any, and cells holding 0.5 m or more
    double head = -1e9;                 // highest head of a supported wet cell over the lake
    double over = 0;                    // supported cell over capacity, um: largest
    int overN = 0;                      // supported cells over by more than 1 mm
    double fallOver = 0, fallOverV = 0; // falling cells over capacity: largest um, and all of it m3
    double E = 0, room = 0, v = 0;
};

Sample Measure(const Scene& sc) {
    const Cells& c = *sc.c;
    Sample m;
    const double K = c.config().group6504 ? 0.0 : c.config().slotK;
    for (int k = 0; k < c.nz(); ++k)
        for (int j = 0; j < c.ny(); ++j)
            for (int i = 0; i < c.nx(); ++i) {
                const int64_t f = c.solid(i, j, k) ? 0 : c.fillUm(i, j, k);
                if (f <= 0) continue;
                const double fm = f * 1e-6, cc = c.openUm(i, j, k) * 1e-6, z = c.cellFloorUm(i, j, k) * 1e-6, o = std::max(0.0, fm - cc);
                const double t = z + std::min(fm, cc) - sc.lake;
                m.top = std::max(m.top, t);
                if (fm >= 0.5) m.top50 = std::max(m.top50, t);
                if (c.supported(i, j, k)) {
                    m.head = std::max(m.head, c.headUm(i, j, k) * 1e-6 - sc.lake);
                    m.over = std::max(m.over, o * 1e6);
                    if (o > 1e-3) ++m.overN;
                } else if (o > 0) { m.fallOver = std::max(m.fallOver, o * 1e6); m.fallOverV += o; }
                double v2 = 0;
                for (int a = 0; a < 3; ++a) { const double v = (double)c.momentum(i, j, k, a) / (double)f * 1e-9; v2 += v * v; }
                m.v = std::max(m.v, std::sqrt(v2));
                m.E += fm * (z + 0.5 * std::min(fm, cc)) + o * cc * 0.5 + 0.5 * K * o * o + fm * v2 / kTwoG;
                if (!sc.room.empty() && sc.room[sc.at(i, j, k)]) m.room += fm;
            }
    if (sc.g)
        for (int j = 0; j < sc.g->ny(); ++j)
            for (int i = 0; i < sc.g->nx(); ++i) {
                if (i >= sc.ox && i < sc.ox + c.nx() && j >= sc.oy && j < sc.oy + c.ny()) continue;
                const double d = sc.g->depthUm(i, j) * 1e-6;
                if (d <= 0) continue;
                const double t = sc.g->surfaceUm(i, j) * 1e-6 - sc.lake;
                m.top = std::max(m.top, t);
                if (d >= 0.5) m.top50 = std::max(m.top50, t);
            }
    return m;
}

// The lines, over a run
struct Result {
    double first5 = -1e9, after5 = -1e9, first5b = -1e9, after5b = -1e9, firstAt = 0, head = -1e9;
    double over = 0, overAt = 0, fallOver = 0, fallOverV = 0;
    int overTicks = 0, eTicks = 0;
    double eWorst = -1e9, eAt = 0;      // largest (energy change - head x volume let in) of a tick, m3 x m
    double roomEnd = 0, room95 = -1, vmax = 0;
    std::vector<double> ms;
    int64_t mass = 0, subs = 0;
    uint64_t hash = 0;
    double med() const { std::vector<double> q = ms; std::nth_element(q.begin(), q.begin() + q.size() / 2, q.end()); return q[q.size() / 2]; }
    double sum() const { double t = 0; for (double v : ms) t += v; return t; }
};

// The lines' tolerance for the energy: integer rounding only, 0.02 m3 x m a tick. Fixed before the first run.
constexpr double kETol = 0.02;

void DumpSlice(const Scene& sc, FILE* f, double t) {
    const Cells& c = *sc.c;
    std::fprintf(f, "T %.2f %d %d %.3f\n", t, c.nx(), c.nz(), sc.lake);
    for (int k = c.nz() - 1; k >= 0; --k) {
        for (int i = 0; i < c.nx(); ++i) std::fprintf(f, "%d ", c.solid(i, sc.sliceJ, k) ? -1 : c.fillUm(i, sc.sliceJ, k));
        std::fprintf(f, "\n");
    }
}

template <class F>
Result Run(Scene& sc, double seconds, const char* dump, F&& each) {
    Result r;
    FILE* df = nullptr;
    if (dump) {
        mkdir("/cache/6504group", 0777);
        df = std::fopen((std::string("/cache/6504group/") + dump).c_str(), "w");
        if (df) DumpSlice(sc, df, 0);
    }
    double e0 = Measure(sc).E, sup0 = sc.c->diagSupply;
    const int64_t sub0 = sc.c->substeps();
    const int n = (int)std::lround(seconds * 40);
    for (int q = 1; q <= n; ++q) {
        const auto a = std::chrono::steady_clock::now();
        sc.step();
        r.ms.push_back(std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count());
        const double t = q * 0.025;
        const Sample m = Measure(sc);
        if (q <= 200) { if (m.top > r.first5) r.first5 = m.top, r.firstAt = t; r.first5b = std::max(r.first5b, m.top50); }
        else { r.after5 = std::max(r.after5, m.top); r.after5b = std::max(r.after5b, m.top50); }
        r.head = std::max(r.head, m.head);
        if (m.over > r.over) r.over = m.over, r.overAt = t;
        r.overTicks += m.overN > 0;
        r.fallOver = std::max(r.fallOver, m.fallOver);
        r.fallOverV = std::max(r.fallOverV, m.fallOverV);
        r.vmax = std::max(r.vmax, m.v);
        const double de = m.E - e0 - (sc.c->diagSupply - sup0);
        if (de > r.eWorst) r.eWorst = de, r.eAt = t;
        r.eTicks += de > kETol;
        e0 = m.E; sup0 = sc.c->diagSupply;
        r.mass = std::max(r.mass, sc.massErr());
        r.roomEnd = m.room;
        if (r.room95 < 0 && m.room >= 0.95 * sc.roomCap) r.room95 = t;
        if (df && q <= 200 && q % 20 == 0) DumpSlice(sc, df, t);
        each(q, m);
    }
    r.subs = sc.c->substeps() - sub0;
    r.hash = sc.s ? sc.s->stateHash() : sc.c->stateHash();
    if (df) std::fclose(df);
    return r;
}
Result Run(Scene& sc, double seconds, const char* dump = nullptr) { return Run(sc, seconds, dump, [](int, const Sample&) {}); }

void Print(const char* name, bool grp, const Scene& sc, const Result& r) {
    std::printf("[ G ] %s %s: splash %.3f m (at %.2f s; cells >= 0.5 m: %.3f), after 5 s %.3f (%.3f) | head over lake %.2f | room %.2f of %.0f = %+.2f %%, 95 %% at %.2f s | mass %lld\n",
                name, grp ? "GROUP" : "today", r.first5, r.firstAt, r.first5b, r.after5, r.after5b, r.head, r.roomEnd, sc.roomCap,
                sc.roomCap > 0 ? 100 * (r.roomEnd / sc.roomCap - 1) : 0.0, r.room95, (long long)r.mass);
    std::printf("[ G ] %s %s: supported over cap %.1f um at %.2f s, in %d ticks; falling over cap %.1f um, %.3f m3 | energy over supply: worst tick %+.4f at %.2f s, %d ticks > %.2f | vmax %.1f | ms median %.3f sum %.0f, substeps %lld, load %.0f | hash %016llx\n",
                name, grp ? "GROUP" : "today", r.over, r.overAt, r.overTicks, r.fallOver, r.fallOverV, r.eWorst, r.eAt, r.eTicks, kETol, r.vmax,
                r.med(), r.sum(), (long long)r.subs, Load(), (unsigned long long)r.hash);
    std::fflush(stdout);
}

// The port case, after seed 1234's mine: the box covers only y < 0 of the hole at (0, 0); lake 20.8 m deep all round (2D), bed at
// 10 m. The hole: an r2 upright shaft from the bed down to 2 m; its rows y 0 and 1 are 2D columns (setBedUm), its row y -1
// box cells. The room: three r3 spheres, centres 5 m under the bed at (0, -3), (4, -3), (8, -3), box cells. Box 32 x 16
// at (-15, -16) as on 1234. At t = 0 the hole is dug: the lake's water stands as it did, the dug cells are dry, and the 2D
// columns keep their depth over the lowered bed. Chosen before the first run.
constexpr int kPBed = 10, kPLakeUm = 30800000;
Scene PortCase(bool grp, JobSystem* js, bool atRest = false) {
    Scene sc;
    Config c2;
    c2.nx = 64; c2.ny = 48; c2.cellMm = 1000;
    Config3 c3;
    c3.nx = 32; c3.ny = 16; c3.nz = 46; c3.group6504 = grp;
    sc.ox = 16; sc.oy = 12;                                   // the hole at grid (31, 28)
    const int hx = sc.ox + 15, hy = sc.oy + 16;
    sc.g = std::make_unique<Grid>(c2);
    sc.c = std::make_unique<Cells>(c3);
    sc.s = std::make_unique<Coupled>(*sc.g, *sc.c, sc.ox, sc.oy);
    sc.s->setJobs(js);
    sc.lake = kPLakeUm * 1e-6;
    sc.sliceJ = 13;                                           // y = -3, the room's middle
    auto shaft = [](int dx, int dy) { return dx * dx + dy * dy < 4; };
    for (int j = 0; j < c2.ny; ++j)
        for (int i = 0; i < c2.nx; ++i) {
            if (i >= sc.ox && i < sc.ox + c3.nx && j >= sc.oy && j < sc.oy + c3.ny) { sc.g->setBedUm(i, j, kBlockedBedUm); continue; }
            sc.g->setBedUm(i, j, kPBed * 1000000);
        }
    sc.g->fillToLevelUm(kPLakeUm);
    for (int dy = 0; dy < 2; ++dy)
        for (int dx = -1; dx <= 1; ++dx)
            if (shaft(dx, dy)) sc.g->setBedUm(hx + dx, hy + dy, 2000000);
    if (atRest) sc.g->fillToLevelUm(kPLakeUm);
    Cells& c = *sc.c;
    sc.room.assign((size_t)c3.nx * c3.ny * c3.nz, 0);
    for (int k = 0; k < c3.nz; ++k)
        for (int j = 0; j < c3.ny; ++j)
            for (int i = 0; i < c3.nx; ++i) {
                const int dx = i - 15, dy = j - 16;
                bool in = false;
                for (int q = 0; q < 3; ++q) {
                    const double z = k + 0.5 - (kPBed - 5), w = 9.0 - (dx - 4 * q) * (dx - 4 * q) - (dy + 3) * (dy + 3);
                    in = in || (w > 0.0625 && std::fabs(z) < std::sqrt(w));
                }
                const bool hole = k < kPBed && k >= 2 && shaft(dx, dy);
                if (k < kPBed && !in && !hole) { c.setSolid(i, j, k, true); continue; }
                if (k < kPBed && in) { sc.room[sc.at(i, j, k)] = 1; sc.roomCap += 1; }
                if (k >= kPBed || atRest) c.setFillUm(i, j, k, (int32_t)std::clamp<int64_t>(kPLakeUm - (int64_t)k * 1000000, 0, 1000000));
            }
    sc.s->autoPorts(true, false);
    return sc;
}

// What the port row at the hole does (e.vel toward the box against the free jet for the head at the cell's middle)
Result RunPort(Scene& sc, double seconds, const char* dump, bool talk) {
    double velMost = -1e9, velJet = 0, velAt = 0, uMost = 0, ratio = 0;
    Result r = Run(sc, seconds, dump, [&](int q, const Sample& m) {
        const Cells& c = *sc.c;
        for (int p = 0; p < c.portCount(); ++p) {
            int i, j, k; PortDir d;
            c.portFace(p, &i, &j, &k, &d);
            if (d != PortDir::North || i != 15 || k >= kPBed) continue;
            const double v = -c.extVelE9(c.portExt(p), 1) * 1e-9, jet = std::sqrt(kTwoG * std::max(0.0, sc.lake - (k + 0.5)));
            if (v > velMost) velMost = v, velJet = jet, velAt = q * 0.025;
            ratio = std::max(ratio, v / jet);
            uMost = std::max(uMost, c.portSpeedE9(p) * 1e-9);
            if (talk && k == 4 && (q <= 40 ? q % 4 == 0 : q <= 200 ? q % 20 == 0 : q % 400 == 0))
                std::printf("[ G ]   t %6.3f port cell (0,-1,k4): fill %.3f sup %d, port speed %.2f, e.vel to the box %.2f, free jet %.2f, 2D level %.2f | top %+.2f head %+.2f energy %.0f room %.1f\n",
                            q * 0.025, c.fillUm(i, j, k) * 1e-6, (int)c.supported(i, j, k), c.portSpeedE9(p) * 1e-9, v, jet, c.extHeadUm(c.portExt(p)) * 1e-6, m.top, m.head, m.E, m.room);
        }
    });
    std::printf("[ G ] port row under the bed: most e.vel toward the box %.2f m/s at %.2f s (free jet there %.2f), largest ratio %.2f; most port speed %.2f m/s; let in %.1f m3, head x volume %.0f\n",
                velMost, velAt, velJet, ratio, uMost, sc.c->diagIn, sc.c->diagSupply);
    return r;
}

// The gate of the round: today's solver must fail this case (water over 3 m above the lake, or a head over 1 m above it)
TEST(Group6504, PortCaseToday) {
    JobSystem js(4);
    Scene sc = PortCase(false, &js);
    const Result r = RunPort(sc, 60, "port_today.txt", true);
    Print("port case", false, sc, r);
    const bool fails = r.first5 > 3 || r.after5 > 3 || r.head > 1;
    std::printf("[ G ] today's solver %s the port case\n", fails ? "FAILS" : "PASSES");
    EXPECT_TRUE(fails) << "the case proves nothing";
}

} // namespace
#endif
