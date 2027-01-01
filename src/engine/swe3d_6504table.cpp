// (#6504) DIAG, never merged: the group-level round's harness (diag/s0-6504-group, swe3d_group6504.cpp) run on the coarse
// prototype of diag/s0-c-used-6504 (board 16771 part 1). Test code only. Dropped: the deck case's roofed/open flips (they
// read the group core's cell states). Sides: COARSE and base-old (the diag base's old solver, NOT today's staging).
#ifdef RAYLIBGAME_UNIT_TESTS
#include "swe3d.h"
#include "swe_tier.h"
#include "swe3d_cgate.h"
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

// The side: coarse = the prototype inside Cells::substep (RAYLIBGAME_6504_C, read every substep); base = the diag base's
// old solver (12-27 staging WITH the receiver rule, not today's staging).
void Side(bool coarse) {
    if (coarse) { setenv("RAYLIBGAME_6504_C", "1", 1); setenv("RAYLIBGAME_6504_SOLVER", "coarse", 1); }
    else unsetenv("RAYLIBGAME_6504_C");
}
const char* SideName(bool coarse) { return coarse ? "COARSE" : "base-old"; }
struct Gate { int64_t rej, unc; };
int Env(const char* n, int d) { const char* e = std::getenv(n); return e ? std::atoi(e) : d; }
Gate GateNow() { return { gCGate.rejected.load(), gCGate.unconverged.load() }; }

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
    int64_t massErr() const { return s ? std::max<int64_t>(std::llabs(s->massErrorUm()), std::llabs(s->seamErrorUm())) : std::llabs(c->massErrorUm()); }
    size_t at(int i, int j, int k) const { return ((size_t)k * c->ny() + j) * c->nx() + i; }
};

struct Sample {
    double top = -1e9, top50 = -1e9;    // highest water over the lake, m: any, and cells holding 0.5 m or more
    double head = -1e9;                 // highest head of a supported wet cell over the lake
    double over = 0;                    // supported cell over capacity, um: largest
    int overN = 0;                      // supported cells over by more than 1 mm
    double fallOver = 0, fallOverV = 0; // falling cells over capacity: largest um, and all of it m3
    double E = 0, room = 0, v = 0, Eface = 0, v50 = 0;
};

Sample Measure(const Scene& sc) {
    const Cells& c = *sc.c;
    Sample m;
    const double K = CGateOn() ? 0.0 : c.config().slotK;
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
                if (fm >= 0.5) m.v50 = std::max(m.v50, std::sqrt(v2));
                m.E += fm * (z + 0.5 * std::min(fm, cc)) + o * cc * 0.5 + 0.5 * K * o * o + fm * v2 / kTwoG;
                m.Eface -= fm * v2 / kTwoG;
                if (!sc.room.empty() && sc.room[sc.at(i, j, k)]) m.room += fm;
            }
    m.Eface += m.E + (CGateOn() ? c.diagFaceKe : 0); // energy with the speed head taken from the faces (coarse)
    if (!CGateOn()) m.Eface = m.E;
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
    double eWorst = -1e9, eAt = 0, efWorst = -1e9;
    int efTicks = 0;
    double last1 = 0, after5At = 0, w10v = 0, w10lo = 1e9, w10hi = -1e9; // last time over 1 m after 5 s, and of the max; the running 10 s window
    double lateV = 0, lateLo = 1e9, lateHi = -1e9; // 50-60 s: fastest cell holding 0.5 m or more, and the top of such cells over the lake
    int64_t rej = 0, unc = 0;      // largest (energy change - head x volume let in) of a tick, m3 x m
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
Result Play(Scene& sc, double seconds, const char* dump, F&& each) {
    Result r;
    FILE* df = nullptr;
    if (dump) {
        mkdir("/cache/6504table", 0777);
        df = std::fopen((std::string("/cache/6504table/") + dump).c_str(), "w");
        if (df) DumpSlice(sc, df, 0);
    }
    const Sample m0 = Measure(sc);
    double e0 = m0.E, f0 = m0.Eface, sup0 = sc.c->diagSupply;
    const Gate g0 = GateNow();
    const int64_t sub0 = sc.c->substeps();
    const int n = (int)std::lround(seconds * 40);
    int64_t fillOver = INT64_MIN;  // (#6504 halving, print only) largest fill over room at a tick end, um
    for (int q = 1; q <= n; ++q) {
        const auto a = std::chrono::steady_clock::now();
        sc.step();
        r.ms.push_back(std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count());
        for (int k = 0; k < sc.c->nz(); ++k) for (int j = 0; j < sc.c->ny(); ++j) for (int i = 0; i < sc.c->nx(); ++i)
            if (!sc.c->solid(i, j, k) && sc.c->fillUm(i, j, k) > 0) fillOver = std::max<int64_t>(fillOver, (int64_t)sc.c->fillUm(i, j, k) - sc.c->openUm(i, j, k));
        const double t = q * 0.025;
        const Sample m = Measure(sc);
        if (q <= 200) { if (m.top > r.first5) r.first5 = m.top, r.firstAt = t; r.first5b = std::max(r.first5b, m.top50); }
        else { if (m.top > 1) r.last1 = t; if (m.top > r.after5) r.after5At = t; r.after5 = std::max(r.after5, m.top); r.after5b = std::max(r.after5b, m.top50); }
        r.head = std::max(r.head, m.head);
        if (m.over > r.over) r.over = m.over, r.overAt = t;
        r.overTicks += m.overN > 0;
        r.fallOver = std::max(r.fallOver, m.fallOver);
        r.fallOverV = std::max(r.fallOverV, m.fallOverV);
        r.vmax = std::max(r.vmax, m.v);
        if (q > 2000) r.lateV = std::max(r.lateV, m.v50), r.lateLo = std::min(r.lateLo, m.top50), r.lateHi = std::max(r.lateHi, m.top50);
        const double de = m.E - e0 - (sc.c->diagSupply - sup0);
        if (de > r.eWorst) r.eWorst = de, r.eAt = t;
        r.eTicks += de > kETol;
        const double df_ = m.Eface - f0 - (sc.c->diagSupply - sup0);
        r.efWorst = std::max(r.efWorst, df_);
        r.efTicks += df_ > kETol;
        e0 = m.E; f0 = m.Eface; sup0 = sc.c->diagSupply;
        r.mass = std::max(r.mass, sc.massErr());
        r.roomEnd = m.room;
        if (r.room95 < 0 && m.room >= 0.95 * sc.roomCap) r.room95 = t;
        if (df && q <= 200 && q % 4 == 0) DumpSlice(sc, df, t);
        r.w10v = std::max(r.w10v, m.v50); r.w10lo = std::min(r.w10lo, m.top50); r.w10hi = std::max(r.w10hi, m.top50);
        if (q % 400 == 0) {
            std::printf("[ W ] %.0f-%.0f s: fastest cell >= 0.5 m %.3f m/s, top of such cells %.3f..%.3f m | last over 1 m at %.2f s, the after-5 s max at %.2f s\n", t - 10, t, r.w10v, r.w10lo, r.w10hi, r.last1, r.after5At);
            r.w10v = 0; r.w10lo = 1e9; r.w10hi = -1e9;
        }
        if (q % 200 == 0) {
            std::printf("[ P ] t %.0f s: splash %.3f after5 %.3f over %.1f um (%d ticks) eworst %+.4f (%d) room %.2f of %.0f, rej %lld, load %.0f, tick ms %.0f\n", t, r.first5, r.after5, r.over, r.overTicks, r.eWorst, r.eTicks, r.roomEnd, sc.roomCap, (long long)(GateNow().rej - g0.rej), Load(), r.ms.back());
            std::fflush(stdout);
        }
        each(q, m);
    }
    std::printf("[ G ] largest fill over room at a tick end %lld um\n", (long long)fillOver);
    r.subs = sc.c->substeps() - sub0;
    r.rej = GateNow().rej - g0.rej;
    r.unc = GateNow().unc - g0.unc;
    r.hash = sc.s ? sc.s->stateHash() : sc.c->stateHash();
    if (df) std::fclose(df);
    return r;
}
Result Play(Scene& sc, double seconds, const char* dump = nullptr) { return Play(sc, seconds, dump, [](int, const Sample&) {}); }

void Print(const char* name, bool grp, const Scene& sc, const Result& r) {
    std::printf("[ G ] %s %s: rejected box substeps %lld, unconverged %lld | energy with face speed head: worst tick %+.4f, %d ticks\n", name, SideName(grp), (long long)r.rej, (long long)r.unc, r.efWorst, r.efTicks);
    if (r.lateHi > -1e9) std::printf("[ G ] %s %s: 50-60 s: fastest cell >= 0.5 m %.3f m/s, top of such cells over the lake %.3f..%.3f m\n", name, SideName(grp), r.lateV, r.lateLo, r.lateHi);
    std::printf("[ G ] %s %s: splash %.3f m (at %.2f s; cells >= 0.5 m: %.3f), after 5 s %.3f (%.3f) | head over lake %.2f | room %.2f of %.0f = %+.2f %%, 95 %% at %.2f s | mass %lld\n",
                name, SideName(grp), r.first5, r.firstAt, r.first5b, r.after5, r.after5b, r.head, r.roomEnd, sc.roomCap,
                sc.roomCap > 0 ? 100 * (r.roomEnd / sc.roomCap - 1) : 0.0, r.room95, (long long)r.mass);
    std::printf("[ G ] %s %s: supported over cap %.1f um at %.2f s, in %d ticks; falling over cap %.1f um, %.3f m3 | energy over supply: worst tick %+.4f at %.2f s, %d ticks > %.2f | vmax %.1f | ms median %.3f sum %.0f, substeps %lld, load %.0f | hash %016llx\n",
                name, SideName(grp), r.over, r.overAt, r.overTicks, r.fallOver, r.fallOverV, r.eWorst, r.eAt, r.eTicks, kETol, r.vmax,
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
    c3.nx = 32; c3.ny = 16; c3.nz = 46;
    Side(grp);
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
    Result r = Play(sc, seconds, dump, [&](int q, const Sample& m) {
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
TEST(Table6504, PortCaseBaseOld) {
    JobSystem js(4);
    Scene sc = PortCase(false, &js);
    const Result r = RunPort(sc, 60, "port_baseold.txt", true);
    Print("port case", false, sc, r);
    const bool fails = r.first5 > 3 || r.after5 > 3 || r.head > 1;
    std::printf("[ G ] base-old solver %s the port case\n", fails ? "FAILS" : "PASSES");
    (void)fails;
}

// ---- The round ----

// The closed box: a flat lake of lakeM over an r2 hole at (sx, sy) into a room of three r3 spheres, centres roomM under the bed
// (RunThreeStart's geometry of diag/s0-c-tall-5887, room depth free). Room and hole dry, or (full) all water at rest at the level
Scene Closed(bool grp, int roomM, int lakeM, int sx, int sy, JobSystem* js, int64_t fullToUm = 0) {
    Scene sc;
    const int bed = roomM + 4;
    Config3 c3;
    c3.nx = 26; c3.ny = 9; c3.nz = bed + lakeM + 10;
    Side(grp);
    sc.c = std::make_unique<Cells>(c3);
    sc.c->setJobs(js);
    sc.lake = fullToUm ? bed + fullToUm * 1e-6 : bed + lakeM;
    sc.sliceJ = 4;
    sc.room.assign((size_t)c3.nx * c3.ny * c3.nz, 0);
    for (int k = 0; k < c3.nz; ++k)
        for (int j = 0; j < c3.ny; ++j)
            for (int i = 0; i < c3.nx; ++i) {
                const int dx = i - 13, dy = j - 4;
                const double z = k + 0.5 - (bed - roomM);
                bool in = false;
                for (int q = 0; q < 3; ++q) {
                    const double w = 9.0 - (dx - 4 * q) * (dx - 4 * q) - dy * dy;
                    in = in || (w > 0.0625 && std::fabs(z) < std::sqrt(w));
                }
                in = in && k < bed;
                const bool hole = (dx - sx) * (dx - sx) + (dy - sy) * (dy - sy) < 4 && z > 0 && k < bed;
                if (k < bed && !in && !hole) { sc.c->setSolid(i, j, k, true); continue; }
                if (in) { sc.room[sc.at(i, j, k)] = 1; sc.roomCap += 1; }
                const int64_t level = fullToUm ? (int64_t)bed * 1000000 + fullToUm : (int64_t)(bed + lakeM) * 1000000;
                if (k >= bed || fullToUm) sc.c->setFillUm(i, j, k, (int32_t)std::clamp<int64_t>(level - (int64_t)k * 1000000, 0, 1000000));
            }
    return sc;
}

void RoomCase(const char* name, int roomM, int lakeM, int sx, int sy, const char* dump) {
    JobSystem js(4);
    for (const bool grp : { true }) {
        Scene sc = Closed(grp, roomM, lakeM, sx, sy, &js);
        const std::string file = dump ? std::string(dump) + (grp ? "_coarse.txt" : "_baseold.txt") : std::string();
        Print(name, grp, sc, Play(sc, 60, dump ? file.c_str() : nullptr));
    }
}
TEST(Table6504, Room20Lake30) { RoomCase("room 20 m, lake 30, hole a", 20, 30, 0, 0, nullptr); }
TEST(Table6504, Room298aLake30) { RoomCase("room 298 m3, lake 30, hole a", 10, 30, 0, 0, "a30"); }
TEST(Table6504, Room298bLake30) { RoomCase("room 298 m3, lake 30, hole b", 10, 30, 1, 0, nullptr); }
TEST(Table6504, Room298cLake30) { RoomCase("room 298 m3, lake 30, hole c", 10, 30, 0, 1, nullptr); }
TEST(Table6504, Room20Lake90) { RoomCase("room 20 m, lake 90, hole a", 20, 90, 0, 0, nullptr); }
TEST(Table6504, Room298aLake90) { RoomCase("room 298 m3, lake 90, hole a", 10, 90, 0, 0, nullptr); }
TEST(Table6504, Room298bLake90) { RoomCase("room 298 m3, lake 90, hole b", 10, 90, 1, 0, nullptr); }
TEST(Table6504, Room298cLake90) { RoomCase("room 298 m3, lake 90, hole c", 10, 90, 0, 1, nullptr); }

TEST(Table6504, PortCaseCoarse) {
    JobSystem js(4);
    Scene sc = PortCase(true, &js);
    const Result r = RunPort(sc, 60, "port_coarse.txt", true);
    Print("port case", true, sc, r);
}

// Old and new in turns, 3 rounds of the first 10 s
TEST(Table6504, Timing) {
    JobSystem js(4);
    const char* names[4] = { "room 20 m, lake 30", "room 298 a, lake 30", "room 20 m, lake 90", "port case" };
    for (int w = Env("D6504T_CASE", 0); w == Env("D6504T_CASE", 0); ++w)
        for (int round = 0; round < 3; ++round)
            for (const bool grp : { false, true }) {
                Scene sc = w == 3 ? PortCase(grp, &js) : Closed(grp, w == 1 ? 10 : 20, w == 2 ? 90 : 30, 0, 0, &js);
                const double l0 = Load();
                const Result r = Play(sc, 10);
                std::printf("[ G ] time %s round %d %s: tick median %.3f ms, mean %.3f, substeps %lld, per substep %.3f ms, load %.0f..%.0f\n", names[w], round,
                            SideName(grp), r.med(), r.sum() / r.ms.size(), (long long)r.subs, r.sum() / r.subs, l0, Load());
                std::fflush(stdout);
            }
}

TEST(Table6504, Threads) {
    const int n = Env("RAYLIBGAME_6504_THREADS", 4);
    for (int w = 0; w < 2; ++w) {
        JobSystem js(n);
        Scene sc = w ? PortCase(true, n == 1 ? nullptr : &js) : Closed(true, 10, 30, 0, 0, n == 1 ? nullptr : &js);
        for (int q = 0; q < 400; ++q) sc.step();
        std::printf("[ G ] threads %d, %s, 10 s: hash %016llx, mass %lld\n", n, w ? "port case" : "room 298 a", (unsigned long long)(sc.s ? sc.s->stateHash() : sc.c->stateHash()), (long long)sc.massErr());
    }
}

// A lake over a full room, 60 s: nothing moves
TEST(Table6504, Rest) {
    JobSystem js(4);
    for (int w = Env("D6504T_CASE", 0); w == Env("D6504T_CASE", 0); ++w) {
        Scene sc = w == 3 ? PortCase(true, &js, true) : Closed(true, w == 2 ? 10 : 20, 30, 0, 0, &js, w == 1 ? 30400000 : 30000000);
        std::vector<int32_t> was;
        auto fills = [&] {
            std::vector<int32_t> v;
            for (int k = 0; k < sc.c->nz(); ++k) for (int j = 0; j < sc.c->ny(); ++j) for (int i = 0; i < sc.c->nx(); ++i) v.push_back(sc.c->fillUm(i, j, k));
            if (sc.g) for (int j = 0; j < sc.g->ny(); ++j) for (int i = 0; i < sc.g->nx(); ++i) v.push_back((int32_t)sc.g->depthUm(i, j));
            return v;
        };
        was = fills();
        const Result r = Play(sc, 60);
        Print("rest", true, sc, r);
        const std::vector<int32_t> now = fills();
        int64_t most = 0;
        for (size_t q = 0; q < now.size(); ++q) most = std::max<int64_t>(most, std::llabs((int64_t)now[q] - was[q]));
        std::printf("[ G ] rest %s: most change of a cell or column %lld um after 60 s, vmax %.9f m/s, awake rows %d, mass %lld\n",
                    w == 0 ? "room 20, lake 30.0" : w == 1 ? "room 20, lake 30.4" : w == 2 ? "room 298 a, lake 30.0" : "port case, lake 20.8",
                    (long long)most, r.vmax, sc.c->awakeRows(), (long long)r.mass);
    }
}

// A river of depthM at 1 m/s through a box with a 3 m pit under it (full); deck: rock from the start surface up over 3 of its columns
struct RiverOut { double v = 0, up = 0, near = 0, box = 0; };
RiverOut River(bool grp, int depthM, bool deck, JobSystem* js) {
    Scene sc;
    Config c2;
    c2.nx = 60; c2.ny = 6; c2.cellMm = 1000;
    c2.edge[East] = Edge::ManningOutflow;
    c2.edgeSlopeE6[East] = (int)std::lround(900.0 / std::pow(depthM, 4.0 / 3.0));       // 1 m/s at this depth, n 0.03
    Config3 c3;
    c3.nx = 10; c3.ny = 6; c3.nz = 3 + depthM + 3; c3.originZUm = -3000000;
    Side(grp);
    sc.ox = 25; sc.oy = 0;
    sc.g = std::make_unique<Grid>(c2);
    sc.c = std::make_unique<Cells>(c3);
    sc.s = std::make_unique<Coupled>(*sc.g, *sc.c, 25, 0);
    sc.s->setJobs(js);
    sc.lake = depthM;
    for (int j = 0; j < 6; ++j)
        for (int i = 0; i < 60; ++i) {
            if (i >= 25 && i < 35) { sc.g->setBedUm(i, j, kBlockedBedUm); continue; }
            sc.g->setDepthUm(i, j, depthM * 1000000);
        }
    for (int j = 0; j < 6; ++j) {
        for (int i = 0; i <= 60; ++i) if (i < 25 || i > 35) sc.g->setFaceVelE9(0, i, j, 1000000000);
        sc.g->setSourceMm3s(0, j, (int64_t)depthM * 1000000000);
        for (int i = 0; i < 10; ++i)
            for (int k = 0; k < c3.nz; ++k) {
                if (k < 3 && (i < 2 || i > 7)) { sc.c->setSolid(i, j, k, true); continue; }
                if (deck && k >= 3 + depthM && i >= 4 && i <= 6) { sc.c->setSolid(i, j, k, true); continue; }
                if (k >= 3 + depthM) continue;
                sc.c->setFillUm(i, j, k, 1000000);
                if (k >= 3) sc.c->setVelE9(i, j, k, 0, 1000000000);
            }
    }
    sc.s->autoPorts(true, false);
    RiverOut o;
    int n = 0;
    double vLo = 1e9, vHi = -1e9;
    const Result r = Play(sc, 60, nullptr, [&](int q, const Sample&) {
        const Cells& c = *sc.c;
        if (q <= 2200) return;
        double p = 0, f = 0;
        for (int k = 3; k < c.nz(); ++k) for (int j = 0; j < 6; ++j) for (int i = 0; i < 10; ++i) if (!c.solid(i, j, k)) { p += c.momentum(i, j, k, 0) * 1e-9; f += c.fillUm(i, j, k); }
        const double v = f > 0 ? p / f : 0;
        vLo = std::min(vLo, v); vHi = std::max(vHi, v);
        o.v += v; ++n;
        double up = 0, nr = 0;
        for (int j = 0; j < 6; ++j) up += sc.g->surfaceUm(8, j) * 1e-6 / 6, nr += sc.g->surfaceUm(24, j) * 1e-6 / 6;
        o.up += up; o.near += nr; o.box += f * 1e-6 / (deck ? 42.0 + 18 : 60.0);
    });
    o.v /= n; o.up /= n; o.near /= n; o.box /= n;
    std::printf("[ G ] river %d m%s %s: hash %016llx\n", depthM, deck ? " under a deck" : "", SideName(grp), (unsigned long long)r.hash);
    std::printf("[ G ] river %d m%s %s: mean speed in the box 55-60 s %.4f m/s (%.3f..%.3f), 2D level 17 m upstream %.4f, beside the box %.4f, water over the bed in the box %.4f m | splash %.3f | over cap %.1f um in %d ticks | energy worst %+.4f, %d ticks | mass %lld | ms median %.3f\n",
                depthM, deck ? " under a deck" : "", SideName(grp), o.v, vLo, vHi, o.up, o.near, o.box, std::max(r.first5, r.after5), r.over, r.overTicks, r.eWorst, r.eTicks, (long long)r.mass, r.med());
    std::printf("[ G ] river %d m%s %s: rejected %lld, unconverged %lld, 2D unit discharge at column 45 %.4f m2/s, depth there %.4f\n", depthM, deck ? " under a deck" : "", SideName(grp), (long long)r.rej, (long long)r.unc, sc.g->faceVelE9(0, 45, 3) * 1e-9 * sc.g->depthUm(45, 3) * 1e-6, sc.g->depthUm(45, 3) * 1e-6);
    std::fflush(stdout);
    return o;
}
TEST(Table6504, River) {
    JobSystem js(4);
    for (int d : { 1, 2 }) {
        if (d != Env("D6504T_CASE", d)) continue;
        const RiverOut a = River(false, d, false, &js), b = River(true, d, false, &js);
        std::printf("[ G ] river %d m: speed COARSE / base-old %+.2f %%\n", d, 100 * (b.v / a.v - 1));
        if (d == 1) {
            const RiverOut da = River(false, d, true, &js), db = River(true, d, true, &js);
            std::printf("[ G ] deck backup beside the box: base-old %+.3f m, COARSE %+.3f m; 17 m upstream: base-old %+.3f, COARSE %+.3f\n", da.near - a.near, db.near - b.near, da.up - a.up, db.up - b.up);
        }
    }
}

// A closed full group with 1 m3/s put into its middle
TEST(Table6504, SourceInClosedGroup) {
    for (const bool grp : { false, true }) {
        const Gate g0 = GateNow();
        Config3 c3;
        c3.nx = c3.ny = c3.nz = 5;
        Side(grp);
        Cells c(c3);
        for (int k = 0; k < 5; ++k) for (int j = 0; j < 5; ++j) for (int i = 0; i < 5; ++i) c.setFillUm(i, j, k, 1000000);
        c.setSourceMm3s(2, 2, 2, 1000000000);
        double first = -1;
        for (int q = 1; q <= 400; ++q) {
            c.step(25000);
            int64_t most = 0, all = 0;
            for (int k = 0; k < 5; ++k) for (int j = 0; j < 5; ++j) for (int i = 0; i < 5; ++i) { const int64_t o = c.fillUm(i, j, k) - 1000000; most = std::max(most, o); all += o; }
            if (first < 0 && most > 1000) first = q * 0.025;
            if (q == 1 || q == 40 || q == 400)
                std::printf("[ G ] source 1 m3/s in a closed 125 m3 %s: t %.3f s, most in a cell %.3f mm over, all cells %.3f m3 over, over 1 mm from %.3f s, mass %lld\n",
                            SideName(grp), q * 0.025, most * 1e-3, all * 1e-6, first, (long long)c.massErrorUm());
        }
        std::printf("[ G ] source %s: rejected %lld, unconverged %lld\n", SideName(grp), (long long)(GateNow().rej - g0.rej), (long long)(GateNow().unc - g0.unc));
    }
}

} // namespace
#endif
