// (#6504 step 2b) DIAG, never merged: the headless mine probe's dig in the REAL game (S0 only) with cure C's prototype in the
// window's 3D cells (RAYLIBGAME_6504_C=1, swe3d_cgate.cpp). Hand values and pass lines: notes/2026-12-27-c-step2b-6504.md.
#include "scenario.h"
#include "s0sites.h"
#include "s0snapshot.h"
#include "s0source.h"
#include "s0spot.h"
#include "s0surface.h"
#include "fallstrands.h"
#include "swe3d_cgate.h"
#include "s0world.h"
#include "terraindeltas.h"
#include "voxel.h"
#include "worldtypes.h"
#include "world.h"
#include "weather.h"
#include "player.h"
#include "s0save.h"
#include "rivers.h"
#include "swe_tier.h"
#include "raymath.h"
#include "rlgl.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <string>
#include <vector>

namespace {

struct Pick {
    std::string kind, what;
    Vector3 dir{};
};

Vector3 Offset(Vector3 d, float ex, float ny, float R) {
    const s0world::Anchor a = s0world::AnchorAt(Vector3Scale(d, R), R);
    return Vector3Normalize(Vector3Add(Vector3Scale(d, R), Vector3Add(Vector3Scale(a.east, ex), Vector3Scale(a.north, ny))));
}

bool PickLake(const PlanetField& f, float lo, float hi, Pick& out) {
    const RiverNetwork* net = f.rivers();
    for (int id = 0; id < net->lakeCount(); ++id) {
        const RiverNetwork::LakeInfo& L = net->lakeInfo(id);
        if (L.r < 20.0f || L.r > 90.0f || L.level < 3.0f || L.depth < lo) continue;
        const float step = std::max(3.0f, L.r / 12.0f);
        float best = 0.0f;
        Vector3 at{};
        for (float y = -L.r; y <= L.r; y += step)
            for (float x = -L.r; x <= L.r; x += step) {
                const Vector3 d = Offset(L.dir, x, y, f.radius);
                float level = 0, outside = 1;
                int got = -1;
                if (!net->lakeAt(d, level, outside, got) || got != id || outside > 0.0f) continue;
                const float depth = level - f.elevation(d, 0.0f);
                if (depth > best) best = depth, at = d;
            }
        if (best < lo || best > hi) continue;
        out.dir = at;
        char s[160];
        std::snprintf(s, sizeof s, "lake %d r %.0f level %.2f bakeDepth %.1f; groundDepth at site %.2f", id, L.r, L.level, L.depth, best);
        out.what = s;
        return true;
    }
    return false;
}

const std::string kOut = std::getenv("RAYLIBGAME_6504_OUT") ? std::getenv("RAYLIBGAME_6504_OUT") : "/cache/6504gate";
constexpr int kSplash = 200, kEnd = 4000; // ticks after the dig: 5 s, 100 s
constexpr int kNear = 80;                  // m round the hole: a river on higher ground stands far off
constexpr double kFilm = 0.5;             // water thinner than this is a film, counted apart

// one measure of "drawn over the lake": every column against its own lake
struct Track {
    double now = -1e9, first5 = -1e9, after5 = -1e9, film = -1e9;
    int after5At = 0, over1 = 0, over1Last = -1, cols = 0;
    void add(int since, int dt) {
        if (since < 0) return;
        if (since <= kSplash) first5 = std::max(first5, now);
        else if (now > after5) after5 = now, after5At = since;
        if (now > 1.0) over1 += dt, over1Last = since;
    }
};

struct State {
    Pick p;
    s0source::Region reg{};
    int kI = 0, kJ = 0;
    double floorM = 0, level = 0, bed = 0, t0 = 0, wall0 = 0, preDrawn = -1e9, preDepth = -1e9;
    std::map<long long, double> surf0; // by region column; absent: dry at the start
    std::map<long long, long long> bed0; // by region column: the bed at the start, um over the window floor (14073 p.2)
    double nearLater = -1e9;             // the near figure's maximum from +1 on (the dig tick's own frame left out)
    int digTick = -1, firstDrawn = -1, lastDrawn = -1, firstDepth = -1, lastDepth = -1, drawnAt = 0, depthAt = 0, lastPrint = -1000;
    double drawnPeak = -1e9, depthPeak = -1e9, nowDrawn = 0, nowDepth = 0, total0 = 0, spanTick = 0;
    int phase = 0, shot = 0, mark0 = 0;
    long long unconv = 0;
    int unconvLast = -1; // ticks after the dig
    double lake = 0;     // mean drawn surface of the columns wet at the start, against their own start surface
    std::string drawnInfo, depthInfo;
    Track near; // (added after the first 42 run) scr, only the columns within kNear of the hole
    Track own;  // near again, a column dry at the start against the higher of the lake level and its own start ground (the 21.81 m)
    Track sim, scr; // sim: solver floor + simulated (or counted) water; scr: the snapshot the renderer draws
    int lastT = -1, lastRow = -1;
    long long massWorst = 0;
    // (board 14052/14053) the lake columns over the opening: highest body of 0.5 m or more against the start surface
    struct Hole { int run = 0, longest = 0, under1 = 0; double deep = 0; int deepAt = 0; } hole[5][5];
    // (14092 p.5) the chain: ticks of the window (saved with it), not of the view
    long long digWin = -1, lastSave = -1, joinAt = -1;
    Vector3 holeDir{}, shoreDir{};
    int view = 0;
    double viewT = -1;
    bool resumed = false, stop = false;
    double floorRadiusR = 0; // (#6504, throwaway) the planet's radius, for CurPrint
} g;

// (14092 p.5) RAYLIBGAME_6504_RUN=<dir>: state saved there, and gone on from in the next process
const std::string kRun = std::getenv("RAYLIBGAME_6504_RUN") ? std::getenv("RAYLIBGAME_6504_RUN") : "";

long long WindowTick() {
    s0world::Wait(); // site() is null while a water step is in flight
    const s0world::World* w = s0world::Active();
    return w && w->site() && w->site()->window() ? (long long)w->site()->window()->tickNo() : -1;
}
int Since() { const long long t = WindowTick(); return g.digWin < 0 || t < 0 ? -1 : (int)(t - g.digWin); }

// what the measurements keep between frames: one function both ways
template <class F> void GateFields(F&& f) {
    f(g.kI); f(g.kJ); f(g.floorM); f(g.level); f(g.bed); f(g.digWin); f(g.holeDir); f(g.shoreDir);
    f(g.drawnPeak); f(g.depthPeak); f(g.drawnAt); f(g.depthAt); f(g.firstDrawn); f(g.lastDrawn); f(g.firstDepth); f(g.lastDepth);
    f(g.nearLater); f(g.massWorst); f(g.unconv); f(g.unconvLast); f(g.shot); f(g.lastT); f(g.lastRow);
    for (Track* k : { &g.near, &g.own, &g.sim, &g.scr }) { f(k->now); f(k->first5); f(k->after5); f(k->film); f(k->after5At); f(k->over1); f(k->over1Last); f(k->cols); }
    for (auto& row : g.hole) for (auto& o : row) f(o);
    f(swe::gCGate.substeps); f(swe::gCGate.sweeps); f(swe::gCGate.fullChanges); f(swe::gCGate.unconverged); f(swe::gCGate.overMostUm);
    f(swe::gCGate.openMost); f(swe::gCGate.openPpm); f(swe::gCGate.films); f(swe::gCGate.filmUm); f(swe::gCGate.filmSubs); f(swe::gCGate.filmDtSubs); f(swe::gCGate.filmMmS);
}

template <class T> void PutRaw(std::ostream& o, const T& v) { o.write((const char*)&v, sizeof v); }
void PutRaw(std::ostream& o, const std::atomic<int64_t>& v) { PutRaw(o, v.load()); }
template <class T> void GetRaw(std::istream& i, T& v) { i.read((char*)&v, sizeof v); }
void GetRaw(std::istream& i, std::atomic<int64_t>& v) { int64_t x = 0; GetRaw(i, x); v = x; }
template <class M> void PutMap(std::ostream& o, const M& m) { PutRaw(o, (uint64_t)m.size()); for (const auto& [k, v] : m) { PutRaw(o, k); PutRaw(o, v); } }
template <class M> void GetMap(std::istream& i, M& m) {
    uint64_t n = 0;
    GetRaw(i, n);
    for (; n > 0 && i; --n) { typename M::key_type k{}; typename M::mapped_type v{}; GetRaw(i, k); GetRaw(i, v); m[k] = v; }
}

// world.sav (+ .s0) and gate.bin in a folder of their own per state; "latest" names it and is moved over last
bool SaveState(ScenarioCtx& c) {
    s0world::Wait();
    const long long t = WindowTick();
    const std::string dir = kRun + "/t" + std::to_string(t - g.digWin);
    std::filesystem::create_directories(dir);
    const std::string world = dir + "/world.sav";
    SetWorldSavePath(world.c_str());
    if (!SaveWorld(c.world) || !FileExists(s0save::PathFor(world.c_str()).c_str())) { printf("D6504K save FAILED at +%lld\n", t - g.digWin); return false; }
    std::ofstream o(dir + "/gate.bin", std::ios::binary);
    PutRaw(o, t);
    GateFields([&](auto& v) { PutRaw(o, v); });
    PutMap(o, g.surf0);
    PutMap(o, g.bed0);
    o.close();
    if (!o) return false;
    { std::ofstream l(kRun + "/latest.tmp"); l << dir << "\n"; }
    std::filesystem::rename(kRun + "/latest.tmp", kRun + "/latest");
    g.lastSave = t - g.digWin;
    printf("D6504K saved at +%lld (window tick %lld, hash %016llx), sidecar %d bytes\n", t - g.digWin, t,
           (unsigned long long)s0world::Active()->site()->window()->stateHashFull(), GetFileLength(s0save::PathFor(world.c_str()).c_str()));
    fflush(stdout);
    return true;
}

long long LoadState(ScenarioCtx& c, const std::string& dir) {
    std::ifstream i(dir + "/gate.bin", std::ios::binary);
    long long t = -1;
    GetRaw(i, t);
    GateFields([&](auto& v) { GetRaw(i, v); });
    GetMap(i, g.surf0);
    GetMap(i, g.bed0);
    const std::string world = dir + "/world.sav";
    SetWorldSavePath(world.c_str());
    if (!i || !LoadWorldSave(c.world)) { printf("D6504K load FAILED from %s: %s\n", dir.c_str(), LastLoadError().c_str()); return -1; }
    g.lastSave = t - g.digWin;
    return t;
}

// top of the highest water body of 0.5 m or more in window column (x, y), in window-floor metres
double BodyTop(const swe::Hybrid& h, int x, int y) {
    const int b = h.boxAt(x, y);
    if (b < 0) return h.bedUm(x, y) * 1e-6 + h.columnWaterUm(x, y) * 1e-6;
    const swe::Cells& c = *h.cells(b);
    const int i = x - h.boxX(b), j = y - h.boxY(b);
    double body = 0, top = -1e9;
    for (int k = c.nz() - 1; k >= 0; --k) {
        const double f = c.fillUm(i, j, k) * 1e-6;
        if (f <= 0) { if (body >= 0.5) return top; body = 0; continue; }
        if (body == 0) top = c.cellFloorUm(i, j, k) * 1e-6 + f;
        body += f;
    }
    return body >= 0.5 ? top : h.bedUm(x, y) * 1e-6;
}

long long Key(int i, int j) { return (long long)j * 1000000 + i; }

int Tick() {
    const s0world::World* w = s0world::Active();
    return w && w->view().now ? (int)w->view().now->tick : 0;
}

void LookAtHole(ScenarioCtx& c, bool up) {
    const PlanetField& f = *c.field;
    const float ground = f.elevation(g.p.dir, 0.0f), level = (float)(g.level != 0 ? g.level : ground + 12.19);
    Vector3 side = g.p.dir;
    float low = 1e9f;
    for (int q = 0; q < 16; ++q) {
        const Vector3 d = Offset(g.p.dir, 14.0f * std::cos(q * 0.3926991f), 14.0f * std::sin(q * 0.3926991f), f.radius);
        const float h = f.elevation(d, 0.0f);
        if (h < low) low = h, side = d;
    }
    const Vector3 eye = Vector3Scale(side, f.radius + std::max(level, low) + 9.0f);
    const Vector3 target = Vector3Scale(g.p.dir, f.radius + level + (up ? 22.0f : -2.0f));
    c.camera(eye, target, side);
    const Vector3 ahead = Vector3Normalize(Vector3Subtract(g.p.dir, side));
    c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(side, 0.7f), Vector3Scale(ahead, -0.4f))));
    Weather_Force((int)WeatherKind::Clear);
}

// (#6504, board 14403; throwaway) RAYLIBGAME_6504_CUR=1: the currents of the columns x -14..15, y -12..11 from the hole
void CurPrint() {
    static const bool on = std::getenv("RAYLIBGAME_6504_CUR") != nullptr;
    if (!on) return;
    s0world::Wait();
    const s0world::World* w = s0world::Active();
    if (!w || !w->view().now || !w->site() || !w->site()->window() || g.digWin < 0) return;
    static long long last = -1;
    static bool first = true;
    const long long t = WindowTick(), since = t - g.digWin;
    if (t == last) return;
    last = t;
    const s0snap::Snapshot& s = *w->view().now;
    const s0sites::Site& site = *w->site();
    const int W = w->view().window, ox = site.originX(), oy = site.originY();
    const double floorNow = (double)w->view().floorRadius - (g.floorRadiusR);
    constexpr int X0 = -14, X1 = 15, Y0 = -12, Y1 = 11, NX = X1 - X0 + 1, NY = Y1 - Y0 + 1;
    struct C { bool wet = false; float vx = 0, vy = 0, surf = 0, depth = 0; int box = 0; } c[NY][NX];
    double sum = 0, mx = 0, surfSum = 0;
    int n = 0, over5 = 0, pairs = 0, opposed = 0, boxed = 0, atX = 0, atY = 0;
    for (int dy = Y0; dy <= Y1; ++dy)
        for (int dx = X0; dx <= X1; ++dx) {
            const int x = g.kI + dx - ox, y = g.kJ + dy - oy;
            if (x < 0 || y < 0 || x >= W || y >= W) continue;
            const s0snap::Column& a = s.col[(size_t)y * W + x];
            if (std::isnan(a.surfM) || a.depthM <= 0) continue;
            C& q = c[dy - Y0][dx - X0];
            q = { true, a.velX, a.velY, (float)(floorNow + a.surfM - g.level), a.depthM, (int)a.box };
            const double v = std::hypot(a.velX, a.velY);
            sum += v, surfSum += q.surf, ++n, over5 += v > 0.05, boxed += q.box;
            if (v > mx) mx = v, atX = dx, atY = dy;
        }
    for (int y = 0; y < NY; ++y)
        for (int x = 0; x < NX; ++x)
            for (const C* o : { x + 1 < NX ? &c[y][x + 1] : nullptr, y + 1 < NY ? &c[y + 1][x] : nullptr }) {
                const C& q = c[y][x];
                if (!o || !q.wet || !o->wet || std::hypot(q.vx, q.vy) <= 0.05f || std::hypot(o->vx, o->vy) <= 0.05f) continue;
                ++pairs, opposed += q.vx * o->vx + q.vy * o->vy < 0;
            }
    printf("P6504V since %lld wet %d box %d mean %.4f max %.4f at %d,%d over5cm %d fastpairs %d opposed %d surfmean %.4f origin %d %d\n", since, n, boxed,
           n ? sum / n : 0.0, mx, atX, atY, over5, pairs, opposed, n ? surfSum / n : 0.0, ox, oy);
    static const long long marks[] = { 1620, 2800, 4000 };
    static size_t next = 0;
    bool full = first;
    first = false;
    while (next < 3 && since >= marks[next]) full = full || since < marks[next] + 40, ++next;
    if (full)
        for (int dy = Y0; dy <= Y1; ++dy)
            for (int dx = X0; dx <= X1; ++dx) {
                const C& q = c[dy - Y0][dx - X0];
                printf("P6504U since %lld col %d %d wet %d surf %.4f depth %.3f vx %+.4f vy %+.4f box %d\n", since, dx, dy, (int)q.wet, q.surf, q.depth, q.vx, q.vy, q.box);
            }
    std::fflush(stdout);
}

// drawn: solver floor + simulated water over 1 m, else the counted water over the true bed. depth: true bed + simulated + counted.
void Measure(ScenarioCtx& c, bool print) {
    g.floorRadiusR = c.field->radius;
    CurPrint();
    s0world::Wait();
    const s0world::World* w = s0world::Active();
    if (!w || !w->view().now || !w->site() || !w->site()->window()) return;
    const s0sites::Site& s = *w->site();
    const swe::Hybrid& h = *s.window();
    const int W = w->view().window, ox = s.originX(), oy = s.originY(), t = (int)h.tickNo();
    const s0snap::Snapshot* snap_ = w->view().now;
    double vis = -1e9, dep = -1e9, visSim = 0, depSim = 0, depCnt = 0;
    int vx = 0, vy = 0, dx = 0, dy = 0, nVis = 0, nDep = 0, nNew = 0;
    double m3 = 0, counted = 0, newM3 = 0, highM3 = 0, nearM3 = 0;
    double near = -1e9;
    int nNear = 0, qx = 0, qy = 0;
    double own = -1e9;
    int nOwn = 0, ux = 0, uy = 0;
    double scr = -1e9, simFilm = -1e9, scrFilm = -1e9;
    int sx = 0, sy = 0, nScr = 0;
    const s0snap::Snapshot* snap = w->view().now;
    const double floorNow = (double)w->view().floorRadius - c.field->radius;
    for (int y = 0; y < W; ++y)
        for (int x = 0; x < W; ++x) {
            const int i = ox + x, j = oy + y;
            const auto it = g.surf0.find(Key(i, j));
            const double base = it == g.surf0.end() ? g.level : it->second;
            const double sim = h.columnWaterUm(x, y) * 1e-6, cnt = s.countedUm(i, j) * 1e-6;
            int64_t um = 0, bedUm = 0;
            s.columnWater(i, j, um, bedUm);
            const double bed = g.floorM + bedUm * 1e-6, depth = um * 1e-6;
            m3 += depth, counted += cnt;
            if (std::max(std::abs(i - g.kI), std::abs(j - g.kJ)) <= 12) nearM3 += depth;
            if (it == g.surf0.end() && depth > 0.05) newM3 += depth, ++nNew;
            double z = -1e9;
            if (sim >= kFilm) z = g.floorM + h.bedUm(x, y) * 1e-6 + sim;
            else if (cnt >= kFilm) z = bed + cnt;
            else if (sim > 0.02) simFilm = std::max(simFilm, g.floorM + h.bedUm(x, y) * 1e-6 + sim - base);
            if (z - base > 1.0) ++nVis;
            const s0snap::Column& col = snap->col[(size_t)y * W + x];
            if (!std::isnan(col.surfM) && col.depthM > 0.02f) {
                const double e = floorNow + col.surfM - base;
                if (col.depthM < kFilm) scrFilm = std::max(scrFilm, e);
                else {
                    if (e > 1.0) ++nScr;
                    if (e > scr) scr = e, sx = i, sy = j;
                    if ((i - g.kI) * (i - g.kI) + (j - g.kJ) * (j - g.kJ) <= kNear * kNear) {
                        if (e > 1.0) ++nNear;
                        if (e > near) near = e, qx = i, qy = j;
                        double eo = e;
                        if (it == g.surf0.end()) // (14130) ground the dig or the break changed keeps the lake as start surface
                            if (const auto b0 = g.bed0.find(Key(i, j)); b0 != g.bed0.end() && std::llabs((long long)bedUm - b0->second) <= 100000) eo = e + base - std::max(base, g.floorM + b0->second * 1e-6);
                        if (eo > 1.0) ++nOwn;
                        if (eo > own) own = eo, ux = i, uy = j;
                    }
                }
            }
            if (z - base > vis) vis = z - base, vx = i, vy = j, visSim = sim;
            if (depth > 0.3) {
                const double e = bed + depth - base;
                if (e > 1.0) ++nDep, highM3 += std::min(depth, e);
                if (e > dep) dep = e, dx = i, dy = j, depSim = sim, depCnt = cnt;
            }
        }
    g.nowDrawn = vis, g.nowDepth = dep;
    const int since = g.digWin < 0 ? -1 : t - (int)g.digWin;
    if (const long long u = swe::gCGate.unconverged.load(); u != g.unconv) g.unconv = u, g.unconvLast = since;
    {
        double sum = 0;
        int n = 0;
        for (const auto& [k, z0] : g.surf0) {
            const int x = (int)(k % 1000000) - ox, y = (int)(k / 1000000) - oy;
            if (x < 0 || y < 0 || x >= W || y >= W) continue;
            const s0snap::Column& col = snap_->col[(size_t)y * W + x];
            if (std::isnan(col.surfM) || col.depthM < kFilm) continue;
            sum += (double)w->view().floorRadius - c.field->radius + col.surfM - z0, ++n;
        }
        g.lake = n ? sum / n : 0;
    }
    const int dt = g.lastT < 0 ? 0 : std::max(0, t - g.lastT);
    g.lastT = t;
    if (since >= 0)
        for (int ry = -2; ry <= 2; ++ry)
            for (int rx = -2; rx <= 2; ++rx) {
                const int x = g.kI + rx - ox, y = g.kJ + ry - oy;
                const auto it = g.surf0.find(Key(g.kI + rx, g.kJ + ry));
                if (rx * rx + ry * ry > 4 || it == g.surf0.end()) continue; // the roof is broken at r 2 m
                const double e = g.floorM + BodyTop(h, x, y) - it->second;
                State::Hole& o = g.hole[ry + 2][rx + 2];
                if (e < -1.0) o.under1 += dt;
                o.run = e < -3.0 ? o.run + dt : 0;
                o.longest = std::max(o.longest, o.run);
                if (e < o.deep) o.deep = e, o.deepAt = since;
                if (e < -3.0 && since <= 400) printf("D6504H +%d col (%d,%d) %.2f m under the start level, %d ticks\n", since, rx, ry, -e, o.run);
            }
    g.sim.now = vis, g.sim.cols = nVis, g.sim.film = std::max(g.sim.film, simFilm);
    g.scr.now = scr, g.scr.cols = nScr, g.scr.film = std::max(g.scr.film, scrFilm);
    g.sim.add(since, dt);
    g.scr.add(since, dt);
    g.near.now = near, g.near.cols = nNear, g.near.film = g.scr.film;
    g.near.add(since, dt);
    g.own.now = own, g.own.cols = nOwn, g.own.film = g.scr.film;
    g.own.add(since, dt);
    g.massWorst = std::max(g.massWorst, std::llabs((long long)s.massErrorUm()));
    if (since >= 1 && since <= kSplash) g.nearLater = std::max(g.nearLater, near);
    printf("D6504N +%d tick %d near %.2f at %d,%d (%d cols>1m) own-ground %.2f at %d,%d (%d cols>1m) far(76,-4) %.3f far(75,-3) %.3f\n", since, t, near, qx - g.kI,
           qy - g.kJ, nNear, own, ux - g.kI, uy - g.kJ, nOwn, h.columnWaterUm(g.kI + 76 - ox, g.kJ - 4 - oy) * 1e-6,
           h.columnWaterUm(g.kI + 75 - ox, g.kJ - 3 - oy) * 1e-6); // every frame, before the dig too
    if (since >= 0) printf("D6504Z tick %d since %d hash %016llx\n", t, since, (unsigned long long)h.stateHashFull());
    // (14092 p.1) every column near the hole over 1 m: who says so, now and in the frame before
    {
        struct Was { int since = -999; float e = 0, surf = 0, depth = 0, sim = 0, counted = 0, site = 0; int box = -1; };
        static std::vector<Was> was;
        was.resize((size_t)W * W);
        int told = 0, toldFar = 0;
        for (int y = std::max(0, g.kJ - oy - kNear); y < std::min(W, g.kJ - oy + kNear + 1); ++y)
            for (int x = std::max(0, g.kI - ox - kNear); x < std::min(W, g.kI - ox + kNear + 1); ++x) {
                const int i = ox + x, j = oy + y;
                if ((i - g.kI) * (i - g.kI) + (j - g.kJ) * (j - g.kJ) > kNear * kNear) continue;
                const auto it = g.surf0.find(Key(i, j));
                const double base = it == g.surf0.end() ? g.level : it->second;
                const s0snap::Column& col = snap->col[(size_t)y * W + x];
                int64_t um = 0, bedUm = 0;
                s.columnWater(i, j, um, bedUm);
                Was now;
                now.since = since;
                now.e = std::isnan(col.surfM) ? -999.0f : (float)(floorNow + col.surfM - base);
                now.surf = col.surfM; now.depth = col.depthM; now.sim = (float)(h.columnWaterUm(x, y) * 1e-6);
                now.counted = (float)(s.countedUm(i, j) * 1e-6); now.site = (float)(um * 1e-6); now.box = h.boxAt(x, y);
                Was& old = was[(size_t)y * W + x];
                // the ring round the hole must not crowd out a far column: columns over 10 m off have their own count
                const bool far = (i - g.kI) * (i - g.kI) + (j - g.kJ) * (j - g.kJ) > 100;
                if (col.depthM >= kFilm && now.e > 1.0f && (far ? (now.e > 3.0f || (i == qx && j == qy)) && toldFar < 4 : told < (since >= 0 ? 4 : 2))) {
                    ++(far ? toldFar : told);
                    printf("D6504W +%d col %d,%d from hole, %s at the start (start surface %.2f, hole lake %.2f, bed now %.2f): over it %.2f, surf %.2f depth %.2f sim %.2f counted %.2f site %.2f box %d | frame before (+%d): over %.2f depth %.2f sim %.2f counted %.2f site %.2f box %d\n",
                           since, i - g.kI, j - g.kJ, it == g.surf0.end() ? "DRY" : "wet", base, g.level, g.floorM + bedUm * 1e-6, now.e, now.surf, now.depth, now.sim, now.counted, now.site, now.box,
                           old.since, old.e, old.depth, old.sim, old.counted, old.site, old.box);
                }
                old = now;
            }
    }
    char b[200];
    if (vis > g.drawnPeak) {
        g.drawnPeak = vis, g.drawnAt = since;
        std::snprintf(b, sizeof b, "col (%d,%d) from hole, sim %.2f", vx - g.kI, vy - g.kJ, visSim);
        g.drawnInfo = b;
    }
    if (dep > g.depthPeak) {
        g.depthPeak = dep, g.depthAt = since;
        std::snprintf(b, sizeof b, "col (%d,%d) from hole, sim %.2f counted %.2f", dx - g.kI, dy - g.kJ, depSim, depCnt);
        g.depthInfo = b;
    }
    if (vis > 1.0) { if (g.firstDrawn < 0) g.firstDrawn = since; g.lastDrawn = since; }
    if (dep > 1.0) { if (g.firstDepth < 0) g.firstDepth = since; g.lastDepth = since; }
    const int row = since < 0 ? -1 : since / 20;
    if (!print && row == g.lastRow) return;
    g.lastRow = row;
    printf("D6504S +%d SO FAR screen-near: first5s %.2f after5s %.2f (at +%d), over 1 m %d ticks; unconverged %lld; massErr worst %lld\n",
           since, g.near.first5, g.near.after5, g.near.after5At, g.near.over1, (long long)swe::gCGate.unconverged.load(), g.massWorst);
    printf("D6504S +%d SO FAR screen-near-own-ground (line 1, board 14130): first5s %.2f after5s %.2f (at +%d), over 1 m %d ticks\n", since, g.own.first5, g.own.after5, g.own.after5At, g.own.over1);
    {
        int longest = 0; double deep = 0;
        for (const auto& row_ : g.hole) for (const State::Hole& o : row_) longest = std::max(longest, o.longest), deep = std::min(deep, o.deep);
        printf("D6504S +%d SO FAR first5s from +1: %.2f; hole columns over 3 m down at most %d ticks in one go (limit 20), deepest %.2f m\n", since, g.nearLater, longest, -deep);
    }
    // (14073 p.2, 14105 c) what each box's cells are: the lake's space (at or over each column's bed at the start) and what is
    // under it; under it, open cells within 0.9 m of a dug sphere are the shaft and the rooms, the others natural holes
    for (int k = 0; k < h.boxCount(); ++k) {
        const swe::Cells& cl = *h.cells(k);
        long long lakeWet = 0, lakeDry = 0, shaftWet = 0, shaftDry = 0, roomWet = 0, roomDry = 0, caveWet = 0, caveDry = 0, rockUp = 0, rockDown = 0;
        for (int j = 0; j < cl.ny(); ++j) {
            int lo = cl.nz();
            for (int i = 0; i < cl.nx(); ++i)
                for (int z = 0; z < lo; ++z)
                    if (!cl.solid(i, j, z)) { lo = z; break; }
            const int hi = std::min(cl.nz(), cl.topK(j) + 2);
            for (int i = 0; i < cl.nx(); ++i) {
                const int wi = ox + h.boxX(k) + i, wj = oy + h.boxY(k) + j;
                const auto it = g.bed0.find(Key(wi, wj));
                for (int z = lo; z < hi; ++z) {
                    const bool up = it == g.bed0.end() || cl.cellFloorUm(i, j, z) >= it->second - 500000;
                    if (cl.solid(i, j, z)) { (up ? rockUp : rockDown)++; continue; }
                    const bool wet = cl.fillUm(i, j, z) > 0;
                    if (up) { (wet ? lakeWet : lakeDry)++; continue; }
                    int kind = 2; // cave
                    if (g.reg.layers > 0) {
                        const float R = c.field->radius;
                        const Vector3 cd = s0source::ColumnDir(g.reg, wi, wj, R);
                        const Vector3 at = Vector3Scale(cd, R + (float)(g.floorM + cl.cellFloorUm(i, j, z) * 1e-6 + 0.5));
                        const Vector3 hd = s0source::ColumnDir(g.reg, g.kI, g.kJ, R);
                        if (Vector3Distance(at, Vector3Scale(hd, R + (float)g.bed - 1.0f)) <= 2.9f) kind = 0;
                        for (float ex : { 0.0f, 4.0f, 8.0f })
                            if (kind == 2 && Vector3Distance(at, Vector3Scale(Offset(hd, ex, 0.0f, R), R + (float)g.bed - 5.0f)) <= 3.9f) kind = 1;
                    }
                    if (kind == 0) (wet ? shaftWet : shaftDry)++;
                    else if (kind == 1) (wet ? roomWet : roomDry)++;
                    else (wet ? caveWet : caveDry)++;
                }
            }
        }
        if (print || since % 20 == 0)
            printf("D6504B +%d box %d [%d,%d %dx%d from hole]: %lld cells; lake space wet %lld dry %lld rock %lld; under the start bed: shaft wet %lld dry %lld, rooms wet %lld dry %lld, caves wet %lld dry %lld, rock %lld\n",
                   since, k, h.boxX(k) - (g.kI - ox), h.boxY(k) - (g.kJ - oy), cl.nx(), cl.ny(), (long long)cl.activeCells(), lakeWet, lakeDry, rockUp,
                   shaftWet, shaftDry, roomWet, roomDry, caveWet, caveDry, rockDown);
    }
    printf("D6504S +%d screen-near %.2f (%d cols>1m, at %d,%d from hole)\n", since, near, nNear, qx - g.kI, qy - g.kJ);
    printf("D6504S +%d sim-drawn %.2f (%d cols>1m) screen %.2f (%d cols>1m, at %d,%d from hole) films sim %.2f screen %.2f massErr %lld wall %.0f\n",
           since, vis, nVis, scr, nScr, sx - g.kI, sy - g.kJ, simFilm, scrFilm, (long long)s.massErrorUm(), GetTime() - g.wall0); // wall-clock: a metric
    const s0sites::Ledger l = s.ledger();
    std::string boxes;
    for (int k = 0; k < h.boxCount(); ++k) {
        std::snprintf(b, sizeof b, " [%d,%d %dx%d]", h.boxX(k) - (g.kI - ox), h.boxY(k) - (g.kJ - oy), h.cells(k)->nx(), h.cells(k)->ny());
        boxes += b;
    }
    int64_t um = 0, bedUm = 0;
    s.columnWater(g.kI, g.kJ, um, bedUm);
    printf("D6504G +%d simT %.1f wall %.0f: drawn %.2f (%d cols>1m) depth %.2f (%d cols>1m); window m3 %.0f counted %.0f near12 %.0f above+1m %.0f; dry-at-start wet %d cols %.0f m3; gen %.0f left %.0f sunk %.0f evap %.0f massErr %lld rebuilds %d behind %lld; hole water %.2f boxAt %d; boxes%s\n",
           since, c.t, GetTime() - g.wall0, vis, nVis, dep, nDep, m3, counted, nearM3, highM3, nNew, newM3, l.generated * 1e-6,
           l.leftEdges * 1e-6, l.sunk * 1e-6, l.evaporated * 1e-6, (long long)s.massErrorUm(), s.rebuilds(), (long long)w->behind(),
           um * 1e-6, h.boxAt(g.kI - ox, g.kJ - oy), boxes.c_str()); // wall-clock: a metric
    fflush(stdout);
}

// coordinator-5's four views (diag_s0_6504_gate_views.cpp), taken in the run itself
constexpr const char* kViews[] = { "1hole_over", "2hole_under", "3mine", "4edge" };
Vector3 At(const ScenarioCtx& c, float east, float north, double h) {
    return Vector3Scale(Offset(g.holeDir, east, north, c.field->radius), c.field->radius + (float)(g.bed + h));
}
void Look(ScenarioCtx& c, int view) {
    const double depth = g.level - g.bed;
    Vector3 eye{}, target{};
    if (view == 0) eye = At(c, -5.0f, -5.0f, depth + 22.0), target = At(c, 0.0f, 0.0f, 0.0);
    else if (view == 1) eye = At(c, -3.0f, -3.0f, 5.0), target = At(c, 0.0f, 0.0f, -1.0);
    else if (view == 2) eye = At(c, 6.0f, 0.0f, -6.0), target = At(c, 0.0f, 0.0f, -2.5);
    else {
        const Vector3 in = Vector3Normalize(Vector3Subtract(g.shoreDir, g.holeDir));
        const Vector3 out = Vector3Normalize(Vector3Add(g.shoreDir, Vector3Scale(in, 7.0f / c.field->radius)));
        eye = Vector3Scale(out, c.field->radius + std::max((float)g.level, c.field->elevation(out, 0.0f)) + 6.0f);
        target = Vector3Scale(Vector3Normalize(Vector3Subtract(g.shoreDir, Vector3Scale(in, 8.0f / c.field->radius))), c.field->radius + (float)g.level);
    }
    c.camera(eye, target, Vector3Normalize(eye));
    c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(g.p.dir, Offset(g.p.dir, -200.0f, -100.0f, c.field->radius))));
    Weather_Force((int)WeatherKind::Clear);
}
// (#6504, throwaway) RAYLIBGAME_6504_PRINT: at the first picture, the columns round the lines on the lake: solver, snapshot, drawn mesh
void PrintLines(ScenarioCtx& c) {
    s0world::Wait();
    const s0world::World* w = s0world::Active();
    const s0sites::Site& site = *w->site();
    const swe::Hybrid& h = *site.window();
    const s0world::View& v = w->view();
    const s0snap::Snapshot& raw = *v.now;
    s0snap::Snapshot f;
    s0surface::FillWindow(v, f);
    const std::vector<uint8_t> covered = s0surface::Covered(v.loaded, f.nx, f.ny);
    static const std::vector<int64_t> none;
    const s0surface::Mesh m = s0surface::Build(f, v.groundUm ? *v.groundUm : none, &covered, nullptr, v.originX, v.originY);
    const int W = v.window, ox = site.originX(), oy = site.originY();
    const double floorNow = (double)v.floorRadius - c.field->radius;
    const auto rel = [&](float z) { return std::isnan(z) ? -999.0 : floorNow + z - g.level; };
    constexpr int X0 = -14, X1 = 15, Y0 = -12, Y1 = 11;
    std::vector<float> lo((size_t)W * W, 1e9f), hi((size_t)W * W, -1e9f);
    int walls = 0;
    for (const auto& t : m.tiles) {
        for (int k = t.first; k + 2 < t.first + t.top; k += 3) {
            const auto& a = m.verts[k]; const auto& b = m.verts[k + 1]; const auto& d = m.verts[k + 2];
            const int x = (int)std::floor((a.x + b.x + d.x) / 3.0f / f.cellM), y = (int)std::floor((a.y + b.y + d.y) / 3.0f / f.cellM);
            if (x < 0 || y < 0 || x >= W || y >= W) continue;
            const size_t q = (size_t)y * W + x;
            for (const auto* p : { &a, &b, &d }) lo[q] = std::min(lo[q], p->z), hi[q] = std::max(hi[q], p->z);
        }
        for (int n = 0; n < t.walls; ++n) {
            const auto* p = &m.verts[t.first + t.top + n * 6];
            float x0 = 1e9f, x1 = -1e9f, y0 = 1e9f, y1 = -1e9f, z0 = 1e9f, z1 = -1e9f;
            for (int k = 0; k < 6; ++k) x0 = std::min(x0, p[k].x), x1 = std::max(x1, p[k].x), y0 = std::min(y0, p[k].y), y1 = std::max(y1, p[k].y), z0 = std::min(z0, p[k].z), z1 = std::max(z1, p[k].z);
            const double dx = 0.5 * (x0 + x1) / f.cellM + ox - g.kI - 0.5, dy = 0.5 * (y0 + y1) / f.cellM + oy - g.kJ - 0.5;
            if (dx < X0 || dx > X1 || dy < Y0 || dy > Y1) continue;
            ++walls;
            printf("P6504W +%d at (%.2f,%.2f) normal (%.0f,%.0f) x %.2f..%.2f y %.2f..%.2f z %.3f..%.3f (rel level) height %.3f\n", Since(), dx, dy, p[0].nx, p[0].ny,
                   x0 / f.cellM + ox - g.kI - 0.5, x1 / f.cellM + ox - g.kI - 0.5, y0 / f.cellM + oy - g.kJ - 0.5, y1 / f.cellM + oy - g.kJ - 0.5, rel(z0), rel(z1), z1 - z0);
        }
    }
    for (int dy = Y0; dy <= Y1; ++dy)
        for (int dx = X0; dx <= X1; ++dx) {
            const int i = g.kI + dx, j = g.kJ + dy, x = i - ox, y = j - oy;
            if (x < 0 || y < 0 || x >= W || y >= W) continue;
            const size_t q = (size_t)y * W + x;
            const s0snap::Column& a = raw.col[q]; const s0snap::Column& b = f.col[q];
            int cellar = 0, drops = 0;
            for (const auto& cc : raw.cellar) if (cc.i == x && cc.j == y) ++cellar;
            for (const auto& d : raw.drop) if (d.i == x && d.j == y && d.q > 0 && d.lipDepthM > 0) drops |= 1 << d.face;
            printf("P6504C +%d col %d %d surf %.3f depth %.3f bed %.3f ground %.3f box %d cut %d cellar %d drops %d roofTop %.3f lowSurf %.3f solverBox %d solverBed %.3f solverWater %.3f body %.3f drawnSurf %.3f mesh %.3f %.3f drawn %d loaded %d\n",
                   Since(), dx, dy, rel(a.surfM), a.depthM, rel(a.bedM), rel(m.ground[q]), (int)a.box, raw.cutAt(x, y) ? 1 : 0, cellar, drops,
                   std::isinf(a.roofTopM) ? 999.0 : rel(a.roofTopM), rel(a.lowSurfM), h.boxAt(x, y), g.floorM + h.bedUm(x, y) * 1e-6 - g.level, h.columnWaterUm(x, y) * 1e-6,
                   g.floorM + BodyTop(h, x, y) - g.level, rel(b.surfM), lo[q] > 1e8f ? -999.0 : rel(lo[q]), hi[q] < -1e8f ? -999.0 : rel(hi[q]), (int)m.drawn[q], v.loaded ? (int)(*v.loaded)[q] : 1);
        }
    printf("P6504S +%d walls in the area %d, in the mesh %d; level %.3f floor %.3f kI %d kJ %d window origin %d %d view origin %d %d\n", Since(), walls, m.walls, g.level, floorNow, g.kI, g.kJ, ox, oy, v.originX, v.originY);
    // the mesh near the hole in body-local metres, with the camera of the picture: per triangle 3 x (pos, normal), wall flag
    s0surface::Source fr;
    fr.radius = v.anchor.radius; fr.floorRadius = v.floorRadius;
    fr.east = v.anchor.east; fr.north = v.anchor.north; fr.up = v.anchor.up;
    fr.originX = ((double)v.originX - 0.5 * v.regionNx) * f.cellM;
    fr.originY = ((double)v.originY - 0.5 * v.regionNy) * f.cellM;
    std::ofstream o(kOut + "/mesh" + std::to_string(Since()) + ".txt");
    const Vector3 eye = At(c, -5.0f, -5.0f, g.level - g.bed + 22.0), target = At(c, 0.0f, 0.0f, 0.0);
    o.precision(10);
    o << eye.x << " " << eye.y << " " << eye.z << " " << target.x << " " << target.y << " " << target.z << " " << c.world.camera.fovy << "\n";
    std::lock_guard<std::mutex> lock(s0surface::gDiagLock);
    printf("P6504R drawn mesh: %zu tiles, %zu vertices, %d sheets; own build %zu tiles %zu vertices\n", s0surface::gDiagTiles.size(), s0surface::gDiagMesh.size(), s0surface::gDiagSheets, m.tiles.size(), m.verts.size());
    for (const auto& [tfirst, ttop, twalls] : s0surface::gDiagTiles)
        for (int k = tfirst; k + 2 < tfirst + ttop + twalls * 6; k += 3) {
            const auto& a = s0surface::gDiagMesh[k];
            if (std::abs(a.x / f.cellM + ox - g.kI) > 45 || std::abs(a.y / f.cellM + oy - g.kJ) > 45) continue;
            o << (k >= tfirst + ttop ? 1 : 0);
            for (int n = 0; n < 3; ++n) {
                const auto& p = s0surface::gDiagMesh[k + n];
                const DVec3 q = s0surface::Local(fr, p.x, p.y, p.z);
                o << " " << q.x << " " << q.y << " " << q.z << " " << p.nx << " " << p.ny << " " << p.nz << " " << p.x / f.cellM + ox - g.kI - 0.5 << " " << p.y / f.cellM + oy - g.kJ - 0.5 << " " << floorNow + p.z - g.level << " " << p.depth << " " << p.velX << " " << p.velY << " " << p.velZ << " " << p.under;
            }
            o << "\n";
        }
    fflush(stdout);
}

// true once all four are saved
bool Views(ScenarioCtx& c, const std::string& mark) {
    Look(c, g.view);
    if (g.viewT < 0) g.viewT = c.t;
    const bool diag = s0surface::gDiagMode != 0;
    if (c.t - g.viewT < (diag ? 0.3 : 0.25) || (!WorldIdle() && c.t - g.viewT < 0.5)) return false;
    const std::string file = kOut + "/s" + std::to_string(c.body->seed) + "_" + mark + "_tick" + std::to_string(Since()) + "_" + kViews[g.view] + (s0surface::gDiagMode ? "_m" + std::to_string(s0surface::gDiagMode) : std::string()) + ".png";
    Image img = LoadImageFromScreen();
    ExportImage(img, file.c_str());
    UnloadImage(img);
    printf("D6504V picture %s taken at +%d\n", file.c_str(), Since());
    g.viewT = -1;
    if (std::getenv("RAYLIBGAME_6504_PRINT")) {
        static int phase = 0;
        if (phase == 0) PrintLines(c);
        g.view = 0;
        g.viewT = -1;
        ++phase;
        s0surface::gDiagMode = phase == 1 ? 7 : phase == 2 ? 8 : 0;
        if (phase == 3) g.stop = true;
        return false;
    }
    if (++g.view < 4) return false;
    g.view = 0;
    return true;
}

void Dig(ScenarioCtx& c, float depth, float ex, float radius) {
    const PlanetField& f = *c.field;
    const Vector3 d = Offset(s0source::ColumnDir(g.reg, g.kI, g.kJ, f.radius), ex, 0.0f, f.radius);
    TerrainEdit e{ Vector3Scale(d, f.radius + (float)g.bed - depth), radius, 0.0f };
    e.carve = true;
    ApplyTerrainEdit(*c.body, e, EditCause::Test);
}

void Picture(ScenarioCtx& c, const char* name) {
    c.shot(name, 100.0);
    Image img = LoadImageFromScreen();
    ExportImage(img, TextFormat("%s/s%u_%s.png", kOut.c_str(), c.body->seed, name));
    UnloadImage(img);
}

} // namespace

SCENARIO("diag/s0-6504-gate") {
    s.tags = { "diag6504gate" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WATER_S0_ONLY", "1" }, { "RAYLIBGAME_6504_C", "1" } };
    s.timeout = 3000.0;
    s.needsRender = true;
    s.record = false;
    s.step("site", 100.0, [](ScenarioCtx& c) {
        g = State{};
        g.wall0 = GetTime(); // wall-clock: a metric
        std::filesystem::create_directories(kOut);
        return c.check("a deep lake", PickLake(*c.field, 10.0f, 30.0f, g.p), g.p.what.c_str());
    });
    s.step("view", 900.0, [](ScenarioCtx& c) {
        // (14092 p.5) go on from the last saved state, if there is one
        if (!kRun.empty() && !g.resumed) {
            const char* endS = std::getenv("RAYLIBGAME_6504_END");
            if (std::filesystem::exists(kRun + "/done" + std::to_string(endS ? std::atoi(endS) : kEnd))) { printf("D6504K the run is finished: nothing to do\n"); g.stop = true; return true; }
            std::string dir;
            std::ifstream(kRun + "/latest") >> dir;
            // (14130 p.5) RAYLIBGAME_6504_FROM=<another run's folder>: a new run starts from that run's first saved state (a copy of it)
            if (const char* from = std::getenv("RAYLIBGAME_6504_FROM"); from && dir.empty()) {
                std::error_code ec;
                std::string first;
                long long low = -1;
                for (const auto& d : std::filesystem::directory_iterator(from, ec)) {
                    const std::string name = d.path().filename().string();
                    if (name.size() < 2 || name[0] != 't' || name.find_first_not_of("0123456789", 1) != std::string::npos || !std::filesystem::exists(d.path() / "gate.bin")) continue;
                    if (const long long at = std::atoll(name.c_str() + 1); low < 0 || at < low) low = at, first = d.path().string();
                }
                if (!c.check("a state to start from", low >= 0, from)) { g.stop = true; return true; }
                dir = kRun + "/from";
                std::filesystem::create_directories(kRun);
                std::filesystem::remove_all(dir, ec);
                std::filesystem::copy(first, dir, std::filesystem::copy_options::recursive);
                printf("D6504K starting from %s (+%lld)\n", first.c_str(), low);
            }
            if (!dir.empty()) {
                g.resumed = true;
                g.joinAt = LoadState(c, dir);
                if (!c.check("state loaded", g.joinAt >= 0)) { g.stop = true; return true; }
                return false;
            }
        }
        if (g.resumed) {
            LookAtHole(c, false);
            c.waitingFor("the saved window");
            const s0world::World* w = s0world::Active();
            if (!w || !w->view().now) return false;
            s0world::Wait(); // before site(): it is null while a water step is in flight (2619's second process never got past here)
            if (!w->site() || !w->site()->window()) return false;
            printf("D6504K loaded: window tick %lld (saved %lld), +%d, hash %016llx, origin (%d,%d)\n", WindowTick(), g.joinAt, Since(),
                   (unsigned long long)w->site()->window()->stateHashFull(), w->site()->originX(), w->site()->originY());
            return true;
        }
        LookAtHole(c, false);
        if (c.frame < 2) g.t0 = c.t;
        const s0world::World* w = s0world::Active();
        c.waitingFor("the window");
        if (!w || !w->view().now || c.t - g.t0 < 15.0 || !WorldIdle()) return false;
        s0world::Wait();
        const PlanetField& f = *c.field;
        g.reg = s0source::FitRegion(f, w->view().anchor.up, s0world::kPlanetRegion, s0world::kPlanetRegion);
        if (!c.check("the hole column", s0source::ColumnOf(g.reg, g.p.dir, f.radius, g.kI, g.kJ))) return true;
        g.floorM = (double)w->view().floorRadius - f.radius;
        g.holeDir = s0source::ColumnDir(g.reg, g.kI, g.kJ, f.radius);
        for (float best = 1e9f, q = 0; q < 32; ++q)
            for (float r = 2.0f; r < std::min(best, 200.0f); r += 1.0f) { // the nearest shore, for the edge view
                const Vector3 d = Offset(g.holeDir, r * std::cos(q * 0.19634954f), r * std::sin(q * 0.19634954f), f.radius);
                if (f.elevation(d, 0.0f) > f.elevation(g.holeDir, 0.0f) + 12.3f) { best = r, g.shoreDir = d; break; }
            }
        const s0sites::Site& site = *w->site();
        int64_t um = 0, bed = 0;
        site.columnWater(g.kI, g.kJ, um, bed);
        g.bed = g.floorM + bed * 1e-6;
        g.level = g.bed + um * 1e-6;
        const int W = w->view().window, ox = site.originX(), oy = site.originY();
        for (int y = 0; y < W; ++y)
            for (int x = 0; x < W; ++x) {
                int64_t u = 0, b = 0;
                if (!site.columnWater(ox + x, oy + y, u, b)) continue;
                g.bed0[Key(ox + x, oy + y)] = b;
                if (u > 300000) g.surf0[Key(ox + x, oy + y)] = g.floorM + (b + u) * 1e-6;
            }
        const Vector3 eye = c.body->toLocalOf(player.position, c.world.renderOrigin);
        const float off = f.radius * std::acos(std::clamp(Vector3DotProduct(g.p.dir, Vector3Normalize(eye)), -1.0f, 1.0f));
        printf("D6504G start seed %u: %s; only %d; hole col (%d,%d) bed %.2f level %.2f depth %.2f; player %.1f m off horizontally, %.1f m over the level; window %d origin (%d,%d) layers %d floor %.2f tick %d\n",
               c.body->seed, g.p.what.c_str(), (int)s0world::Only(), g.kI, g.kJ, g.bed, g.level, g.level - g.bed, off,
               Vector3Length(eye) - f.radius - (float)g.level, W, ox, oy, g.reg.layers, g.floorM, Tick());
        const char* roomsS = std::getenv("RAYLIBGAME_6504_ROOMSAT"); // (board 14338) throwaway
        if (roomsS && WindowTick() < std::atoll(roomsS)) return false;
        printf("P6504E rooms at window tick %lld\n", WindowTick());
        Measure(c, true);
        Picture(c, "0before");
        g.mark0 = Tick();
        for (float ex : { 0.0f, 4.0f, 8.0f }) Dig(c, 2.0f + 3.0f, ex, 3.0f); // the sealed rooms
        return true;
    });
    s.step("sealed", 900.0, [](ScenarioCtx& c) {
        if (g.resumed || g.stop) return true;
        LookAtHole(c, false);
        Measure(c, false);
        const s0world::World* w = s0world::Active();
        const int n = Tick() - g.mark0;
        c.waitingFor("the sealed rooms");
        if (const char* at = std::getenv("RAYLIBGAME_6504_ROOFAT")) {
            if (WindowTick() < std::atoll(at)) return false;
        } else if (n < 200 || (n < 800 && w->waitingBlocks() > 0))
            return false;
        printf("D6504G pre-dig peak: drawn %.2f depth %.2f after %d ticks\n", g.drawnPeak, g.depthPeak, n);
        g.drawnPeak = g.depthPeak = -1e9;
        g.firstDrawn = g.lastDrawn = g.firstDepth = g.lastDepth = -1;
        s0world::Wait();
        g.digWin = WindowTick();
        printf("D6504G dig at window tick %lld; hole column in the window: %d,%d\n", g.digWin, g.kI - w->site()->originX(), g.kJ - w->site()->originY());
        if (!std::getenv("RAYLIBGAME_6504_NODIG")) Dig(c, 1.0f, 0.0f, 2.0f); // the roof broken open
        return true;
    });
    s.step("after", 2800.0, [](ScenarioCtx& c) {
        if (g.stop) return true;
        const int since = Since();
        const char* wallS = std::getenv("RAYLIBGAME_6504_WALL");
        const bool out = GetTime() - g.wall0 > (wallS ? std::atof(wallS) : 780.0); // wall-clock: the sandbox kills a command at 900 s
        // (14092 p.5) RAYLIBGAME_6504_PROOF=a,b: one save at +a, then on to +b and stop; the next process goes on from +a to +b
        int proofA = 0, proofB = 0;
        if (const char* e = std::getenv("RAYLIBGAME_6504_PROOF")) std::sscanf(e, "%d,%d", &proofA, &proofB);
        const bool proofEnd = proofB > 0 && since >= proofB;
        // RAYLIBGAME_6504_END=<ticks>: the chain stops there (marked done<ticks>); a later job with a higher figure goes on
        const char* endS = std::getenv("RAYLIBGAME_6504_END");
        const int stopAt = endS ? std::atoi(endS) : kEnd;
        static const int marks[] = { 60, 380, 1600, kEnd }; // four views one after the other, about 70 ticks
        static const char* const names[] = { "2s", "10s", "40s", "100s" };
        constexpr int kShots = 4;
        const bool due = g.shot < kShots && since >= marks[g.shot] && !proofB;
        if (!due) LookAtHole(c, false);
        else Look(c, g.view);
        Measure(c, false);
        c.waitingFor("ticks after the dig");
        constexpr int kEvery = 200; // ticks between saved states
        if (!kRun.empty()) {
            const bool want = proofB ? !g.resumed && g.lastSave < 0 && since >= proofA : since >= g.lastSave + kEvery || (g.lastSave < 0 && since >= 1);
            if (want && since >= 0) SaveState(c);
        }
        // the views come after the save and the stop test: they once held both back for the whole job (2618)
        if (!out && !proofEnd && since < stopAt) {
            if (due && Views(c, names[g.shot])) ++g.shot;
            return false;
        }
        if (!kRun.empty() && !proofB) {
            SaveState(c);
            if (since >= stopAt) std::ofstream(kRun + "/done" + std::to_string(stopAt)) << since << "\n";
        }
        Measure(c, true);
        printf("D6504G RESULT seed %u: drawn peak %.2f m at +%d (%s), >1m from +%d to +%d, at end %.2f; depth-figure peak %.2f m at +%d (%s), >1m from +%d to +%d, at end %.2f; ticks run %d, wall %.0f s\n",
               c.body->seed, g.drawnPeak, g.drawnAt, g.drawnInfo.c_str(), g.firstDrawn, g.lastDrawn, g.nowDrawn, g.depthPeak, g.depthAt,
               g.depthInfo.c_str(), g.firstDepth, g.lastDepth, g.nowDepth, since, GetTime() - g.wall0); // wall-clock: a metric
        for (const auto& [name, k] : { std::pair{ "sim-drawn", &g.sim }, std::pair{ "screen", &g.scr }, std::pair{ "screen-near", &g.near }, std::pair{ "screen-near-own-ground", &g.own } })
            printf("D6504S RESULT seed %u %s: first5s %.2f after5s %.2f (at +%d) end %.2f; over 1 m for %d ticks, last +%d; film max %.2f; massErr worst %lld; ticks %d; %s\n",
                   c.body->seed, name, k->first5, k->after5, k->after5At, k->now, k->over1, k->over1Last, k->film, g.massWorst, since,
                   k->first5 < 3.0 && k->after5 <= 1.0 && g.massWorst == 0 ? "PASS" : "FAIL");
        printf("D6504C RESULT seed %u: %s at %d ticks; lake mean at end %+.3f m; substeps %lld sweeps %lld full-changes %lld; unconverged substeps %lld, the last at +%d (later than +200 = the 3 m / 1 m lines do not count; any before: splash is \"solver not converged\"); largest overfill %lld um\n",
               c.body->seed, since >= kEnd ? "full run" : "SHORT RUN", since, g.lake, (long long)swe::gCGate.substeps.load(), (long long)swe::gCGate.sweeps.load(),
               (long long)swe::gCGate.fullChanges.load(), (long long)swe::gCGate.unconverged.load(), g.unconvLast, (long long)swe::gCGate.overMostUm.load());
        for (int ry = -2; ry <= 2; ++ry)
            for (int rx = -2; rx <= 2; ++rx)
                if (const State::Hole& o = g.hole[ry + 2][rx + 2]; o.under1 > 0)
                    printf("D6504H RESULT col (%d,%d): deepest %.2f m at +%d; over 3 m down for at most %d ticks in one go (limit 20); over 1 m down %d ticks in all\n",
                           rx, ry, -o.deep, o.deepAt, o.longest, o.under1);
        printf("D6504C RESULT2: decisions open after round 3, most %lld in one substep (%.4f %% of wet cells); hanging films most %lld (%lld um), in %lld substeps, face above to %lld mm/s, sets the step in %lld substeps\n",
               (long long)swe::gCGate.openMost.load(), swe::gCGate.openPpm.load() * 1e-4, (long long)swe::gCGate.films.load(), (long long)swe::gCGate.filmUm.load(),
               (long long)swe::gCGate.filmSubs.load(), (long long)swe::gCGate.filmMmS.load(), (long long)swe::gCGate.filmDtSubs.load());
        return true;
    });
}
