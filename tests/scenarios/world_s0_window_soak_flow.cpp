// world/s0-window-soak-flow (#5655): the moving S0 window over a sloping channel, for S0_SOAK_MIN sim minutes
// (default 2): mass exact, no move loses mass, no velocity spike, and water actually flows (non-zero speed), as the player walks the window back and forth.
#include "scenario.h"
#include "player.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

namespace {

constexpr int kRegion = 1024, kMid = kRegion / 2;
constexpr int32_t kWetUm = 10000; // columns thinner than this have no speed of their own

// diagnostics (#5655): S0_FLOW_NOMOVE=1 requests no move; S0_FLOW_SHIFT=<m> puts the ground of x + shift at x (default 0)
int Shift() { const char* e = getenv("S0_FLOW_SHIFT"); return e ? atoi(e) : 0; }
bool NoMove() { const char* e = getenv("S0_FLOW_NOMOVE"); return e && atoi(e) != 0; }

struct FlowChannel : s0sites::ColumnSource {
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int x = cx * s0sites::kChunk + i - kMid;
                const int y = cy * s0sites::kChunk + j - kMid;
                const bool wet = y >= -12 && y < 12;
                s0sites::Column c;
                if (wet) {
                    c.bedUm = 5000000 - (int64_t)(x + Shift()) * 5000; // bed falls 0.005 m per metre east, 7.56 m at x=-512 to 2.445 m at x=511 (unshifted)
                    c.depthUm = 2000000;
                } else {
                    c.bedUm = 12000000; // dry ground stays above the wet surface, at most 9.56 m (unshifted)
                    c.depthUm = 0;
                }
                out[j * s0sites::kChunk + i] = c;
            }
    }
};

s0world::Anchor gAnchor;
bool gHaveAnchor = false;

struct State {
    bool started = false;
    int64_t startTick = 0, lastMoveTick = 0;
    float destX = 160.5f;
    bool pending = false;
    int pendingMoves = 0, pendingOrigin = 0, movesSeen = 0;
    int lastMoves = -1, lastOriginX = -1, lastOriginY = -1; // last seen, for moves the test did not request
    int reqOriginX = -1, reqOriginY = -1; float reqDestX = -1.0f; // origin and destination of the last request
    double fast = 0.0;
} S;

void SetMaker() {
    s0world::SetMaker([](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
        const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
        const float floor = a.radius + pf->elevation(a.up) - 5.0f;
        if (!gHaveAnchor) gAnchor = a; // first time only: At() is relative to this anchor
        gHaveAnchor = true;
        return [floor](s0world::Region& r, std::string&) {
            r.source = std::make_shared<FlowChannel>();
            r.cfg.regionNx = r.cfg.regionNy = kRegion;
            r.cfg.layers = 16;
            r.floorRadius = floor;
            return true;
        };
    });
}

// body-local, x m east and y m north of the first anchor, z m over the real ground there
Vector3 At(ScenarioCtx& c, float x, float y, float z) {
    const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(gAnchor.up, gAnchor.radius),
                                                  Vector3Add(Vector3Scale(gAnchor.east, x), Vector3Scale(gAnchor.north, y))));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + z);
}

// The fastest water now: 2D columns and the 3D boxes' cells, as in world/s0-spot; where it is, and how much is fast.
struct Now {
    double v = 0.0, vx = 0.0, vy = 0.0, vz = 0.0;
    int box = -1, wi = -1, wj = -1, k = -1; // window column; box >= 0: a 3D cell
    double vol20 = 0.0, vol10 = 0.0;        // m^3 faster than 20 / 10 m/s
    int n20 = 0, n10 = 0;                   // 2D columns and 3D cells
};

Now Speeds(const swe::Hybrid& h) {
    Now n;
    auto add = [&](double v, double m3) {
        if (v > 20.0) { n.n20++; n.vol20 += m3; }
        if (v > 10.0) { n.n10++; n.vol10 += m3; }
    };
    for (int j = 0; j < h.g.ny(); ++j)
        for (int i = 0; i < h.g.nx(); ++i)
            if (h.g.depthUm(i, j) >= kWetUm) {
                const double v = (double)h.g.speedMmS(i, j) * 1e-3;
                add(v, (double)h.g.depthUm(i, j) * 1e-6);
                if (v > n.v) { n.v = v; n.box = -1; n.wi = i; n.wj = j; n.k = -1;
                               n.vx = h.g.velXMmS(i, j) * 1e-3; n.vy = h.g.velYMmS(i, j) * 1e-3; n.vz = 0.0; }
            }
    for (int b = 0; b < h.boxCount(); ++b) {
        const swe::Cells& cells = *h.cells(b);
        for (int k = 0; k < cells.nz(); ++k)
            for (int j = 0; j < cells.ny(); ++j)
                for (int i = 0; i < cells.nx(); ++i) {
                    if (cells.fillUm(i, j, k) < kWetUm) continue;
                    double c[3], v2 = 0.0;
                    for (int a = 0; a < 3; ++a) { c[a] = (double)cells.velE9(i, j, k, a) * 1e-9; v2 += c[a] * c[a]; }
                    const double v = std::sqrt(v2);
                    add(v, (double)cells.fillUm(i, j, k) * 1e-6);
                    if (v > n.v) { n.v = v; n.box = b; n.wi = h.boxX(b) + i; n.wj = h.boxY(b) + j; n.k = k;
                                   n.vx = c[0]; n.vy = c[1]; n.vz = c[2]; }
                }
    }
    return n;
}

struct Diag {
    int64_t lastTick = -1, maxGap = 0, moveTick = -1;
    int prevOx = 0, prevOy = 0, curOx = 0, curOy = 0;
    double printedMax = 0.0;
    int64_t above = 0, run = 0, runStart = 0, longest = 0, first = -1, last = -1;
    double worstVol20 = 0.0, worstVol10 = 0.0;
    double segFast = 0.0; // fastest since the last move
} D;

void Line(ScenarioCtx& c, const char* why, const s0sites::Site& site, const Now& n, int64_t tick) {
    const swe::Hybrid& h = *site.window();
    const int W = h.g.nx();
    const int edge = std::min(std::min(n.wi, W - 1 - n.wi), std::min(n.wj, h.g.ny() - 1 - n.wj));
    const int ri = site.originX() + n.wi, rj = site.originY() + n.wj;
    const bool entered = D.moveTick >= 0 && (ri < D.prevOx || ri >= D.prevOx + W || rj < D.prevOy || rj >= D.prevOy + h.g.ny());
    std::string cell;
    if (n.wi < 0) cell = "none";
    else if (n.box < 0)
        cell = TextFormat("2D depth=%.3f m simbed=%.3f m", h.g.depthUm(n.wi, n.wj) * 1e-6, h.g.bedUm(n.wi, n.wj) * 1e-6);
    else {
        const swe::Cells& cs = *h.cells(n.box);
        const int i = n.wi - h.boxX(n.box), j = n.wj - h.boxY(n.box);
        cell = TextFormat("3D box %d/%d cell(%d,%d,%d) of %dx%dx%d fill=%.3f m column=%.3f m supported=%d", n.box, h.boxCount(), i, j, n.k,
                          cs.nx(), cs.ny(), cs.nz(), cs.fillUm(i, j, n.k) * 1e-6, (double)h.columnWaterUm(n.wi, n.wj) * 1e-6,
                          (int)cs.supported(i, j, n.k));
    }
    c.note(TextFormat("flow[%s] tick=%lld moves=%d since=%lld fast=%.2f v=(%.2f,%.2f,%.2f) x=%d y=%d %s edge=%d strip=%d origin=(%d,%d) boxes=%d over20=%.3f m3/%d over10=%.3f m3/%d",
                      why, (long long)(tick - S.startTick), site.moves(), (long long)(D.moveTick < 0 ? -1 : tick - D.moveTick), n.v,
                      n.vx, n.vy, n.vz, ri - kMid, rj - kMid, cell.c_str(), edge, (int)entered, site.originX(), site.originY(), h.boxCount(),
                      n.vol20, n.n20, n.vol10, n.n10));
}

// diag (#5655): water momentum over the window, sum of volume x velocity (m^4/s) and volume x speed, per column
struct Col { double px = 0.0, py = 0.0, pz = 0.0, ps = 0.0, vol = 0.0; };
struct Mom { int ox = 0, oy = 0, w = 0, h = 0; std::vector<Col> col; } gPrevMom;

Mom Momentum(const s0sites::Site& site) {
    const swe::Hybrid& h = *site.window();
    Mom m{ site.originX(), site.originY(), h.g.nx(), h.g.ny(), {} };
    m.col.assign((size_t)m.w * m.h, Col{});
    auto add = [&](int i, int j, double vol, double x, double y, double z) {
        Col& q = m.col[(size_t)j * m.w + i];
        q.px += vol * x; q.py += vol * y; q.pz += vol * z; q.ps += vol * std::sqrt(x * x + y * y + z * z); q.vol += vol;
    };
    for (int j = 0; j < m.h; ++j)
        for (int i = 0; i < m.w; ++i)
            if (h.boxAt(i, j) < 0 && h.g.depthUm(i, j) >= kWetUm)
                add(i, j, h.g.depthUm(i, j) * 1e-6, h.g.velXMmS(i, j) * 1e-3, h.g.velYMmS(i, j) * 1e-3, 0.0);
    for (int b = 0; b < h.boxCount(); ++b) {
        const swe::Cells& cs = *h.cells(b);
        for (int k = 0; k < cs.nz(); ++k)
            for (int j = 0; j < cs.ny(); ++j)
                for (int i = 0; i < cs.nx(); ++i)
                    if (cs.fillUm(i, j, k) >= kWetUm)
                        add(h.boxX(b) + i, h.boxY(b) + j, cs.fillUm(i, j, k) * 1e-6, cs.velE9(i, j, k, 0) * 1e-9,
                            cs.velE9(i, j, k, 1) * 1e-9, cs.velE9(i, j, k, 2) * 1e-9);
    }
    return m;
}

// the whole window, or only the region columns also inside `also`
Col Sum(const Mom& m, const Mom* also) {
    Col t;
    for (int j = 0; j < m.h; ++j)
        for (int i = 0; i < m.w; ++i) {
            const int ri = m.ox + i, rj = m.oy + j;
            if (also && (ri < also->ox || ri >= also->ox + also->w || rj < also->oy || rj >= also->oy + also->h)) continue;
            const Col& q = m.col[(size_t)j * m.w + i];
            t.px += q.px; t.py += q.py; t.pz += q.pz; t.ps += q.ps; t.vol += q.vol;
        }
    return t;
}

void Swap(ScenarioCtx& c, const char* what, const Col& a, const Col& b, int64_t tick) {
    const double va = std::sqrt(a.px * a.px + a.py * a.py + a.pz * a.pz), vb = std::sqrt(b.px * b.px + b.py * b.py + b.pz * b.pz);
    c.note(TextFormat("flow[momentum] tick=%lld %s: before vol=%.3f m3 P=(%.3f,%.3f,%.3f) |P|=%.3f sum=%.3f; at swap vol=%.3f P=(%.3f,%.3f,%.3f) |P|=%.3f sum=%.3f; growth |P| %.3f%% sum %.3f%%",
                      (long long)(tick - S.startTick), what, a.vol, a.px, a.py, a.pz, va, a.ps, b.vol, b.px, b.py, b.pz, vb, b.ps,
                      va > 0.0 ? (vb / va - 1.0) * 100.0 : 0.0, a.ps > 0.0 ? (b.ps / a.ps - 1.0) * 100.0 : 0.0));
}

void Watch(ScenarioCtx& c, const s0sites::Site& site, const Now& n, int64_t tick, bool moved) {
    if (moved) {
        c.note(TextFormat("flow[segment] ends at tick=%lld, fastest since the previous move %.2f m/s", (long long)(tick - S.startTick), D.segFast));
        D.segFast = 0.0; D.moveTick = tick; D.prevOx = D.curOx; D.prevOy = D.curOy;
    }
    D.curOx = site.originX(); D.curOy = site.originY();
    if (moved) {
        const Mom now = Momentum(site);
        Swap(c, "window", Sum(gPrevMom, nullptr), Sum(now, nullptr), tick);
        Swap(c, "overlap", Sum(gPrevMom, &now), Sum(now, &gPrevMom), tick);
    }
    if (tick == D.lastTick) return;
    gPrevMom = Momentum(site);
    if (D.lastTick >= 0) D.maxGap = std::max(D.maxGap, tick - D.lastTick);
    const int64_t step = D.lastTick < 0 ? 1 : tick - D.lastTick;
    D.lastTick = tick;
    D.segFast = std::max(D.segFast, n.v);
    D.worstVol20 = std::max(D.worstVol20, n.vol20);
    D.worstVol10 = std::max(D.worstVol10, n.vol10);
    if (n.v > 20.0) {
        if (D.run == 0) { D.runStart = tick; Line(c, "over20-start", site, n, tick); }
        D.run += step; D.above += step; D.longest = std::max(D.longest, D.run);
        if (D.first < 0) D.first = tick - S.startTick;
        D.last = tick - S.startTick;
    } else if (D.run > 0) {
        c.note(TextFormat("flow[over20-end] tick=%lld: stayed over 20 m/s for %lld ticks", (long long)(tick - S.startTick), (long long)D.run));
        D.run = 0;
    }
    const bool rose = n.v > D.printedMax + 1.0;
    if (rose) D.printedMax = n.v;
    if (rose) Line(c, "rise", site, n, tick);
    else if (n.v > 10.0) Line(c, "over10", site, n, tick); // diag (#5655): every tick over 10 m/s
    else if (D.moveTick >= 0 && tick - D.moveTick <= 100) Line(c, "move", site, n, tick);
    else if ((tick - S.startTick) % 100 == 0) Line(c, "every100", site, n, tick);
}

} // namespace

SCENARIO("world/s0-window-soak-flow") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    s.record = false;
    const char* soakEnv = getenv("S0_SOAK_MIN");
    const double soakMin = soakEnv ? atof(soakEnv) : 2.0;
    s.timeout = 600.0 + soakMin * 600.0;
    s.step("a source", 10.0, [](ScenarioCtx& c) {
        (void)c;
        gHaveAnchor = false;
        S = State{};
        D = Diag{};
        gPrevMom = Mom{};
        SetMaker();
        return true;
    });
    s.step("the window settles", 200.0, [](ScenarioCtx& c) {
        (void)c;
        const s0world::World* w = s0world::Active();
        return w && w->view().now && w->view().now->tick >= 200;
    });
    s.step("the moving-window soak", 1e9, [soakMin](ScenarioCtx& c) {
        s0world::Wait();
        const s0world::World* w = s0world::Active();
        const s0sites::Site* site = w ? w->site() : nullptr;
        if (!w || !w->view().now || !site || !site->window()) return false;
        const int64_t tick = w->view().now->tick;
        if (!S.started) { S.started = true; S.startTick = tick; S.lastMoveTick = tick; S.lastMoves = site->moves(); S.lastOriginX = site->originX(); S.lastOriginY = site->originY(); }
        const Now now = Speeds(*site->window());
        S.fast = std::max(S.fast, now.v);
        Watch(c, *site, now, tick, site->moves() != S.lastMoves || site->originX() != S.lastOriginX || site->originY() != S.lastOriginY);
        const int64_t want = std::max<int64_t>(1600, (int64_t)(soakMin * 2400.0));
        if (site->moves() != S.lastMoves || site->originX() != S.lastOriginX || site->originY() != S.lastOriginY) {
            const bool wasPending = S.pending;
            S.movesSeen += std::max(1, site->moves() - S.lastMoves);
            S.lastMoves = site->moves(); S.lastOriginX = site->originX(); S.lastOriginY = site->originY();
            S.pending = false; S.lastMoveTick = tick;
            S.destX = S.destX == 0.5f ? 160.5f : 0.5f; // next target is the other end, whatever made this move land
            c.note(TextFormat("move %d%s: origin=(%d,%d) moves=%d, sim %.2f min, total %lld um (%.3f m^3), mass error %lld um, worst move error %lld um, hash %016llx, saved hash %016llx, fastest %.2f m/s",
                              S.movesSeen, wasPending ? "" : " (unrequested)", site->originX(), site->originY(), site->moves(),
                              (double)(tick - S.startTick) / 2400.0, (long long)site->totalUm(), (double)site->totalUm() * 1e-6,
                              (long long)site->massErrorUm(), (long long)site->worstMoveErrorUm(),
                              (unsigned long long)site->window()->stateHash(), (unsigned long long)site->savedHash(), S.fast));
            c.check("mass exact after a move", site->massErrorUm() == 0, std::to_string(site->massErrorUm()));
            c.check("no move lost mass", site->worstMoveErrorUm() == 0, std::to_string(site->worstMoveErrorUm()));
            c.check("no velocity spike", S.fast < 20.0, std::to_string(S.fast));
        }
        if (!NoMove() && !S.pending && tick - S.lastMoveTick >= 400 && tick - S.startTick >= 400 && tick - S.startTick + 800 <= want
            && !(S.reqDestX == S.destX && site->originX() == S.reqOriginX && site->originY() == S.reqOriginY)) {
            player.placeAt(c.world, *c.body, c.body->toWorld(At(c, S.destX, 0.5f, 7.0f)));
            S.reqDestX = S.destX; S.reqOriginX = site->originX(); S.reqOriginY = site->originY();
            S.pending = true;
            S.pendingMoves = site->moves();
            S.pendingOrigin = site->originX();
            S.lastMoveTick = tick;
            c.note(TextFormat("request move to x=%.1f: origin=(%d,%d) moves=%d", (double)S.destX, site->originX(), site->originY(), site->moves()));
        }
        if (S.pending && tick - S.lastMoveTick > 800) {
            const char* diag = TextFormat("move timeout after %lld ticks: building=%d lastSettleTicks=%d unsteadyBuilds=%d staleBuilds=%d moves=%d origin=(%d,%d) pendingOrigin=%d (steady/late/badX/badY/pending target: no accessor)",
                                          (long long)(tick - S.lastMoveTick), (int)site->building(), site->lastSettleTicks(),
                                          site->unsteadyBuilds(), site->staleBuilds(), site->moves(), site->originX(), site->originY(), S.pendingOrigin);
            c.note(diag);
            c.check("a move completes", false, diag);
            S.pending = false;
        }
        if (tick - S.startTick >= want) {
            c.note(TextFormat("flow[summary] nomove=%d shift=%d: fastest %.2f m/s; over 20 m/s on %lld ticks (first %lld, last %lld, longest run %lld); most water over 20: %.3f m3, over 10: %.3f m3; max tick gap %lld; unmeasured if >1",
                              (int)NoMove(), Shift(), S.fast, (long long)D.above, (long long)D.first, (long long)D.last, (long long)D.longest,
                              D.worstVol20, D.worstVol10, (long long)D.maxGap));
            if (!NoMove()) c.check("at least two moves", S.movesSeen >= 2, std::to_string(S.movesSeen));
            c.check("mass exact at the end", site->massErrorUm() == 0, std::to_string(site->massErrorUm()));
            c.check("no move lost mass at the end", site->worstMoveErrorUm() == 0, std::to_string(site->worstMoveErrorUm()));
            c.check("no velocity spike at the end", S.fast < 20.0, std::to_string(S.fast));
            c.check("no move pending at the end", !S.pending);
            c.check("water flows", S.fast > 0.0, std::to_string(S.fast));
            c.metric("sim minutes run", (float)((double)(tick - S.startTick) / 2400.0), "min");
            c.metric("window moves", (float)S.movesSeen);
            c.metric("fastest water (m/s)", (float)S.fast, "m/s");
            s0world::SetMaker(nullptr);
            return true;
        }
        return false;
    });
}
