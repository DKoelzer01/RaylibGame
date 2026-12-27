// (#6368) Capture and restore of the S0 solver's moving state (Grid, Cells, TierMask, Hybrid): what a save must hold so that the
// first tick after a load is the tick that would have followed without one. New sim state in any of the four must be added here.
//
// What is left out is made again from the rest: heads and support, hash caches. Sleep is left out too: every tile and row
// wakes, which is exact (swe.h, Sleep). Kept although the next tick would make them again, for an edit or a reader between
// two ticks: the discharges (a substep's limited ones, not depth times velocity), the rows' tops (the cells the cap counts)
// and where a kept probe's depth is not the column's as it stands. The cached CFL speeds are kept: an edit may leave them
// above what the state gives, and they set the substep count.
#include "swe_state.h"
#include "swe_tier.h"

#include <algorithm>

#include <cstdio>
#include <set>
namespace swe {
static std::vector<int32_t> gB, gLid; static RockColumns gTerr; static size_t gCuts; // diag
void DiagGround(const char* w, const std::vector<int32_t>& b, const std::vector<int32_t>& lid);

namespace {

constexpr uint64_t kStateVersion = 1;
constexpr uint64_t kStateCellars = 1u << 16; // (#6427) or-ed in: a cellar section before the boxes
constexpr uint64_t kStateStacked = 1u << 17; // (#6562) and the columns with water over their lid that wait for a box
constexpr int kFar = 1 << 24;      // an event's columns may lie off the grid; further than this is damage

uint64_t Mix(uint64_t x, uint64_t v) { x ^= v; x *= 0x100000001b3ull; x ^= x >> 29; return x; }

int64_t Minus(int64_t a, int64_t b) { return (int64_t)((uint64_t)a - (uint64_t)b); }
int64_t Plus(int64_t a, int64_t b) { return (int64_t)((uint64_t)a + (uint64_t)b); }

// n values as runs: zeros skipped, then a run of others, each as its difference from the one before it.
// on(k): value k is not zero; at(k): what is written for it
template <class On, class At> void PutRuns(StateOut& w, size_t n, On&& on, At&& at) {
    for (size_t k = 0; k < n;) {
        size_t a = k;
        while (a < n && !on(a)) ++a;
        size_t b = a;
        while (b < n && on(b)) ++b;
        w.u(a - k);
        w.u(b - a);
        int64_t was = 0;
        for (size_t q = a; q < b; ++q) { const int64_t v = at(q); w.s(Minus(v, was)); was = v; }
        k = b;
    }
}

template <class Set> void GetRuns(StateIn& r, size_t n, Set&& set) {
    for (size_t k = 0; k < n && r.ok;) {
        const uint64_t zeros = r.u(), run = r.u();
        if (zeros > n - k || run > n - k - zeros || run > r.left() || zeros + run == 0) { r.fail(); return; }
        k += zeros;
        int64_t was = 0;
        for (size_t q = 0; q < run && r.ok; ++q, ++k) { was = Plus(was, r.s()); set(k, was); }
    }
}

template <class T> void PutNow(StateOut& w, const std::vector<T>& v) {
    PutRuns(w, v.size(), [&](size_t k) { return v[k] != 0; }, [&](size_t k) { return (int64_t)v[k]; });
}
template <class T> void Put(StateOut& w, const std::vector<T>& v) {
    if (!w.later) return PutNow(w, v);
    w.defer([c = v](StateOut& o) { PutNow(o, c); });
}
template <class T> void Put(StateOut& w, std::vector<T>&& v) { // the same, with a scratch vector given up
    w.defer([c = std::move(v)](StateOut& o) { PutNow(o, c); });
}

// into a vector that has its size already
template <class T> void Get(StateIn& r, std::vector<T>& v) {
    std::fill(v.begin(), v.end(), T{});
    GetRuns(r, v.size(), [&](size_t k, int64_t x) {
        v[k] = (T)x;
        if ((int64_t)v[k] != x) r.fail();
    });
}

void Put(StateOut& w, const Ledger3& l) { w.s(l.edits); w.s(l.sourced); w.s(l.sunk); w.s(l.ports); }
void Get(StateIn& r, Ledger3& l) { l.edits = r.s(); l.sourced = r.s(); l.sunk = r.s(); l.ports = r.s(); }

} // namespace

// ---------------- Grid ----------------

uint64_t Grid::groundHash() const {
    uint64_t x = Mix(0xcbf29ce484222325ull, (uint64_t)cfg.nx << 32 | (uint32_t)cfg.ny);
    x = Mix(x, (uint64_t)cfg.cellMm << 32 | (uint32_t)cfg.tileSize);
    for (size_t k = 0; k < b.size(); ++k) x = Mix(x, (uint64_t)(uint32_t)b[k] << 32 | (uint32_t)(lid.empty() ? kNoLidUm : lid[k]));
    for (const auto& [k, c] : cuts) {
        x = Mix(Mix(x, k), (uint64_t)(uint32_t)c.topUm);
        for (uint16_t m : c.mask) x = Mix(x, m);
        for (uint16_t m : c.edge) x = Mix(x, m);
    }
    return x;
}

void Grid::captureState(StateOut& w) const {
    w.u(groundHash());
    gB = b; gLid = lid; gCuts = cuts.size(); // diag
    // depths as surfaces: a lake over any bed is a run of equal values
    const auto surfaces = [](StateOut& o, const std::vector<int32_t>& h, const std::vector<int32_t>& b) {
        PutRuns(o, h.size(), [&](size_t k) { return h[k] != 0; }, [&](size_t k) { return (int64_t)b[k] + h[k]; });
    };
    if (w.later) w.defer([surfaces, h = h, b = b](StateOut& o) { surfaces(o, h, b); });
    else surfaces(w, h, b);
    Put(w, ux); Put(w, uy);
    Put(w, qx); Put(w, qy);
    Put(w, rx); Put(w, ry);
    Put(w, fed);
    Put(w, tileSpeed);
    w.s(filmUs); w.s(nSub); w.s(simUs);
    w.u(sources.size());
    for (const Source& q : sources) { w.s(q.col); w.s(q.rateMm3s); w.s(q.accMm3Us); }
    w.u(spongeInit);
    w.u(sponge.size());
    for (const SpongeCol& q : sponge) { w.s(q.col); w.s(q.rateE6); w.s(q.hRef); w.s(q.uxRef); w.s(q.uyRef); }
    for (int64_t v : { led.edits, led.sourced, led.sunk, led.leftEdges, led.seam, led.spongeIn, led.spongeOut, led.evaporated }) w.s(v);
}

bool Grid::restoreState(StateIn& r) {
    if (r.u() != groundHash()) { printf("D6504L ground hash differs, cuts %zu / %zu\n", gCuts, cuts.size()); DiagGround("2D", b, lid); r.fail(); }
    if (!r.ok) return false;
    std::fill(h.begin(), h.end(), 0);
    GetRuns(r, h.size(), [&](size_t k, int64_t v) {
        const int64_t d = Minus(v, b[k]);
        if (d <= 0 || d > INT32_MAX) r.fail();
        else h[k] = (int32_t)d;
    });
    Get(r, ux); Get(r, uy);
    Get(r, qx); Get(r, qy);
    Get(r, rx); Get(r, ry);
    Get(r, fed);
    Get(r, tileSpeed);
    filmUs = r.s(); nSub = r.s(); simUs = r.s();
    const int64_t cols = (int64_t)h.size();
    sources.resize(r.count());
    for (size_t n = 0; n < sources.size(); ++n) {      // by column, each once (setSourceMm3s searches them)
        Source& q = sources[n];
        q.col = r.s(); q.rateMm3s = r.s(); q.accMm3Us = r.s();
        if (q.col < 0 || q.col >= cols || (n > 0 && q.col <= sources[n - 1].col)) r.fail();
    }
    spongeInit = r.u() != 0;
    sponge.resize(r.count());
    for (SpongeCol& q : sponge) {
        q.col = r.s(); q.rateE6 = r.s(); q.hRef = r.s(); q.uxRef = r.s(); q.uyRef = r.s();
        if (q.col < 0 || q.col >= cols) r.fail();
    }
    for (int64_t* v : { &led.edits, &led.sourced, &led.sunk, &led.leftEdges, &led.seam, &led.spongeIn, &led.spongeOut, &led.evaporated }) *v = r.s();
    if (!r.ok) return false;
    std::fill(tx.begin(), tx.end(), 0);
    std::fill(ty.begin(), ty.end(), 0);
    for (int t = 0; t < tilesX * tilesY; ++t) {
        tileChg[t] = 0;
        active[t] = 1;
        dirtyTile(t);
    }
    return true;
}

// ---------------- Cells ----------------

uint64_t Cells::groundHash() const {
    uint64_t x = 0xcbf29ce484222325ull;
    for (size_t c = 0; c < sol.size(); ++c) x = Mix(x, (uint64_t)sol[c] << 32 | (uint32_t)shareAt(c));
    return x;
}

void Cells::captureState(StateOut& w) const {
    w.u(sol.size());
    w.u(groundHash());
    Put(w, f);
    for (const auto& v : p) Put(w, v);
    Put(w, rx); Put(w, ry); Put(w, rz);
    Put(w, rowSpeed);
    Put(w, rowTop);
    w.u(ports.size());
    std::vector<int64_t> u(ports.size()), lastIn(ports.size());
    for (size_t k = 0; k < ports.size(); ++k) { u[k] = ports[k].u; lastIn[k] = ports[k].lastIn; }
    Put(w, std::move(u));
    Put(w, std::move(lastIn));
    w.u(sources.size());
    for (const Source& q : sources) { w.s(q.cell); w.s(q.rateMm3s); w.s(q.accMm3Us); }
    Put(w, led);
    w.s(nSub); w.s(simUs);
}

bool Cells::restoreState(StateIn& r) {
    if (r.u() != sol.size() || r.u() != groundHash()) r.fail();
    if (!r.ok) return false;
    Get(r, f);
    for (auto& v : p) Get(r, v);
    Get(r, rx); Get(r, ry); Get(r, rz);
    Get(r, rowSpeed);
    Get(r, rowTop);
    if (r.u() != ports.size()) r.fail();
    for (Port& q : ports) { q.u = 0; q.lastIn = 0; }
    GetRuns(r, ports.size(), [&](size_t k, int64_t v) { ports[k].u = v; });
    GetRuns(r, ports.size(), [&](size_t k, int64_t v) { ports[k].lastIn = v; });
    sources.resize(r.count());
    for (size_t n = 0; n < sources.size(); ++n) {
        Source& q = sources[n];
        q.cell = r.s(); q.rateMm3s = r.s(); q.accMm3Us = r.s();
        if (q.cell < 0 || q.cell >= (int64_t)f.size() || (n > 0 && q.cell <= sources[n - 1].cell)) r.fail();
    }
    Get(r, led);
    nSub = r.s(); simUs = r.s();
    for (size_t c = 0; c < f.size(); ++c)
        if (f[c] < 0 || (f[c] > 0 && sol[c])) r.fail();
    if (!r.ok) return false;
    for (int j = 0; j < cfg.ny; ++j) {
        if (rowTop[j] < 0 || rowTop[j] > cfg.nz) r.fail();
        for (int k = std::max(0, std::min(rowTop[j], cfg.nz)); k < cfg.nz; ++k)    // no water at or over it
            for (int i = 0; i < cfg.nx; ++i)
                if (f[idx(i, j, k)] > 0) r.fail();
        rowAll[j] = 1;                         // the next substep computes every layer: no scratch of before is read
        rowIdleDtUs[j] = 0;
        wakeRow(j);
    }
    if (!r.ok) return false;
    refreshSupport();
    return true;
}

// ---------------- TierMask ----------------

void TierMask::captureState(StateOut& w) const {
    w.u((uint64_t)tx); w.u((uint64_t)ty);
    Put(w, tierV); Put(w, whyV); Put(w, pendV);
    Put(w, cNeed.empty() ? std::vector<uint8_t>(tierV.size(), 0) : cNeed);   // empty before the first decide()
    for (const auto* v : { &ageV, &steadyV, &k1V, &fallV, &baseSpeedV, &changesV }) Put(w, *v);
    Put(w, lastEventV); Put(w, lastChangeV);
    w.u(events.size());
    for (const Event& e : events) {
        for (int v : { e.i0, e.j0, e.i1, e.j1, e.radius }) w.s(v);
        w.s(e.receipt); w.s(e.apply);
    }
    w.s(nProm); w.s(nDem);
}

bool TierMask::restoreState(StateIn& r) {
    if (r.u() != (uint64_t)tx || r.u() != (uint64_t)ty) r.fail();
    if (!r.ok) return false;
    cNeed.resize(tierV.size());
    Get(r, tierV); Get(r, whyV); Get(r, pendV); Get(r, cNeed);
    for (auto* v : { &ageV, &steadyV, &k1V, &fallV, &baseSpeedV, &changesV }) Get(r, *v);
    Get(r, lastEventV); Get(r, lastChangeV);
    events.resize(r.count());
    for (Event& e : events) {
        for (int* v : { &e.i0, &e.j0, &e.i1, &e.j1, &e.radius }) {
            *v = r.i();
            if (*v < -kFar || *v > kFar) r.fail();
        }
        if (e.i0 > e.i1 || e.j0 > e.j1 || e.radius < 0) r.fail();
        e.receipt = r.s(); e.apply = r.s();
    }
    nProm = r.s(); nDem = r.s();
    cOk = false;                               // the next decide() scans every tile
    nSteady.clear();
    return r.ok;
}

// ---------------- Hybrid ----------------

void DiagGround(const char* w, const std::vector<int32_t>& b, const std::vector<int32_t>& lid) {
    int n = 0;
    for (size_t q = 0; q < b.size() && q < gB.size(); ++q) {
        const int l = lid.empty() ? kNoLidUm : lid[q], g = gLid.empty() ? kNoLidUm : gLid[q];
        if ((b[q] != gB[q] || l != g) && ++n <= 25) printf("D6504L %s col %zu bed saved %d built %d lid saved %d built %d\n", w, q, gB[q], b[q], g, l);
    }
    printf("D6504L %s: %d columns differ of %zu\n", w, n, b.size());
}
void DiagTerr(const RockColumns& t) {
    int n = 0;
    for (int j = 0; j < t.ny; ++j) for (int i = 0; i < t.nx; ++i) {
        const RockRuns a = gTerr.column(i, j), b = t.column(i, j);
        if ((a.runs != b.runs || a.share != b.share) && ++n <= 40) {
            printf("D6504L rock (%d, %d) q %d share %d / %d saved", i, j, j * t.nx + i, a.share, b.share);
            for (int k : a.runs) printf(" %d", k);
            printf(" | built");
            for (int k : b.runs) printf(" %d", k);
            printf("\n");
        }
    }
    printf("D6504L rock: %d columns differ\n", n);
}
void Hybrid::captureState(std::vector<uint8_t>& out, std::vector<StateLater>* later) const {
    gTerr = terr; // diag
    StateOut w{ out, later };
    w.u(kStateVersion | (cellars.empty() ? 0 : kStateCellars) | (stacked.empty() ? 0 : kStateStacked));
    if (!cellars.empty()) { // (#6427) first: the boxes' cells are made over this rock
        w.s(heldEditUm);
        w.u(cellars.size());
        for (const auto& [q, m] : cellars) {
            const RockRuns r = terr.column((int)(q % g.nx()), (int)(q / g.nx()));
            w.s((int64_t)q); w.s(m.bedUm); w.s(m.heldUm); w.s(kb2[q]); w.s(r.share);
            w.u(r.runs.size());
            for (const int32_t k : r.runs) w.s(k);
        }
    }
    if (!stacked.empty()) {
        w.u(stacked.size());
        for (const size_t q : stacked) w.s((int64_t)q);
    }
    w.u(boxes.size());
    for (const Box& b : boxes) { w.s(b.r.x0); w.s(b.r.y0); w.s(b.r.x1); w.s(b.r.y1); }
    g.captureState(w);
    mask.captureState(w);
    for (const Box& b : boxes) {
        w.s(b.grownAt); w.s(b.stillAt);
        w.u(!b.ref.empty());
        if (!b.ref.empty()) Put(w, b.ref);
        b.c->captureState(w);
    }
    Put(w, retired);
    w.u(srcs.size());
    for (const Src& q : srcs) { w.s(q.i); w.s(q.j); w.s(q.rate); }
    w.u(drops.size());
    for (const Drop& d : drops) { for (int v : { d.i0, d.j0, d.i1, d.j1, (int)d.depth }) w.s(v); w.s(d.apply); }
    w.s(tickN); w.s(worstLedger); w.s(nRebuild);
    for (int64_t v : { nShrinkRefused, nSteadyClosed, nCapClosed, nCapRefused, nCapLogged }) w.s(v);
    // the kept probes' depths (regionCells reads them in an edit): where they are not the column's as it stands
    const int nx = g.nx(), ny = g.ny();
    const bool kept = probes.sized(nx, ny, mask.config().tileSize);    // false before the first evaluate
    w.u(kept);
    if (kept) {
        std::vector<int64_t> d((size_t)nx * ny);
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) d[(size_t)j * nx + i] = probes.at(i, j).depthUm - probe(i, j).depthUm;
        Put(w, std::move(d));
    }
}

bool Hybrid::restoreState(const uint8_t* data, size_t size) {
    StateIn r{ data, data + size };
    const uint64_t version = r.u();
    if ((version & ~(kStateCellars | kStateStacked)) != kStateVersion) return false;
    const int nx = g.nx(), ny = g.ny(), S = mask.config().tileSize;
    auto beds = [&](const Rect& q, bool blocked) {   // under a box the 2D columns are walls (rebuild)
        for (int j = q.y0; j < q.y1; ++j)
            for (int i = q.x0; i < q.x1; ++i)
                g.setBedUm(i, j, blocked ? kBlockedBedUm : (int32_t)std::min<int64_t>(bedOf((size_t)j * nx + i), kBlockedBedUm));
    };
    for (Box& b : boxes) beds(b.r, false);
    boxes.clear();
    cellars.clear();
    heldEditUm = 0;
    if (version & kStateCellars) {
        heldEditUm = r.s();
        for (size_t n = r.count(); n > 0 && r.ok; --n) {
            const int64_t q = r.s();
            Cellar m;
            m.bedUm = r.s(); m.heldUm = r.s();
            const int kTop = r.i();
            RockRuns rock;
            rock.share = r.i();
            rock.runs.resize(r.count());
            for (int32_t& k : rock.runs) k = r.i();
            if (!r.ok || q < 0 || q >= (int64_t)nx * ny || kTop < 0 || kTop > terr.nz || rock.runs.size() % 2) return false;
            cellars[(size_t)q] = m;
            cellarRock((size_t)q, rock, kTop);
        }
    }
    stacked.clear();
    if (version & kStateStacked)
        for (size_t n = r.count(); n > 0 && r.ok; --n) {
            const int64_t q = r.s();
            if (q < 0 || q >= (int64_t)nx * ny) return false;
            stacked.insert((size_t)q);
        }
    std::vector<Rect> rects(r.count());
    for (size_t n = 0; n < rects.size(); ++n) {
        Rect& q = rects[n];
        q.x0 = r.i(); q.y0 = r.i(); q.x1 = r.i(); q.y1 = r.i();
        if (q.x0 < 0 || q.y0 < 0 || q.x1 > nx || q.y1 > ny || q.empty() || q.x0 % S || q.y0 % S) r.fail();
        if ((q.x1 % S && q.x1 != nx) || (q.y1 % S && q.y1 != ny)) r.fail();
        for (size_t m = 0; m < n && r.ok; ++m)
            if (q.x0 < rects[m].x1 && rects[m].x0 < q.x1 && q.y0 < rects[m].y1 && rects[m].y0 < q.y1) r.fail();
        if (!r.ok) return false;
        beds(q, true);
    }
    if (!g.restoreState(r)) { printf("D6504L grid refused\n"); DiagTerr(terr); return false; }
    if (!mask.restoreState(r)) { printf("D6504L mask refused\n"); return false; }
    for (const Rect& q : rects) {
        Box b;
        b.r = q;
        b.grownAt = r.s(); b.stillAt = r.s();
        if (r.u() != 0) { b.ref.resize((size_t)(q.x1 - q.x0) * (q.y1 - q.y0)); Get(r, b.ref); }
        if (!r.ok) return false;
        b.c = boxCells(q);
        addBox(std::move(b));                  // its ports; the state after them
        if (!boxes.back().c->restoreState(r)) { printf("D6504L box %d %d refused\n", q.x0, q.y0); DiagTerr(terr); return false; }
    }
    Get(r, retired);
    std::fill(src2.begin(), src2.end(), 0);
    srcs.resize(r.count());
    for (Src& q : srcs) {
        q.i = r.i(); q.j = r.i(); q.rate = r.s();
        if (q.i < 0 || q.j < 0 || q.i >= nx || q.j >= ny) r.fail();
        else src2[(size_t)q.j * nx + q.i] = q.rate > 0;
    }
    drops.resize(r.count());
    for (Drop& d : drops) {
        d.i0 = r.i(); d.j0 = r.i(); d.i1 = r.i(); d.j1 = r.i(); d.depth = r.i(); d.apply = r.s();
        if (d.i0 < 0 || d.j0 < 0 || d.i1 >= nx || d.j1 >= ny || d.i0 > d.i1 || d.j0 > d.j1) r.fail();
    }
    tickN = r.s(); worstLedger = r.s(); nRebuild = r.i();
    for (int64_t* v : { &nShrinkRefused, &nSteadyClosed, &nCapClosed, &nCapRefused, &nCapLogged }) *v = r.s();
    const bool kept = r.u() != 0;
    std::vector<int64_t> d((size_t)nx * ny);
    if (kept) Get(r, d);
    if (!r.ok || r.left() != 0) return false;
    probes = ProbeStore{};                     // none of what this Hybrid held before
    probes.bind(dryTables());
    if (kept) {
        probes.reset(nx, ny, S);
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                ColumnProbe p = probe(i, j);
                p.depthUm = Plus(p.depthUm, d[(size_t)j * nx + i]);
                probes.set(mask.tileOf(i, j), i, j, p);
            }
        for (int t = 0; t < mask.tileCount(); ++t) probes.trim(t);
    }
    probesOk = false;                          // the next evaluate probes every column again
    std::fill(waterT.begin(), waterT.end(), 1);
    return true;
}

} // namespace swe

#ifdef RAYLIBGAME_UNIT_TESTS
#include "jobsystem.h"
#include <gtest/gtest.h>

#include <chrono>
#include <functional>

namespace {

using namespace swe;

// 160 x 144 columns. Rows 20..25: a stream flowing west over a 5 m step at column 80 into a pool (SweCarry's fall).
// Rows 64..95: a flat dry valley with room for a dam's wave. Rows 112..127: a basin for a lake at rest.
constexpr int kNx = 160, kNy = 144;

Terrain3 World() {
    Terrain3 t(kNx, kNy, 14);
    for (int j = 0; j < kNy; ++j)
        for (int i = 0; i < kNx; ++i) {
            const int64_t river = i >= 80 ? 7000000 + (i - 80) * 5000 : i >= 68 ? 1000000 : 2000000 + i * 5000;
            int64_t bed = j < 48 ? river + 3000000 : 9000000;
            if (j >= 20 && j < 26) bed = river;
            if (j >= 64 && j < 96 && i >= 8 && i < 152) bed = 2000000;
            if (j >= 112 && j < 128 && i >= 8 && i < 40) bed = 4000000 + (i * 7 + j * 13) % 5 * 100000;
            t.setBedUm(i, j, bed);
        }
    return t;
}

std::unique_ptr<Hybrid> Make(JobSystem* js, const TierConfig& tc = TierConfig{}) {
    Config c;
    c.nx = kNx; c.ny = kNy;
    auto h = std::make_unique<Hybrid>(c, Config3{}, World(), tc);
    h->setJobs(js);
    return h;
}

void StartRiverAndLake(Hybrid& h) {
    for (int j = 20; j < 26; ++j)
        for (int i = 68; i < 140; ++i) h.setDepthUm(i, j, i < 80 ? 1300000 : 260000);
    for (int j = 112; j < 128; ++j)
        for (int i = 8; i < 40; ++i) h.setDepthUm(i, j, (int32_t)(6000000 - h.g.bedUm(i, j)));
    h.evaluate();
    for (int j = 20; j < 26; ++j) h.setSourceMm3s(140, j, 250000007);   // leaves a fraction every substep
}

void BreakDam(Hybrid& h) {
    for (int j = 64; j < 96; ++j)
        for (int i = 8; i < 40; ++i) h.setDepthUm(i, j, 3000000);
}

int64_t MaxFaceSpeed(const Grid& g, int j0, int j1) {
    int64_t m = 0;
    for (int j = j0; j < j1; ++j)
        for (int i = 0; i < g.nx(); ++i) m = std::max(m, std::abs(g.faceVelE9(0, i, j)));
    return m / 1000000;
}

bool Falling(const Hybrid& h) {
    for (int b = 0; b < h.boxCount(); ++b) {
        const Cells& c = *h.cells(b);
        for (int k = 1; k < c.nz(); ++k)
            for (int j = 0; j < c.ny(); ++j)
                for (int i = 0; i < c.nx(); ++i)
                    if (c.fillUm(i, j, k) > 0 && !c.supported(i, j, k)) return true;
    }
    return false;
}

std::vector<uint8_t> Capture(const Hybrid& h) {
    std::vector<uint8_t> out;
    h.captureState(out);
    return out;
}

// what a reader or an edit sees between two ticks: face speeds, the kept probes' water, the cells the cap counts
void ExpectSameReads(const Hybrid& h, const Hybrid& n) {
    int speed = 0, probe = 0, water = 0;
    for (int j = 0; j < kNy; ++j)
        for (int i = 0; i < kNx; ++i) {
            speed += n.g.velXMmS(i, j) != h.g.velXMmS(i, j) || n.g.velYMmS(i, j) != h.g.velYMmS(i, j);
            probe += n.lastProbe(i, j).depthUm != h.lastProbe(i, j).depthUm;
            water += n.columnWaterUm(i, j) != h.columnWaterUm(i, j);
        }
    EXPECT_EQ(speed, 0) << "columns with another velXMmS or velYMmS";
    EXPECT_EQ(probe, 0) << "columns with another kept probe";
    EXPECT_EQ(water, 0);
    EXPECT_EQ(n.cells3(), h.cells3());
}

struct Also {
    TierConfig tc;
    std::function<void(Hybrid&)> ground;   // on the fresh Hybrid before the restore: its rock as h's
    std::function<void(Hybrid&)> edit;     // on both, right after the restore
};

// h is captured and goes on; the copy made from the bytes must keep step with it for `ticks`
void ExpectSameRun(Hybrid& h, int ticks, JobSystem* js, const char* what, const Also& also = Also{}) {
    SCOPED_TRACE(what);
    const Grid& g = h.g;
    const auto t0 = std::chrono::steady_clock::now();
    const std::vector<uint8_t> bytes = Capture(h);
    const auto t1 = std::chrono::steady_clock::now();
    std::vector<uint8_t> head;
    std::vector<StateLater> later;
    h.captureState(head, &later);
    EXPECT_EQ(Packed(head, later), bytes) << "copied now and encoded later";
    auto n = Make(js, also.tc);
    n->setDepthUm(100, 70, 1234567);           // water it held before is gone
    if (also.ground) also.ground(*n);
    const auto t2 = std::chrono::steady_clock::now();
    ASSERT_TRUE(n->restoreState(bytes.data(), bytes.size()));
    const auto t3 = std::chrono::steady_clock::now();
    int wet = 0, cells = 0, wetCells = 0;
    for (int j = 0; j < kNy; ++j)
        for (int i = 0; i < kNx; ++i) wet += g.depthUm(i, j) > 0;
    for (int b = 0; b < h.boxCount(); ++b) {
        const Cells& c = *h.cells(b);
        cells += c.nx() * c.ny() * c.nz();
        for (int k = 0; k < c.nz(); ++k)
            for (int j = 0; j < c.ny(); ++j)
                for (int i = 0; i < c.nx(); ++i) wetCells += c.fillUm(i, j, k) > 0;
    }
    auto ms = [](auto a, auto b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
    std::printf("[ swe state ] %s: %zu bytes; %d wet 2D columns, %d boxes, %d of %d cells wet; %d of %d tiles awake; capture %.2f ms, "
                "restore %.2f ms\n", what, bytes.size(), wet, h.boxCount(), wetCells, cells, g.awakeTiles(), g.tileCount(), ms(t0, t1), ms(t2, t3));
    EXPECT_EQ(n->g.awakeTiles(), g.tileCount());   // sleep is not in the bytes
    EXPECT_EQ(Capture(*n), bytes);
    EXPECT_EQ(n->totalUm(), h.totalUm());
    ExpectSameReads(h, *n);
    if (also.edit) {
        also.edit(h);
        also.edit(*n);
        ExpectSameReads(h, *n);
    }
    for (int t = 0; t <= ticks; ++t) {
        ASSERT_EQ(n->stateHashFull(), h.stateHashFull()) << "tick " << t;
        ASSERT_EQ(n->stateHash(), h.stateHash()) << "tick " << t;
        if (t < ticks) { h.tick(); n->tick(); }
    }
    EXPECT_EQ(n->totalUm(), h.totalUm());
    EXPECT_EQ(n->massErrorUm(), 0);
    EXPECT_EQ(h.massErrorUm(), 0);
    EXPECT_EQ(n->seamErrorUm(), 0);
    EXPECT_EQ(Capture(*n), Capture(h));        // and what the hash does not cover: remainders, marks, clocks, ledgers
}

TEST(SweState, HybridStepsOnBitIdentical) {
    uint64_t end[2] = {};
    for (int run = 0; run < 2; ++run) {
        SCOPED_TRACE(run ? "8 threads" : "1 thread");
        JobSystem js8(8);
        JobSystem* js = run ? &js8 : nullptr;
        auto h = Make(js);
        StartRiverAndLake(*h);
        for (int t = 0; t < 240; ++t) h->tick();
        ASSERT_TRUE(h->hasBox());
        ASSERT_TRUE(Falling(*h));
        EXPECT_LT(h->g.awakeTiles(), h->g.tileCount());
        ExpectSameRun(*h, 100, js, "river and fall");
        BreakDam(*h);
        for (int t = 0; t < 30; ++t) h->tick();
        EXPECT_GT(MaxFaceSpeed(h->g, 64, 96), 3000);
        ExpectSameRun(*h, 200, js, "mid dam break");
        h->receiveDrop(100, 70, 103, 73, 800000);   // its tiles promoted, the water still to come
        h->tick();
        ExpectSameRun(*h, 200, js, "a drop pending");
        end[run] = h->stateHashFull();
    }
    EXPECT_EQ(end[0], end[1]);
}

// columns i0..i1 x j0..j1 of the flat valley: its bed (2 m), then solid from z0 to z1 as well
std::vector<ColumnRock> Rock(int i0, int j0, int i1, int j1, int64_t z0, int64_t z1) {
    std::vector<ColumnRock> v;
    for (int j = j0; j <= j1; ++j)
        for (int i = i0; i <= i1; ++i) v.push_back(ColumnRock{ i, j, { { 0, 2000000 }, { z0, z1 } } });
    return v;
}

TEST(SweState, TwoBoxesAndAnEditStepOnBitIdentical) {
    auto h = Make(nullptr);
    StartRiverAndLake(*h);
    for (int t = 0; t < 200; ++t) h->tick();
    h->receiveDrop(20, 118, 23, 121, 800000);       // on the lake, far from the fall
    for (int t = 0; t < 12; ++t) h->tick();
    ASSERT_GE(h->boxCount(), 2);
    ExpectSameRun(*h, 100, nullptr, "two boxes");
}

// pumps and pours between ticks leave the kept probes and the boxes' row tops as of the last evaluate
TEST(SweState, AfterPumpAndPourBetweenTicks) {
    auto h = Make(nullptr);
    StartRiverAndLake(*h);
    for (int t = 0; t < 240; ++t) h->tick();
    ASSERT_TRUE(h->hasBox());
    int64_t took = 0;
    for (int j = 20; j < 26; ++j)
        for (int i = 70; i < 90; ++i) took += h->takeUm(i, j, 100000000);
    ASSERT_GT(took, 0);
    ASSERT_GT(h->pourUm(20, 118, 500000), 0);
    Also a;
    a.edit = [](Hybrid& x) { x.setColumns(Rock(60, 20, 60, 25, 2000000, 12000000)); };
    ExpectSameRun(*h, 100, nullptr, "pumped dry, then a dam", a);
}

TEST(SweState, PlacedPartsAndARoofStepOnBitIdentical) {
    auto rock = [](Hybrid& x) {
        std::vector<ColumnRock> v = Rock(60, 70, 63, 73, 3500000, 4500000);          // a roof the wave runs under
        for (ColumnRock c : Rock(90, 66, 90, 90, 2000000, 2500000)) { c.placed = true; v.push_back(c); }   // a low wall of parts
        for (int j = 66; j <= 90; ++j) {                                             // and a thin wall across columns
            ColumnRock c{ 120, j, { { 0, 2000000 } } };
            c.placed = true;
            c.cut.topUm = 6000000;
            c.cut.mask.fill(0x0ff0);
            c.cut.edge = { 0, 0, 0x0ff0, 0x0ff0 };
            v.push_back(c);
        }
        x.setColumns(v);
    };
    auto h = Make(nullptr);
    rock(*h);
    StartRiverAndLake(*h);
    BreakDam(*h);
    for (int t = 0; t < 200; ++t) h->tick();
    ASSERT_TRUE(h->hasBox());
    Also a;
    a.ground = rock;
    ExpectSameRun(*h, 100, nullptr, "parts and a roof", a);
    a.edit = [](Hybrid& x) { x.setColumns(Rock(59, 70, 59, 73, 2000000, 12000000)); };
    a.ground = [&](Hybrid& x) { rock(x); };
    ExpectSameRun(*h, 100, nullptr, "a dam at the roof", a);
}

TEST(SweState, ASteadyCloseStepsOnBitIdentical) {
    TierConfig tc;
    tc.steadyCloseTicks = 40;
    auto h = Make(nullptr, tc);
    StartRiverAndLake(*h);
    h->receiveDrop(20, 118, 21, 119, 0);                // nothing in it: a box on the lake at rest
    for (int t = 0; t < 25; ++t) h->tick();
    ASSERT_TRUE(h->hasBox());
    const int64_t closed = h->steadyCloses();
    Also a;
    a.tc = tc;
    ExpectSameRun(*h, 100, nullptr, "the steady clock running", a);
    EXPECT_GT(h->steadyCloses(), closed);
}

// a small scene with a box, a sink, a source and a drop to come: few bytes, so that every one can be damaged
std::unique_ptr<Hybrid> Small(bool start) {
    Config c;
    c.nx = 32; c.ny = 16;
    TierConfig tc;
    tc.tileSize = 16;
    Terrain3 t(c.nx, c.ny, 6);
    for (int j = 0; j < c.ny; ++j)
        for (int i = 0; i < c.nx; ++i) t.setBedUm(i, j, i >= 4 && i < 28 && j >= 4 && j < 12 ? 1000000 : 3000000);
    auto h = std::make_unique<Hybrid>(c, Config3{}, t, tc);
    if (!start) return h;
    for (int j = 4; j < 12; ++j)
        for (int i = 4; i < 10; ++i) h->setDepthUm(i, j, 1500000);
    h->evaluate();
    h->setSourceMm3s(5, 5, 20000000);
    h->setSourceMm3s(26, 9, -1000000);
    h->receiveDrop(6, 6, 7, 7, 0);
    for (int i = 0; i < 6; ++i) h->tick();
    h->receiveDrop(20, 6, 21, 7, 400000);
    return h;
}

TEST(SweState, EveryDamagedByteIsRefusedOrStepsOn) {
    auto h = Small(true);
    ASSERT_TRUE(h->hasBox());
    const std::vector<uint8_t> bytes = Capture(*h);
    int taken = 0;
    for (size_t k = 0; k < bytes.size(); ++k)
        for (int bit : { 0, 5, 6 }) {                   // a value, its sign or size, a longer or shorter varint
            std::vector<uint8_t> bad = bytes;
            bad[k] ^= (uint8_t)(1 << (bit == 6 ? 7 : bit));
            auto n = Small(false);
            if (!n->restoreState(bad.data(), bad.size())) continue;
            ++taken;
            n->tick();
        }
    std::printf("[ swe state ] %zu bytes, %d of %zu damaged ones taken\n", bytes.size(), taken, bytes.size() * 3);
}

// what a list in the bytes may name: columns of the grid only
TEST(SweState, RestoreRefusesEntriesOutsideTheGrid) {
    const std::vector<uint8_t> good = Capture(*Small(true));
    auto taken = [](Hybrid& x) {
        const std::vector<uint8_t> b = Capture(x);
        return Small(false)->restoreState(b.data(), b.size());
    };
    ASSERT_TRUE(Small(false)->restoreState(good.data(), good.size()));
    for (int i : { -1, 32, 1 << 20 }) {
        auto h = Small(true);
        h->setSourceMm3s(i, 3, 5);
        h->tick();                                       // (#6402) stepping with it writes nothing outside the grid
        EXPECT_FALSE(taken(*h)) << "a source at " << i;
    }
    auto h = Small(true);
    h->receiveDrop(-1000000000, 0, 1000000000, 1, 0);   // an edit reaching over the edges is cut to the grid
    EXPECT_FALSE(taken(*h)) << "an event far outside";
    h = Small(true);
    h->receiveDrop(-3, -3, 40, 1, 1000);
    EXPECT_TRUE(taken(*h));
}

TEST(SweState, RestoreRefusesOtherGroundAndDamagedBytes) {
    auto h = Make(nullptr);
    StartRiverAndLake(*h);
    for (int t = 0; t < 80; ++t) h->tick();
    ASSERT_TRUE(h->hasBox());
    const std::vector<uint8_t> bytes = Capture(*h);
    for (size_t cut = 0; cut < bytes.size(); cut += bytes.size() / 40 + 1) EXPECT_FALSE(Make(nullptr)->restoreState(bytes.data(), cut)) << cut;
    std::vector<uint8_t> longer = bytes;
    longer.push_back(0);
    EXPECT_FALSE(Make(nullptr)->restoreState(longer.data(), longer.size()));
    Terrain3 t = World();
    t.setBedUm(150, 140, 8000000);
    Config c;
    c.nx = kNx; c.ny = kNy;
    EXPECT_FALSE(Hybrid(c, Config3{}, t, TierConfig{}).restoreState(bytes.data(), bytes.size()));
}

// what the Hybrid scene has none of: a sponge, open edges, a sink
TEST(SweState, GridWithSpongeAndSourcesStepsOnBitIdentical) {
    Config c;
    c.nx = 64; c.ny = 32;
    c.edge[West] = Edge::ManningOutflow; c.edgeSlopeE6[West] = 1000;
    c.edge[East] = Edge::FreeOutflow;
    c.spongeCols[West] = 8;
    auto make = [&] {
        auto g = std::make_unique<Grid>(c);
        for (int j = 0; j < c.ny; ++j)
            for (int i = 0; i < c.nx; ++i) g->setBedUm(i, j, i * 3000);
        return g;
    };
    auto a = make(), b = make();
    for (int j = 0; j < c.ny; ++j)
        for (int i = 0; i < c.nx; ++i) a->setDepthUm(i, j, i < 40 ? 500000 : 3000);
    a->setSourceMm3s(50, 16, 123456789);
    a->setSourceMm3s(20, 5, -7654321);
    for (int t = 0; t < 100; ++t) a->step(25000);
    std::vector<uint8_t> bytes;
    StateOut w{ bytes };
    a->captureState(w);
    StateIn r{ bytes.data(), bytes.data() + bytes.size() };
    ASSERT_TRUE(b->restoreState(r));
    EXPECT_EQ(r.left(), 0u);
    for (int t = 0; t < 600; ++t) {            // past a film window's end
        ASSERT_EQ(b->stateHashFull(), a->stateHashFull()) << "tick " << t;
        a->step(25000);
        b->step(25000);
    }
    EXPECT_EQ(b->totalUm(), a->totalUm());
    EXPECT_EQ(b->massErrorUm(), 0);
    EXPECT_NE(a->ledger().spongeIn + a->ledger().spongeOut, 0);
    EXPECT_GT(a->ledger().leftEdges, 0);
    std::vector<uint8_t> ea, eb;
    StateOut wa{ ea }, wb{ eb };
    a->captureState(wa);
    b->captureState(wb);
    EXPECT_EQ(ea, eb);
}

} // namespace
#endif
