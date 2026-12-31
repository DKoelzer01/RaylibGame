// (#4176 l) Hybrid 2D/3D switching, slice A: the tier mask, its triggers and the automatic voxel box (swe_tier.h).
#include "swe_tier.h"

#include "jobsystem.h"
#include "profiler.h"
#include "utils/logger.h"

#include <algorithm>
#include <cstdio>
#include <atomic>
#include <cstdio>
#include <cstdlib>

namespace swe {

namespace {
uint64_t Mix(uint64_t x, uint64_t v) { x ^= v; x *= 0x100000001b3ull; x ^= x >> 29; return x; }
int64_t Abs64(int64_t v) { return v < 0 ? -v : v; }
// Fr = u / sqrt(g h) > frPermille / 1000, with u mm/s and h um: u^2 / (9.81 h) > fr^2 / 1e6
bool FrAbove(int64_t uMmS, int64_t hUm, int64_t frPermille) {
    if (hUm <= 0) return uMmS != 0;
    return (__int128)uMmS * uMmS * 100 * 1000000 > (__int128)frPermille * frPermille * 981 * hUm;
}
bool SameProbe(const ColumnProbe& a, const ColumnProbe& b) {
    return a.bedUm == b.bedUm && a.lidUm == b.lidUm && a.depthUm == b.depthUm && a.uMmS == b.uMmS && a.vMmS == b.vMmS &&
           a.vzMaxMmS == b.vzMaxMmS && a.airborne == b.airborne && a.hidden == b.hidden && a.source == b.source;
}
// (#4901) fn(t) for every tile of the list, on the pool as Grid::forParts does (one job per thread pulling chunks of the
// list); fewer than kSerialTiles tiles on the calling thread. fn(t) must write only tile t's data: which thread runs a
// tile changes nothing.
template <class F> void ForTiles(JobSystem* js, const std::vector<int>& list, F&& fn) {
    constexpr int kSerialTiles = 4;
    const int n = (int)list.size(), threads = js ? (int)js->threadCount() + 1 : 1;
    if (threads <= 1 || n < kSerialTiles) {
        for (int t : list) fn(t);
        return;
    }
    const int chunk = std::max(1, n / (threads * 4));
    std::atomic<int> next{ 0 };
    ParallelParts(*js, std::min(threads, n), [&](int) {
        for (int a; (a = next.fetch_add(chunk, std::memory_order_relaxed)) < n;)
            for (int k = a, e = std::min(n, a + chunk); k < e; ++k) fn(list[k]);
    }, 0.0f, JobTag::Fluid);
}
} // namespace

// ---------------- TierMask ----------------

TierMask::TierMask(int nx_, int ny_, const TierConfig& c) : cfg(c), nx(std::max(1, nx_)), ny(std::max(1, ny_)) {
    cfg.tileSize = std::max(1, cfg.tileSize);
    tx = (nx + cfg.tileSize - 1) / cfg.tileSize;
    ty = (ny + cfg.tileSize - 1) / cfg.tileSize;
    const size_t n = (size_t)tx * ty;
    tierV.assign(n, 0); whyV.assign(n, 0); pendV.assign(n, 0);
    ageV.assign(n, 0); steadyV.assign(n, 0); k1V.assign(n, 0); fallV.assign(n, 0); baseSpeedV.assign(n, 0); changesV.assign(n, 0);
    lastEventV.assign(n, INT64_MIN / 2); lastChangeV.assign(n, INT64_MIN / 2);
    cWhy.assign(n, 0); cCalm.assign(n, 1); cK1.assign(n, 0); cNeed.assign(n, 0); cSpd.assign(n, 0); cFall.assign(n, 0);
}

int TierMask::count(Tier w) const {
    int n = 0;
    for (uint8_t v : tierV) n += v == (uint8_t)w;
    return n;
}

int TierMask::pending() const {
    int n = 0;
    for (uint8_t v : pendV) n += v != 0;
    return n;
}

int64_t TierMask::receiveEvent(int64_t tick, int i0, int j0, int i1, int j1, int radius) {
    Event e{ std::min(i0, i1), std::min(j0, j1), std::max(i0, i1), std::max(j0, j1), std::max(0, radius), tick,
             tick + cfg.eventDelayTicks };
    events.push_back(e);
    return e.apply;
}

// ---------------- ProbeStore (#4903) ----------------

void ProbeStore::reset(int nx_, int ny_, int tileSize) {
    nx = nx_; ny = ny_; S = std::max(1, tileSize);
    tx = (nx + S - 1) / S; ty = (ny + S - 1) / S;
    blk.clear();
    blk.resize((size_t)tx * ty);
    wet.assign((size_t)tx * ty, 0);
}

bool ProbeStore::set(int t, int i, int j, const ColumnProbe& p) {
    const size_t q = (size_t)j * nx + i;
    std::unique_ptr<ColumnProbe[]>& b = blk[(size_t)t];
    const int x0 = (t % tx) * S, y0 = (t / tx) * S, w = std::min(S, nx - x0);
    const size_t k = (size_t)(j - y0) * w + (i - x0);
    const ColumnProbe d = dryProbe(q);
    const ColumnProbe old = b ? b[k] : d;
    if (SameProbe(p, old)) return false;
    if (!b) {
        materialize(t);
        wet[(size_t)t] = 0;
    }
    wet[(size_t)t] += (int32_t)!SameProbe(p, d) - (int32_t)!SameProbe(old, d);
    b[k] = p;
    return true;
}

void ProbeStore::trim(int t) {
    if (blk[(size_t)t] && wet[(size_t)t] == 0) blk[(size_t)t].reset();
}

void ProbeStore::materialize(int t) {
    if (blk.empty() || blk[(size_t)t]) return;
    const int x0 = (t % tx) * S, y0 = (t / tx) * S, x1 = std::min(nx, x0 + S), y1 = std::min(ny, y0 + S);
    std::unique_ptr<ColumnProbe[]> b(new ColumnProbe[tileCols(t)]);
    size_t k = 0;
    for (int j = y0; j < y1; ++j)
        for (int i = x0; i < x1; ++i) b[k++] = dryProbe((size_t)j * nx + i);
    blk[(size_t)t] = std::move(b);
    wet[(size_t)t] = 0;
}

void ProbeStore::recount(int t) {
    if (blk.empty() || !blk[(size_t)t]) return;
    const int x0 = (t % tx) * S, y0 = (t / tx) * S, x1 = std::min(nx, x0 + S), y1 = std::min(ny, y0 + S);
    const ColumnProbe* b = blk[(size_t)t].get();
    int32_t n = 0;
    size_t k = 0;
    for (int j = y0; j < y1; ++j)
        for (int i = x0; i < x1; ++i) n += !SameProbe(b[k++], dryProbe((size_t)j * nx + i));
    wet[(size_t)t] = n;
}

void ProbeStore::assignDense(int nx_, int ny_, int tileSize, const std::vector<ColumnProbe>& P) {
    reset(nx_, ny_, tileSize);
    for (int t = 0; t < tx * ty; ++t) {
        const int x0 = (t % tx) * S, y0 = (t / tx) * S, x1 = std::min(nx, x0 + S), y1 = std::min(ny, y0 + S);
        std::unique_ptr<ColumnProbe[]> b(new ColumnProbe[tileCols(t)]);
        size_t k = 0;
        for (int j = y0; j < y1; ++j)
            for (int i = x0; i < x1; ++i) b[k++] = P[(size_t)j * nx + i];
        blk[(size_t)t] = std::move(b);
        wet[(size_t)t] = 1;
    }
}

size_t ProbeStore::bytes() const {
    size_t n = blk.size() * sizeof(blk[0]) + wet.size() * sizeof(int32_t);
    for (size_t t = 0; t < blk.size(); ++t)
        if (blk[t]) n += tileCols((int)t) * sizeof(ColumnProbe);
    return n;
}

int ProbeStore::blocks() const {
    int n = 0;
    for (const auto& b : blk) n += b != nullptr;
    return n;
}

// (#4901) One tile's share of the column and face tests: its columns, and every face with a column in it (a face on its
// edge counts for both tiles beside it, as it did when one walk over all faces set both). Each result is an OR (the
// bits, the K1 face), an AND (calm) or a max (speed) over these columns and faces, so it does not depend on the order
// or on which other tiles are scanned.
void TierMask::scanTile(int t, const ProbeStore& P) {
    const int S = cfg.tileSize;
    const int64_t dxUm = (int64_t)cfg.cellMm * 1000;
    const int x0 = (t % tx) * S, y0 = (t / tx) * S, x1 = std::min(nx, x0 + S), y1 = std::min(ny, y0 + S);
    uint8_t why = 0, calm = 1, k1face = 0, need = 0;
    int32_t spd = 0;
    int64_t fall = 0;
    const ColumnProbe* own = P.block(t);   // (#4903) this tile's block (nullptr: dry); a column beside it from the store
    auto at = [&](int i, int j) -> ColumnProbe {
        if (own && i >= x0 && i < x1 && j >= y0 && j < y1) return own[(size_t)(j - y0) * (x1 - x0) + (i - x0)];
        return P.at(i, j);
    };

    // ---- columns: G1, K3, and the demote conditions that are per column ----
    for (int j = y0; j < y1; ++j)
        for (int i = x0; i < x1; ++i) {
            const ColumnProbe p = at(i, j);
            if (p.airborne) { why |= WhyAir; calm = 0; }
            if (p.hidden || p.vzMaxMmS >= cfg.demoteVzMmS) calm = 0;
            if (p.hidden) need = 1;
            if (p.depthUm < cfg.wetUm) continue;
            if (p.lidUm != INT64_MAX) {
                const int64_t fb = p.lidUm - p.surfUm(), head = p.lidUm - p.bedUm;
                if (fb < cfg.roofFreeboardUm && p.depthUm >= std::min<int64_t>(cfg.minDepthUm, head / 2)) why |= WhyG1;
                if (fb <= cfg.demoteFreeboardUm) { calm = 0; need = 1; }
            }
            const int64_t sp = ISqrt((uint64_t)((int64_t)p.uMmS * p.uMmS + (int64_t)p.vMmS * p.vMmS));
            spd = std::max<int32_t>(spd, (int32_t)sp);
            if (sp >= cfg.speedCapMmS) why |= WhyK3;
            if (FrAbove(sp, p.depthUm, cfg.demoteFrPermille - 1)) calm = 0;   // Fr >= 2
        }

    // ---- faces: K1, G2, K2 and the per-face demote conditions ----
    auto face = [&](const ColumnProbe& a, const ColumnProbe& b, int64_t ua, int64_t ub) {
        const bool wa = a.depthUm >= cfg.wetUm, wb = b.depthUm >= cfg.wetUm, src = a.source || b.source ||
                   a.surfUm() >= a.lidUm || b.surfUm() >= b.lidUm; // at its lid a column's level is a head (G1 sees it)
        if (wa && wb && !src) {
            const int64_t de = Abs64(a.surfUm() - b.surfUm());
            if (!cfg.plainIn2D && de * 1000 > (int64_t)cfg.slopePermille * dxUm && std::max(a.depthUm, b.depthUm) >= cfg.minDepthUm)
                k1face = 1;
            if (de * 1000 >= (int64_t)cfg.demoteSlopePermille * dxUm) calm = 0;
        }
        const int64_t uf = ua + ub;
        if (uf == 0) return;
        const ColumnProbe& up = uf > 0 ? a : b;
        const ColumnProbe& dn = uf > 0 ? b : a;
        const int64_t uu = uf > 0 ? ua : -ub;          // the upwind column's speed toward the face
        if (up.depthUm < cfg.wetUm || uu <= 0) return;
        const int64_t db = up.surfUm() - dn.surfUm();      // the fall: to the water (or bed) below, over a ledge
        // G2: x = u sqrt(2 db / g) > throw dx  <=>  u^2 2 db 100 > 981 throw^2 dx^2 (u mm/s, db um, dx mm, throw o/oo)
        if (db > cfg.fallDropUm && up.depthUm >= cfg.fallMinDepthUm && dn.bedUm < up.bedUm && (int64_t)up.depthUm * uu > cfg.fallMinQE9 &&
            (__int128)uu * uu * 2 * db * 100 > (__int128)981 * cfg.throwPermilleDx * cfg.throwPermilleDx * cfg.cellMm * cfg.cellMm) {
            why |= WhyG2;
            fall = std::max(fall, ((int64_t)up.depthUm * uu / 1000) * (db / 1000));   // (#6588) discharge x drop
        }
        if (dn.depthUm >= cfg.wetUm && !src) {
            const int64_t dh = dn.depthUm - up.depthUm;
            if (!cfg.plainIn2D && dh > cfg.jumpDhUm && FrAbove(uu, up.depthUm, cfg.jumpFrPermille) &&
                std::max(up.depthUm, dn.depthUm) >= cfg.minDepthUm) {
                why |= WhyK2;
            }
            if (dh > cfg.demoteDhUm && FrAbove(uu, up.depthUm, 1000)) calm = 0;
        }
    };
    for (int j = y0; j < y1; ++j)                                  // x faces (i, i + 1) with i or i + 1 in the tile
        for (int i = std::max(0, x0 - 1); i < std::min(x1, nx - 1); ++i) {
            const ColumnProbe a = at(i, j), b = at(i + 1, j);
            face(a, b, a.uMmS, b.uMmS);
        }
    for (int j = std::max(0, y0 - 1); j < std::min(y1, ny - 1); ++j) // y faces (j, j + 1) with j or j + 1 in the tile
        for (int i = x0; i < x1; ++i) {
            const ColumnProbe a = at(i, j), b = at(i, j + 1);
            face(a, b, a.vMmS, b.vMmS);
        }
    cWhy[t] = why; cCalm[t] = calm; cK1[t] = k1face; cNeed[t] = need; cSpd[t] = spd; cFall[t] = fall;
}

TierDecision TierMask::decide(int64_t tick, const std::vector<ColumnProbe>& P, const std::vector<uint8_t>* changed) {
    ProbeStore s;
    s.assignDense(nx, ny, cfg.tileSize, P);
    return decide(tick, s, changed);
}

TierDecision TierMask::decide(int64_t tick, const ProbeStore& P, const std::vector<uint8_t>* changed) {
    const int T = tx * ty, S = cfg.tileSize;
    auto at = [&](int i, int j) { return P.at(i, j); };

    // ---- columns and faces, per tile: only where a probe of the tile or of a 4-neighbour changed (#4901) ----
    scanList.clear();
    if (!changed || !cOk || (int)changed->size() != T) {
        for (int t = 0; t < T; ++t) scanList.push_back(t);
    } else {
        const std::vector<uint8_t>& c = *changed;
        for (int t = 0; t < T; ++t) {
            const int a = t % tx, b = t / tx;
            if (c[t] || (a > 0 && c[t - 1]) || (a + 1 < tx && c[t + 1]) || (b > 0 && c[t - tx]) || (b + 1 < ty && c[t + tx]))
                scanList.push_back(t);
        }
    }
    ForTiles(jobs, scanList, [&](int t) { scanTile(t, P); });
    nScanned += (int64_t)scanList.size();
    cOk = changed != nullptr;
    whyV = cWhy;
    const std::vector<uint8_t>& calm = cCalm;
    const std::vector<uint8_t>& k1face = cK1;
    const std::vector<int32_t>& spd = cSpd;

    nK1.assign(T, 0);
    for (int t = 0; t < T; ++t) {
        nK1[t] = k1face[t] ? k1V[t] + 1 : 0;
        if (nK1[t] >= cfg.slopeTicks) whyV[t] |= WhyK1;
    }
    nFall.assign(T, 0);
    for (int t = 0; t < T && cfg.fallTicks > 1; ++t) {
        if (!(whyV[t] & WhyG2)) continue;
        nFall[t] = std::min(fallV[t] + 1, cfg.fallTicks);
        if (nFall[t] < cfg.fallTicks && tierV[t] == (uint8_t)Tier::D2) whyV[t] &= (uint8_t)~WhyG2;   // a wave going by, so far
    }

    // ---- E1: events received by now promote at once, uncapped ----
    TierDecision d;
    std::vector<uint8_t> prom(T, 0);
    nLastEvent = lastEventV;
    edits.clear();
    for (Event& e : events) {
        if (e.receipt > tick || e.receipt == INT64_MIN) continue;
        edits.push_back(Edit{ e.i0, e.j0, e.i1, e.j1 });
        const int r = e.radius + cfg.margin * S;
        const int ti0 = std::max(0, (e.i0 - r) / S), ti1 = std::min(tx - 1, std::max(0, e.i1 + r) / S);
        const int tj0 = std::max(0, (e.j0 - r) / S), tj1 = std::min(ty - 1, std::max(0, e.j1 + r) / S);
        for (int b = tj0; b <= tj1; ++b)
            for (int a = ti0; a <= ti1; ++a) {
                const int t = b * tx + a;
                nLastEvent[t] = tick;
                bool wetNear = false;                       // wet, or within 2 columns of wet
                for (int j = std::max(0, b * S - 2); j < std::min(ny, (b + 1) * S + 2) && !wetNear; ++j)
                    for (int i = std::max(0, a * S - 2); i < std::min(nx, (a + 1) * S + 2); ++i)
                        if (at(i, j).depthUm >= cfg.wetUm) { wetNear = true; break; }
                if (!wetNear) continue;
                whyV[t] |= WhyEvent;
                if (tierV[t] == (uint8_t)Tier::D2) prom[t] = 1;
            }
        e.receipt = INT64_MIN;                               // processed (commit drops it)
    }

    // ---- G/K: queue (persistent), then at most maxPromotePerTick in order geometric, kinematic, index ----
    nPend = pendV;
    std::vector<uint8_t> hot(T, 0);
    for (int t = 0; t < T; ++t) {
        const uint8_t w = whyV[t];
        hot[t] = (w & (WhyG1 | WhyG2 | WhyK1 | WhyK2 | WhyK3 | WhyAir)) != 0;
        if (tierV[t] != (uint8_t)Tier::D2) { nPend[t] = 0; continue; }
        uint8_t cls = (w & (WhyG1 | WhyG2)) ? 1 : (w & (WhyK1 | WhyK2 | WhyK3)) ? 2 : 0;
        if (cls && (nPend[t] == 0 || cls < nPend[t])) nPend[t] = cls;
    }
    auto around = [&](int t, int n, auto&& fn) {
        const int a = t % tx, b = t / tx;
        for (int y = std::max(0, b - n); y <= std::min(ty - 1, b + n); ++y)
            for (int x = std::max(0, a - n); x <= std::min(tx - 1, a + n); ++x) fn(y * tx + x);
    };
    auto haloOf = [&](int t, auto&& fn) { around(t, cfg.halo, fn); };
    int taken = 0;
    for (int cls = 1; cls <= 2; ++cls)
        for (int t = 0; t < T && taken < cfg.maxPromotePerTick; ++t) {
            if (nPend[t] != cls) continue;
            ++taken;
            const bool roofOnly = (whyV[t] & (WhyG1 | WhyG2 | WhyK1 | WhyK2 | WhyK3)) == WhyG1;   // (#6588)
            around(t, roofOnly ? cfg.margin : cfg.halo, [&](int n) { if (tierV[n] == (uint8_t)Tier::D2) prom[n] = 1; });
        }
    for (int t = 0; t < T; ++t)
        if (prom[t]) { d.promote.push_back(t); nPend[t] = 0; }

    // ---- demote: the steady window ----
    nSteady.assign(T, 0);
    nBase = baseSpeedV;
    const int W = cfg.windowTicks;
    for (int t = 0; t < T; ++t) {
        if (tierV[t] != (uint8_t)Tier::D3) continue;
        bool ok = calm[t] != 0;
        haloOf(t, [&](int n) { if (hot[n] || nLastEvent[n] == tick) ok = false; }); // so W steady ticks hold neither
        if (!ok) { nSteady[t] = 0; continue; }
        if (steadyV[t] == 0 || std::abs(spd[t] - baseSpeedV[t]) >= cfg.demoteDuMmS) { nSteady[t] = 1; nBase[t] = spd[t]; }
        else nSteady[t] = steadyV[t] + 1;
        if (nSteady[t] >= W && ageV[t] + 1 >= W) d.demote.push_back(t);
    }
    return d;
}

void TierMask::commit(int64_t tick, const TierDecision& d) {
    const int T = tx * ty;
    if ((int)nSteady.size() != T) { nSteady = steadyV; nK1 = k1V; nFall = fallV; nPend = pendV; nBase = baseSpeedV; nLastEvent = lastEventV; }
    for (int t = 0; t < T; ++t) {
        ageV[t] = std::min(ageV[t] + 1, INT32_MAX - 1);
        steadyV[t] = nSteady[t]; k1V[t] = nK1[t]; fallV[t] = nFall[t]; pendV[t] = nPend[t]; baseSpeedV[t] = nBase[t];
        lastEventV[t] = nLastEvent[t];
    }
    auto change = [&](int t, Tier w) {
        if (tierV[t] == (uint8_t)w) return;
        tierV[t] = (uint8_t)w;
        ageV[t] = 0; steadyV[t] = 0; baseSpeedV[t] = 0; pendV[t] = 0;
        ++changesV[t];
        lastChangeV[t] = tick;
    };
    for (int t : d.promote) { if (tierV[t] != (uint8_t)Tier::D3) ++nProm; change(t, Tier::D3); }
    for (int t : d.demote) { if (tierV[t] == (uint8_t)Tier::D3) ++nDem; change(t, Tier::D2); }
    events.erase(std::remove_if(events.begin(), events.end(), [](const Event& e) { return e.receipt == INT64_MIN; }),
                 events.end());
    nSteady.clear();
}

void TierMask::promoteNow(int64_t tick, int t) {
    if (tierV[t] == (uint8_t)Tier::D3) return;
    tierV[t] = (uint8_t)Tier::D3;
    ageV[t] = 0; steadyV[t] = 0; baseSpeedV[t] = 0; pendV[t] = 0;
    ++changesV[t];
    lastChangeV[t] = tick;
    ++nProm;
}

void TierMask::demoteNow(int64_t tick, int t) {
    if (tierV[t] != (uint8_t)Tier::D3) return;
    tierV[t] = (uint8_t)Tier::D2;
    ageV[t] = 0; steadyV[t] = 0; baseSpeedV[t] = 0; pendV[t] = 0;
    ++changesV[t];
    lastChangeV[t] = tick;
    ++nDem;
}

bool TierMask::absorb(const TierMask& o, int dtx, int dty) {
    if (o.cfg.tileSize != cfg.tileSize || dtx < 0 || dty < 0 || dtx + o.tx > tx || dty + o.ty > ty) return false;
    copyFrom(o, 0, 0, o.tx, o.ty, dtx, dty);
    return true;
}

void TierMask::markLive(std::vector<uint8_t>& live) const {
    const int S = cfg.tileSize;
    for (size_t t = 0; t < tierV.size(); ++t)
        if (tierV[t] != (uint8_t)Tier::D2 || pendV[t]) live[t] = 1;
    for (const Event& e : events)
        for (int b = std::max(0, e.j0 - e.radius) / S; b <= std::min(ny - 1, e.j1 + e.radius) / S; ++b)
            for (int a = std::max(0, e.i0 - e.radius) / S; a <= std::min(nx - 1, e.i1 + e.radius) / S; ++a) live[(size_t)b * tx + a] = 1;
}

bool TierMask::crop(const TierMask& o, int dtx, int dty) {
    if (o.cfg.tileSize != cfg.tileSize || dtx < 0 || dty < 0 || dtx + tx > o.tx || dty + ty > o.ty) return false;
    std::vector<uint8_t> live(o.tierV.size(), 0);
    o.markLive(live);
    for (int t = 0; t < o.tx * o.ty; ++t) {
        const int a = t % o.tx - dtx, b = t / o.tx - dty;
        if (live[(size_t)t] && (a < 0 || b < 0 || a >= tx || b >= ty)) return false;
    }
    copyFrom(o, dtx, dty, tx, ty, 0, 0);
    return true;
}

void TierMask::copyFrom(const TierMask& o, int sx, int sy, int w, int h, int dtx, int dty) {
    for (int b = 0; b < h; ++b)
        for (int a = 0; a < w; ++a) {
            const size_t s = (size_t)(b + sy) * o.tx + a + sx, d = (size_t)(b + dty) * tx + a + dtx;
            tierV[d] = o.tierV[s]; whyV[d] = o.whyV[s]; pendV[d] = o.pendV[s];
            ageV[d] = o.ageV[s]; steadyV[d] = o.steadyV[s]; k1V[d] = o.k1V[s]; fallV[d] = o.fallV[s]; baseSpeedV[d] = o.baseSpeedV[s];
            changesV[d] = o.changesV[s]; lastEventV[d] = o.lastEventV[s]; lastChangeV[d] = o.lastChangeV[s];
        }
    const int di = (dtx - sx) * cfg.tileSize, dj = (dty - sy) * cfg.tileSize;
    for (Event e : o.events) {
        e.i0 += di; e.i1 += di; e.j0 += dj; e.j1 += dj;
        events.push_back(e);
    }
    nProm += o.nProm;
    nDem += o.nDem;
    nScanned += o.nScanned;
    cOk = false;
    nSteady.clear();
}

uint64_t TierMask::hash() const {
    uint64_t x = 0xcbf29ce484222325ull;
    for (size_t t = 0; t < tierV.size(); ++t) {
        x = Mix(x, tierV[t] | (uint64_t)pendV[t] << 8);
        x = Mix(x, (uint64_t)(uint32_t)ageV[t] | (uint64_t)(uint32_t)steadyV[t] << 32);
        x = Mix(x, (uint64_t)(uint32_t)k1V[t] | (uint64_t)(uint32_t)baseSpeedV[t] << 32);
        x = Mix(x, (uint64_t)lastEventV[t]);
        if (cfg.fallTicks > 1) x = Mix(x, (uint64_t)(uint32_t)fallV[t]);
    }
    for (const Event& e : events) {
        x = Mix(x, (uint64_t)(uint32_t)e.i0 | (uint64_t)(uint32_t)e.j0 << 32);
        x = Mix(x, (uint64_t)(uint32_t)e.i1 | (uint64_t)(uint32_t)e.j1 << 32);
        x = Mix(x, (uint64_t)e.receipt ^ (uint64_t)e.apply << 1 ^ (uint64_t)e.radius << 3);
    }
    return x;
}

// ---------------- Terrain3 ----------------

int Terrain3::groundK(int i, int j) const {
    int k = 0;
    while (k < nz && solid(i, j, k)) ++k;
    return k;
}

int Terrain3::lidK(int i, int j) const {
    int k = groundK(i, j);
    while (k < nz && !solid(i, j, k)) ++k;
    return k;
}

int64_t Terrain3::setBedUm(int i, int j, int64_t bedUm) {
    const int64_t bed = std::min(SnapBedUm(std::max<int64_t>(0, bedUm), cellUm), nz * cellUm);
    const int kb = (int)(bed / cellUm), old = groundK(i, j);
    for (int k = 0; k < kb; ++k) set(i, j, k, true);
    for (int k = kb; k < old; ++k) set(i, j, k, false);
    if (bedTop.empty() && bed % cellUm != 0) bedTop.assign((size_t)nx * ny, 0);
    if (!bedTop.empty()) bedTop[(size_t)j * nx + i] = bed;
    return this->bedUm(i, j);
}

int32_t Terrain3::shareUm(int i, int j) const {
    if (bedTop.empty()) return 0;
    const int k = groundK(i, j);
    const int64_t s = bedTop[(size_t)j * nx + i] - k * cellUm;   // outside the ground's layer: set() moved the ground since
    return k < nz && s > 0 && s < cellUm ? (int32_t)s : 0;
}

// ---------------- RockColumns ----------------

RockColumns::RockColumns(const Terrain3& t) : nx(t.nx), ny(t.ny), nz(t.nz), cellUm(t.cellUm) {
    off.assign((size_t)nx * ny + 1, 0);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const size_t q = (size_t)j * nx + i;
            off[q] = (uint32_t)(runs.size() / 2);
            for (int k = 0; k < nz;) {
                if (!t.solid(i, j, k)) { ++k; continue; }
                const int k0 = k;
                while (k < nz && t.solid(i, j, k)) ++k;
                runs.push_back(k0);
                runs.push_back(k);
            }
        }
    off[(size_t)nx * ny] = (uint32_t)(runs.size() / 2);
    runs.shrink_to_fit();
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            if (const int32_t s = t.shareUm(i, j)) {
                if (share.empty()) share.assign((size_t)nx * ny, 0);
                share[(size_t)j * nx + i] = s;
            }
}

bool RockColumns::solid(int i, int j, int k) const {
    const uint32_t r0 = first(i, j), r1 = r0 + count(i, j);
    for (uint32_t r = r0; r < r1; ++r) {
        if (k < runs[2 * r]) return false;
        if (k < runs[2 * r + 1]) return true;
    }
    return false;
}

int RockColumns::groundK(int i, int j) const {
    // runs are maximal: the layer after a run from 0 is open
    return count(i, j) > 0 && runs[2 * first(i, j)] == 0 ? runs[2 * first(i, j) + 1] : 0;
}

int RockColumns::lidK(int i, int j) const {
    const int kb = groundK(i, j);
    const uint32_t r0 = first(i, j), r1 = r0 + count(i, j);
    for (uint32_t r = r0; r < r1; ++r)
        if (runs[2 * r] > kb) return runs[2 * r];
    return nz;
}

// ---------------- Hybrid ----------------

namespace {
Config GridCfg(Config c, const Terrain3& t) { c.nx = t.nx; c.ny = t.ny; return c; }
} // namespace

Hybrid::Hybrid(const Config& c2, const Config3& c3_, const Terrain3& terr_, const TierConfig& tc)
    : g(GridCfg(c2, terr_)), mask(terr_.nx, terr_.ny, tc), c3(c3_), terr(terr_) {
    c3.cellMm = c2.cellMm;
    if (!terr.share.empty() && terr.cellUm != (int64_t)c3.cellMm * 1000) {   // shares of another cell size: a caller's bug
        std::fprintf(stderr, "swe Hybrid: the terrain's cells are %lld um, the grid's %d mm\n", (long long)terr.cellUm, c3.cellMm);
        std::abort();
    }
    const size_t n = (size_t)terr.nx * terr.ny;
    kb2.assign(n, 0); kl2.assign(n, terr.nz); src2.assign(n, 0);
    reprobeT.assign((size_t)mask.tileCount(), 0);
    waterT.assign((size_t)mask.tileCount(), 1);
    for (int j = 0; j < terr.ny; ++j)
        for (int i = 0; i < terr.nx; ++i) {
            const size_t q = (size_t)j * terr.nx + i;
            kb2[q] = terr.groundK(i, j);
            kl2[q] = terr.lidK(i, j);
            g.setBedUm(i, j, (int32_t)std::min<int64_t>(bedOf(q), kBlockedBedUm));
            g.setLidUm(i, j, (int32_t)std::min<int64_t>(lidOf(q), kNoLidUm));
        }
    hashBeds();
}

void Hybrid::hashBeds() {
    bedHash = 0;
    if (terr.share.empty()) return;
    bedHash = 0xcbf29ce484222325ull;
    for (size_t q = 0; q < kb2.size(); ++q) bedHash = Mix(bedHash, (uint64_t)bedOf(q));
}

Hybrid::~Hybrid() { boxes.clear(); }

void Hybrid::setJobs(JobSystem* js) {
    jobs = js;
    g.setJobs(js);
    mask.setJobs(js);
    for (Box& b : boxes) b.c->setJobs(js);
}

int Hybrid::boxAt(int i, int j) const {
    for (size_t b = 0; b < boxes.size(); ++b)
        if (boxes[b].r.in(i, j)) return (int)b;
    return -1;
}

void Hybrid::setDepthUm(int i, int j, int32_t depthUm) {
    if (boxAt(i, j) < 0) g.setDepthUm(i, j, depthUm);
    if (i >= 0 && j >= 0 && i < g.nx() && j < g.ny()) waterT[(size_t)mask.tileOf(i, j)] = 1;
}

int64_t Hybrid::openRoomUm(int i, int j) const {
    const int64_t cell = (int64_t)c3.cellMm * 1000;
    const size_t q = (size_t)j * g.nx() + i;
    int64_t open = std::max<int64_t>(0, terr.nz * cell - bedOf(q));
    const uint32_t r0 = terr.first(i, j), r1 = r0 + terr.count(i, j);
    for (uint32_t r = r0; r < r1; ++r)
        if (terr.runs[2 * r] >= kb2[q]) open -= (terr.runs[2 * r + 1] - terr.runs[2 * r]) * cell;
    return open;
}

void Hybrid::setStackedUm(int i, int j, int32_t depthUm) {
    setDepthUm(i, j, depthUm);
    if (i < 0 || j < 0 || i >= g.nx() || j >= g.ny() || boxAt(i, j) >= 0) return;
    const size_t q = (size_t)j * g.nx() + i;
    if (kl2[q] < terr.nz && depthUm > g.volumeAtUm(i, j, kl2[q] * ((int64_t)c3.cellMm * 1000))) stacked.insert(q);
    else stacked.erase(q);
}

void Hybrid::takeWaterTiles(std::vector<uint8_t>& out) {
    out.assign(waterT.begin(), waterT.end());
    std::fill(waterT.begin(), waterT.end(), 0);
}

void Hybrid::setSourceMm3s(int i, int j, int64_t rateMm3s) {
    bool found = false;
    for (Src& q : srcs)
        if (q.i == i && q.j == j) { q.rate = rateMm3s; found = true; }
    if (!found) srcs.push_back(Src{ i, j, rateMm3s });
    if (i >= 0 && j >= 0 && i < terr.nx && j < terr.ny) {
        const size_t q = (size_t)j * terr.nx + i;
        if (src2[q] != (rateMm3s > 0)) {
            // (#4903) the flag is part of the column's dry probe: a tile without a block keeps the probes it had
            const int t = mask.tileOf(i, j);
            probes.bind(dryTables());
            probes.materialize(t);
            src2[q] = rateMm3s > 0;   // one entry per column
            probes.recount(t);
        }
        reprobeT[mask.tileOf(i, j)] = 1;                 // (#4901) its probe's source flag
    }
    applySources();
    srcs.erase(std::remove_if(srcs.begin(), srcs.end(), [](const Src& q) { return q.rate == 0; }), srcs.end());
}

void Hybrid::applySources() {
    for (const Src& q : srcs) {
        if (!onGrid(q)) continue;                        // (#6402) kept in srcs (a restore refuses it), written nowhere
        const int b = boxAt(q.i, q.j);
        if (b >= 0) {
            g.setSourceMm3s(q.i, q.j, 0);
            const int kb = kb2[(size_t)q.j * terr.nx + q.i];   // in a box: on the grid
            if (kb < terr.nz) boxes[b].c->setSourceMm3s(q.i - boxes[b].r.x0, q.j - boxes[b].r.y0, kb, q.rate);
        } else {
            g.setSourceMm3s(q.i, q.j, q.rate);
        }
    }
}

int64_t Hybrid::receiveDrop(int i0, int j0, int i1, int j1, int32_t depthUm) {
    int64_t apply = mask.receiveEvent(tickN, i0, j0, i1, j1, 0);
    // the water on the grid's columns only (tick skips others; #6368: a restore takes no others)
    const Drop d{ std::max(0, std::min(i0, i1)), std::max(0, std::min(j0, j1)), std::min(g.nx() - 1, std::max(i0, i1)),
                  std::min(g.ny() - 1, std::max(j0, j1)), depthUm, apply };
    if (d.i0 <= d.i1 && d.j0 <= d.j1) drops.push_back(d);
    return apply;
}

int64_t Hybrid::takeUm(int i, int j, int64_t um) {
    if (i < 0 || j < 0 || i >= g.nx() || j >= g.ny() || um <= 0) return 0;
    int64_t taken = 0;
    const int b = boxAt(i, j);
    if (b < 0) {
        const int32_t d = g.depthUm(i, j);
        taken = std::min<int64_t>(um, d);
        if (taken > 0) g.setDepthUm(i, j, (int32_t)(d - taken));
    } else {
        Cells& c = *boxes[b].c;
        const int ci = i - boxes[b].r.x0, cj = j - boxes[b].r.y0;
        for (int k = c.nz() - 1; k >= (cellar((size_t)j * g.nx() + i) ? kb2[(size_t)j * g.nx() + i] : 0) && taken < um; --k)
            if (c.fillUm(ci, cj, k) > 0) taken -= c.editFillUm(ci, cj, k, taken - um);
    }
    if (taken > 0) waterT[(size_t)mask.tileOf(i, j)] = 1;
    if (taken > 0 && b >= 0) boxes[b].ref.clear();       // a pump at work: not steady
    return taken;
}

int64_t Hybrid::pourUm(int i, int j, int64_t um) {
    if (i < 0 || j < 0 || i >= g.nx() || j >= g.ny() || um <= 0) return 0;
    const size_t q = (size_t)j * g.nx() + i;
    const int kb = kb2[q], kl = std::min(kl2[q], terr.nz);    // the open run the 2D column stands for
    if (kb >= kl) return 0;
    int64_t put = 0;
    const int b = boxAt(i, j);
    if (b < 0) {
        const int64_t d = g.depthUm(i, j), room = std::min<int64_t>(g.volumeAtUm(i, j, kl * ((int64_t)c3.cellMm * 1000)), INT32_MAX) - d;
        put = std::max<int64_t>(0, std::min(um, room));
        if (put > 0) g.setDepthUm(i, j, (int32_t)(d + put));
    } else {
        Cells& c = *boxes[b].c;
        const int ci = i - boxes[b].r.x0, cj = j - boxes[b].r.y0;
        // the highest water on a cell at least half full: spray over a gap and thin falling sheets are passed by, and
        // resting water always is on one (a suction limit is at most half a cell). From the fills alone, not Cells::supported,
        // which is not state: a copied box has none before its first substep
        int k = kl - 1;
        while (k > kb && !(c.fillUm(ci, cj, k) > 0 && c.fillUm(ci, cj, k - 1) >= c.openUm(ci, cj, k - 1) / 2)) --k;
        for (; k < kl && put < um; ++k) {
            const int64_t room = c.openUm(ci, cj, k) - c.fillUm(ci, cj, k);
            if (room > 0) put += c.editFillUm(ci, cj, k, std::min(um - put, room));
        }
    }
    if (put > 0) waterT[(size_t)mask.tileOf(i, j)] = 1;
    if (put > 0 && b >= 0) boxes[b].ref.clear();
    return put;
}

ColumnProbe Hybrid::probe(int i, int j) const {
    ColumnProbe p;
    const int64_t cap = (int64_t)c3.cellMm * 1000;
    const size_t q = (size_t)j * g.nx() + i;
    const int kb = kb2[q];
    p.bedUm = bedOf(q);
    p.lidUm = lidOf(q);
    p.source = src2[q] != 0;
    const int b = boxAt(i, j);
    if (b < 0) {
        p.depthUm = g.surfaceUm(i, j) - g.bedUm(i, j);       // (#6092) of a cut column its true depth, not its volume
        p.uMmS = g.velXMmS(i, j);
        p.vMmS = g.velYMmS(i, j);
        return p;
    }
    const Cells& cc = *boxes[b].c;
    const int ci = i - boxes[b].r.x0, cj = j - boxes[b].r.y0, nz = cc.topK(cj);   // no water above
    const int64_t wet = mask.config().wetUm;
    const int64_t tens = cap * std::max(0, std::min(999, cc.config().tensionPermille)) / 1000;
    int64_t depth = 0, sumF = 0, px = 0, py = 0, vz = 0;
    bool runOpen = true, hidden = false, air = false;
    for (int k = 0; k < nz; ++k) {
        if (cc.solid(ci, cj, k)) { if (k >= kb) runOpen = false; continue; }
        const int64_t f = cc.fillUm(ci, cj, k);
        if (f <= 0) { if (k >= kb) runOpen = false; continue; }
        sumF += f;
        px += cc.momentum(ci, cj, k, 0);
        py += cc.momentum(ci, cj, k, 1);
        if (f >= wet) {
            vz = std::max<int64_t>(vz, Abs64(cc.velE9(ci, cj, k, 2)) / 1000000);
            if (!cc.supported(ci, cj, k)) air = true;
        }
        if (k < kb) { hidden = hidden || !cellar(q); continue; } // (#6427) a cellar's water keeps no box open
        // (#4176 G seam) the run is every water cell from the bed up to the first empty cell or rock, an underfilled
        // cell included: the depth is the run's volume per footprint (min(f, cap) per cell), as the 2D depth the
        // column gets on demote. Pass n stopped at the first cell under `full` (cap less the suction limit): one cell
        // a few mm underfilled hid the water above it from K1 and the demote tests (unit test
        // SweHybrid.ProbeAndDemoteUseTheColumnVolume).
        // (#5334) a cell with a solid share holds less, and its suction limit is at most half of that (swe3d.h)
        const int64_t holds = cc.openUm(ci, cj, k), full = holds - (holds < cap ? std::min(tens, holds / 2) : tens);
        if (runOpen) depth += std::min<int64_t>(f, holds);
        else if (f >= wet) hidden = true;            // water above a gap or a rock: not one run from the bed
        if (f < full && (k + 1 >= nz || cc.solid(ci, cj, k + 1) || cc.fillUm(ci, cj, k + 1) <= 0)) runOpen = false;
    }
    p.depthUm = depth;
    p.uMmS = sumF > 0 ? (int32_t)(px / sumF / 1000000) : 0;
    p.vMmS = sumF > 0 ? (int32_t)(py / sumF / 1000000) : 0;
    p.vzMaxMmS = (int32_t)std::min<int64_t>(vz, INT32_MAX);
    p.airborne = air;
    p.hidden = hidden;
    return p;
}

// The region's rectangles in tiles (inclusive) from the D3 tiles: the held rectangles and the 8-connected components'
// bounding rectangles, merged while two overlap or touch (a gap under one tile, diagonals included), in (y0, x0) order. Tile index order
// throughout: deterministic.
std::vector<Hybrid::Rect> Hybrid::regionRects(const std::vector<uint8_t>& is3, std::vector<Rect> held) const {
    const int TX = mask.tilesX(), TY = mask.tilesY();
    std::vector<Rect> r = std::move(held);
    std::vector<uint8_t> seen(is3.size(), 0);
    std::vector<int> stack;
    for (int t0 = 0; t0 < TX * TY; ++t0) {
        if (!is3[t0] || seen[t0]) continue;
        Rect q{ t0 % TX, t0 / TX, t0 % TX, t0 / TX };
        seen[t0] = 1;
        stack.assign(1, t0);
        while (!stack.empty()) {
            const int t = stack.back();
            stack.pop_back();
            const int a = t % TX, b = t / TX;
            q.x0 = std::min(q.x0, a); q.x1 = std::max(q.x1, a); q.y0 = std::min(q.y0, b); q.y1 = std::max(q.y1, b);
            for (int dj = -1; dj <= 1; ++dj)
                for (int di = -1; di <= 1; ++di) {
                    const int na = a + di, nb = b + dj;
                    if (na < 0 || nb < 0 || na >= TX || nb >= TY) continue;
                    const int u = nb * TX + na;
                    if (is3[u] && !seen[u]) { seen[u] = 1; stack.push_back(u); }
                }
        }
        r.push_back(q);
    }
    for (bool merged = true; merged;) {
        merged = false;
        for (size_t a = 0; a < r.size() && !merged; ++a)
            for (size_t b = a + 1; b < r.size() && !merged; ++b) {
                const Rect &p = r[a], &q = r[b];
                if (p.x0 <= q.x1 + 1 && q.x0 <= p.x1 + 1 && p.y0 <= q.y1 + 1 && q.y0 <= p.y1 + 1) {
                    r[a] = Rect{ std::min(p.x0, q.x0), std::min(p.y0, q.y0), std::max(p.x1, q.x1), std::max(p.y1, q.y1) };
                    r.erase(r.begin() + (long)b);
                    merged = true;
                }
            }
    }
    std::sort(r.begin(), r.end(), [](const Rect& p, const Rect& q) { return p.y0 != q.y0 ? p.y0 < q.y0 : p.x0 < q.x0; });
    return r;
}

int64_t Hybrid::columnWaterUm(int i, int j) const {
    const int b = boxAt(i, j);
    if (b < 0) return g.depthUm(i, j);
    const Cells& c = *boxes[b].c;
    const int ci = i - boxes[b].r.x0, cj = j - boxes[b].r.y0;
    int64_t sum = 0;
    for (int k = cellar((size_t)j * g.nx() + i) ? kb2[(size_t)j * g.nx() + i] : 0; k < c.nz(); ++k)
        if (!c.solid(ci, cj, k)) sum += std::max(0, c.fillUm(ci, cj, k));
    return sum;                                       // as rebuild's step 1 moves it (the same walk)
}

int64_t Hybrid::cellarUm(int i, int j) const {
    const size_t q = (size_t)j * g.nx() + i;
    const Cellar* m = cellar(q);
    if (!m) return 0;
    const int b = boxAt(i, j);
    if (b < 0) return m->heldUm;
    const Cells& c = *boxes[b].c;
    const int ci = i - boxes[b].r.x0, cj = j - boxes[b].r.y0;
    int64_t sum = 0;
    for (int k = 0; k < kb2[q]; ++k)
        if (!c.solid(ci, cj, k)) sum += std::max(0, c.fillUm(ci, cj, k));
    return sum;
}

int64_t Hybrid::cellarRoomUm(int i, int j) const {
    if (!cellared(i, j)) return 0;
    const int64_t all = (int64_t)(terr.lidK(i, j) - terr.groundK(i, j)) * c3.cellMm * 1000 - terr.column(i, j).share;
    return std::max<int64_t>(0, all - cellarUm(i, j));
}

int64_t Hybrid::pourCellarUm(int i, int j, int64_t um) {
    const int64_t put = std::max<int64_t>(0, std::min(um, cellarRoomUm(i, j)));
    if (put == 0) return 0;
    const size_t q = (size_t)j * g.nx() + i;
    const int b = boxAt(i, j);
    if (b < 0) {
        cellars[q].heldUm += put;
        heldEditUm += put;
    } else {
        Cells& c = *boxes[b].c;
        int64_t left = put;
        for (int k = terr.groundK(i, j); k < terr.lidK(i, j) && left > 0; ++k) {
            const int64_t room = c.openUm(i - boxes[b].r.x0, j - boxes[b].r.y0, k) - c.fillUm(i - boxes[b].r.x0, j - boxes[b].r.y0, k);
            if (room > 0) left -= c.editFillUm(i - boxes[b].r.x0, j - boxes[b].r.y0, k, std::min(left, room));
        }
        boxes[b].ref.clear();
        waterT[(size_t)mask.tileOf(i, j)] = 1;
        return put - left;
    }
    waterT[(size_t)mask.tileOf(i, j)] = 1;
    return put;
}

int64_t Hybrid::takeCellarUm(int i, int j, int64_t um) {
    const int64_t got = std::max<int64_t>(0, std::min(um, cellarUm(i, j)));
    if (got == 0) return 0;
    const size_t q = (size_t)j * g.nx() + i;
    waterT[(size_t)mask.tileOf(i, j)] = 1;
    const int b = boxAt(i, j);
    if (b < 0) {
        cellars[q].heldUm -= got;
        heldEditUm -= got;
        return got;
    }
    Cells& c = *boxes[b].c;
    const int ci = i - boxes[b].r.x0, cj = j - boxes[b].r.y0;
    int64_t taken = 0;
    for (int k = kb2[q] - 1; k >= 0 && taken < got; --k)
        if (c.fillUm(ci, cj, k) > 0) taken -= c.editFillUm(ci, cj, k, taken - got);
    boxes[b].ref.clear();
    return taken;
}

void Hybrid::cellarRock(size_t q, const RockRuns& r, int kTop) {
    const int i = (int)(q % g.nx()), j = (int)(q / g.nx()), t = mask.tileOf(i, j), b = boxAt(i, j);
    probes.bind(dryTables());
    probes.materialize(t);
    terr.replace({ { q, r } });
    kb2[q] = kTop;
    int lid = kTop;
    while (lid < terr.nz && !terr.solid(i, j, lid)) ++lid;
    kl2[q] = lid;
    if (b < 0) g.setBedUm(i, j, (int32_t)std::min<int64_t>(bedOf(q), kBlockedBedUm));
    g.setLidUm(i, j, (int32_t)std::min<int64_t>(lidOf(q), kNoLidUm));
    int64_t out = 0;
    if (b >= 0) {
        Box& box = boxes[(size_t)b];
        bool edge = false;
        out = setBoxColumn(box, i, j, r, edge);
        // (#6584) water where the rock now is stood on a roof that stayed rounded up: it goes on top of it, each layer filled
        // to what it holds; the last open one (under a lid, or the top) takes what is left
        const int ci = i - box.r.x0, cj = j - box.r.y0;
        const Cells& c = *box.c;
        for (int k = kTop; k < c.nz() && !c.solid(ci, cj, k) && out > 0; ++k) {
            const bool last = k + 1 >= c.nz() || c.solid(ci, cj, k + 1);
            const int64_t room = last ? out : std::max<int64_t>(0, c.openUm(ci, cj, k) - c.fillUm(ci, cj, k));
            out -= box.c->editFillUm(ci, cj, k, std::min(out, room));
        }
        if (edge) {
            box.c->remakePorts([&] {
                box.s = std::make_unique<Coupled>(g, *box.c, box.r.x0, box.r.y0);
                box.s->autoPorts(true, false);
                box.s->setJobs(jobs);
            });
            applySources();
        }
    }
    spare.erase(std::remove_if(spare.begin(), spare.end(), [&](const Box& s) { return s.r.in(i, j); }), spare.end());
    hashBeds();
    probes.bind(dryTables());
    probes.recount(t);
    reprobeT[(size_t)t] = 1;
    waterT[(size_t)t] = 1;
    if (out > 0) rockLostUm += out - pourAroundUm(i, j, out); // no open layer over the rock: to the columns round it
}

bool Hybrid::canCellar(int i, int j, const RockRuns& rock) const {
    if (cellared(i, j)) return true;
    const size_t roof = rock.groundK() > 0 ? 2 : 0;
    if (roof >= rock.runs.size()) return false;
    const int64_t cell = (int64_t)c3.cellMm * 1000, floor = roof ? rock.runs[roof - 1] * cell : 0;
    return bedOf((size_t)j * g.nx() + i) >= floor - cell / 4 || columnWaterUm(i, j) == 0;
}

void Hybrid::setCellar(int i, int j, const RockRuns& rock) {
    const size_t q = (size_t)j * g.nx() + i;
    const size_t roof = rock.groundK() > 0 ? 2 : 0;
    if (cellar(q) || !canCellar(i, j, rock)) return;
    const int64_t cell = (int64_t)c3.cellMm * 1000, was = bedOf(q);
    const bool onFloor = was < rock.runs[roof] * cell; // the column is the cellar itself
    Cellar m;
    m.bedUm = onFloor ? rock.runs[roof + 1] * cell : was;
    if (onFloor && boxAt(i, j) < 0) {
        m.heldUm = g.depthUm(i, j);
        g.exchangeSeamUm(i, j, -m.heldUm);
    }
    cellars[q] = m;
    // (#6568) the roof was rounded to a whole layer: where it went up, it ends at the layer below, and the rest is its share.
    // (#6584) a roof of one layer moves down a layer for that, where the cellar keeps one; else it stays rounded up
    RockRuns r = rock;
    const int k = (int)(m.bedUm / cell), floorK = roof ? r.runs[roof - 1] : 0;
    if (k < r.runs[roof + 1]) {
        if (k > r.runs[roof]) r.runs[roof + 1] = k;
        else if (k - 1 > floorK) { r.runs[roof] = k - 1; r.runs[roof + 1] = k; }
    } else if (k > r.runs[roof + 1]) {
        // (#6551) a bed raised over the roof run leaves rock between the roof and the bed, so the roof run reaches the bed
        r.runs[roof + 1] = k;
        while (roof + 3 < (int)r.runs.size() && r.runs[roof + 2] <= k) {
            r.runs[roof + 1] = std::max(r.runs[roof + 1], r.runs[roof + 3]);
            r.runs.erase(r.runs.begin() + roof + 2, r.runs.begin() + roof + 4);
        }
    }
    cellarRock(q, r, r.runs[roof + 1]);
}

int64_t Hybrid::takeCellar(int i, int j) {
    const size_t q = (size_t)j * g.nx() + i;
    const auto it = cellars.find(q);
    if (it == cellars.end()) return 0;
    int64_t um = it->second.heldUm;
    heldEditUm -= um;
    if (const int b = boxAt(i, j); b >= 0) {
        Cells& c = *boxes[b].c;
        for (int k = 0; k < kb2[q]; ++k)
            um -= c.editFillUm(i - boxes[b].r.x0, j - boxes[b].r.y0, k, -(int64_t)c.fillUm(i - boxes[b].r.x0, j - boxes[b].r.y0, k));
        boxes[b].ref.clear();
    }
    std::vector<SolidSpan> solid = terr.spans(i, j);
    // (#6561) the bed comes back as it was: the cellar's roof is stored in whole layers, its top over that bed. Left, a later
    // edit read the higher bed as a raised floor and filled the cavity with rock
    for (SolidSpan& s : solid)
        if (s.z0Um < it->second.bedUm) s.z1Um = std::min(s.z1Um, it->second.bedUm);
    solid.push_back({ 0, it->second.bedUm });
    const RockRuns buried = RunsOf(std::move(solid), terr.nz, (int64_t)c3.cellMm * 1000);
    cellars.erase(it);
    foldHeld();
    cellarRock(q, buried, buried.groundK());
    return um;
}

bool Hybrid::openCellarBoxes(const std::vector<std::array<int, 2>>& cols) {
    std::vector<int> tiles;
    for (const auto& c : cols) tiles.push_back(mask.tileOf(c[0], c[1]));
    std::sort(tiles.begin(), tiles.end());
    tiles.erase(std::unique(tiles.begin(), tiles.end()), tiles.end());
    openBoxes(tiles, tiles);
    for (const auto& c : cols)
        if (boxAt(c[0], c[1]) < 0) return false;
    return true;
}

int64_t Hybrid::columnWaterAboveUm(int i, int j, int64_t zUm) const {
    auto above = [&](int64_t floor, int64_t d) { return std::max<int64_t>(0, std::min(d, floor + d - zUm)); };
    const int b = boxAt(i, j);
    if (b < 0) return std::max<int64_t>(0, g.depthUm(i, j) - std::max<int64_t>(0, g.volumeAtUm(i, j, zUm)));
    const Cells& c = *boxes[b].c;
    const int ci = i - boxes[b].r.x0, cj = j - boxes[b].r.y0;
    int64_t sum = 0;
    for (int k = cellar((size_t)j * g.nx() + i) ? kb2[(size_t)j * g.nx() + i] : 0; k < c.nz(); ++k) // (#6427) as columnWaterUm
        if (!c.solid(ci, cj, k)) sum += above(c.cellFloorUm(ci, cj, k), std::max(0, c.fillUm(ci, cj, k)));
    return sum;
}

int64_t Hybrid::shrinkStepUm(const Box& b, const std::vector<Rect>& tr, const ProbeStore& P) const {
    const int nx = g.nx(), ny = g.ny(), S = mask.config().tileSize;
    const int64_t wet = mask.config().wetUm;
    auto inTr = [&](int i, int j) {
        for (const Rect& q : tr)
            if (i / S >= q.x0 && i / S <= q.x1 && j / S >= q.y0 && j / S <= q.y1) return true;
        return false;
    };
    // a column's level after this rebuild, or -1 where it does not count (dry, a source, at its lid: a head)
    auto level = [&](int i, int j) -> int64_t {
        const ColumnProbe p = P.at(i, j);
        if (p.source) return -1;
        int64_t s;
        if (boxAt(i, j) >= 0 && !inTr(i, j)) {            // leaving: its 2D column gets all its water
            const int64_t w = columnWaterUm(i, j);
            if (w < wet) return -1;
            s = bedOf((size_t)j * nx + i) + w;
        } else {                                          // 2D, or staying in a box: the probe's volume level
            if (p.depthUm < wet) return -1;
            s = p.surfUm();
        }
        return s >= p.lidUm ? -1 : s;
    };
    int64_t worst = 0;
    for (int j = b.r.y0; j < b.r.y1; ++j)
        for (int i = b.r.x0; i < b.r.x1; ++i) {
            if (inTr(i, j)) continue;
            const int64_t a = level(i, j);
            if (a < 0) continue;
            const int di[4] = { -1, 1, 0, 0 }, dj[4] = { 0, 0, -1, 1 };
            for (int n = 0; n < 4; ++n) {
                const int i2 = i + di[n], j2 = j + dj[n];
                if (i2 < 0 || j2 < 0 || i2 >= nx || j2 >= ny) continue;
                const int64_t o = level(i2, j2);
                if (o >= 0) worst = std::max(worst, Abs64(a - o));
            }
        }
    return worst;
}

void Hybrid::watchSteady(Box& b) {
    // airborne water alone does not count: a thin stream crossing a layer of cells lies on a cell that is not full, for good,
    // and is still one run from the bed, as 2D holds it. A fall is G2, water over a gap needs3D
    const int S = mask.config().tileSize, TX = mask.tilesX(), w = b.r.x1 - b.r.x0, h = b.r.y1 - b.r.y0;
    for (int y = b.r.y0 / S; y <= (b.r.y1 - 1) / S; ++y)
        for (int x = b.r.x0 / S; x <= (b.r.x1 - 1) / S; ++x)
            if ((mask.why(y * TX + x) & ~WhyAir) || mask.needs3D(y * TX + x)) { b.ref.clear(); return; }
    const int64_t tol = mask.config().steadyUm;
    bool moved = b.ref.empty();
    for (int j = 0; j < h && !moved; ++j)
        for (int i = 0; i < w && !moved; ++i) {
            const int x0 = b.r.x0 + i, y0 = b.r.y0 + j;
            if (i % S == 0 && !chgT[(size_t)mask.tileOf(x0, y0)]) { i += S - 1; continue; }   // boxes are whole tiles
            moved = Abs64(probes.at(x0, y0).depthUm - b.ref[(size_t)j * w + i]) > tol;
        }
    if (!moved) return;
    b.ref.resize((size_t)w * h);
    for (int j = 0; j < h; ++j)
        for (int i = 0; i < w; ++i)
            b.ref[(size_t)j * w + i] = (int32_t)std::min<int64_t>(probes.at(b.r.x0 + i, b.r.y0 + j).depthUm, INT32_MAX);
    b.stillAt = tickN;
}

int64_t Hybrid::regionCells(const std::vector<Rect>& tr) const {
    const int S = mask.config().tileSize;
    const int64_t cell = (int64_t)c3.cellMm * 1000;
    int64_t n = 0;
    std::vector<int> top, lo;
    for (const Rect& q : tr) {
        const Rect r{ q.x0 * S, q.y0 * S, std::min(g.nx(), (q.x1 + 1) * S), std::min(g.ny(), (q.y1 + 1) * S) };
        const Box* same = nullptr;
        for (const Box& b : boxes) if (b.r == r) same = &b;
        if (same) { n += same->c->activeCells(); continue; }
        // a box to be: per row what Cells::activeCells will say, from the columns' water (and what a box in it holds higher up)
        const int h = r.y1 - r.y0;
        top.assign((size_t)h, 0); lo.assign((size_t)h, terr.nz);
        for (int j = r.y0; j < r.y1; ++j)
            for (int i = r.x0; i < r.x1; ++i) {
                lo[j - r.y0] = std::min(lo[j - r.y0], kb2[(size_t)j * g.nx() + i]);
                const ColumnProbe p = probes.at(i, j);
                if (p.depthUm > 0) top[j - r.y0] = std::max(top[j - r.y0], (int)std::min<int64_t>(terr.nz, (p.surfUm() + cell - 1) / cell));
            }
        for (const Box& b : boxes)
            if (b.r.x0 >= r.x0 && b.r.x1 <= r.x1)
                for (int j = std::max(r.y0, b.r.y0); j < std::min(r.y1, b.r.y1); ++j) top[j - r.y0] = std::max(top[j - r.y0], b.c->topK(j - b.r.y0));
        for (int j = 0; j < h; ++j) {
            const int t = std::max({ top[j], j > 0 ? top[j - 1] : 0, j + 1 < h ? top[j + 1] : 0 });
            if (t > 0) n += (int64_t)std::max(0, std::min(terr.nz, t + 2) - lo[j]) * (r.x1 - r.x0);
        }
    }
    return n;
}

std::vector<Hybrid::Rect> Hybrid::settle(const std::vector<uint8_t>& is3In, const std::vector<uint8_t>& closing, std::vector<Rect>& held,
                                         int& refused, const std::vector<uint8_t>& loose) const {
    const int S = mask.config().tileSize, TX = mask.tilesX();
    std::vector<uint8_t> is3 = is3In, isHeld(boxes.size(), 0);
    held.clear();
    refused = 0;
    auto tiles = [&](const Rect& r) { return Rect{ r.x0 / S, r.y0 / S, (r.x1 - 1) / S, (r.y1 - 1) / S }; };
    for (size_t b = 0; b < boxes.size(); ++b) {
        const Rect q = tiles(boxes[b].r);
        if (closing[b]) {                                 // its own tiles go; one promoted this tick was never in it
            for (int y = q.y0; y <= q.y1; ++y)
                for (int x = q.x0; x <= q.x1; ++x) is3[y * TX + x] = 0;
        } else if (!loose.empty() && loose[b]) {          // (#6588) no hold: it is what is3 says
            isHeld[b] = 1;
        } else if (tickN - boxes[b].grownAt < mask.config().regionHoldTicks) {
            isHeld[b] = 1;                                // active within the hold: keeps its rectangle
            held.push_back(q);
        }
    }
    std::vector<Rect> tr = regionRects(is3, held);
    // (G seam) a box whose hold ran out shrinks only if the columns it gives back would stand within the seam-step gate of
    // their neighbours; else it keeps its rectangle this tick (held). Holding one box can only grow the region, so the
    // loop ends within boxCount rounds. Box order: deterministic.
    if (mask.config().shrinkStepUm <= 0) return tr;
    for (bool added = true; added;) {
        added = false;
        for (size_t b = 0; b < boxes.size(); ++b) {
            if (closing[b] || isHeld[b] || shrinkStepUm(boxes[b], tr, probes) <= mask.config().shrinkStepUm) continue;
            held.push_back(tiles(boxes[b].r));
            isHeld[b] = 1;
            added = true;
            ++refused;
        }
        if (added) tr = regionRects(is3, held);
    }
    return tr;
}

// (#6626) a dig box: any tile of it is edited (mask.edited, from saved state), so it closes last over the cap.
bool Hybrid::isDigBox(size_t b) const {
    const int S0 = mask.config().tileSize, TX = mask.tilesX();
    for (int y = boxes[b].r.y0 / S0; y <= (boxes[b].r.y1 - 1) / S0; ++y)
        for (int x = boxes[b].r.x0 / S0; x <= (boxes[b].r.x1 - 1) / S0; ++x)
            if (mask.edited(y * TX + x)) return true;
    return false;
}

// The region of is3 is over maxCells3, or joining tiles take it over 9/10 of that (the rest is for water that rises in open boxes): take the promoted tiles (D2 in the mask) out, then let their 8-connected groups in one
// by one, in tile order, each if the region then fits; boxes steady for capCloseTicks close for it, the longest-steady
// first, unless even all of them would not make room. refusedT: the tiles left out. Boxes over the cap by themselves (their
// water rose): steady non-dig, then the others non-dig, then steady dig, then the others dig; the longest-steady first,
// then the longest without a trigger, but none with water 2D cannot hold.
void Hybrid::capRegion(std::vector<uint8_t>& is3, std::vector<uint8_t>& closing, std::vector<uint8_t>& loose, std::vector<uint8_t>& refusedT,
                       std::vector<uint8_t>& keptT) const {
    const int TX = mask.tilesX(), TY = mask.tilesY();
    const int64_t cap = mask.config().maxCells3;
    std::vector<uint8_t> todo(is3.size(), 0);
    refusedT.assign(is3.size(), 0);
    keptT.assign(is3.size(), 0);
    loose.assign(boxes.size(), 0);
    for (size_t t = 0; t < is3.size(); ++t)
        if (is3[t] && mask.tier((int)t) == Tier::D2) { todo[t] = 1; is3[t] = 0; }
    // (#6626) a dig box: an edit opened a tile of it (mask.edited, from the saved lastEvent/lastChange: no new state).
    // A rebuild or a merge with a fall's box keeps it a dig box while any of its tiles is edited. Over the cap the
    // boxes close in four parts: steady non-dig, then non-steady non-dig that may go, then steady dig, then
    // non-steady dig that may go; within a part, stillAt, then grownAt.
    std::vector<uint8_t> digBox(boxes.size(), 0);
    for (size_t b = 0; b < boxes.size(); ++b) digBox[b] = isDigBox(b);
    std::vector<size_t> steady;                           // steady boxes, non-dig first, then dig, longest-steady first
    for (size_t b = 0; b < boxes.size(); ++b)
        if (!closing[b] && !boxes[b].ref.empty() && tickN - boxes[b].stillAt >= mask.config().capCloseTicks) steady.push_back(b);
    std::stable_sort(steady.begin(), steady.end(), [&](size_t a, size_t b) {
        if (digBox[a] != digBox[b]) return !digBox[a];
        return boxes[a].stillAt < boxes[b].stillAt; });
    std::vector<Rect> held;
    int dummy = 0;
    // true, and `closing` with the boxes it took, when the region of `with` fits; closes from `list` in order
    auto fits = [&](const std::vector<uint8_t>& with, int64_t limit, const std::vector<size_t>& list) {
        std::vector<uint8_t> c = closing;
        for (size_t s = 0;; ++s) {
            if (regionCells(settle(with, c, held, dummy, loose)) <= limit) { closing = c; return true; }
            while (s < list.size() && c[list[s]]) ++s;
            if (s >= list.size()) return false;
            c[list[s]] = 1;
        }
    };
    // one list in four parts; `steady` itself is kept, so the ones still open stay candidates below
    std::vector<uint8_t> isSteady(boxes.size(), 0);
    for (size_t b : steady) isSteady[b] = 1;
    std::vector<size_t> order;
    for (size_t b : steady) if (!digBox[b]) order.push_back(b);
    const int S = mask.config().tileSize;
    std::vector<size_t> rest[2];                          // [0] non-dig, [1] dig, grownAt order
    for (size_t b = 0; b < boxes.size(); ++b) {
        if (isSteady[b]) continue;
        const Rect& r = boxes[b].r;
        bool may = !closing[b];
        for (int y = r.y0 / S; y <= (r.y1 - 1) / S; ++y)
            for (int x = r.x0 / S; x <= (r.x1 - 1) / S; ++x) may = may && !mask.needs3D(y * TX + x);
        if (may) rest[digBox[b] ? 1 : 0].push_back(b);
    }
    for (int k = 0; k < 2; ++k)
        std::stable_sort(rest[k].begin(), rest[k].end(), [&](size_t a, size_t b) { return boxes[a].grownAt < boxes[b].grownAt; });
    for (size_t b : rest[0]) order.push_back(b);
    for (size_t b : steady) if (digBox[b]) order.push_back(b);
    for (size_t b : rest[1]) order.push_back(b);
    if (!fits(is3, cap, order))
        for (size_t b : order) closing[b] = 1;
    const int64_t join = cap - cap / 10;
    // (#6588) the events first, on the tiles of their own columns. mine: those tiles, also the ones already 3D
    std::vector<uint8_t> mine(is3.size(), 0);
    std::vector<size_t> falls;                            // boxes that may be dropped for an event: a fall's, no roof
    for (size_t b = 0; b < boxes.size() && !mask.lastEdits().empty(); ++b) {
        const Rect& r = boxes[b].r;
        bool fall = false, may = !closing[b];
        for (int y = r.y0 / S; y <= (r.y1 - 1) / S; ++y)
            for (int x = r.x0 / S; x <= (r.x1 - 1) / S; ++x) {
                fall = fall || (mask.why(y * TX + x) & WhyG2);
                may = may && !mask.needs3D(y * TX + x);
            }
        for (int j = r.y0; j < r.y1 && fall && may; ++j)
            for (int i = r.x0; i < r.x1 && may; ++i) may = !probes.at(i, j).hidden && probes.at(i, j).lidUm == INT64_MAX;
        if (fall && may) falls.push_back(b);
    }
    std::stable_sort(falls.begin(), falls.end(), [&](size_t a, size_t b) { return boxes[a].grownAt < boxes[b].grownAt; });
    // the 8-connected groups of todo's tiles that pass `in`, in tile order
    auto groups = [&](auto&& in, auto&& fn) {
        std::vector<int> group, stack;
        for (int t0 = 0; t0 < TX * TY; ++t0) {
            if (!todo[t0] || !in(t0)) continue;
            group.clear();
            stack.assign(1, t0);
            todo[t0] = 0;
            while (!stack.empty()) {
                const int t = stack.back();
                stack.pop_back();
                group.push_back(t);
                for (int b = std::max(0, t / TX - 1); b <= std::min(TY - 1, t / TX + 1); ++b)
                    for (int a = std::max(0, t % TX - 1); a <= std::min(TX - 1, t % TX + 1); ++a)
                        if (todo[b * TX + a] && in(b * TX + a)) { todo[b * TX + a] = 0; stack.push_back(b * TX + a); }
            }
            fn(group);
        }
    };
    // the tiles of the groups that hold a fall: only there, or with a fall's box standing, are the events served apart
    std::vector<uint8_t> byFall(is3.size(), falls.empty() ? 0 : 1);
    if (!mask.lastEdits().empty()) {
        const std::vector<uint8_t> was = todo;
        groups([](int) { return true; }, [&](const std::vector<int>& group) {
            bool fall = false;
            for (int t : group) fall = fall || (mask.why(t) & WhyG2);
            for (int t : group) byFall[t] = byFall[t] || fall;
        });
        todo = was;
    }
    for (const TierMask::Edit& e : mask.lastEdits()) {
        std::vector<int> own;
        bool asks = false, apart = false;
        for (int y = std::max(0, e.j0) / S; y <= std::min(g.ny() - 1, e.j1) / S; ++y)
            for (int x = std::max(0, e.i0) / S; x <= std::min(g.nx() - 1, e.i1) / S; ++x) {
                const int t = y * TX + x;
                if (!todo[t] && !is3[t]) continue;
                own.push_back(t);
                asks = asks || todo[t];
                apart = apart || byFall[t];
            }
        if (!apart) continue;                             // no fall in play: with its group, below
        std::vector<uint8_t> with = is3;
        for (int t : own) with[t] = 1;
        if (asks) {
            const std::vector<uint8_t> was = loose;
            std::vector<size_t> took;
            // the region with the boxes of `loose` cut down to the events' tiles, this tick's and earlier ones'
            auto without = [&] {
                std::vector<uint8_t> w = is3;
                for (size_t b : took) {
                    if (!loose[b]) continue;
                    const Rect& r = boxes[b].r;
                    for (int y = r.y0 / S; y <= (r.y1 - 1) / S; ++y)
                        for (int x = r.x0 / S; x <= (r.x1 - 1) / S; ++x) {
                            const int t = y * TX + x;
                            w[t] = mine[t] || (w[t] && mask.edited(t));
                        }
                }
                for (int t : own) w[t] = 1;
                return w;
            };
            bool ok = fits(with, join, steady);
            for (size_t b : falls) {
                if (ok) break;
                if (loose[b]) continue;
                loose[b] = 1;
                took.push_back(b);
                with = without();
                ok = fits(with, join, steady);
            }
            for (size_t b : took) {                       // a box whose room is not needed stays
                if (!ok) break;
                loose[b] = 0;
                std::vector<uint8_t> w = without();
                if (fits(w, join, steady)) with = std::move(w);
                else loose[b] = 1;
            }
            if (!ok) {
                loose = was;
                for (int t : own)
                    if (todo[t]) refusedT[t] = 1, todo[t] = 0;
                continue;
            }
        }
        is3 = std::move(with);
        for (int t : own) mine[t] = 1, todo[t] = 0;
    }
    auto whole = [&](const std::vector<int>& group) {
        std::vector<uint8_t> with = is3;
        for (int t : group) with[t] = 1;
        if (!fits(with, join, steady)) return false;
        is3 = std::move(with);
        return true;
    };
    // (#6588 need-first) the 8-connected set of need tiles of `group` containing `seed`, whole or not at all
    auto needComponent = [&](const std::vector<int>& group, int seed) {
        std::vector<int> comp, stack;
        std::vector<uint8_t> inGroup(is3.size(), 0);
        for (int t : group) inGroup[t] = 1;
        if (!inGroup[seed] || !mask.needs3D(seed)) return comp;
        stack.push_back(seed); inGroup[seed] = 0;
        while (!stack.empty()) {
            const int t = stack.back(); stack.pop_back();
            comp.push_back(t);
            for (int b = std::max(0, t / TX - 1); b <= std::min(TY - 1, t / TX + 1); ++b)
                for (int a = std::max(0, t % TX - 1); a <= std::min(TX - 1, t % TX + 1); ++a)
                    if (inGroup[b * TX + a] && mask.needs3D(b * TX + a)) { inGroup[b * TX + a] = 0; stack.push_back(b * TX + a); }
        }
        std::sort(comp.begin(), comp.end());
        return comp;
    };
    groups([&](int t) { return (mask.why(t) & WhyEvent) && byFall[t]; }, [&](const std::vector<int>& group) {
        if (!whole(group))
            for (int t : group) refusedT[t] = !is3[t];
    });
    groups([](int) { return true; }, [&](const std::vector<int>& group) {
        if (whole(group)) return;
        bool fall = false;
        for (int t : group) fall = fall || (mask.why(t) & WhyG2);
        if (!fall) {
            // (#6588 need-first) the need sets first, each whole or not at all, in tile order; then the rest of the group whole
            std::vector<uint8_t> seen(is3.size(), 0);
            for (int t : group) {
                if (!mask.needs3D(t) || seen[t]) continue;
                const std::vector<int> comp = needComponent(group, t);
                for (int u : comp) seen[u] = 1;
                whole(comp);
            }
            std::vector<int> rest;
            for (int t : group) if (!is3[t]) rest.push_back(t);
            if (!rest.empty()) whole(rest);
            for (int t : group) refusedT[t] = !is3[t];
            return;
        }
        // what has a trigger of its own, each with its halo: first what 2D cannot hold (a roof, airborne water: refused when
        // it does not fit), then what else is no fall, then the falls. No box of an edit closes to make their room
        std::vector<int> seeds;
        for (int t : group)
            if (mask.why(t) & (WhyG1 | WhyG2 | WhyK1 | WhyK2 | WhyK3 | WhyAir)) seeds.push_back(t);
        auto must = [&](int t) { return (mask.why(t) & (WhyG1 | WhyAir)) != 0; };
        std::sort(seeds.begin(), seeds.end(), [&](int a, int b) {
            if (must(a) != must(b)) return must(a);
            const bool fa = mask.why(a) & WhyG2, fb = mask.why(b) & WhyG2;
            if (fa != fb) return fb;
            if (mask.fallStrength(a) != mask.fallStrength(b)) return mask.fallStrength(a) > mask.fallStrength(b);
            return a < b;
        });
        std::vector<uint8_t> in(is3.size(), 0);
        for (int t : group) in[t] = 1;
        const std::vector<size_t> all = steady;
        steady.erase(std::remove_if(steady.begin(), steady.end(), [&](size_t b) {
            const Rect& r = boxes[b].r;
            for (int y = r.y0 / S; y <= (r.y1 - 1) / S; ++y)
                for (int x = r.x0 / S; x <= (r.x1 - 1) / S; ++x)
                    if (mine[y * TX + x] || mask.edited(y * TX + x)) return true;
            return false;
        }), steady.end());
        for (int s : seeds) {
            if (is3[s]) continue;
            std::vector<int> unit;
            // (#6588) as decide(): a roof alone takes no halo
            const int halo = (mask.why(s) & (WhyG1 | WhyG2 | WhyK1 | WhyK2 | WhyK3)) == WhyG1 ? mask.config().margin : mask.config().halo;
            bool back = false;                            // left 3D a short while ago (its box grew over the cap, or went)
            for (int b = std::max(0, s / TX - halo); b <= std::min(TY - 1, s / TX + halo); ++b)
                for (int a = std::max(0, s % TX - halo); a <= std::min(TX - 1, s % TX + halo); ++a)
                    if (in[b * TX + a]) {
                        unit.push_back(b * TX + a);
                        back = back || tickN - mask.lastChange(b * TX + a) < mask.config().regionHoldTicks;
                    }
            if (must(s)) {
                if (!whole(unit)) {                              // (#6588 need-first) same fallback: the need set without its halo
                    const std::vector<int> comp = needComponent(group, s); // empty for a must tile that is not needs3D: skip, so no steady box closes for nothing
                    if (!comp.empty()) whole(comp);
                    for (int t : unit) refusedT[t] = !is3[t];
                }
            } else if (!back) whole(unit);                // else it would open and close in turn
        }
        steady = all;
        for (int t : group) keptT[t] = !is3[t] && !refusedT[t];
    });
}

// (pass n; #4176: rows; #6092: parts) see swe_tier.h
std::vector<Hybrid::Rect> Hybrid::cutRegion(std::vector<uint8_t>& is3, std::vector<Rect>& held, const std::vector<uint8_t>& src) const {
    const int TX = mask.tilesX();
    // roofed places in row (or column) `at` of rectangle q: what a cut there would take 3D from
    auto roofs = [&](const Rect& q, int at, bool isRow) {
        int n = 0;
        for (int k = isRow ? q.x0 : q.y0; k <= (isRow ? q.x1 : q.y1); ++k) n += roofT[(size_t)(isRow ? at * TX + k : k * TX + at)];
        return n;
    };
    // of rectangle q only the roofed places stay; false: there was nothing else
    auto onlyRoofs = [&](const Rect& q) {
        bool other = false;
        std::vector<Rect> rest;
        for (const Rect& r : held) {
            if (r.x0 < q.x0 || r.x1 > q.x1 || r.y0 < q.y0 || r.y1 > q.y1) { rest.push_back(r); continue; }
            for (int b = r.y0; b <= r.y1; ++b)
                for (int a = r.x0; a <= r.x1; ++a) is3[(size_t)b * TX + a] = 1;
        }
        held = std::move(rest);
        for (int b = q.y0; b <= q.y1; ++b)
            for (int a = q.x0; a <= q.x1; ++a) {
                const size_t t = (size_t)b * TX + a;
                other = other || (is3[t] && !roofT[t]);
                is3[t] = is3[t] && roofT[t];
            }
        return other;
    };
    for (;;) {
        std::vector<Rect> tr = regionRects(is3, held);
        int sa = -1, sb = -1;
        bool row = false;
        Rect cr;
        for (const Rect& q : tr) {
            for (int b = q.y0; b <= q.y1 && sa < 0; ++b)
                for (int a = q.x0; a <= q.x1 && sa < 0; ++a)
                    if (src[b * TX + a]) { sa = a; sb = b; row = src[b * TX + a] == 2; cr = q; }
            if (sa >= 0) break;
        }
        if (sa < 0) return tr;
        if (src[sb * TX + sa] == 3) {
            const int inRow = roofs(cr, sb, true), inCol = roofs(cr, sa, false);
            row = inRow < inCol;
            if (inRow > 0 && inCol > 0 && onlyRoofs(cr)) continue;
        }
        std::vector<Rect> split;
        if (row) {
            for (int a = cr.x0; a <= cr.x1; ++a) is3[sb * TX + a] = 0;
            for (const Rect& q : held) {
                if (q.y0 > sb || q.y1 < sb || q.x0 > cr.x1 || q.x1 < cr.x0) { split.push_back(q); continue; }
                if (q.y0 < sb) split.push_back(Rect{ q.x0, q.y0, q.x1, sb - 1 });
                if (q.y1 > sb) split.push_back(Rect{ q.x0, sb + 1, q.x1, q.y1 });
            }
            held = std::move(split);
            continue;
        }
        for (int b = cr.y0; b <= cr.y1; ++b) is3[b * TX + sa] = 0;
        for (const Rect& q : held) {
            if (q.x0 > sa || q.x1 < sa || q.y0 > cr.y1 || q.y1 < cr.y0) { split.push_back(q); continue; }
            if (q.x0 < sa) split.push_back(Rect{ q.x0, q.y0, sa - 1, q.y1 });
            if (q.x1 > sa) split.push_back(Rect{ sa + 1, q.y0, q.x1, q.y1 });
        }
        held = std::move(split);
    }
}

void Hybrid::evaluate() {
    const int nx = g.nx(), ny = g.ny(), S = mask.config().tileSize, TX = mask.tilesX(), TY = mask.tilesY();
    ProbeStore& P = probes;
    P.bind(dryTables());
    // (#4901) a column's probe reads its bed, lid and source flag (constant but for setSourceMm3s, which marks the tile),
    // which box holds it (changes only in rebuild, which clears probesOk), its cells in a box (probed every tick), and
    // else the grid's depth and the discharge of its four faces: the west and south are its own block's, the east and
    // north the next column's (Grid::takeChangedBlocks marks a block on every write). A column in a box reads only its
    // row of cells (Cells::takeChangedRows marks a row on every write). So a tile is probed again when its source was set,
    // or (2D) a grid block over its columns or the next column and row changed, or (a box covers it) only the columns
    // whose box row changed; a probe kept is the one a new probe would give. The tiles are probed on the pool: each
    // writes only its own columns' probes, its chgT and its count.
    g.takeChangedBlocks(chgBlk);
    const int T = TX * TY;
    chgT.assign((size_t)T, 0);
    boxRows.resize(boxes.size());
    for (size_t b = 0; b < boxes.size(); ++b) boxes[b].c->takeChangedRows(boxRows[b]);
    probeList.clear();
    probeMode.assign((size_t)T, 0);
    probeN.assign((size_t)T, 0);
    if (!evalCache || !probesOk || !P.sized(nx, ny, S)) {
        if (!P.sized(nx, ny, S)) P.reset(nx, ny, S);   // every probe is set below: last tick's values never leak
        for (int t = 0; t < T; ++t) { probeList.push_back(t); probeMode[t] = 1; }
        std::fill(chgT.begin(), chgT.end(), 1);
        probesOk = true;
    } else {
        // the box whose rectangle holds the whole tile (rectangles are whole tiles); a tile a box covers in part
        // (none should) is probed in full
        tileBox.assign((size_t)T, -1);
        for (size_t b = 0; b < boxes.size(); ++b) {
            const Rect& r = boxes[b].r;
            for (int y = r.y0 / S; y <= (r.y1 - 1) / S; ++y)
                for (int x = r.x0 / S; x <= (r.x1 - 1) / S; ++x) {
                    const int x0 = x * S, y0 = y * S, x1 = std::min(nx, x0 + S), y1 = std::min(ny, y0 + S);
                    if (r.in(x0, y0) && r.in(x1 - 1, y1 - 1)) tileBox[y * TX + x] = (int)b;
                    else reprobeT[y * TX + x] = 1;
                }
        }
        const int HB = Grid::kHashBlock, HX = (nx + HB - 1) / HB;
        for (int t = 0; t < T; ++t) {
            const int x0 = (t % TX) * S, y0 = (t / TX) * S, x1 = std::min(nx, x0 + S), y1 = std::min(ny, y0 + S);
            uint8_t mode = reprobeT[t] ? 1 : 0;
            if (!mode && tileBox[t] >= 0) {
                const Box& b = boxes[tileBox[t]];
                for (int j = y0; j < y1 && !mode; ++j) mode = boxRows[tileBox[t]][j - b.r.y0] ? 2 : 0;
            } else if (!mode) {
                for (int by = y0 / HB; by <= std::min(y1, ny - 1) / HB && !mode; ++by)
                    for (int bx = x0 / HB; bx <= std::min(x1, nx - 1) / HB && !mode; ++bx)
                        mode = chgBlk[(size_t)by * HX + bx] ? 1 : 0;
            }
            if (mode) { probeMode[t] = mode; probeList.push_back(t); }
        }
    }
    ForTiles(jobs, probeList, [&](int t) {
        const int x0 = (t % TX) * S, y0 = (t / TX) * S, x1 = std::min(nx, x0 + S), y1 = std::min(ny, y0 + S);
        const int b = probeMode[t] == 2 ? tileBox[t] : -1;   // probe only the box rows that changed
        const bool all = chgT[t] != 0;                        // every probe new (set-up, rebuild, cache off)
        int n = 0;
        uint8_t chg = chgT[t];
        for (int j = y0; j < y1; ++j) {
            if (b >= 0 && !boxRows[b][j - boxes[b].r.y0]) continue;
            for (int i = x0; i < x1; ++i) {
                if (P.set(t, i, j, probe(i, j)) || all) chg = 1;
            }
            n += x1 - x0;
        }
        P.trim(t);                                            // (#4903) no block for a tile whose probes are all dry
        chgT[t] = chg;
        probeN[t] = n;
    });
    for (int t : probeList) { nProbed += probeN[t]; waterT[(size_t)t] = 1; }
    std::fill(reprobeT.begin(), reprobeT.end(), 0);
    TierDecision d = mask.decide(tickN, P, evalCache ? &chgT : nullptr);
    // (pass n) a tile holding a running source sits outside the boxes: it never promotes or seeds a component, and a
    // rectangle that would cover it is cut along the source tile's column: that column's D3 tiles inside the rectangle go
    // back to 2D, a held rectangle is split there, and the region is recomputed
    // (#4176) so does a tile with water on an outflow edge: a box has no way out there (its side on the grid's edge is a
    // wall, the rating is the grid's), so it would dam the outlet. Cut along the edge: a row for south and north
    std::vector<uint8_t> src(TX * TY, 0);
    auto outlet = [&](int side) { return g.config().edge[side] == Edge::ManningOutflow || g.config().edge[side] == Edge::FreeOutflow; };
    auto wetAt = [&](int i, int j) { return P.at(i, j).depthUm >= mask.config().wetUm; };
    for (int i = 0; i < nx; ++i) {
        if (outlet(South) && wetAt(i, 0)) src[mask.tileOf(i, 0)] = 2;
        if (outlet(North) && wetAt(i, ny - 1)) src[mask.tileOf(i, ny - 1)] = 2;
    }
    for (int j = 0; j < ny; ++j) {
        if (outlet(West) && wetAt(0, j)) src[mask.tileOf(0, j)] = 1;
        if (outlet(East) && wetAt(nx - 1, j)) src[mask.tileOf(nx - 1, j)] = 1;
    }
    for (const Src& q : srcs)
        if (q.rate > 0 && onGrid(q)) src[mask.tileOf(q.i, q.j)] = 1;
    for (size_t t = 0; t < partT.size(); ++t)             // (#6092) placed parts
        if (partT[t] && !src[t]) src[t] = 3;
    std::vector<uint8_t> is3(TX * TY, 0);
    for (int t = 0; t < TX * TY; ++t) is3[t] = mask.tier(t) == Tier::D3;
    for (int t : d.promote) is3[t] = 1;
    for (int t : d.demote) is3[t] = 0;
    for (int t = 0; t < TX * TY; ++t)
        if (src[t]) is3[t] = 0;
    // a kinematic trigger, a fall or airborne water inside a box keeps it active (a roof, G1, is geometry: it does not)
    for (Box& b : boxes) {
        for (int y = b.r.y0 / S; y <= (b.r.y1 - 1) / S; ++y)
            for (int x = b.r.x0 / S; x <= (b.r.x1 - 1) / S; ++x)
                if (mask.why(y * TX + x) & (WhyG2 | WhyK1 | WhyK2 | WhyK3 | WhyAir)) b.grownAt = tickN;
    }
    // (#4176) a box steady for steadyCloseTicks goes, whatever its step; not while a tile beside it promotes (it would grow)
    std::vector<uint8_t> closing(boxes.size(), 0), loose, refusedT, keptT;
    const TierConfig& tc = mask.config();
    for (size_t b = 0; b < boxes.size(); ++b) {
        watchSteady(boxes[b]);
        if (tc.steadyCloseTicks <= 0 || boxes[b].ref.empty() || tickN - boxes[b].stillAt < tc.steadyCloseTicks) continue;
        const Rect& r = boxes[b].r;
        bool beside = false;
        for (int t : d.promote)
            beside = beside || (is3[t] && t % TX >= r.x0 / S - 1 && t % TX <= (r.x1 - 1) / S + 1 && t / TX >= r.y0 / S - 1 && t / TX <= (r.y1 - 1) / S + 1);
        if (beside) continue;
        closing[b] = 1;
        ++nSteadyClosed;
    }
    std::vector<Rect> held;
    int stepRefused = 0;
    std::vector<Rect> tr = settle(is3, closing, held, stepRefused);
    bool grows = false;                                   // tiles joining: only up to 9/10 of the cap (capRegion)
    for (int t = 0; t < TX * TY && !grows; ++t) grows = is3[t] && mask.tier(t) == Tier::D2;
    if (tc.maxCells3 > 0 && regionCells(tr) > tc.maxCells3 - (grows ? tc.maxCells3 / 10 : 0)) {
        const std::vector<uint8_t> timed = closing;
        capRegion(is3, closing, loose, refusedT, keptT);
        for (size_t b = 0; b < boxes.size(); ++b) nCapClosed += closing[b] && !timed[b];
        for (size_t b = 0; b < boxes.size(); ++b) {       // (#6626) one line per dig box the cap closes
            if (!closing[b] || timed[b] || !isDigBox(b)) continue;
            LOG_INFO("Water", "S0: the 3D cap closes a dig box at tick %lld, box %zu, %lld cells\n",
                     (long long)tickN, b, (long long)boxes[b].c->activeCells());
        }
        for (const auto& [q, m] : cellars) { // (#6427) the cap takes its box: the water is held, not merged
            const int i = (int)(q % nx), j = (int)(q / nx), b = boxAt(i, j);
            if (b >= 0 && closing[b] && !timed[b] && cellarUm(i, j) > 0) {
                LOG_WARN("Water", "S0: the 3D cap of %lld cells closes a box with cellar water at %d,%d: it is held still, none is lost\n",
                         (long long)tc.maxCells3, i, j);
                break;
            }
        }
        tr = settle(is3, closing, held, stepRefused, loose);
    }
    nShrinkRefused += stepRefused;
    for (size_t b = 0; b < boxes.size(); ++b)
        if (closing[b])
            for (int y = boxes[b].r.y0 / S; y <= (boxes[b].r.y1 - 1) / S; ++y)
                for (int x = boxes[b].r.x0 / S; x <= (boxes[b].r.x1 - 1) / S; ++x)
                    if (mask.tier(y * TX + x) == Tier::D3) is3[y * TX + x] = 0;
    tr = cutRegion(is3, held, src);
    auto inR = [&](int t) {
        for (const Rect& q : tr)
            if (t % TX >= q.x0 && t % TX <= q.x1 && t / TX >= q.y0 && t / TX <= q.y1) return true;
        return false;
    };
    // the mask follows the region: every tile inside a box is D3 (decide's demotes there vetoed, 2D tiles joining),
    // every tile outside 2D (decide's promotes of source tiles and of cut strips dropped, their D3 tiles demoted)
    d.promote.clear();
    d.demote.clear();
    for (int t = 0; t < TX * TY; ++t) {
        const bool want = inR(t), now = mask.tier(t) == Tier::D3;
        if (want && !now) d.promote.push_back(t);
        if (!want && now) d.demote.push_back(t);
    }
    for (int t = 0; t < (int)refusedT.size(); ++t) gPrintStats.tiles += refusedT[t] && !inR(t); // (#6588) print only: tile-ticks
    for (int t = 0; t < (int)keptT.size(); ++t) gPrintStats.kept += keptT[t] && !inR(t);
    if (!refusedT.empty())
        for (const TierMask::Edit& e : mask.lastEdits()) {   // an edit whose own columns the cap left in 2D
            bool out = false;
            for (int y = std::max(0, e.j0) / S; y <= std::min(ny - 1, e.j1) / S; ++y)
                for (int x = std::max(0, e.i0) / S; x <= std::min(nx - 1, e.i1) / S; ++x) out = out || (refusedT[y * TX + x] && !inR(y * TX + x));
            nCapRefused += out;
            gPrintStats.refused += out;
        }
    if (nCapRefused != nCapLogged && tickN - capLogAt >= 400) {
        // normal for an open dig by water: its 3D box would be over the cap, and 2D water fills it (under a roof: #5335)
        LOG_INFO("Water", "S0: %lld edits stay on 2D water (normal by open water): 3D box over the cap, %lld of %lld cells in use\n",
                 (long long)(nCapRefused - nCapLogged), (long long)regionCells(tr), (long long)tc.maxCells3);
        nCapLogged = nCapRefused;
        capLogAt = tickN;
    }
    mask.commit(tickN, d);
    std::vector<Rect> n;
    for (const Rect& q : tr) n.push_back(Rect{ q.x0 * S, q.y0 * S, std::min(nx, (q.x1 + 1) * S), std::min(ny, (q.y1 + 1) * S) });
    bool same = n.size() == boxes.size();
    for (size_t b = 0; same && b < n.size(); ++b) same = n[b] == boxes[b].r;
    if (!same) rebuild(n);
    // (#6588) the printed peak (gPrintStats); Sites evaluate their Hybrids on the pool
    const int64_t cells = cells3();
    int64_t peak = gPrintStats.peak.load();
    while (cells > peak && !gPrintStats.peak.compare_exchange_weak(peak, cells)) {}
    if (cells > peak || gPrintStats.cap.load() < 0) gPrintStats.cap = tc.maxCells3;
}

void Hybrid::rebuild(const std::vector<Rect>& n) {
    const int nx = g.nx(), ny = g.ny();
    // boxes whose rectangle stays are kept as they are (cells, ports, port velocities); the others are torn down
    std::fill(waterT.begin(), waterT.end(), 1);   // (#4903) water moved between the grid and boxes: every tile
    std::vector<uint8_t> newKept(n.size(), 0);
    std::vector<Box> kept, gone;
    for (Box& b : boxes) {
        bool keep = false;
        for (size_t m = 0; m < n.size() && !keep; ++m)
            if (n[m] == b.r) { keep = true; newKept[m] = 1; }
        if (keep) kept.push_back(std::move(b));
        else { b.s.reset(); gone.push_back(std::move(b)); }
    }
    boxes.clear();
    auto inNew = [&](int i, int j) { for (const Rect& r : n) if (r.in(i, j)) return true; return false; };
    auto inGone = [&](int i, int j) { for (const Box& b : gone) if (b.r.in(i, j)) return true; return false; };
    // 1. columns that leave every box: all their water to the 2D column, velocity mass-weighted onto the faces.
    // (#4903) Kept per torn-down box over its rectangle (the boxes are disjoint), not over the domain: 17 B per column
    // of the gone boxes, not of the whole grid, per rebuild
    struct Left { std::vector<uint8_t> on; std::vector<int64_t> u, v; };
    std::vector<Left> lefts(gone.size());
    // the gone box holding (i, j) and the column's index in it; -1 when none does
    auto goneAt = [&](int i, int j, size_t& q) -> int {
        for (size_t b = 0; b < gone.size(); ++b)
            if (gone[b].r.in(i, j)) { q = (size_t)(j - gone[b].r.y0) * (gone[b].r.x1 - gone[b].r.x0) + (i - gone[b].r.x0); return (int)b; }
        return -1;
    };
    for (size_t gb = 0; gb < gone.size(); ++gb) {
        Box& ob = gone[gb];
        const Rect& o = ob.r;
        Cells* old = ob.c.get();
        const size_t area = (size_t)(o.x1 - o.x0) * (o.y1 - o.y0);
        Left& L = lefts[gb];
        L.on.assign(area, 0); L.u.assign(area, 0); L.v.assign(area, 0);
        for (int j = o.y0; j < o.y1; ++j)
            for (int i = o.x0; i < o.x1; ++i) {
                if (inNew(i, j)) continue;
                const int ci = i - o.x0, cj = j - o.y0;
                int64_t mom[2], below = 0; // (#6427) a cellar's water stays the cellar's
                if (const auto it = cellars.find((size_t)j * nx + i); it != cellars.end()) {
                    for (int k = 0; k < kb2[(size_t)j * nx + i]; ++k)
                        if (!old->solid(ci, cj, k)) below += std::max(0, old->fillUm(ci, cj, k));
                    it->second.heldUm += below;
                }
                const int64_t sum = old->leaveColumnUm(ci, cj, mom);
                g.setBedUm(i, j, (int32_t)std::min<int64_t>(bedOf((size_t)j * nx + i), kBlockedBedUm));
                g.exchangeSeamUm(i, j, sum - below);
                const size_t q = (size_t)cj * (o.x1 - o.x0) + ci;
                L.on[q] = 1;
                L.u[q] = sum > 0 ? mom[0] / sum : 0;
                L.v[q] = sum > 0 ? mom[1] / sum : 0;
            }
    }
    auto colU = [&](int i, int j, int axis) -> int64_t {   // E9 velocity of a column that is 2D after the rebuild
        size_t q = 0;
        const int b = goneAt(i, j, q);
        if (b >= 0 && lefts[b].on[q]) return axis == 0 ? lefts[b].u[q] : lefts[b].v[q];
        return (int64_t)(axis == 0 ? g.velXMmS(i, j) : g.velYMmS(i, j)) * 1000000;
    };
    auto faceVel = [&](int axis, int ia, int ja, int ib, int jb, int fi, int fj) {
        if (ib < 0 || jb < 0 || ib >= nx || jb >= ny || inNew(ib, jb)) { g.setFaceVelE9(axis, fi, fj, 0); return; }
        const int64_t ha = g.depthUm(ia, ja), hb = g.depthUm(ib, jb);
        const int64_t v = ha + hb > 0 ? (int64_t)(((__int128)colU(ia, ja, axis) * ha + (__int128)colU(ib, jb, axis) * hb) / (ha + hb)) : 0;
        g.setFaceVelE9(axis, fi, fj, v);
    };
    for (size_t gb = 0; gb < gone.size(); ++gb) {
        const Rect& o = gone[gb].r;
        for (int j = o.y0; j < o.y1; ++j)
            for (int i = o.x0; i < o.x1; ++i) {
                if (!lefts[gb].on[(size_t)(j - o.y0) * (o.x1 - o.x0) + (i - o.x0)]) continue;
                faceVel(0, i, j, i - 1, j, i, j); faceVel(0, i, j, i + 1, j, i + 1, j);
                faceVel(1, i, j, i, j - 1, i, j); faceVel(1, i, j, i, j + 1, i, j + 1);
            }
    }
    // (#6651) second loop, after every faceVel: write the discharge of the faces just written, with pass 0's
    // formula, so velXMmS reads the new speed at once. Not inside the first loop: colU reads velXMmS of 2D
    // neighbours, and an early discharge would change the next face. Pass 0 overwrites qx / qy next substep.
    for (size_t gb = 0; gb < gone.size(); ++gb) {
        const Rect& o = gone[gb].r;
        for (int j = o.y0; j < o.y1; ++j)
            for (int i = o.x0; i < o.x1; ++i) {
                if (!lefts[gb].on[(size_t)(j - o.y0) * (o.x1 - o.x0) + (i - o.x0)]) continue;
                g.refreshFaceDischarge(0, i, j); g.refreshFaceDischarge(0, i + 1, j);
                g.refreshFaceDischarge(1, i, j); g.refreshFaceDischarge(1, i, j + 1);
            }
    }
    // 2. the new boxes: rock from the terrain, the cells shared with torn-down boxes copied; ledgers start at zero (the
    // torn-down boxes' go to `retired`)
    for (size_t m = 0; m < n.size(); ++m) {
        if (newKept[m] || n[m].empty()) continue;
        const Rect& r = n[m];
        auto nc = boxCells(r);
        for (const Box& ob : gone)
            if (ob.r.x0 < r.x1 && r.x0 < ob.r.x1 && ob.r.y0 < r.y1 && r.y0 < ob.r.y1) nc->adoptState(*ob.c, ob.r.x0 - r.x0, ob.r.y0 - r.y0);
        nc->setLedger(Ledger3{});
        // 3. columns that enter: their 2D depth into the cells from the bed up, their velocity with it
        for (int j = r.y0; j < r.y1; ++j)
            for (int i = r.x0; i < r.x1; ++i) {
                if (inGone(i, j)) continue;
                const int ci = i - r.x0, cj = j - r.y0;
                const int64_t h = g.depthUm(i, j);
                const int64_t u = (int64_t)g.velXMmS(i, j) * 1000000, v = (int64_t)g.velYMmS(i, j) * 1000000;
                // the open run from the bed: up to the lid (or nz); above a lid: overfill
                g.exchangeSeamUm(i, j, -nc->enterColumnUm(ci, cj, kb2[(size_t)j * nx + i], kl2[(size_t)j * nx + i], h, u, v,
                                                               stacked.erase((size_t)j * nx + i) > 0));
                if (gProbe6588) {
                    const int k0 = kb2[(size_t)j * nx + i], k1 = kl2[(size_t)j * nx + i];
                    int64_t run = 0, inRun = 0; int last = -1, nOver = 0;
                    for (int k = k0; k < k1; ++k) if (!nc->solid(ci, cj, k)) run += nc->openUm(ci, cj, k);
                    for (int k = 0; k < nc->nz(); ++k) if (!nc->solid(ci, cj, k)) {
                        inRun += nc->fillUm(ci, cj, k);
                        if (nc->fillUm(ci, cj, k) > 0) last = k;
                        nOver += nc->fillUm(ci, cj, k) > nc->openUm(ci, cj, k);
                    }
                    std::printf("E tick %lld col %d,%d box@%d,%d depth %lld k0 %d k1 %d openRun %lld topCell %d put %d open %d columnAfter %lld overCells %d u %lld v %lld\n",
                                (long long)tickN, i, j, r.x0, r.y0, (long long)h, k0, k1, (long long)run, last, last < 0 ? 0 : nc->fillUm(ci, cj, last),
                                last < 0 ? 0 : nc->openUm(ci, cj, last), (long long)inRun, nOver, (long long)u, (long long)v);
                }
                g.setBedUm(i, j, kBlockedBedUm);
                g.setFaceVelE9(0, i, j, 0); g.setFaceVelE9(0, i + 1, j, 0);
                g.setFaceVelE9(1, i, j, 0); g.setFaceVelE9(1, i, j + 1, 0);
                if (const auto it = cellars.find((size_t)j * nx + i); it != cellars.end() && it->second.heldUm > 0)
                    it->second.heldUm -= nc->enterColumnUm(ci, cj, terr.groundK(i, j), terr.lidK(i, j), it->second.heldUm, 0, 0);
            }
        Box nb;
        nb.r = r;
        // grown: not inside one torn-down box; a box that shrank keeps the time its predecessors last grew
        nb.grownAt = tickN;
        for (const Box& ob : gone)
            if (r.x0 >= ob.r.x0 && r.y0 >= ob.r.y0 && r.x1 <= ob.r.x1 && r.y1 <= ob.r.y1) nb.grownAt = ob.grownAt;
        nb.c = std::move(nc);
        addBox(std::move(nb));
    }
    for (Box& ob : gone) {
        const Ledger3& l = ob.c->ledger();
        retired.edits += l.edits; retired.sourced += l.sourced; retired.sunk += l.sunk; retired.ports += l.ports;
    }
    gone.clear();
    for (Box& b : kept) boxes.push_back(std::move(b));
    std::sort(boxes.begin(), boxes.end(), [](const Box& p, const Box& q) { return p.r.y0 != q.r.y0 ? p.r.y0 < q.r.y0 : p.r.x0 < q.r.x0; });
    ++nRebuild;
    probesOk = false;   // (#4901) columns changed box: the next evaluate probes every column
    applySources();
}

std::unique_ptr<Cells> Hybrid::boxCells(const Rect& r) const {
    Config3 k3 = c3;
    k3.nx = r.x1 - r.x0; k3.ny = r.y1 - r.y0; k3.nz = terr.nz; k3.originZUm = 0;
    if (const auto& river = g.config().river) { // (#6008) the 2D columns' own
        auto own = std::make_shared<RiverBed>();
        for (int j = r.y0; j < r.y1; ++j)
            for (int i = r.x0; i < r.x1; ++i) {
                own->nE4.push_back(river->nE4[(size_t)j * terr.nx + i]);
                if (!river->overE4.empty()) own->overE4.push_back(river->overE4[(size_t)j * terr.nx + i]);
                own->levelUm.push_back(river->levelUm[(size_t)j * terr.nx + i]);
            }
        k3.river = std::move(own);
    }
    auto nc = std::make_unique<Cells>(k3);
    // (#4903) from each column's runs (the box is fresh: every row is dirty already, so the order of the
    // setSolid calls does not change any state)
    for (int j = 0; j < k3.ny; ++j)
        for (int i = 0; i < k3.nx; ++i) {
            const uint32_t r0 = terr.first(r.x0 + i, r.y0 + j), r1 = r0 + terr.count(r.x0 + i, r.y0 + j);
            for (uint32_t s = r0; s < r1; ++s)
                for (int k = terr.runs[2 * s]; k < terr.runs[2 * s + 1]; ++k) nc->setSolid(i, j, k, true);
            const int32_t part = terr.shareUm(r.x0 + i, r.y0 + j);           // (#5334) the bed's own height: the 2D bed
            if (part > 0) nc->setShareUm(i, j, terr.groundK(r.x0 + i, r.y0 + j), part);
            const size_t q = (size_t)(r.y0 + j) * g.nx() + r.x0 + i;
            if (const int32_t top = roofShareUm(q)) nc->setShareUm(i, j, kb2[q], top); // (#6568)
        }
    return nc;
}

void Hybrid::addBox(Box&& nb) {
    nb.c->setJobs(jobs);
    nb.s = std::make_unique<Coupled>(g, *nb.c, nb.r.x0, nb.r.y0);
    nb.s->autoPorts(true, false);
    nb.s->setJobs(jobs);
    nb.c->refreshSupport();                  // a snapshot of this tick must not take a lake for falling water
    boxes.push_back(std::move(nb));
}

bool Hybrid::absorb(const Hybrid& o, int di, int dj) {
    const int S = mask.config().tileSize;
    if (di < 0 || dj < 0 || di % S || dj % S || di % g.config().tileSize || dj % g.config().tileSize) return false;
    if (!g.absorb(o.g, di, dj)) return false;
    if (!mask.absorb(o.mask, di / S, dj / S)) return false;
    adopt(o, di, dj);
    return true;
}

bool Hybrid::crop(const Hybrid& o, int x0, int y0) {
    const int S = mask.config().tileSize, nx = g.nx(), ny = g.ny();
    if (x0 < 0 || y0 < 0 || x0 % S || y0 % S || x0 + nx > o.g.nx() || y0 + ny > o.g.ny() || terr.nz != o.terr.nz) return false;
    auto in = [&](int i0, int j0, int i1, int j1) { return i0 >= x0 && j0 >= y0 && i1 <= x0 + nx && j1 <= y0 + ny; };
    for (const Box& b : o.boxes) if (!in(b.r.x0, b.r.y0, b.r.x1, b.r.y1)) return false;
    for (const Src& q : o.srcs) if (!in(q.i, q.j, q.i + 1, q.j + 1)) return false;
    for (const Drop& d : o.drops) if (!in(d.i0, d.j0, d.i1 + 1, d.j1 + 1)) return false;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const size_t q = (size_t)j * nx + i, a = (size_t)(j + y0) * o.g.nx() + i + x0;
            if (bedOf(q) != o.bedOf(a) || kl2[q] != o.kl2[a]) return false;
        }
    if (!g.crop(o.g, x0, y0) || !mask.crop(o.mask, x0 / S, y0 / S)) return false;
    adopt(o, -x0, -y0);
    return true;
}

void Hybrid::markLive(std::vector<uint8_t>& live) const {
    const int S = mask.config().tileSize, TX = mask.tilesX();
    mask.markLive(live);
    auto over = [&](int i0, int j0, int i1, int j1) {     // columns, inclusive
        for (int y = std::max(0, j0) / S; y <= std::min(g.ny() - 1, j1) / S; ++y)
            for (int x = std::max(0, i0) / S; x <= std::min(g.nx() - 1, i1) / S; ++x) live[(size_t)y * TX + x] = 1;
    };
    for (const Box& b : boxes) over(b.r.x0, b.r.y0, b.r.x1 - 1, b.r.y1 - 1);
    for (const Src& q : srcs) over(q.i, q.j, q.i, q.j);
    for (const Drop& d : drops) over(d.i0, d.j0, d.i1, d.j1);
}

bool Hybrid::still() const {
    if (!boxes.empty() || !srcs.empty() || !drops.empty()) return false;
    std::vector<uint8_t> live((size_t)mask.tileCount(), 0);
    mask.markLive(live);
    return std::find(live.begin(), live.end(), 1) == live.end() && g.still();
}

Ledger Hybrid::massLedger() const {
    Ledger l = g.ledger();
    const Ledger3 b = ledgerSum();
    l.edits += b.edits; l.sourced += b.sourced; l.sunk += b.sunk; l.seam += b.ports;
    l.edits += heldEditUm;
    l.seam += heldUm() - heldEditUm; // (#6427) held water is the seam's, as a box's
    return l;
}

void Hybrid::adopt(const Hybrid& o, int di, int dj) {
    const int nx = g.nx(), onx = o.g.nx();
    for (int j = std::max(0, -dj); j < std::min(o.g.ny(), g.ny() - dj); ++j)
        for (int i = std::max(0, -di); i < std::min(onx, nx - di); ++i) src2[(size_t)(j + dj) * nx + i + di] = o.src2[(size_t)j * onx + i];
    if (!o.placed.empty()) {                               // (#6092) the columns stand as in o
        const int S = mask.config().tileSize, TX = mask.tilesX(), oTX = o.mask.tilesX();
        for (const auto& [q, p] : o.placed) {
            const int i = (int)(q % onx) + di, j = (int)(q / onx) + dj;
            if (i >= 0 && j >= 0 && i < nx && j < g.ny()) placed[(size_t)j * nx + i] = p;
        }
        partT.resize((size_t)mask.tileCount(), 0);
        roofT.resize((size_t)mask.tileCount(), 0);
        for (size_t t = 0; t < o.partT.size(); ++t) {
            const int a = (int)t % oTX + di / S, b = (int)t / oTX + dj / S;
            if (a < 0 || b < 0 || a >= TX || b >= mask.tilesY()) continue;
            partT[(size_t)b * TX + a] = o.partT[t];
            roofT[(size_t)b * TX + a] = o.roofT[t];
        }
    }
    for (const Box& ob : o.boxes) {
        Box nb;
        nb.r = Rect{ ob.r.x0 + di, ob.r.y0 + dj, ob.r.x1 + di, ob.r.y1 + dj };
        nb.grownAt = ob.grownAt;
        nb.ref = ob.ref; nb.stillAt = ob.stillAt;
        nb.c = boxCells(nb.r);
        nb.c->adoptState(*ob.c, 0, 0);        // fills, momenta and the box's ledger (ports included: the grid's seam is
        addBox(std::move(nb));                // copied with it, so seam + ports stays 0)
    }
    std::sort(boxes.begin(), boxes.end(), [](const Box& p, const Box& q) { return p.r.y0 != q.r.y0 ? p.r.y0 < q.r.y0 : p.r.x0 < q.r.x0; });
    retired.edits += o.retired.edits; retired.sourced += o.retired.sourced; retired.sunk += o.retired.sunk;
    retired.ports += o.retired.ports;
    for (const Src& q : o.srcs) srcs.push_back(Src{ q.i + di, q.j + dj, q.rate });
    for (Drop d : o.drops) {
        d.i0 += di; d.i1 += di; d.j0 += dj; d.j1 += dj;
        drops.push_back(d);
    }
    tickN = o.tickN;
    worstLedger = std::max(worstLedger, o.worstLedger);
    nRebuild += o.nRebuild;
    nShrinkRefused += o.nShrinkRefused;
    nSteadyClosed += o.nSteadyClosed; nCapClosed += o.nCapClosed; nCapRefused += o.nCapRefused; nCapLogged += o.nCapLogged;
    nProbed += o.nProbed;
    evalCache = o.evalCache;
    probesOk = false;
    std::fill(waterT.begin(), waterT.end(), 1);
    applySources();
    if (!placed.empty()) setColumns({});                   // (#6092) this grid's edge or neighbours may make other tiles of them
}

void Hybrid::tick() {
    // E1 edits due now (received eventDelay ticks ago; their tiles promoted then)
    for (const Drop& d : drops) {
        if (d.apply != tickN || d.depth <= 0) continue;
        for (int j = d.j0; j <= d.j1; ++j)
            for (int i = d.i0; i <= d.i1; ++i) {
                if (i < 0 || j < 0 || i >= g.nx() || j >= g.ny()) continue;
                waterT[(size_t)mask.tileOf(i, j)] = 1;
                const int b = boxAt(i, j);
                if (b >= 0) {
                    boxes[b].ref.clear();
                    Cells& c = *boxes[b].c;
                    const int ci = i - boxes[b].r.x0, cj = j - boxes[b].r.y0;
                    for (int k = c.nz() - 1; k >= 0; --k)
                        if (!c.solid(ci, cj, k)) { c.setFillUm(ci, cj, k, c.fillUm(ci, cj, k) + d.depth); break; }
                } else {
                    g.setDepthUm(i, j, g.depthUm(i, j) + d.depth);
                }
            }
    }
    drops.erase(std::remove_if(drops.begin(), drops.end(), [&](const Drop& d) { return d.apply <= tickN; }), drops.end());
    auto check = [&]() {
        PROFILE_SCOPE("swe: tick ledger check");
        worstLedger = std::max(worstLedger, Abs64(massErrorUm()) + Abs64(seamErrorUm()));
    };
    { PROFILE_SCOPE("swe: tick substeps");
    if (!boxes.empty()) {
        if (gProbe6588 && tickN <= 2) for (const Box& b : boxes) b.c->probe6588("before-substeps", b.r.x0, b.r.y0, 20 - b.r.x0, 20 - b.r.y0, tickN == 0);
        int64_t rem = 25000;
        while (rem > 0) {                                      // as Coupled::step over every box, checking the ledgers per substep
            int64_t lim = g.config().maxSubstepUs;
            for (const Box& b : boxes) lim = std::min<int64_t>(lim, b.c->cflLimitUs());
            int64_t s2 = g.maxWaveSpeedUmS();
            if (s2 > 0) lim = std::min<int64_t>(lim, (int64_t)g.config().cflPermille * g.config().cellMm * 1000000ll / s2);
            lim = std::max<int64_t>(lim, 1);
            int64_t parts = (rem + lim - 1) / lim, dt = (rem + parts - 1) / parts;
            for (Box& b : boxes) b.s->readHeads();
            g.substep(dt);                                     // the grid once, then each box's half (Coupled::substep)
            for (Box& b : boxes) b.s->substepBox(dt);
            if (gProbe6588 && tickN <= 17) {
                static int nq = 0;
                gProbe6588 = nq++ < 4 ? 2 : 1;
                char tag[64]; std::snprintf(tag, sizeof tag, "sub tick %lld dt %lld", (long long)tickN, (long long)dt);
                int gv = 0; for (int j = 0; j < 64; ++j) for (int i = 0; i < 64; ++i) if (boxAt(i, j) < 0) gv = std::max(gv, std::max(std::abs(g.velXMmS(i, j)), std::abs(g.velYMmS(i, j))));
                if (nq <= 40) { std::printf("Q gridVmax %d mm/s\n", gv); for (const Box& b : boxes) b.c->probe6588(tag, b.r.x0, b.r.y0, 20 - b.r.x0, 20 - b.r.y0, false); }
            }
            rem -= dt;
            check();
        }
    } else {
        g.step(25000);
        check();
    }
    }
    ++tickN;
    if (gProbe6588 && tickN <= 18) {
        std::printf("Q end tick %lld boxes %d col20 water %lld box %d depth2D %d\n", (long long)tickN - 1, boxCount(), (long long)columnWaterUm(20, 20), boxAt(20, 20), g.depthUm(20, 20));
        for (const Box& b : boxes) b.c->probe6588("tickend", b.r.x0, b.r.y0, 20 - b.r.x0, 20 - b.r.y0, boxAt(20, 20) >= 0);
    }
    { PROFILE_SCOPE("swe: tick evaluate"); evaluate(); }
    check();
}

Ledger3 Hybrid::ledgerSum() const {
    Ledger3 l = retired;
    for (const Box& b : boxes) {
        const Ledger3& x = b.c->ledger();
        l.edits += x.edits; l.sourced += x.sourced; l.sunk += x.sunk; l.ports += x.ports;
    }
    return l;
}

int64_t Hybrid::totalUm() const {
    int64_t t = g.totalUm() + heldUm();
    for (const Box& b : boxes) t += b.c->totalUm();
    return t;
}

int64_t Hybrid::massErrorUm() const {
    const Ledger3 l = ledgerSum();
    int64_t t3 = 0;
    for (const Box& b : boxes) t3 += b.c->totalUm();
    return g.massErrorUm() + t3 - (l.edits + l.sourced - l.sunk + l.ports);
}

int64_t Hybrid::seamErrorUm() const { return g.ledger().seam + ledgerSum().ports + heldUm() - heldEditUm; }

uint64_t Hybrid::stateHash() const { return hashOf(false); }
uint64_t Hybrid::stateHashFull() const { return hashOf(true); }

// (#4908) full: the grid's and the boxes' full walks in place of their remembered values (the same value)
uint64_t Hybrid::hashOf(bool full) const {
    // one box (or none) mixes as pass l did: its hashes are unchanged
    auto gh = [full](const Grid& q) { return full ? q.stateHashFull() : q.stateHash(); };
    auto ch = [full](const Cells& q) { return full ? q.stateHashFull() : q.stateHash(); };
    auto rect = [](uint64_t x, const Rect& r) {
        x = Mix(x, (uint64_t)(uint32_t)r.x0 | (uint64_t)(uint32_t)r.y0 << 32);
        return Mix(x, (uint64_t)(uint32_t)r.x1 | (uint64_t)(uint32_t)r.y1 << 32);
    };
    uint64_t x = Mix(0xcbf29ce484222325ull, gh(g));
    x = Mix(x, boxes.empty() ? 0 : ch(*boxes[0].c));
    x = Mix(x, mask.hash());
    x = rect(x, boxes.empty() ? Rect{} : boxes[0].r);
    for (size_t b = 1; b < boxes.size(); ++b) x = rect(Mix(x, ch(*boxes[b].c)), boxes[b].r);
    for (const auto& [q, m] : cellars) x = Mix(Mix(Mix(x, (uint64_t)q), (uint64_t)m.bedUm), (uint64_t)m.heldUm); // (#6427)
    return bedHash ? Mix(x, bedHash) : x;     // (#5334) true beds: a differing terrain shows at once
}

// ---------------- Sites (#4903) ----------------

namespace {
int Gcd(int a, int b) { while (b) { const int t = a % b; a = b; b = t; } return a; }
int Lcm(int a, int b) { return a / Gcd(a, b) * b; }
} // namespace

Sites::Sites(const Config& c2_, const Config3& c3_, const Terrain3& w, const TierConfig& tc_, const SiteConfig& sc_)
    : c2(c2_), c3(c3_), tc(tc_), sc(sc_), world(w) {
    c2.nx = w.nx; c2.ny = w.ny;
    for (int s = 0; s < 4; ++s) { c2.edge[s] = Edge::Wall; c2.spongeCols[s] = 0; }
    c2.tileSize = std::max(1, c2.tileSize);
    tc.tileSize = std::max(1, tc.tileSize);
    U = Lcm(Lcm(c2.tileSize, tc.tileSize), Grid::kHashBlock);
    sc.marginTiles = std::max(1, sc.marginTiles);
    sc.growTiles = std::max(sc.marginTiles + 1, sc.growTiles);
    sc.mergeGapTiles = std::max(0, sc.mergeGapTiles);
    sc.coverTiles = std::max(sc.marginTiles, sc.coverTiles);
}

Sites::~Sites() = default;

void Sites::setJobs(JobSystem* js) {
    jobs = js;
    for (Site& s : sites) s.h->setJobs(js);
}

Sites::Rect Sites::snap(int i0, int j0, int i1, int j1, int pad) const {
    Rect r;
    r.x0 = std::max(0, (std::min(i0, i1) / U - pad) * U);
    r.y0 = std::max(0, (std::min(j0, j1) / U - pad) * U);
    r.x1 = std::min(world.nx, (std::max(i0, i1) / U + 1 + pad) * U);
    r.y1 = std::min(world.ny, (std::max(j0, j1) / U + 1 + pad) * U);
    return r;
}

bool Sites::inner(const Rect& r, int side) const {
    switch (side) {
    case West: return r.x0 > 0;
    case East: return r.x1 < world.nx;
    case South: return r.y0 > 0;
    default: return r.y1 < world.ny;
    }
}

int Sites::siteAt(int i, int j) const {
    for (size_t k = 0; k < sites.size(); ++k)
        if (sites[k].r.in(i, j)) return (int)k;
    return -1;
}

std::unique_ptr<Hybrid> Sites::make(const Rect& r) const {
    // the site's own terrain: the world's rock over its columns (a temporary of its columns x layers)
    Terrain3 t(r.x1 - r.x0, r.y1 - r.y0, world.nz);
    t.cellUm = world.cellUm;
    for (int j = r.y0; j < r.y1; ++j)
        for (int i = r.x0; i < r.x1; ++i) {
            const uint32_t a = world.first(i, j), e = a + world.count(i, j);
            for (uint32_t s = a; s < e; ++s)
                for (int k = world.runs[2 * s]; k < world.runs[2 * s + 1]; ++k) t.set(i - r.x0, j - r.y0, k, true);
            if (const int32_t part = world.shareUm(i, j)) t.setBedUm(i - r.x0, j - r.y0, world.groundK(i, j) * world.cellUm + part);
        }
    auto h = std::make_unique<Hybrid>(c2, c3, t, tc);
    h->startAt(tickN);
    h->setJobs(jobs);
    return h;
}

void Sites::place(std::vector<Rect> want) {
    // clusters: a rectangle and the old sites in it; merged while two are mergeGapTiles site tiles apart or closer (the
    // gap along the farther axis: diagonals count), first pair in index order, as the boxes merge
    struct Cl { Rect r; std::vector<int> mem; };
    std::vector<Cl> cl;
    for (size_t k = 0; k < want.size(); ++k) {
        Cl c;
        c.r = want[k];
        if (k < sites.size()) c.mem.push_back((int)k);
        cl.push_back(std::move(c));
    }
    const int gapMax = sc.mergeGapTiles * U;
    for (bool merged = true; merged;) {
        merged = false;
        for (size_t a = 0; a < cl.size() && !merged; ++a)
            for (size_t b = a + 1; b < cl.size() && !merged; ++b) {
                const Rect &p = cl[a].r, &q = cl[b].r;
                const int gx = std::max(q.x0 - p.x1, p.x0 - q.x1), gy = std::max(q.y0 - p.y1, p.y0 - q.y1);
                if (std::max(gx, gy) > gapMax) continue;
                cl[a].r = Rect{ std::min(p.x0, q.x0), std::min(p.y0, q.y0), std::max(p.x1, q.x1), std::max(p.y1, q.y1) };
                cl[a].mem.insert(cl[a].mem.end(), cl[b].mem.begin(), cl[b].mem.end());
                cl.erase(cl.begin() + (long)b);
                merged = true;
            }
    }
    std::vector<Site> next;
    for (Cl& c : cl) {
        std::sort(c.mem.begin(), c.mem.end());   // site order: the absorb order, so the events' and boxes' order
        if (c.mem.size() == 1 && sites[(size_t)c.mem[0]].r == c.r) { next.push_back(std::move(sites[(size_t)c.mem[0]])); continue; }
        Site s;
        s.r = c.r;
        s.h = make(c.r);
        for (int m : c.mem) {
            const Site& o = sites[(size_t)m];
            if (!s.h->absorb(*o.h, o.r.x0 - c.r.x0, o.r.y0 - c.r.y0)) {   // a site rectangle off the unit grid: a bug
                std::fprintf(stderr, "swe Sites::place: absorb refused site (%d,%d)-(%d,%d) into (%d,%d)-(%d,%d)\n", o.r.x0, o.r.y0, o.r.x1, o.r.y1,
                             c.r.x0, c.r.y0, c.r.x1, c.r.y1);
                std::abort();
            }
        }
        if (c.mem.size() == 1) ++nGrow;
        if (c.mem.size() > 1) nMerge += (int)c.mem.size() - 1;
        log.push_back(Change{ tickN, c.r, (int)c.mem.size() });
        next.push_back(std::move(s));
    }
    std::sort(next.begin(), next.end(), [](const Site& p, const Site& q) { return p.r.y0 != q.r.y0 ? p.r.y0 < q.r.y0 : p.r.x0 < q.r.x0; });
    sites = std::move(next);
}

void Sites::cover(int i0, int j0, int i1, int j1) {
    const Rect need = snap(i0, j0, i1, j1, 0);   // the edit's site tiles
    const int m = sc.marginTiles * U;
    for (const Site& s : sites) {
        const Rect& r = s.r;
        if (need.x0 >= r.x0 && need.y0 >= r.y0 && need.x1 <= r.x1 && need.y1 <= r.y1 &&
            (!inner(r, West) || need.x0 - r.x0 >= m) && (!inner(r, East) || r.x1 - need.x1 >= m) &&
            (!inner(r, South) || need.y0 - r.y0 >= m) && (!inner(r, North) || r.y1 - need.y1 >= m))
            return;
    }
    std::vector<Rect> want;
    for (const Site& s : sites) want.push_back(s.r);
    want.push_back(snap(i0, j0, i1, j1, sc.coverTiles));
    place(std::move(want));
}

void Sites::setDepthUm(int i, int j, int32_t depthUm) {
    if (i < 0 || j < 0 || i >= world.nx || j >= world.ny) return;
    if (depthUm > 0) cover(i, j, i, j);
    const int k = siteAt(i, j);
    if (k >= 0) sites[(size_t)k].h->setDepthUm(i - sites[(size_t)k].r.x0, j - sites[(size_t)k].r.y0, depthUm);
}

void Sites::setSourceMm3s(int i, int j, int64_t rateMm3s) {
    if (i < 0 || j < 0 || i >= world.nx || j >= world.ny) return;
    if (rateMm3s != 0) cover(i, j, i, j);
    const int k = siteAt(i, j);
    if (k >= 0) sites[(size_t)k].h->setSourceMm3s(i - sites[(size_t)k].r.x0, j - sites[(size_t)k].r.y0, rateMm3s);
}

int64_t Sites::receiveDrop(int i0, int j0, int i1, int j1, int32_t depthUm) {
    const int a0 = std::max(0, std::min(i0, i1)), b0 = std::max(0, std::min(j0, j1));
    const int a1 = std::min(world.nx - 1, std::max(i0, i1)), b1 = std::min(world.ny - 1, std::max(j0, j1));
    if (a0 > a1 || b0 > b1) return tickN + tc.eventDelayTicks;
    cover(a0, b0, a1, b1);                       // one site holds the whole drop afterwards
    const int k = siteAt(a0, b0);
    const Rect& r = sites[(size_t)k].r;
    return sites[(size_t)k].h->receiveDrop(a0 - r.x0, b0 - r.y0, a1 - r.x0, b1 - r.y0, depthUm);
}

void Sites::evaluate() {
    if (jobs && sites.size() > 1) ParallelParts(*jobs, (int)sites.size(), [this](int k) { sites[(size_t)k].h->evaluate(); }, 0.0f, JobTag::Fluid);
    else for (Site& s : sites) s.h->evaluate();
}

void Sites::tick() {
    // (slice 2) one part per site: disjoint sites, each part writes only its own Hybrid (whose passes nest on the pool)
    if (jobs && sites.size() > 1) ParallelParts(*jobs, (int)sites.size(), [this](int k) { sites[(size_t)k].h->tick(); }, 0.0f, JobTag::Fluid);
    else for (Site& s : sites) s.h->tick();
    ++tickN;
    grow();
    shrink();
}

void Sites::refreshWet(Site& s) {
    // (slice 2) the tiles whose water may have changed are read again; a new site (empty wetT) reads every tile it needs
    const size_t T = (size_t)s.h->mask.tileCount();
    s.h->takeWaterTiles(marks);
    if (s.wetT.size() != T) s.wetT.assign(T, 2);
    for (size_t t = 0; t < T; ++t)
        if (marks[t]) s.wetT[t] = 2;
}

bool Sites::tileWet(Site& s, int t, bool cached, int64_t& cols) const {
    if (cached && s.wetT[(size_t)t] != 2) return s.wetT[(size_t)t] != 0;
    const Hybrid& h = *s.h;                               // read the whole tile again
    const int S = h.mask.config().tileSize, TX = h.mask.tilesX(), x0 = t % TX * S, y0 = t / TX * S;
    const int x1 = std::min(s.r.x1 - s.r.x0, x0 + S), y1 = std::min(s.r.y1 - s.r.y0, y0 + S);
    bool wet = false;
    for (int j = y0; j < y1 && !wet; ++j)
        for (int i = x0; i < x1 && !wet; ++i) {
            ++cols;
            wet = h.columnWaterUm(i, j) > 0;
        }
    if (cached) s.wetT[(size_t)t] = wet;
    return wet;
}

int Sites::wetSides(Site& s, bool cached, int64_t& cols) {
    const Rect& r = s.r;
    const Hybrid& h = *s.h;
    const int m = sc.marginTiles * U, W = r.x1 - r.x0, H = r.y1 - r.y0;
    const int S = h.mask.config().tileSize, TX = h.mask.tilesX();
    // any water in the band [a0, a1) x [b0, b1) (site columns)
    auto wet = [&](int a0, int b0, int a1, int b1) {
        a0 = std::max(a0, 0); b0 = std::max(b0, 0); a1 = std::min(a1, W); b1 = std::min(b1, H);
        const bool tiles = cached && a0 % S == 0 && b0 % S == 0 && (a1 % S == 0 || a1 == W) && (b1 % S == 0 || b1 == H);
        if (!tiles) {                                     // every column (a band off the tile grid: none expected)
            for (int j = b0; j < b1; ++j)
                for (int i = a0; i < a1; ++i) {
                    ++cols;
                    if (h.columnWaterUm(i, j) > 0) return true;
                }
            return false;
        }
        for (int ty = b0 / S; ty * S < b1; ++ty)
            for (int tx = a0 / S; tx * S < a1; ++tx) {
                if (tileWet(s, ty * TX + tx, true, cols)) return true;
            }
        return false;
    };
    int sides = 0;
    if (inner(r, West) && wet(0, 0, m, H)) sides |= 1 << West;
    if (inner(r, East) && wet(W - m, 0, W, H)) sides |= 1 << East;
    if (inner(r, South) && wet(0, 0, W, m)) sides |= 1 << South;
    if (inner(r, North) && wet(0, H - m, W, H)) sides |= 1 << North;
    return sides;
}

void Sites::grow() {
    const int gr = sc.growTiles * U;
    std::vector<Rect> want;
    bool any = false;
    for (Site& s : sites) {
        const Rect& r = s.r;
        refreshWet(s);
        const int sides = wetSides(s, growCache, nScanCols);
        if (growCheck) {
            int64_t c = 0;
            const int full = wetSides(s, false, c);
            nFullCols += c;
            for (int d = 0; d < 4; ++d)
                if (inner(r, d)) { ++nGrowChk; nGrowMis += ((sides ^ full) >> d) & 1; }
        }
        Rect w = r;
        if (sides & 1 << West) w.x0 = std::max(0, r.x0 - gr);
        if (sides & 1 << East) w.x1 = std::min(world.nx, r.x1 + gr);
        if (sides & 1 << South) w.y0 = std::max(0, r.y0 - gr);
        if (sides & 1 << North) w.y1 = std::min(world.ny, r.y1 + gr);
        any = any || !(w == r);
        want.push_back(w);
    }
    if (any) place(std::move(want));
}

int Sites::dryRows(Site& s, int side, bool cached, int64_t& cols) const {
    const int K = U / s.h->mask.config().tileSize, TX = s.h->mask.tilesX(), TY = s.h->mask.tilesY();   // mask tiles a site tile
    const bool x = side == West || side == East;
    const int n = ((x ? s.r.x1 - s.r.x0 : s.r.y1 - s.r.y0) + U - 1) / U;
    for (int row = 0; row < n; ++row) {
        const int a = (side == West || side == South ? row : n - 1 - row) * K;                          // the row's first mask tiles
        const int tx0 = x ? a : 0, tx1 = x ? std::min(TX, a + K) : TX, ty0 = x ? 0 : a, ty1 = x ? TY : std::min(TY, a + K);
        for (int ty = ty0; ty < ty1; ++ty)
            for (int tx = tx0; tx < tx1; ++tx)
                if (live[(size_t)ty * TX + tx] || tileWet(s, ty * TX + tx, cached, cols)) return row;
    }
    return n;
}

void Sites::shrink() {
    const int band = sc.growTiles + sc.marginTiles;
    std::vector<Site> next;
    for (Site& s : sites) {
        const Rect r = s.r;
        const int NX = (r.x1 - r.x0 + U - 1) / U;
        refreshWet(s);                                    // (a site grow just made: every tile)
        live.assign((size_t)s.h->mask.tileCount(), 0);
        s.h->markLive(live);
        int rows[4] = { dryRows(s, West, growCache, nShrinkCols), 0, 0, 0 };
        const bool dry = rows[West] == NX;                // no live tile at all
        for (int d = East; d <= North && !dry; ++d) rows[d] = dryRows(s, d, growCache, nShrinkCols);
        if (growCheck) {
            int64_t c = 0;
            for (int d = West; d <= (dry ? West : North); ++d) { ++nShrinkChk; nShrinkMis += dryRows(s, d, false, c) != rows[d]; }
        }
        if (dry) {
            for (int d = 0; d < 4; ++d) s.holdT[d] = s.holdRows[d] = 0;
            if (sc.dropHoldTicks > 0) s.dryTicks = std::min(s.dryTicks + 1, sc.dropHoldTicks);
            if (sc.dropHoldTicks <= 0 || s.dryTicks < sc.dropHoldTicks || !s.h->still()) { next.push_back(std::move(s)); continue; }
            const Ledger l = s.h->massLedger();
            dropped.edits += l.edits; dropped.sourced += l.sourced; dropped.sunk += l.sunk; dropped.leftEdges += l.leftEdges;
            dropped.seam += l.seam; dropped.spongeIn += l.spongeIn; dropped.spongeOut += l.spongeOut;
            dropped.evaporated += l.evaporated;
            droppedWorst = std::max(droppedWorst, s.h->worstLedgerUm());
            log.push_back(Change{ tickN, r, 0, What::Dropped });
            ++nDrop;
            continue;
        }
        s.dryTicks = 0;
        int cut[4] = { 0, 0, 0, 0 };                      // rows each side gives back
        for (int d = 0; d < 4 && sc.shrinkHoldTicks > 0; ++d) {
            if (rows[d] < band) { s.holdT[d] = s.holdRows[d] = 0; continue; }
            s.holdRows[d] = s.holdT[d] ? std::min(s.holdRows[d], rows[d]) : rows[d];
            if (++s.holdT[d] >= sc.shrinkHoldTicks) cut[d] = s.holdRows[d] - sc.growTiles;
        }
        if (!(cut[West] | cut[East] | cut[South] | cut[North])) { next.push_back(std::move(s)); continue; }
        Site n;
        const int NY = (r.y1 - r.y0 + U - 1) / U;         // the last row may be a partial tile (the world's edge)
        n.r.x0 = r.x0 + cut[West] * U;
        n.r.y0 = r.y0 + cut[South] * U;
        n.r.x1 = cut[East] ? r.x0 + (NX - cut[East]) * U : r.x1;
        n.r.y1 = cut[North] ? r.y0 + (NY - cut[North]) * U : r.y1;
        n.h = make(n.r);
        if (!n.h->crop(*s.h, n.r.x0 - r.x0, n.r.y0 - r.y0)) {   // water or state in rows found dry for the whole hold: a bug
            std::fprintf(stderr, "swe Sites::shrink: crop refused site (%d,%d)-(%d,%d) to (%d,%d)-(%d,%d)\n", r.x0, r.y0, r.x1, r.y1,
                         n.r.x0, n.r.y0, n.r.x1, n.r.y1);
            std::abort();
        }
        // the rows cut were not live: the other sides' counts stay true
        for (int d = 0; d < 4; ++d)
            if (!cut[d]) { n.holdT[d] = s.holdT[d]; n.holdRows[d] = s.holdRows[d]; }
        log.push_back(Change{ tickN, n.r, 1, What::Shrunk });
        ++nShrink;
        next.push_back(std::move(n));
    }
    // a west or south cut moves an origin: the order again
    std::sort(next.begin(), next.end(), [](const Site& p, const Site& q) { return p.r.y0 != q.r.y0 ? p.r.y0 < q.r.y0 : p.r.x0 < q.r.x0; });
    sites = std::move(next);
}

int64_t Sites::edgeWaterUm() const {
    int64_t sum = 0;
    for (const Site& s : sites) {
        const Rect& r = s.r;
        const int W = r.x1 - r.x0, H = r.y1 - r.y0;
        for (int j = 0; j < H; ++j)
            for (int i = 0; i < W; ++i) {
                const bool edge = (i == 0 && inner(r, West)) || (i == W - 1 && inner(r, East)) ||
                                  (j == 0 && inner(r, South)) || (j == H - 1 && inner(r, North));
                if (edge) sum += s.h->columnWaterUm(i, j);
            }
    }
    return sum;
}

int64_t Sites::totalUm() const {
    int64_t t = 0;
    for (const Site& s : sites) t += s.h->totalUm();
    return t;
}

int64_t Sites::massErrorUm() const {
    const Ledger& d = dropped;                             // the dropped sites held 0 um: their ledgers come to 0
    int64_t e = -(d.edits + d.sourced - d.sunk - d.leftEdges + d.seam + d.spongeIn - d.spongeOut - d.evaporated);
    for (const Site& s : sites) e += s.h->massErrorUm();
    return e;
}

Ledger Sites::ledger() const {
    Ledger t = dropped;
    for (const Site& s : sites) {
        const Ledger l = s.h->massLedger();
        t.edits += l.edits; t.sourced += l.sourced; t.sunk += l.sunk; t.leftEdges += l.leftEdges;
        t.seam += l.seam; t.spongeIn += l.spongeIn; t.spongeOut += l.spongeOut;
        t.evaporated += l.evaporated;
    }
    return t;
}

int64_t Sites::worstLedgerUm() const {
    int64_t w = droppedWorst;
    for (const Site& s : sites) w = std::max(w, s.h->worstLedgerUm());
    return w;
}

int64_t Sites::seamErrorUm() const {
    int64_t e = dropped.seam;
    for (const Site& s : sites) e += s.h->seamErrorUm();
    return e;
}

uint64_t Sites::stateHash() const {
    if (sites.size() == 1 && sites[0].r == Rect{ 0, 0, world.nx, world.ny }) return sites[0].h->stateHash();
    uint64_t x = Mix(0xcbf29ce484222325ull, (uint64_t)sites.size());
    for (const Site& s : sites) {
        x = Mix(x, (uint64_t)(uint32_t)s.r.x0 | (uint64_t)(uint32_t)s.r.y0 << 32);
        x = Mix(x, (uint64_t)(uint32_t)s.r.x1 | (uint64_t)(uint32_t)s.r.y1 << 32);
        x = Mix(x, s.h->stateHash());
        // (slice 3) running holds decide later drops and shrinks; a site with none hashes as in slices 1 and 2
        uint64_t any = (uint64_t)s.dryTicks;
        for (int d = 0; d < 4; ++d) any |= (uint64_t)s.holdT[d];
        if (!any) continue;
        x = Mix(x, (uint64_t)s.dryTicks);
        for (int d = 0; d < 4; ++d) x = Mix(x, (uint64_t)(uint32_t)s.holdT[d] | (uint64_t)(uint32_t)s.holdRows[d] << 32);
    }
    return x;
}

} // namespace swe

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#4176 l): the triggers, the window and the box on made-up scenes ----
#include "jobsystem.h"

#include <gtest/gtest.h>
#include "rivers.h" // Seed42DeepLakeStudy
#include <raymath.h>
#include "voxel.h"

#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>

namespace {
using namespace swe;

// A made-up field of columns: still water 0.2 m deep (under the 0.5 m depth gate) on a flat bed, open sky.
struct Field {
    int nx, ny;
    std::vector<ColumnProbe> p;
    Field(int nx_, int ny_, int64_t depthUm = 200000) : nx(nx_), ny(ny_), p((size_t)nx_ * ny_) {
        for (auto& c : p) c.depthUm = depthUm;
    }
    ColumnProbe& at(int i, int j) { return p[(size_t)j * nx + i]; }
};

TierConfig Cfg(int halo = 0) {
    TierConfig c;
    c.halo = halo;
    return c;
}

// one decide + commit; returns the decision
TierDecision Step(TierMask& m, int64_t tick, const Field& f) {
    TierDecision d = m.decide(tick, f.p);
    m.commit(tick, d);
    return d;
}

TEST(SweTier, TriggersOnMadeUpColumns) {
    {   // nothing: thin still water stays 2D
        Field f(32, 16);
        TierMask m(32, 16, Cfg());
        EXPECT_TRUE(Step(m, 0, f).promote.empty());
    }
    {   // G1: 0.3 m of water under a lid 0.6 m up (freeboard 0.3 m) promotes its tile; at 0.6 m freeboard it does not
        Field f(32, 16);
        f.at(5, 5).lidUm = 600000; f.at(5, 5).depthUm = 300000;
        TierMask m(32, 16, Cfg());
        TierDecision d = Step(m, 0, f);
        ASSERT_EQ(d.promote.size(), 1u);
        EXPECT_EQ(d.promote[0], 0);
        EXPECT_TRUE(m.why(0) & WhyG1);
        Field f2(32, 16);
        f2.at(5, 5).lidUm = 900000; f2.at(5, 5).depthUm = 300000;
        TierMask m2(32, 16, Cfg());
        EXPECT_TRUE(Step(m2, 0, f2).promote.empty());
    }
    {   // G2: 0.2 m at 1.5 m/s off a 10 m ledge throws 2.1 m: promotes; at 0.3 m/s it throws 0.4 m: does not
        for (int u : { 1500, 300 }) {
            Field f(32, 16);
            f.at(20, 5).bedUm = 10000000; f.at(20, 5).uMmS = u;
            f.at(21, 5).depthUm = 0;
            TierMask m(32, 16, Cfg());
            TierDecision d = Step(m, 0, f);
            EXPECT_EQ(d.promote.size(), u == 1500 ? 1u : 0u) << u;
            if (u == 1500) { EXPECT_EQ(d.promote[0], 1); EXPECT_TRUE(m.why(1) & WhyG2); }
        }
    }
    {   // G2 with fallTicks: a trough that goes by in 4 ticks opens nothing, a fall does on the 5th; a gap starts the count again
        TierConfig k = Cfg();
        k.fallTicks = 5;
        TierMask m(32, 16, k);
        Field f(32, 16);
        f.at(20, 5).bedUm = 10000000; f.at(21, 5).depthUm = 0;
        for (int t = 0; t < 10; ++t) {
            f.at(20, 5).uMmS = t == 4 ? 0 : 1500;
            const TierDecision d = Step(m, t, f);
            EXPECT_EQ(d.promote.size(), t == 9 ? 1u : 0u) << t;
        }
        k.fallMinDepthUm = 250000;                                  // 0.2 m at the lip is too thin now
        TierMask thin(32, 16, k);
        for (int t = 0; t < 10; ++t) EXPECT_TRUE(Step(thin, t, f).promote.empty()) << t;
        TierMask e(32, 16, k);                                      // an edit there does not wait
        e.receiveEvent(0, 20, 5, 20, 5, 0);
        EXPECT_FALSE(Step(e, 0, f).promote.empty());
    }
    {   // K1: a 0.6 slope on 1 m water takes 3 consecutive ticks; on 0.4 m water (both under 0.5 m) never
        Field f(32, 16);
        f.at(20, 5).depthUm = 1000000; f.at(21, 5).depthUm = 400000;
        TierMask m(32, 16, Cfg());
        EXPECT_TRUE(Step(m, 0, f).promote.empty());
        EXPECT_TRUE(Step(m, 1, f).promote.empty());
        TierDecision d = Step(m, 2, f);
        ASSERT_EQ(d.promote.size(), 1u);
        EXPECT_TRUE(m.why(1) & WhyK1);
        Field g(32, 16);
        g.at(20, 5).depthUm = 450000; g.at(21, 5).depthUm = 20000;
        TierMask m2(32, 16, Cfg());
        for (int t = 0; t < 10; ++t) EXPECT_TRUE(Step(m2, t, g).promote.empty());
    }
    {   // K2: 0.2 m at 5 m/s (Fr 3.6) into 0.8 m promotes at once; at 3.5 m/s (Fr 2.5) it does not (K1 alone waits 3)
        for (int u : { 5000, 3500 }) {
            Field f(32, 16);
            f.at(20, 5).uMmS = u; f.at(21, 5).uMmS = 1000; f.at(21, 5).depthUm = 800000;
            TierMask m(32, 16, Cfg());
            TierDecision d = Step(m, 0, f);
            EXPECT_EQ(d.promote.size(), u == 5000 ? 1u : 0u) << u;
            EXPECT_EQ((m.why(1) & WhyK2) != 0, u == 5000);
        }
    }
    {   // K3: a column at the 2D speed cap
        Field f(32, 16);
        f.at(3, 3).uMmS = 20000;
        TierMask m(32, 16, Cfg());
        EXPECT_EQ(Step(m, 0, f).promote.size(), 1u);
        EXPECT_TRUE(m.why(0) & WhyK3);
    }
}

TEST(SweTier, HaloAndMaskInHash) {
    Field f(48, 48);
    f.at(20, 20).lidUm = 400000;                                 // G1 in the middle tile
    TierMask m(48, 48, Cfg(1)), m2(48, 48, Cfg(1));
    const uint64_t h0 = m.hash();
    TierDecision d = Step(m, 0, f);
    EXPECT_EQ(d.promote.size(), 9u) << "the triggering tile and its 8 neighbours";
    EXPECT_NE(m.hash(), h0) << "the tier mask is in the hash";
    Step(m2, 0, f);
    EXPECT_EQ(m.hash(), m2.hash()) << "same probes, same mask";
    m2.forceTier(0, Tier::D2);
    EXPECT_NE(m.hash(), m2.hash());
}

TEST(SweTier, RateLimitSixteenPerTickInIndexOrder) {
    Field f(16 * 8, 16 * 5);                                     // 40 tiles, each with a G1 column
    for (int b = 0; b < 5; ++b)
        for (int a = 0; a < 8; ++a) f.at(a * 16 + 3, b * 16 + 3).lidUm = 400000;
    f.at(7 * 16 + 5, 4 * 16 + 5).uMmS = 20000;                   // tile 39 also kinematic: still after the geometric ones
    TierMask m(f.nx, f.ny, Cfg());
    TierDecision d0 = Step(m, 0, f);
    ASSERT_EQ(d0.promote.size(), 16u);
    for (int q = 0; q < 16; ++q) EXPECT_EQ(d0.promote[q], q);
    EXPECT_EQ(m.pending(), 24);
    EXPECT_EQ(Step(m, 1, f).promote.size(), 16u);
    TierDecision d2 = Step(m, 2, f);
    EXPECT_EQ(d2.promote.size(), 8u);
    EXPECT_EQ(d2.promote.back(), 39);
    EXPECT_EQ(m.count(Tier::D3), 40);
    {   // the queue persists: a K1 that queued promotes later even after the slope has gone
        Field g(16 * 8, 16 * 5);
        for (int b = 0; b < 5; ++b)
            for (int a = 0; a < 8; ++a) g.at(a * 16 + 3, b * 16 + 3).lidUm = 400000;
        TierMask q(g.nx, g.ny, Cfg());
        Step(q, 0, g);
        for (int b = 0; b < 5; ++b)
            for (int a = 0; a < 8; ++a) g.at(a * 16 + 3, b * 16 + 3).lidUm = INT64_MAX;
        Step(q, 1, g);
        Step(q, 2, g);
        EXPECT_EQ(q.count(Tier::D3), 40);
    }
}

TEST(SweTier, EventPromotesAtReceiptUncappedAppliesFourTicksLater) {
    Field f(16 * 8, 16 * 5, 0);                                  // dry, but for a pond in tiles 0-1 and a G1 everywhere
    for (int j = 0; j < 12; ++j)
        for (int i = 0; i < 32; ++i) f.at(i, j).depthUm = 1000000;
    TierMask m(f.nx, f.ny, Cfg());
    const int64_t apply = m.receiveEvent(10, 14, 4, 17, 6, 2);
    EXPECT_EQ(apply, 14) << "applied 4 ticks (100 ms) after receipt";
    TierDecision d = Step(m, 10, f);
    // dilated by radius 2 + one tile: columns -4..35 x -14..24: tiles 0-2 in rows 0-1; wet or within 2 of wet: 0, 1, 2
    // (column 32 is within 2 of the pond, rows 0-11), not 8-10 (rows 14-33 are dry)
    EXPECT_EQ(d.promote, (std::vector<int>{ 0, 1, 2 }));
    EXPECT_TRUE(m.why(0) & WhyEvent);
    // events are not capped and come before the queue
    Field g(16 * 8, 16 * 5);
    for (int b = 0; b < 5; ++b)
        for (int a = 0; a < 8; ++a) g.at(a * 16 + 3, b * 16 + 3).lidUm = 400000;
    TierMask m2(g.nx, g.ny, Cfg());
    m2.receiveEvent(0, 0, 48, 127, 79, 0);                       // dilated by a tile: rows 2-4, 24 tiles
    EXPECT_EQ(Step(m2, 0, g).promote.size(), 24u + 16u);
}

TEST(SweTier, DemoteAfterWindowWithHysteresis) {
    TierConfig c = Cfg(1);
    const int W = c.windowTicks;
    Field f(16, 16, 1000000);
    TierMask m(16, 16, c);
    auto slope = [&](int permille) { f.at(8, 8).depthUm = 1000000 + permille * 1000; };
    slope(600);
    int64_t t = 0;
    for (; t < 3; ++t) Step(m, t, f);
    ASSERT_EQ(m.tier(0), Tier::D3) << "K1 after 3 ticks";
    const int64_t promotedAt = m.lastChange(0);
    slope(300);                                                  // inside the band: neither promote nor demote
    for (; t < 600; ++t) Step(m, t, f);
    EXPECT_EQ(m.tier(0), Tier::D3);
    EXPECT_EQ(m.changes(0), 1);
    slope(100);                                                  // calm: demote exactly W ticks later
    const int64_t calmFrom = t;
    while (m.tier(0) == Tier::D3 && t < 2000) Step(m, t++, f);
    EXPECT_EQ(m.lastChange(0) - calmFrom, W - 1) << "the W-th calm tick demotes";
    EXPECT_GE(m.lastChange(0) - promotedAt, W);
    slope(300);                                                  // back into the band: stays 2D
    for (int64_t e = t + 600; t < e; ++t) Step(m, t, f);
    EXPECT_EQ(m.tier(0), Tier::D2);
    EXPECT_EQ(m.changes(0), 2);
    {   // never within W of promoting, even when calm at once
        Field g(16, 16, 1000000);
        TierMask q(16, 16, c);
        g.at(8, 8).depthUm = 1600000;
        for (int k = 0; k < 3; ++k) Step(q, k, g);
        ASSERT_EQ(q.tier(0), Tier::D3);
        const int64_t at = q.lastChange(0);
        g.at(8, 8).depthUm = 1000000;
        int64_t k = 3;
        while (q.tier(0) == Tier::D3 && k < 1000) Step(q, k++, g);
        EXPECT_GE(q.lastChange(0) - at, W);
    }
}

// The flip-flop gate (design 6 S-A): a jump at Fr ~ 3 drifting slowly; at most one promote or demote per tile per 10 s.
TEST(SweTier, NoFlipFlopDriftingJump) {
    TierConfig c = Cfg(1);
    {   // Fr oscillating 2.4 .. 3.6 at a fixed place (period 10 s): promotes once, never demotes (Fr stays over 2)
        Field f(64, 16, 300000);
        TierMask m(64, 16, c);
        for (int t = 0; t < 60 * 40; ++t) {
            const int ph = t % 400, tri = ph < 200 ? ph : 400 - ph;          // 0 .. 200 .. 0
            const int fr = 2400 + tri * 6;                                     // 2.4 .. 3.6
            const int u = (int)(fr * 1715 / 1000);                             // sqrt(g 0.3 m) = 1.715 m/s
            for (int j = 0; j < 16; ++j) {
                for (int i = 0; i < 64; ++i) { f.at(i, j).depthUm = i < 30 ? 300000 : 900000; f.at(i, j).uMmS = i < 30 ? u : 600; }
            }
            Step(m, t, f);
        }
        for (int q = 0; q < m.tileCount(); ++q) EXPECT_LE(m.changes(q), 1) << q;
        EXPECT_EQ(m.tier(1), Tier::D3);
    }
    {   // a jump drifting upstream at 1 column per second: each tile promotes once as it comes and demotes once after
        Field f(128, 16);
        TierMask m(128, 16, c);
        int changes = 0;
        for (int t = 0; t < 120 * 40; ++t) {
            const int x = 120 - t / 40;                                         // the jump's face: x - 1 | x
            for (int j = 0; j < 16; ++j)
                for (int i = 0; i < 128; ++i) {
                    const bool upstream = i < x;
                    f.at(i, j).depthUm = upstream ? 300000 : 1000000;
                    f.at(i, j).uMmS = upstream ? 5500 : 300;                    // Fr 3.2 into a deep, slow pool
                }
            Step(m, t, f);
        }
        for (int q = 0; q < m.tileCount(); ++q) {
            EXPECT_LE(m.changes(q), 2) << q;                                    // 120 s: far under 1 per 10 s
            changes += m.changes(q);
        }
        std::printf("[ swe tier ] drifting jump: %d tier changes over 8 tiles in 120 s, %lld promotions, %lld demotions\n",
                    changes, (long long)m.promotions(), (long long)m.demotions());
        EXPECT_GT(m.demotions(), 0) << "the pool behind the jump goes back to 2D";
    }
}

// ---- Hybrid: a lake at rest round-trips 2D -> 3D -> 2D bit-exact; a drop splashes in 3D and demotes ----
Terrain3 LakeTerrain(int n, int nz) {
    Terrain3 t(n, n, nz);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            const int g = ((i / 5) + (j / 7)) % 3;                // a bed of 0-2 m steps
            for (int k = 0; k < g; ++k) t.set(i, j, k, true);
        }
    for (int k = 0; k < nz; ++k) t.set(30, 30, k, true);          // a rock pillar
    return t;
}

std::unique_ptr<Hybrid> Lake(int64_t levelUm, const TierConfig& tc = TierConfig{}) {
    Config c2;
    c2.tileSize = 16;
    Config3 c3;
    auto h = std::make_unique<Hybrid>(c2, c3, LakeTerrain(64, 8), tc);
    for (int j = 0; j < 64; ++j)
        for (int i = 0; i < 64; ++i) h->setDepthUm(i, j, (int32_t)std::max<int64_t>(0, levelUm - h->bedUm(i, j)));
    h->evaluate();
    return h;
}

TEST(SweHybrid, LakeRoundTripBitExact) {
    auto h = Lake(3500000);
    for (int t = 0; t < 4; ++t) h->tick();
    ASSERT_FALSE(h->hasBox()) << "a lake at rest triggers nothing";
    const uint64_t h2 = h->g.stateHash();
    const int64_t tot = h->totalUm();
    std::vector<int32_t> depth;
    for (int j = 0; j < 64; ++j)
        for (int i = 0; i < 64; ++i) depth.push_back(h->g.depthUm(i, j));
    h->receiveDrop(20, 20, 21, 21, 0);                           // an event with nothing in it: promotes, changes nothing
    h->tick();
    ASSERT_TRUE(h->hasBox());
    EXPECT_EQ(h->mask.count(Tier::D3), 9);
    EXPECT_EQ(h->boxX(), 0);
    int64_t in3 = h->cells()->totalUm();
    EXPECT_GT(in3, 0);
    EXPECT_EQ(h->totalUm(), tot);
    int64_t ticks3 = 0;
    while (h->hasBox() && ticks3 < 2000) { h->tick(); ++ticks3; }
    std::printf("[ swe hybrid ] lake round trip: %.1f m^3 in 3D for %lld ticks; ledger %lld, seam %lld; rebuilds %d\n",
                in3 * 1e-6, (long long)ticks3, (long long)h->worstLedgerUm(), (long long)h->g.ledger().seam, h->rebuilds());
    EXPECT_FALSE(h->hasBox()) << "the lake demotes after the window";
    EXPECT_GE(ticks3, TierConfig{}.windowTicks - 1);
    EXPECT_EQ(h->worstLedgerUm(), 0);
    EXPECT_EQ(h->g.ledger().seam, 0) << "everything that went to 3D came back";
    EXPECT_EQ(h->totalUm(), tot);
    std::vector<int32_t> after;
    for (int j = 0; j < 64; ++j)
        for (int i = 0; i < 64; ++i) after.push_back(h->g.depthUm(i, j));
    EXPECT_EQ(after, depth) << "every column's depth bit-exact";
    EXPECT_EQ(h->g.stateHash(), h2) << "depths and face velocities bit-exact";
    for (int q = 0; q < h->mask.tileCount(); ++q) EXPECT_LE(h->mask.changes(q), 2);
}

// (#5434) A 140 m deep lake at rest with a shelf 120 m high along its west edge. The column blocked out under a box had a bed
// of 100 m, so the water beside the box poured over that "wall" (seed 42's lake 421, 239 m: 49 m/s after 1 s), and a real bed
// over 100 m was cut to 100 m. A box in the lake must change nothing: no depth, no velocity, in the box and beside it.
TEST(SweHybrid, LakeOver100mStaysAtRest) {
    constexpr int n = 24, nz = 143, shelfK = 120;
    constexpr int64_t level = 140200000;
    Terrain3 t(n, n, nz);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < 4; ++i)
            for (int k = 0; k < shelfK; ++k) t.set(i, j, k, true);
    Config c2; c2.tileSize = 4;
    TierConfig tc; tc.tileSize = 4; tc.windowTicks = 1000000000; tc.steadyCloseTicks = 0; tc.maxCells3 = 0;   // the box never demotes
    Hybrid h(c2, Config3{}, t, tc);
    EXPECT_EQ(h.g.bedUm(0, 0), shelfK * 1000000) << "a real bed over 100 m keeps its height";
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) h.setDepthUm(i, j, (int32_t)(level - h.bedUm(i, j)));
    h.evaluate();
    for (int s = 0; s < 4; ++s) h.tick();
    ASSERT_FALSE(h.hasBox()) << "a lake at rest triggers nothing";
    const int64_t total = h.totalUm();
    h.receiveDrop(12, 12, 13, 13, 0);                              // nothing in it: makes a box, changes no water
    int64_t off = 0, v3 = 0, v2 = 0;
    for (int s = 0; s < 80 && off < 1000000; ++s) {                // 2 s; stops once a column is 1 m off
        h.tick();
        ASSERT_EQ(h.boxCount(), 1);
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
                off = std::max(off, std::abs(h.bedUm(i, j) + h.columnWaterUm(i, j) - level));
                if (h.boxAt(i, j) < 0) v2 = std::max<int64_t>(v2, h.g.speedMmS(i, j));
            }
        const Cells& c = *h.cells();
        for (int k = 0; k < c.nz(); ++k)
            for (int j = 0; j < c.ny(); ++j)
                for (int i = 0; i < c.nx(); ++i)
                    for (int a = 0; a < 3; ++a) v3 = std::max(v3, std::abs(c.velE9(i, j, k, a)));
    }
    EXPECT_GT(h.boxX(), 4) << "2D columns on every side of the box";
    EXPECT_LT(h.boxX() + h.cells()->nx(), n);
    std::printf("[ swe hybrid ] 140 m lake: level off by at most %lld um, max speed %lld mm/s in 2D, %.6f m/s in 3D\n",
                (long long)off, (long long)v2, v3 * 1e-9);
    EXPECT_EQ(off, 0) << "every column keeps the lake's level";
    EXPECT_EQ(v2, 0);
    EXPECT_EQ(v3, 0);
    EXPECT_EQ(h.totalUm(), total);
    EXPECT_EQ(h.worstLedgerUm(), 0);
}

TEST(SweHybrid, DropPromotesAtReceiptAppliesFourTicksLaterThenDemotes) {
    auto h = Lake(3500000);
    for (int t = 0; t < 4; ++t) h->tick();
    const int64_t tot = h->totalUm();
    const int64_t r = h->tickNo();
    const int64_t apply = h->receiveDrop(24, 24, 25, 25, 800000); // 4 x 0.8 m^3 of water
    EXPECT_EQ(apply, r + 4);
    h->tick();
    EXPECT_TRUE(h->hasBox()) << "promoted at receipt";
    while (h->tickNo() < apply) {
        EXPECT_EQ(h->totalUm(), tot) << "not applied before T + 4";
        h->tick();
    }
    EXPECT_EQ(h->totalUm(), tot);
    h->tick();                                                   // the tick numbered T + 4
    EXPECT_EQ(h->totalUm(), tot + 4 * 800000) << "applied at T + 4";
    int64_t t = 0, firstGone = -1;
    for (; t < 90 * 40; ++t) {
        h->tick();
        if (!h->hasBox() && firstGone < 0) firstGone = t;
    }
    std::printf("[ swe hybrid ] drop: box gone after %.2f s, rebuilds %d, promotions %lld, demotions %lld, ledger %lld\n",
                firstGone / 40.0, h->rebuilds(), (long long)h->mask.promotions(), (long long)h->mask.demotions(),
                (long long)h->worstLedgerUm());
    EXPECT_EQ(h->worstLedgerUm(), 0);
    EXPECT_EQ(h->totalUm(), tot + 4 * 800000);
    EXPECT_GE(firstGone, 0) << "the splash settles and the tiles demote";
    EXPECT_FALSE(h->hasBox());
    for (int q = 0; q < h->mask.tileCount(); ++q) EXPECT_LE(h->mask.changes(q), 2) << q;
}

// (#4176 G seam) A lake promoted by an empty event, then one column's water rearranged in its cells: its bottom cell
// 6 cm under the suction limit, the 6 cm on its top cell. The probe reads the column's volume from the bed (pass n's
// stopped at the underfilled cell: 1 cell + 0.94 m), and the demote gives every column exactly its cells' water.
struct UnderfilledLake {
    std::unique_ptr<Hybrid> h;
    int i = 0, j = 0, kb = 0, kTop = 0;
    explicit UnderfilledLake(TierConfig tc) {
        tc.regionHoldTicks = 0;                                   // no hold: the box goes when its tiles go
        h = Lake(3500000, tc);
        h->tick();
        h->receiveDrop(20, 20, 21, 21, 0);
        h->tick();
        Cells& c = *h->cells();
        i = 20; j = 20;                                           // bed 0 + ((20/5)+(20/7)) % 3 = 0: cells 0-2 full, 3 half
        kb = h->terrain().groundK(i, j);
        const int ci = i - h->boxX(), cj = j - h->boxY();
        kTop = 3;
        EXPECT_EQ(kb, 0);
        EXPECT_EQ(c.fillUm(ci, cj, kb), c.capUm());
        EXPECT_EQ(c.fillUm(ci, cj, kTop), 500000);
        c.setFillUm(ci, cj, kb, c.capUm() - 60000);               // under cap - tension (5 cm)
        c.setFillUm(ci, cj, kTop, 560000);
    }
};

TEST(SweHybrid, ProbeAndDemoteUseTheColumnVolume) {
    TierConfig tc;
    tc.shrinkStepUm = 0;                                          // the demote itself, unconditional
    UnderfilledLake L(tc);
    Hybrid& h = *L.h;
    ASSERT_TRUE(h.hasBox());
    EXPECT_EQ(h.probe(L.i, L.j).depthUm, 3500000) << "the run goes on through the underfilled cell";
    EXPECT_FALSE(h.probe(L.i, L.j).hidden);
    EXPECT_EQ(h.columnWaterUm(L.i, L.j), 3500000);
    const int64_t tot = h.totalUm();
    std::vector<int64_t> want;
    for (int j = 0; j < 64; ++j)
        for (int i = 0; i < 64; ++i) want.push_back(h.columnWaterUm(i, j));
    for (int t = 0; t < h.mask.tileCount(); ++t) h.mask.forceTier(t, Tier::D2);
    h.evaluate();                                                 // every tile 2D, no hold: the box goes
    ASSERT_FALSE(h.hasBox());
    for (int j = 0; j < 64; ++j)
        for (int i = 0; i < 64; ++i) EXPECT_EQ(h.g.depthUm(i, j), want[(size_t)j * 64 + i]) << i << "," << j;
    EXPECT_EQ(h.g.depthUm(L.i, L.j), 3500000) << "h = volume / area, not the probe's run";
    EXPECT_EQ(h.totalUm(), tot);
    EXPECT_EQ(h.massErrorUm(), 0);
    EXPECT_EQ(h.seamErrorUm(), 0);
}

TEST(SweHybrid, ShrinkRefusedOverTheSeamStepGate) {
    UnderfilledLake L(TierConfig{});                              // shrinkStepUm 10 mm
    Hybrid& h = *L.h;
    ASSERT_TRUE(h.hasBox());
    const int bx = h.boxX(), by = h.boxY(), nx = h.cells()->nx(), ny = h.cells()->ny();
    Cells& c = *h.cells();
    const int ci = L.i - bx, cj = L.j - by;
    c.setFillUm(ci, cj, L.kTop, 560000 + 50000);                  // the column 5 cm over its neighbours
    const int64_t tot = h.totalUm();
    for (int t = 0; t < h.mask.tileCount(); ++t) h.mask.forceTier(t, Tier::D2);
    h.evaluate();
    ASSERT_TRUE(h.hasBox()) << "demoting would leave a 5 cm step: the box stays";
    EXPECT_EQ(h.boxX(), bx); EXPECT_EQ(h.boxY(), by);
    EXPECT_EQ(h.cells()->nx(), nx); EXPECT_EQ(h.cells()->ny(), ny);
    EXPECT_EQ(h.cells(), &c) << "kept, not rebuilt";
    EXPECT_EQ(h.mask.count(Tier::D3), (nx / 16) * (ny / 16)) << "the mask follows the box";
    EXPECT_EQ(h.shrinkRefusals(), 1);
    c.setFillUm(ci, cj, L.kTop, 560000 + 8000);                   // 8 mm: within the gate
    const int64_t tot2 = h.totalUm();
    EXPECT_EQ(tot2, tot - 42000);
    for (int t = 0; t < h.mask.tileCount(); ++t) h.mask.forceTier(t, Tier::D2);
    h.evaluate();
    EXPECT_FALSE(h.hasBox()) << "within the gate the box goes";
    EXPECT_EQ(h.shrinkRefusals(), 1);
    EXPECT_EQ(h.g.depthUm(L.i, L.j), 3508000);
    EXPECT_EQ(h.totalUm(), tot2);
    EXPECT_EQ(h.massErrorUm(), 0);
    EXPECT_EQ(h.seamErrorUm(), 0);
}

// (#4176 S0 seam pump) A flat 5.2 m lake at rest across an open lateral seam: the east half of a 40 x 30 lake on a
// flat bed is a held 3D box (columns 20..39: the drop's tiles and their halo), the west half 2D with a bump of bumpUm on
// its 4 westmost columns. The bump runs as a seiche (about 10 s; with 5 cm +-5 to 10 mm in each half's mean level, as in
// an all-2D lake), so the box's mean level is read averaged over 20 s, and over the last 60 s. Before the fix in
// Cells::passFaces (drowned side ports took inflow at their own remembered velocity) the box pumped itself up through
// the seam: 5.205 -> 5.326 m in 90 s with the 5 cm bump (mean over the last 60 s 122 mm over the level, |vz| 0.71 m/s).
struct SeamLakeResult {
    double worstAvg = 0, vz = 0, lateAvg = 0;
    int crossings = 0;                                  // ticks the 2D surface next to the seam crossed 5.0 m (a cell top)
    double worstBox = 0, vzStep = 0;                    // worst 1 s mean off the level; worst tick-to-tick change of |vz| max (m/s)
    std::vector<double> series;                         // the box's (twoD: columns 20..39) mean level, every second
    bool held = true;                                   // one box over columns 20..39 at every sample
    int64_t mass = 0;
    uint64_t hash = 0;
};
SeamLakeResult SeamLake(int32_t bumpUm, int seconds, JobSystem* js, bool verbose, int64_t levelUm = 5200000,
                        bool stepStats = false, bool twoD = false) {
    Terrain3 t(40, 30, 8);
    Config c2; c2.tileSize = 4;
    TierConfig tc; tc.tileSize = 4; tc.windowTicks = 1000000000; tc.steadyCloseTicks = 0;  // the box never demotes
    auto h = std::make_unique<Hybrid>(c2, Config3{}, t, tc);
    h->setJobs(js);
    for (int j = 0; j < 30; ++j)
        for (int i = 0; i < 40; ++i) h->setDepthUm(i, j, (int32_t)(levelUm + (i < 4 ? bumpUm : 0)));
    h->evaluate();
    if (!twoD) h->receiveDrop(24, 0, 39, 29, 0);                  // twoD: the same lake all 2D (a reference)
    const double level = (levelUm + bumpUm * 4.0 / 40) * 1e-6;     // the whole lake's mean level
    SeamLakeResult r;
    std::vector<double> box;                                      // the box's mean level, every second
    double lateSum = 0;
    int lateN = 0;
    int64_t vzPrev = 0;
    bool over = false;
    for (int s = 1; s <= seconds; ++s) {
        for (int q = 0; q < 40; ++q) {
            h->tick();
            if (!stepStats) continue;
            int64_t vt = 0;
            for (int j = 0; j < 30; ++j)
                for (int i = 20; i < 40; ++i) vt = std::max<int64_t>(vt, h->probe(i, j).vzMaxMmS);
            if (s > 1 || q > 0) r.vzStep = std::max(r.vzStep, std::fabs((double)(vt - vzPrev)) * 1e-3);
            vzPrev = vt;
            const bool o = h->probe(19, 15).surfUm() >= 5000000;
            if ((s > 1 || q > 0) && o != over) ++r.crossings;
            over = o;
        }
        double v3 = 0; int n3 = 0; int64_t vz = 0;
        if (twoD) {                                               // the box's columns, 20..39, in 2D (flat bed at 0)
            for (int j = 0; j < 30; ++j)
                for (int i = 20; i < 40; ++i) { v3 += h->columnWaterUm(i, j) * 1e-6; ++n3; }
            r.held = r.held && h->boxCount() == 0 && n3 == 600;
        } else {
            for (int j = 0; j < 30; ++j)
                for (int i = 0; i < 40; ++i)
                    if (h->boxAt(i, j) >= 0) {
                        v3 += h->columnWaterUm(i, j) * 1e-6; ++n3;
                        vz = std::max<int64_t>(vz, h->probe(i, j).vzMaxMmS);
                        r.held = r.held && i >= 20;
                    }
            r.held = r.held && n3 == 600 && h->boxCount() == 1;
        }
        box.push_back(n3 ? v3 / n3 : 0);
        if (stepStats) r.worstBox = std::max(r.worstBox, std::fabs(box.back() - level));
        if (s >= 20) {
            double avg = 0;
            for (int q = s - 20; q < s; ++q) avg += box[(size_t)q];
            r.worstAvg = std::max(r.worstAvg, std::fabs(avg / 20 - level));
        }
        if (s > seconds / 2) { r.vz = std::max(r.vz, vz * 1e-3); lateSum += box.back(); ++lateN; }
        if (verbose && s % 20 == 0)
            std::printf("  seam lake %3d s: box %.4f m, 20 s mean %.4f m, vz max %.4f m/s\n", s, box.back(),
                        s >= 20 ? [&] { double x = 0; for (int q = s - 20; q < s; ++q) x += box[(size_t)q]; return x / 20; }() : 0.0,
                        vz * 1e-3);
    }
    r.series = box;
    r.lateAvg = lateN ? lateSum / lateN - level : 0;
    r.mass = h->worstLedgerUm();
    r.hash = h->stateHash();
    return r;
}

TEST(SweHybrid, SeamLakeHoldsLevel) {
    // A lake at rest, disturbed by 5 mm: the box holds the level within 1 mm all along, and is still. (0.22 mm; the old
    // port passed this too, 0.73 mm: the pump needs a larger wobble to start. The 5 cm check below is the one it fails.)
    const SeamLakeResult r = SeamLake(5000, 120, nullptr, false);
    std::printf("[ tier ] seam lake 5.2 m, 5 mm bump, 120 s: box level (20 s mean) off by at most %.3f mm, %.3f mm over the "
                "last 60 s, max |vz| %.4f m/s over the last 60 s\n", r.worstAvg * 1e3, r.lateAvg * 1e3, r.vz);
    EXPECT_TRUE(r.held) << "the box stays as it was put";
    EXPECT_LT(r.worstAvg, 0.001) << "the box holds the lake's level within 1 mm: nothing pumps through the seam";
    EXPECT_LT(r.vz, 0.01) << "at rest: |vz| under 1 cm/s";
    EXPECT_EQ(r.mass, 0);
    // The pump's repro, a 5 cm bump: the seiche settles to the lake's level (the box's mean over the last 60 s within
    // 1 mm: 0.07 mm, was 122 mm). Not gated: while the seiche is large (20-40 s) the box's 20 s mean stands up to 5.8 mm
    // over the level (an all-2D lake: 0.65 mm); |vz| is 1.4 cm/s at 20 s and 3 mm/s over the last 60 s.
    const SeamLakeResult b = SeamLake(50000, 120, nullptr, true);
    std::printf("[ tier ] seam lake 5.2 m, 5 cm bump, 120 s: box level (20 s mean) off by at most %.3f mm, %.3f mm over the "
                "last 60 s, max |vz| %.4f m/s over the last 60 s\n", b.worstAvg * 1e3, b.lateAvg * 1e3, b.vz);
    EXPECT_TRUE(b.held);
    EXPECT_LT(std::fabs(b.lateAvg), 0.001) << "the box settles at the lake's level";
    EXPECT_EQ(b.mass, 0);
    JobSystem js4(4), js8(8);
    const uint64_t h1 = SeamLake(50000, 20, nullptr, false).hash;
    EXPECT_EQ(SeamLake(50000, 20, &js4, false).hash, h1) << "4 threads";
    EXPECT_EQ(SeamLake(50000, 20, &js8, false).hash, h1) << "8 threads";
}

// Gate (#4176 S0, #4541): a lake whose level stands at a cell top (5.0 m: the top of layer 4 in 1 m cells), disturbed by
// a 3 cm bump: the 2D head at the seam crosses the side ports' drowned threshold (2D head over the cell top, the cell
// full to its suction limit) again and again. Switching there between the port's remembered free-surface inflow speed
// and the drowned one (passFaces `port`) must not kick the box. Before the momentum-consistent suction face (swe3d
// verticalAcc) the box's 1 s mean stood 37-63 mm off the level and |vz| stepped 0.07-0.5 m/s per tick; after it 3.6 mm
// (the seiche) and 0.002 m/s, with no blend at the threshold (a blend over a band under it was tried: no change).
// The level is checked against the same lake all in 2D, in two ways that a kick fails and the seiche passes:
// - the box's 1 s mean never stands further off the level than the all-2D lake's east half does, plus 2 mm (3.64 mm
//   against the 2D's own 4.15 mm);
// - the box's 20 s mean (about two seiche periods) follows the all-2D lake's within 2 mm.
// Not the 1 s means one against the other: the 2D seiche runs as a sharp front (the east half's mean flips +3 -> -3 mm
// within a second as it passes), the box's as a smoother wave arriving up to ~2 s apart, so second by second they
// differ by up to 5.9 mm with no offset at all (the 20 s means agree within ~0.2 mm). |vz| in the box changes by less
// than 2 cm/s from one tick to the next. Mass exact; the same hash on 1, 4 and 8 threads.
TEST(SweHybrid, SeamPortToggle) {
    const SeamLakeResult r = SeamLake(30000, 120, nullptr, false, 5000000, true);
    const SeamLakeResult ref = SeamLake(30000, 120, nullptr, false, 5000000, true, true);
    const size_t n = std::min(r.series.size(), ref.series.size());
    double off = 0, offAvg = 0;
    for (size_t q = 0; q < n; ++q) {
        off = std::max(off, std::fabs(r.series[q] - ref.series[q]));
        if (q + 1 < 20) continue;
        double d = 0;
        for (size_t w = q + 1 - 20; w <= q; ++w) d += r.series[w] - ref.series[w];
        offAvg = std::max(offAvg, std::fabs(d / 20));
    }
    std::printf("[ tier ] seam lake 5.0 m (cell top), 3 cm bump, 120 s: box 1 s mean off the lake's level by at most %.3f mm "
                "(the all-2D lake's own %.3f mm; 1 s means one against the other %.3f mm), 20 s mean off the all-2D lake's "
                "%.3f mm, max |vz| %.4f m/s, worst tick-to-tick change of |vz| %.4f m/s, %d crossings of the cell top\n",
                r.worstBox * 1e3, ref.worstBox * 1e3, off * 1e3, offAvg * 1e3, r.vz, r.vzStep, r.crossings);
    EXPECT_TRUE(r.held);
    EXPECT_TRUE(ref.held) << "the reference stays 2D";
    EXPECT_EQ(r.series.size(), ref.series.size());
    EXPECT_EQ(r.mass, 0);
    EXPECT_GT(ref.worstBox, 0.001) << "the reference moves: the all-2D seiche";
    EXPECT_LT(r.worstBox, ref.worstBox + 0.002) << "the box's 1 s mean stays within the all-2D seiche's swing plus 2 mm";
    EXPECT_LT(offAvg, 0.002) << "the box's 20 s mean follows the all-2D lake's within 2 mm";
    EXPECT_LT(r.vzStep, 0.02) << "no kick: |vz| steps under 2 cm/s per tick";
    JobSystem js4(4), js8(8);
    const uint64_t h1 = SeamLake(30000, 20, nullptr, false, 5000000).hash;
    EXPECT_EQ(SeamLake(30000, 20, &js4, false, 5000000).hash, h1) << "4 threads";
    EXPECT_EQ(SeamLake(30000, 20, &js8, false, 5000000).hash, h1) << "8 threads";
}

// The seam lake with the box in a corner (#4176 S0: scene G's corner slab): the box takes the north-east corner of the
// 40 x 30 lake (the drop over 24..39 x 16..29 and a tile of halo: columns 20..39 x 12..29), so it has a west and a south
// seam meeting at a corner; a 5 cm bump on the lake's west and south edges (4 columns or rows deep) runs a seiche
// against both. Max |v| and kinetic energy (sum of v^2 / 2 * fill, m^3/s^2 per m^2 of cell) over the box, every second.
struct CornerLakeResult {
    double vLate = 0, keEarly = 0, keLate = 0, worstLate = 0, meanLate = 0; // over the last half: max |v|, KE, worst column
                                                                           // and the box's mean level off the lake's; KE over the first half
    bool held = true;
    int64_t mass = 0;
    uint64_t hash = 0;
};
CornerLakeResult CornerLake(int seconds, JobSystem* js, int64_t levelUm = 5200000, int64_t bumpUm = 50000) {
    Terrain3 t(40, 30, 8);
    Config c2; c2.tileSize = 4;
    TierConfig tc; tc.tileSize = 4; tc.windowTicks = 1000000000; tc.steadyCloseTicks = 0;  // the box never demotes
    auto h = std::make_unique<Hybrid>(c2, Config3{}, t, tc);
    h->setJobs(js);
    int bumped = 0;
    for (int j = 0; j < 30; ++j)
        for (int i = 0; i < 40; ++i) {
            const bool b = i < 4 || j < 4;
            bumped += b;
            h->setDepthUm(i, j, (int32_t)(levelUm + (b ? bumpUm : 0)));
        }
    h->evaluate();
    h->receiveDrop(24, 16, 39, 29, 0);
    const double level = (levelUm + bumpUm * (double)bumped / 1200) * 1e-6;
    CornerLakeResult r;
    for (int s = 1; s <= seconds; ++s) {
        for (int q = 0; q < 40; ++q) h->tick();
        r.held = r.held && h->boxCount() == 1 && h->boxX() == 20 && h->boxY() == 12;
        if (!r.held) break;
        const Cells& cc = *h->cells();
        double vmax = 0, ke = 0, worst = 0, mean = 0;
        for (int j = 0; j < cc.ny(); ++j)
            for (int i = 0; i < cc.nx(); ++i) {
                worst = std::max(worst, std::fabs(h->columnWaterUm(20 + i, 12 + j) * 1e-6 - level));
                mean += (h->columnWaterUm(20 + i, 12 + j) * 1e-6 - level) / (cc.nx() * cc.ny());
                for (int k = 0; k < cc.nz(); ++k) {
                    if (cc.solid(i, j, k) || cc.fillUm(i, j, k) == 0) continue;
                    double v2 = 0;
                    for (int a = 0; a < 3; ++a) { const double v = cc.velE9(i, j, k, a) * 1e-9; v2 += v * v; }
                    vmax = std::max(vmax, std::sqrt(v2));
                    ke += 0.5 * v2 * cc.fillUm(i, j, k) * 1e-6;
                }
            }
        if (s > seconds / 2) { r.vLate = std::max(r.vLate, vmax); r.keLate = std::max(r.keLate, ke); r.worstLate = std::max(r.worstLate, worst);
                                r.meanLate = std::max(r.meanLate, std::fabs(mean)); }
        else r.keEarly = std::max(r.keEarly, ke);
    }
    r.mass = h->worstLedgerUm();
    r.hash = h->stateHash();
    return r;
}

// Gate (#4176 S0, the corner slab): the box in a corner of a 5.2 m lake (west and south seams), a 5 cm bump on the
// lake's west and south edges, 120 s. The seiche passes through both seams and dies away; no surface cell runs away:
// over the last 60 s the box's max |v| under 0.1 m/s and its kinetic energy smaller than over the first 60 s and under
// 0.5 (m^3/s^2 summed over the box; a cell moving at 1 m/s alone is ~0.1), every column within 1 cm of the lake's level.
// Before the side ports' inflow memory was advected from upwind (Cells::passFaces) a free-surface port took 2D water at
// rest in at full speed, so a loop (in at the surface, out below) gained energy every turn: in auto scene G a surface
// slab at the south seam ran at 3.6-4.0 m/s (box KE 250-306). Mass exact; the same hash on 1, 4 and 8 threads.
// This lake does not reproduce that runaway: without the advection it passes too (A/B, sandbox -O1: max |v| 0.053
// against 0.052 m/s, KE 0.18 both; also at 5.05 and 5.6 m and with a 30 cm bump). The runaway needs the flood's
// through-flow; SweScenesAuto.G_TwoStoreyFloodStudy's seam step gate guards it (42.0 mm before the advection and
// the seam momentum's mixing, 3.8 mm after).
// This one guards the corner itself (two seams meeting at a box corner stay quiet at rest).
TEST(SweHybrid, SeamCornerLakeStill) {
    const CornerLakeResult r = CornerLake(120, nullptr);
    std::printf("[ tier ] seam corner lake 5.2 m, 5 cm bump, 120 s: last 60 s max |v| %.4f m/s, KE %.4f (first 60 s %.4f), "
                "worst column %.3f mm, box mean level %.3f mm\n", r.vLate, r.keLate, r.keEarly, r.worstLate * 1e3, r.meanLate * 1e3);
    EXPECT_TRUE(r.held) << "one box over columns 20..39 x 12..29";
    EXPECT_LT(r.vLate, 0.1) << "no surface cell runs away";
    EXPECT_LT(r.keLate, r.keEarly) << "the seiche dies away";
    EXPECT_LT(r.keLate, 0.5);
    EXPECT_EQ(r.mass, 0);
    JobSystem js4(4), js8(8);
    const uint64_t h1 = CornerLake(20, nullptr).hash;
    EXPECT_EQ(CornerLake(20, &js4).hash, h1) << "4 threads";
    EXPECT_EQ(CornerLake(20, &js8).hash, h1) << "8 threads";
}

// (#5478) A 24 x 24 m lake, 40.2 m deep, 0.8 m of water dropped on 4 x 4 m of it, which makes a 16 x 16 m box with 2D water
// on every side. Kinetic energy over the box (as CornerLake's), its largest value over [5, 10) s, after the splash, and
// over the last 5 s.
struct DeepDropResult {
    double keEarly = 0, keLate = 0, vLate = 0;
    bool held = true;
    int64_t mass = 0;
    uint64_t hash = 0;
};
DeepDropResult DeepDrop(int seconds, JobSystem* js) {
    constexpr int n = 24, deep = 40;
    Terrain3 t(n, n, deep + 4);
    Config c2; c2.tileSize = 4;
    TierConfig tc; tc.tileSize = 4; tc.windowTicks = 1000000000; tc.steadyCloseTicks = 0;  // the box never demotes
    Hybrid h(c2, Config3{}, t, tc);
    h.setJobs(js);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) h.setDepthUm(i, j, deep * 1000000 + 200000);
    h.evaluate();
    h.receiveDrop(10, 10, 13, 13, 800000);
    DeepDropResult r;
    for (int s = 1; s <= seconds * 40; ++s) {
        h.tick();
        r.held = r.held && h.boxCount() == 1 && h.cells()->nx() == 16 && h.cells()->ny() == 16;
        if (!r.held) break;
        const bool early = s >= 5 * 40 && s < 10 * 40, late = s > (seconds - 5) * 40;
        if (s % 10 || !(early || late)) continue;
        const Cells& c = *h.cells();
        double ke = 0, vmax = 0;
        for (int k = 0; k < c.nz(); ++k)
            for (int j = 0; j < c.ny(); ++j)
                for (int i = 0; i < c.nx(); ++i) {
                    double v2 = 0;
                    for (int a = 0; a < 3; ++a) { const double v = c.velE9(i, j, k, a) * 1e-9; v2 += v * v; }
                    ke += 0.5 * v2 * c.fillUm(i, j, k) * 1e-6;
                    if (c.fillUm(i, j, k) >= 10000) vmax = std::max(vmax, std::sqrt(v2));
                }
        if (early) r.keEarly = std::max(r.keEarly, ke);
        if (late) { r.keLate = std::max(r.keLate, ke); r.vLate = std::max(r.vLate, vmax); }
    }
    r.mass = h.worstLedgerUm();
    r.hash = h.stateHash();
    return r;
}

// Gate (#5478): the waves of that drop die away. While the box's ports pushed against the 2D surface after the grid's
// substep (Coupled::readHeads) the seam fed them: the box's kinetic energy fell to 1.2 at 10 s, then grew to 86 at 20 s and
// 615 at 25 s, and the lake blew up at 32 s (54 m/s at 35 s). Mass exact; the same hash on 1, 4 and 8 threads.
TEST(SweHybrid, DeepLakeSettlesAfterADrop) {
    const DeepDropResult r = DeepDrop(25, nullptr);
    std::printf("[ tier ] 40 m lake, 0.8 m drop, 25 s: box KE %.4f at most over 5-10 s, %.4f over the last 5 s, max |v| %.4f m/s "
                "over the last 5 s\n", r.keEarly, r.keLate, r.vLate);
    EXPECT_TRUE(r.held) << "one box of 16 x 16 columns all along: no wave made it grow";
    EXPECT_GT(r.keEarly, 0);
    EXPECT_LT(r.keLate, r.keEarly) << "the waves die away";
    EXPECT_EQ(r.mass, 0);
    JobSystem js4(4), js8(8);
    const uint64_t h1 = DeepDrop(4, nullptr).hash;
    EXPECT_EQ(DeepDrop(4, &js4).hash, h1) << "4 threads";
    EXPECT_EQ(DeepDrop(4, &js8).hash, h1) << "8 threads";
}

TEST(SweHybrid, HashesOneFourEight) {
    JobSystem js4(4), js8(8);
    auto run = [](JobSystem* js) {
        auto h = Lake(3500000);
        h->setJobs(js);
        for (int t = 0; t < 4; ++t) h->tick();
        h->receiveDrop(24, 24, 25, 25, 800000);
        for (int t = 0; t < 400; ++t) h->tick();
        EXPECT_EQ(h->worstLedgerUm(), 0);
        return h->stateHash();
    };
    uint64_t a = run(nullptr), b = run(&js4), c = run(&js8);
    std::printf("[ swe hybrid ] drop hash after 10 s: 1 thread %016llx, 4 %016llx, 8 %016llx\n", (unsigned long long)a,
                (unsigned long long)b, (unsigned long long)c);
    EXPECT_EQ(b, a);
    EXPECT_EQ(c, a);
}

// (#4908) Grid and Cells remember their stateHash while nothing changed. A lake at rest (every tile asleep), a drop that
// builds a box (2D tiles and 3D rows awake and asleep), a source that runs and stops and a second drop: the hash must be
// the full walk's at every check, every tick (1 thread) and every 40 ticks as lockstep asks (1, 4, 8 threads), and the
// final hash the same in all four runs. The run has checks with the whole grid asleep (no walk) and awake ones after them.
TEST(SweHybrid, StateHashMemoMatchesFullWalk) {
    struct R { uint64_t hash = 0; int hits = 0, walks = 0, wakes = 0, bad = 0, awakeAtHit = 0; };
    auto run = [](JobSystem* js, int every) {
        auto h = Lake(3500000);
        h->setJobs(js);
        R r;
        bool lastHit = false;
        for (int k = 0; k < 720; ++k) {
            if (k == 100) h->receiveDrop(24, 24, 25, 25, 800000);
            if (k == 150) h->setSourceMm3s(10, 50, 40000000);
            if (k == 300) h->setSourceMm3s(10, 50, 0);
            if (k == 640) h->receiveDrop(50, 12, 51, 13, 600000);
            h->tick();
            if (k % every) continue;
            const int64_t w = h->g.hashWords();
            const uint64_t a = h->stateHash();
            const bool hit = h->g.hashWords() == w;
            if (hit) { ++r.hits; r.awakeAtHit += h->g.awakeTiles(); }
            else { ++r.walks; r.wakes += lastHit ? 1 : 0; }
            lastHit = hit;
            if (a != h->stateHashFull() && r.bad++ < 5) ADD_FAILURE() << "memo differs from the walk at tick " << k;
            if (h->hasBox() && h->cells()->stateHash() != h->cells()->stateHashFull() && r.bad++ < 5)
                ADD_FAILURE() << "box memo differs at tick " << k;
        }
        EXPECT_EQ(h->worstLedgerUm(), 0);
        EXPECT_GT(h->rebuilds(), 0) << "the drops built a box";
        r.hash = h->stateHash();
        return r;
    };
    JobSystem js4(4), js8(8);
    const R e = run(nullptr, 1), a = run(nullptr, 40), b = run(&js4, 40), c = run(&js8, 40);
    std::printf("[ swe hybrid ] hash memo: every tick %d checks without a walk, %d with (%d after a sleep); every 40 ticks "
                "%d / %d; hash %016llx\n", e.hits, e.walks, e.wakes, a.hits, a.walks, (unsigned long long)e.hash);
    for (const R* r : { &e, &a, &b, &c }) {
        EXPECT_EQ(r->bad, 0);
        EXPECT_EQ(r->awakeAtHit, 0) << "no walk only with every tile asleep";
        EXPECT_EQ(r->hash, e.hash) << "the hash checks change nothing; 1, 4, 8 threads agree";
    }
    EXPECT_GT(e.hits, 0) << "the lake slept";
    EXPECT_GT(e.wakes, 0) << "and woke";
    EXPECT_GT(a.hits, 0);
    EXPECT_GT(a.wakes, 0);
}

// (#4901) evaluate() reads each column's bed, lid and source flag from per-column caches filled at construction and by
// setSourceMm3s, not from a walk of the terrain's layers and of the source list per column per tick. The probes must be
// what the walk gives, and the run bit-identical: a lake on stepped beds with a roof (finite lids), a pillar (all rock),
// a source that runs and is stopped, and a drop that promotes and demotes. Every tick every column's probe is checked
// against the terrain walk and the source list; the hash is pinned to the value before the caches (1, 4 and 8 threads).
TEST(SweHybrid, EvaluateCachesBitIdentical) {
    auto run = [](JobSystem* js, bool check) {
        Terrain3 t = LakeTerrain(64, 8);
        for (int j = 40; j < 52; ++j)
            for (int i = 40; i < 52; ++i) t.set(i, j, 6, true);  // a roof at 6 m over a 12 x 12 patch
        Config c2;
        c2.tileSize = 16;
        auto h = std::make_unique<Hybrid>(c2, Config3{}, t, TierConfig{});
        h->setJobs(js);
        for (int j = 0; j < 64; ++j)
            for (int i = 0; i < 64; ++i) h->setDepthUm(i, j, (int32_t)std::max<int64_t>(0, 3500000 - h->bedUm(i, j)));
        h->evaluate();
        const int64_t cap = (int64_t)Config3{}.cellMm * 1000;
        int bad = 0;
        auto verify = [&](int si, int sj, bool srcOn) {
            for (int j = 0; j < 64; ++j)
                for (int i = 0; i < 64; ++i) {
                    const ColumnProbe p = h->probe(i, j);
                    const int kb = t.groundK(i, j), kl = t.lidK(i, j);
                    const bool ok = p.bedUm == kb * cap && p.lidUm == (kl < t.nz ? kl * cap : INT64_MAX) &&
                                    p.source == (srcOn && i == si && j == sj);
                    if (!ok && bad++ < 5) ADD_FAILURE() << "probe (" << i << "," << j << ") differs from the terrain walk";
                }
        };
        int64_t tot = h->totalUm();
        for (int k = 0; k < 600; ++k) {
            if (k == 4) h->receiveDrop(24, 24, 25, 25, 800000);
            if (k == 10) h->setSourceMm3s(44, 44, 40000000);       // under the roof
            if (k == 300) h->setSourceMm3s(44, 44, 0);
            h->tick();
            if (check && k % 7 == 0) verify(44, 44, k >= 10 && k < 300);
        }
        tot = h->totalUm() - tot;
        EXPECT_EQ(h->worstLedgerUm(), 0);
        EXPECT_GT(h->rebuilds(), 0) << "the drop built a box";
        EXPECT_GT(tot, 0) << "the drop and the source added water";
        return h->stateHash();
    };
    JobSystem js4(4), js8(8);
    const uint64_t a = run(nullptr, true), b = run(&js4, false), c = run(&js8, false);
    std::printf("[ swe hybrid ] evaluate caches: hash after 15 s: 1 thread %016llx, 4 %016llx, 8 %016llx\n",
                (unsigned long long)a, (unsigned long long)b, (unsigned long long)c);
    EXPECT_EQ(b, a) << "4 threads";
    EXPECT_EQ(c, a) << "8 threads";
    // pinned (Linux -O1), under #4908's per-block / per-row hash. Recorded again for #5365 (faces keep a remainder) and
    // #5478 (the ports read the 2D surface before the grid's substep: every run with a box changes) and #6010 (the shear on
    // water the 2D side sends in is bounded by its speed: a run whose box takes in 2D water changes) and #6647 (entering
    // water takes the outside column's speed along the edge: a run whose box takes in 2D water changes), so it guards
    // against later changes of the state; the first pin was the state before the caches (staging adc690696).
    EXPECT_EQ(a, 0x2cb05e569a3cfc10ull) << std::hex << "pinned (#6647: the along-edge speed); got 0x" << a;
}

// (#4901) What evaluate() costs on a resting lake, 320 x 320 columns (102k) and 32 layers, all 2D and asleep. Gated in
// work: once the lake sleeps a tick probes no column and scans no tile (the cross-tick caches), and the water does not
// change. The time per call, with the caches and without (setEvalCache(false): every column, every tile), is printed,
// not gated (time it in a release build, RB_RELEASE=1; an -O1 build's ms say little).
TEST(SweHybrid, EvaluateCostRestingLake) {
    const int n = 320, nz = 32;
    Terrain3 t(n, n, nz);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i)
            for (int k = 0; k < ((i / 5) + (j / 7)) % 3; ++k) t.set(i, j, k, true);
    Config c2;
    c2.tileSize = 16;
    auto h = std::make_unique<Hybrid>(c2, Config3{}, t, TierConfig{});
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) h->setDepthUm(i, j, (int32_t)std::max<int64_t>(0, 3500000 - h->bedUm(i, j)));
    h->evaluate();
    for (int k = 0; k < 8; ++k) h->tick();
    ASSERT_FALSE(h->hasBox());
    const uint64_t before = h->g.stateHash();
    const int64_t p0 = h->probedColumns(), s0 = h->mask.tilesScanned();
    for (int k = 0; k < 8; ++k) h->tick();
    const int64_t probed = h->probedColumns() - p0, scanned = h->mask.tilesScanned() - s0;
    const int reps = 40;
    auto timeIt = [&]() {
        const auto t0 = std::chrono::steady_clock::now();
        for (int k = 0; k < reps; ++k) h->evaluate();
        return std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count() / reps;
    };
    const double us = timeIt();
    h->setEvalCache(false);
    const int64_t p1 = h->probedColumns(), s1 = h->mask.tilesScanned();
    const double usFull = timeIt();
    const int64_t probedFull = (h->probedColumns() - p1) / reps, scannedFull = (h->mask.tilesScanned() - s1) / reps;
    std::printf("[ swe hybrid ] evaluate on a resting lake, %d x %d columns, %d layers, %d awake tiles: 8 ticks probed %lld "
                "columns and scanned %lld tiles (without the caches %lld and %lld per evaluate); %.1f us per call, %.1f "
                "without the caches\n", n, n, nz, h->g.awakeTiles(), (long long)probed, (long long)scanned,
                (long long)probedFull, (long long)scannedFull, us, usFull);
    EXPECT_EQ(h->g.awakeTiles(), 0) << "the lake sleeps";
    EXPECT_EQ(probed, 0) << "a sleeping lake's columns are not probed again";
    EXPECT_EQ(scanned, 0) << "nor its tiles scanned";
    EXPECT_EQ(probedFull, (int64_t)n * n);
    EXPECT_EQ(scannedFull, (int64_t)h->mask.tileCount());
    EXPECT_FALSE(h->hasBox());
    EXPECT_EQ(h->g.stateHash(), before) << "evaluate on a resting lake changes no water";
}

// (#4901) What evaluate() costs beside a box at rest: a 192 x 192 x 32 lake 3.7 m deep with a 4 m roof over 64 x 64
// columns, so the roof's tiles (G1, freeboard 0.3 m) and their halo stay 3D for good, a 96 x 96 box. Once box and lake
// sleep, a tick probes no column (a box column is probed again only when its row of cells changed) and scans no tile;
// before, every column of the box was probed every tick. The run is the one without the caches tick for tick, and the
// same on 4 and 8 threads. Printed, not gated: the time per evaluate with the caches, and without them on 1, 4 and 8 threads
// (probes and scans run per tile on the pool; time it in a release build, RB_RELEASE=1).
TEST(SweHybrid, EvaluateCostRestingBox) {
    const int n = 192, nz = 32;
    auto make = [&](bool cache, JobSystem* js) {
        Terrain3 t(n, n, nz);
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
                for (int k = 0; k < ((i / 5) + (j / 7)) % 3; ++k) t.set(i, j, k, true);
                if (i >= 64 && i < 128 && j >= 64 && j < 128) t.set(i, j, 4, true);
            }
        Config c2;
        c2.tileSize = 16;
        TierConfig tc;
        tc.maxCells3 = 0;                                        // the roof's box is 96 x 96 columns, over the default cap
        auto h = std::make_unique<Hybrid>(c2, Config3{}, t, tc);
        h->setJobs(js);
        h->setEvalCache(cache);
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) h->setDepthUm(i, j, (int32_t)std::max<int64_t>(0, 3700000 - h->bedUm(i, j)));
        h->evaluate();
        return h;
    };
    JobSystem js4(4), js8(8);
    auto h = make(true, nullptr), f = make(false, nullptr), m = make(true, &js4), e = make(true, &js8);
    int bad = 0;
    for (int k = 0; k < 40; ++k) {
        h->tick(); f->tick(); m->tick(); e->tick();
        if ((h->stateHash() != f->stateHash() || h->stateHash() != m->stateHash() || h->stateHash() != e->stateHash()) &&
            bad++ < 5)
            ADD_FAILURE() << "hash differs from the run without the caches or on 4 or 8 threads at tick " << k;
    }
    e.reset();
    ASSERT_TRUE(h->hasBox());
    const int boxCols = (h->cells()->nx()) * (h->cells()->ny());
    const int64_t p0 = h->probedColumns(), s0 = h->mask.tilesScanned();
    for (int k = 0; k < 8; ++k) {
        h->tick(); f->tick();
        if (h->stateHash() != f->stateHash() && bad++ < 5) ADD_FAILURE() << "hash differs at rest, tick " << k;
    }
    const uint64_t water = h->g.stateHash() ^ h->cells()->stateHash();
    const int64_t probed = h->probedColumns() - p0, scanned = h->mask.tilesScanned() - s0;
    const int reps = 40;
    auto timeIt = [&](Hybrid& x) {
        const auto t0 = std::chrono::steady_clock::now();
        for (int k = 0; k < reps; ++k) x.evaluate();
        return std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count() / reps;
    };
    const double us = timeIt(*h);
    const double full1 = timeIt(*f);
    f->setJobs(&js4);
    const double full4 = timeIt(*f);
    f->setJobs(&js8);
    const double full8 = timeIt(*f);
    std::printf("[ swe hybrid ] evaluate beside a box at rest, %d x %d columns, %d layers, box %d x %d, %d awake rows, %d "
                "awake tiles: 8 ticks probed %lld columns and scanned %lld tiles (the box's columns every tick before: %d); "
                "%.1f us per call; without the caches %.1f us on 1 thread, %.1f on 4, %.1f on 8\n", n, n, nz,
                h->cells()->nx(), h->cells()->ny(), h->cells()->awakeRows(), h->g.awakeTiles(), (long long)probed,
                (long long)scanned, boxCols, us, full1, full4, full8);
    EXPECT_EQ(bad, 0);
    EXPECT_EQ(h->worstLedgerUm(), 0);
    EXPECT_EQ(h->boxCount(), 1);
    EXPECT_EQ(h->cells()->awakeRows(), 0) << "the box sleeps";
    EXPECT_EQ(h->g.awakeTiles(), 0) << "the lake sleeps";
    EXPECT_EQ(probed, 0) << "a sleeping box's columns are not probed again";
    EXPECT_EQ(scanned, 0) << "nor its tiles scanned";
    EXPECT_EQ(h->g.stateHash() ^ h->cells()->stateHash(), water) << "evaluate at rest changes no water";
}

// (#6640) Probe only: Hybrid::tick's substeps, ledger checks and evaluate are separate profiler zones, and timing
// changes no water. The roofed box below opens one 3D box, so all three zones run.
TEST(SweHybrid, TickZonesSplitSubsteps) {
    auto make = [&](bool timed) {
        const int n = 96, nz = 32;
        Terrain3 t(n, n, nz);
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
                for (int k = 0; k < ((i / 5) + (j / 7)) % 3; ++k) t.set(i, j, k, true);
                if (i >= 32 && i < 64 && j >= 32 && j < 64) t.set(i, j, 4, true);
            }
        Config c2;
        c2.tileSize = 16;
        TierConfig tc;
        tc.maxCells3 = 0;
        auto h = std::make_unique<Hybrid>(c2, Config3{}, t, tc);
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) h->setDepthUm(i, j, (int32_t)std::max<int64_t>(0, 3700000 - h->bedUm(i, j)));
        h->evaluate();
        Profiler_Enable(timed);
        if (timed) Profiler_Reset();
        for (int k = 0; k < 10; ++k) h->tick();
        if (timed) PROFILE_FRAME(); // drain the ring into zone stats while still enabled (queries return -1 once off)
        else Profiler_Enable(false);
        return h;
    };
    auto plain = make(false);
    auto timed = make(true);
    EXPECT_TRUE(timed->hasBox());
    EXPECT_EQ(plain->stateHash(), timed->stateHash());
    EXPECT_GE(Profiler_ZoneMeanMs("swe: tick substeps"), 0.0);
    EXPECT_GE(Profiler_ZoneMeanMs("swe: tick ledger check"), 0.0);
    EXPECT_GE(Profiler_ZoneMeanMs("swe: tick evaluate"), 0.0);
    Profiler_Enable(false);
    EXPECT_EQ(timed->worstLedgerUm(), 0);
}

// (#4901) The cross-tick caches of evaluate() (kept probes, per-tile scans) give the decisions and the state of a run
// without them, tick for tick: a lake on stepped beds with a roof and a pillar, a drop that builds a box that later goes,
// a source that runs under the roof and stops, a sink, a second drop; with the mask's tiles as the grid's (16) and
// smaller than its hash blocks and not dividing the domain (12). Every tick: the hash and every tile's trigger bits are
// the run's without the caches, and every kept probe is what probe() gives now. 1, 4 and 8 threads end on the same hash.
TEST(SweHybrid, EvalCacheMatchesFullEvaluate) {
    for (int ts : { 16, 12 }) {
        auto make = [&](bool cache, JobSystem* js) {
            Terrain3 t = LakeTerrain(64, 8);
            for (int j = 40; j < 52; ++j)
                for (int i = 40; i < 52; ++i) t.set(i, j, 6, true);  // a roof at 6 m over a 12 x 12 patch
            Config c2;
            c2.tileSize = 16;
            TierConfig tc;
            tc.tileSize = ts;
            auto h = std::make_unique<Hybrid>(c2, Config3{}, t, tc);
            h->setJobs(js);
            h->setEvalCache(cache);
            for (int j = 0; j < 64; ++j)
                for (int i = 0; i < 64; ++i) h->setDepthUm(i, j, (int32_t)std::max<int64_t>(0, 3500000 - h->bedUm(i, j)));
            h->evaluate();
            return h;
        };
        auto drive = [](Hybrid& h, int k) {
            if (k == 60) h.receiveDrop(24, 24, 25, 25, 800000);
            if (k == 90) h.setSourceMm3s(44, 44, 40000000);          // under the roof
            if (k == 200) h.setSourceMm3s(5, 60, -20000000);         // a sink
            if (k == 300) h.setSourceMm3s(44, 44, 0);
            if (k == 420) h.setSourceMm3s(5, 60, 0);
            if (k == 640) h.receiveDrop(50, 12, 51, 13, 600000);
            h.tick();
        };
        auto a = make(true, nullptr), b = make(false, nullptr);
        int bad = 0, rebuildTicks = 0, idleTicks = 0;
        for (int k = 0; k < 900 && bad < 5; ++k) {
            const int r0 = a->rebuilds();
            const int64_t p0 = a->probedColumns();
            drive(*a, k);
            drive(*b, k);
            rebuildTicks += a->rebuilds() != r0;
            idleTicks += a->probedColumns() == p0;
            if (a->stateHash() != b->stateHash()) { ++bad; ADD_FAILURE() << "tile " << ts << ": hash differs at tick " << k; }
            for (int t = 0; t < a->mask.tileCount(); ++t)
                if (a->mask.why(t) != b->mask.why(t) && bad++ < 5) ADD_FAILURE() << "tile " << ts << ": why of " << t << " at " << k;
            for (int j = 0; j < 64; ++j)
                for (int i = 0; i < 64; ++i) {
                    const ColumnProbe q = a->probe(i, j), p = a->lastProbe(i, j);
                    // a rebuild after the decision changes the probes; the next evaluate probes every column again
                    if (a->rebuilds() != r0) continue;
                    const bool same = p.bedUm == q.bedUm && p.lidUm == q.lidUm && p.depthUm == q.depthUm && p.uMmS == q.uMmS &&
                                      p.vMmS == q.vMmS && p.vzMaxMmS == q.vzMaxMmS && p.airborne == q.airborne &&
                                      p.hidden == q.hidden && p.source == q.source;
                    if (!same && bad++ < 5) ADD_FAILURE() << "tile " << ts << ": kept probe (" << i << "," << j << ") stale at " << k;
                }
        }
        EXPECT_EQ(bad, 0);
        EXPECT_EQ(a->worstLedgerUm(), 0);
        EXPECT_GT(rebuildTicks, 1) << "a box was built and changed";
        // the run is mostly awake (a box, a source and a sink); before the first drop the lake sleeps
        EXPECT_GT(idleTicks, 0) << "ticks that probed no column";
        EXPECT_LT(a->probedColumns(), b->probedColumns());
        EXPECT_LT(a->mask.tilesScanned(), b->mask.tilesScanned());
        std::printf("[ swe hybrid ] eval cache, mask tile %d: %d of 900 ticks probed no column; %lld columns probed and "
                    "%lld tiles scanned, %lld and %lld without the caches; hash %016llx\n", ts, idleTicks, (long long)a->probedColumns(),
                    (long long)a->mask.tilesScanned(), (long long)b->probedColumns(), (long long)b->mask.tilesScanned(),
                    (unsigned long long)a->stateHash());
        JobSystem js4(4), js8(8);
        for (JobSystem* js : { &js4, &js8 }) {
            auto c = make(true, js);
            for (int k = 0; k < 900; ++k) drive(*c, k);
            EXPECT_EQ(c->stateHash(), a->stateHash()) << "tile " << ts << ": threads";
        }
    }
}

// (#4901) A box column's probe is kept until its row of cells changes (Cells::takeChangedRows). EvaluateCostRestingBox
// shows a box at rest is not probed; this shows a changed row is not missed. The box of EvaluateCostRestingBox, at rest,
// gets a sink on one column under the roof for 8 ticks (its row and then its neighbours change while the tiles are not
// marked for a full probe), then is left to rest again. Run with the caches and without them in lockstep: every tick the
// hash and every tile's trigger bits are the run's without the caches, and every kept probe is what probe() gives now.
// After the sink the box's columns are probed again, at first only some of its rows. Whether the box rests again is not
// gated: a row of cells sleeps only once every face force in it is exactly 0 (Cells, exact sleep), which the disturbed
// box need not reach in a bounded time; the run stops 400 ticks after the sink, or 8 ticks after the box goes quiet. The
// run with the caches on 4 and 8 threads ends on the same hash.
TEST(SweHybrid, BoxRowChangeReprobed) {
    const int n = 192, nz = 32, si = 96, sj = 96;     // the sink: the middle of the roof (64..127)
    auto make = [&](bool cache, JobSystem* js) {
        Terrain3 t(n, n, nz);
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
                for (int k = 0; k < ((i / 5) + (j / 7)) % 3; ++k) t.set(i, j, k, true);
                if (i >= 64 && i < 128 && j >= 64 && j < 128) t.set(i, j, 4, true);
            }
        Config c2;
        c2.tileSize = 16;
        TierConfig tc;
        tc.maxCells3 = 0;                                        // the roof's box is 96 x 96 columns, over the default cap
        auto h = std::make_unique<Hybrid>(c2, Config3{}, t, tc);
        h->setJobs(js);
        h->setEvalCache(cache);
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) h->setDepthUm(i, j, (int32_t)std::max<int64_t>(0, 3700000 - h->bedUm(i, j)));
        h->evaluate();
        return h;
    };
    const int settle = 48, sinkOn = settle, sinkOff = settle + 8, maxTicks = sinkOff + 400, restTicks = 8;
    auto drive = [&](Hybrid& h, int k) {
        if (k == sinkOn) h.setSourceMm3s(si, sj, -20000000);
        if (k == sinkOff) h.setSourceMm3s(si, sj, 0);
        h.tick();
    };
    auto a = make(true, nullptr), b = make(false, nullptr);
    int bad = 0, boxCols = 0, partialTicks = 0, probedTicks = 0, quiet = 0, end = maxTicks, restAt = -1;
    int64_t probedBefore = -1;
    for (int k = 0; k < maxTicks && bad < 5; ++k) {
        const int r0 = a->rebuilds();
        const int64_t p0 = a->probedColumns();
        drive(*a, k);
        drive(*b, k);
        const int64_t probed = a->probedColumns() - p0;
        if (a->stateHash() != b->stateHash()) { ++bad; ADD_FAILURE() << "hash differs at tick " << k; }
        for (int t = 0; t < a->mask.tileCount(); ++t)
            if (a->mask.why(t) != b->mask.why(t) && bad++ < 5) ADD_FAILURE() << "why of tile " << t << " at tick " << k;
        if (a->rebuilds() == r0) {   // a rebuild after the decision changes the probes; the next evaluate probes all
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i) {
                    const ColumnProbe q = a->probe(i, j), p = a->lastProbe(i, j);
                    const bool same = p.bedUm == q.bedUm && p.lidUm == q.lidUm && p.depthUm == q.depthUm && p.uMmS == q.uMmS &&
                                      p.vMmS == q.vMmS && p.vzMaxMmS == q.vzMaxMmS && p.airborne == q.airborne &&
                                      p.hidden == q.hidden && p.source == q.source;
                    if (!same && bad++ < 5) ADD_FAILURE() << "kept probe (" << i << "," << j << ") stale at tick " << k;
                }
        }
        if (k == sinkOn - 1) {       // at rest before the sink
            ASSERT_TRUE(a->hasBox());
            ASSERT_TRUE(a->boxAt(si, sj) >= 0) << "the sink's column is in the box";
            boxCols = a->cells()->nx() * a->cells()->ny();
            probedBefore = probed;
            EXPECT_EQ(a->cells()->awakeRows(), 0) << "the box sleeps before the sink";
        }
        if (k > sinkOn) {            // the ticks the sink is set and stopped probe its tile in full (setSourceMm3s)
            probedTicks += probed > 0;
            partialTicks += k != sinkOff && probed > 0 && probed < boxCols;
            quiet = probed == 0 ? quiet + 1 : 0;
            if (k > sinkOff && quiet == restTicks) { end = k + 1; restAt = k + 1 - restTicks; break; }
        }
    }
    std::printf("[ swe hybrid ] box row change: box %d x %d, probed %lld columns the tick before the sink; after it %d ticks "
                "probed columns (%d only some rows), at rest again from tick %d of %d (-1: not yet; %d rows awake); %lld "
                "columns probed, %lld without the caches; %d rebuilds; hash %016llx\n", a->cells() ? a->cells()->nx() : 0,
                a->cells() ? a->cells()->ny() : 0, (long long)probedBefore, probedTicks, partialTicks, restAt, end,
                a->cells() ? a->cells()->awakeRows() : -1, (long long)a->probedColumns(),
                (long long)b->probedColumns(), a->rebuilds(), (unsigned long long)a->stateHash());
    EXPECT_EQ(bad, 0);
    EXPECT_EQ(a->worstLedgerUm(), 0);
    EXPECT_EQ(probedBefore, 0) << "the box at rest is not probed";
    EXPECT_GT(probedTicks, 0) << "the changed rows are probed again";
    EXPECT_GT(partialTicks, 0) << "only the rows that changed";
    EXPECT_EQ(a->boxCount(), 1);
    EXPECT_LT(a->probedColumns(), b->probedColumns());
    JobSystem js4(4), js8(8);
    for (JobSystem* js : { &js4, &js8 }) {
        auto c = make(true, js);
        for (int k = 0; k < end; ++k) drive(*c, k);
        EXPECT_EQ(c->stateHash(), a->stateHash()) << js->threadCount() << " threads";
    }
}

// (#4903) Hybrid keeps the rock as runs per column (RockColumns), not as Terrain3's nx * ny * nz voxels. The runs answer
// solid, groundK and lidK exactly as the voxels on a made-up terrain with caves, overhangs, all-rock and all-open
// columns; and a 256 x 256 x 64 domain with a ground and one roofed patch takes 4 B per column + 8 B per run, not 1 B per
// voxel (exact byte counts).
TEST(SweHybrid, RockColumnsMatchTerrainAndScaleWithColumns) {
    Terrain3 t(37, 23, 11);
    uint32_t s = 12345u;
    for (int j = 0; j < t.ny; ++j)
        for (int i = 0; i < t.nx; ++i)
            for (int k = 0; k < t.nz; ++k) {
                s = s * 1664525u + 1013904223u;
                const int mode = (i + 3 * j) % 5;               // 0 open, 1 all rock, 2-4 random runs
                t.set(i, j, k, mode == 1 || (mode >= 2 && ((s >> 16) % 3) == 0));
            }
    const RockColumns rc(t);
    int bad = 0;
    for (int j = 0; j < t.ny; ++j)
        for (int i = 0; i < t.nx; ++i) {
            if (rc.groundK(i, j) != t.groundK(i, j) && bad++ < 5) ADD_FAILURE() << "groundK (" << i << "," << j << ")";
            if (rc.lidK(i, j) != t.lidK(i, j) && bad++ < 5) ADD_FAILURE() << "lidK (" << i << "," << j << ")";
            for (int k = 0; k < t.nz; ++k)
                if (rc.solid(i, j, k) != t.solid(i, j, k) && bad++ < 5) ADD_FAILURE() << "solid (" << i << "," << j << "," << k << ")";
        }
    EXPECT_EQ(bad, 0);

    const int n = 256, nz = 64;
    Terrain3 big(n, n, nz);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            for (int k = 0; k < 2 + (i + j) % 3; ++k) big.set(i, j, k, true);           // the ground: one run
            if (i >= 100 && i < 132 && j >= 100 && j < 132)
                for (int k = 20; k < 24; ++k) big.set(i, j, k, true);                    // a roof: a second run
        }
    const RockColumns br(big);
    const size_t voxels = (size_t)n * n * nz, runsB = ((size_t)n * n + 32 * 32) * 2 * sizeof(int32_t);
    const size_t offB = ((size_t)n * n + 1) * sizeof(uint32_t);
    std::printf("[ swe hybrid ] rock of a %d x %d x %d domain: %zu B as runs, %zu B as voxels\n", n, n, nz, br.bytes(), voxels);
    EXPECT_EQ(br.bytes(), offB + runsB);
    EXPECT_LT(br.bytes() * 5, voxels) << "the runs take under a fifth of the voxels";
}


// (#5334) Terrain3::setBedUm: the height kept is SnapBedUm's (within 12.5 cm of the one given), layers follow it, a roof
// stays, a later set() that moves the ground drops the part of a layer; RockColumns and Hybrid (2D bed, probe, cells of a box)
// give the same integer. Whole-metre beds take no memory and leave the state hash alone.
TEST(SweHybrid, BedUmSetter) {
    const int n = 32, nz = 6;
    Terrain3 t(n, n, nz);
    uint32_t s = 7u;
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            if (i == 20) t.set(i, j, 5, true);                                            // a roof
            for (int k = 0; k < (i + j) % 4; ++k) t.set(i, j, k, true);                   // old ground, above or below the new
            s = s * 1664525u + 1013904223u;
            const int64_t z = (s >> 8) % 3500000, got = t.setBedUm(i, j, z);
            EXPECT_EQ(got, SnapBedUm(z, 1000000));
            EXPECT_LE(std::llabs(got - z), 125000);
            EXPECT_EQ(t.bedUm(i, j), got);
            EXPECT_EQ(t.lidK(i, j), i == 20 ? 5 : nz);
        }
    const RockColumns rc(t);
    Hybrid h(Config{}, Config3{}, t, TierConfig{});
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            EXPECT_EQ(rc.shareUm(i, j), t.shareUm(i, j));
            EXPECT_EQ(h.bedUm(i, j), t.bedUm(i, j));
            EXPECT_EQ(h.g.bedUm(i, j), t.bedUm(i, j));
            EXPECT_EQ(h.probe(i, j).bedUm, t.bedUm(i, j));
        }
    h.setDepthUm(4, 4, 500000);
    h.receiveDrop(0, 0, n - 1, n - 1, 1000);
    h.evaluate();
    ASSERT_TRUE(h.hasBox());
    const Cells& c = *h.cells();
    for (int j = 0; j < c.ny(); ++j)
        for (int i = 0; i < c.nx(); ++i)
            EXPECT_EQ(c.cellFloorUm(i, j, t.groundK(h.boxX() + i, h.boxY() + j)), t.bedUm(h.boxX() + i, h.boxY() + j));

    Terrain3 a(4, 1, 4), b(4, 1, 4);
    EXPECT_EQ(a.setBedUm(0, 0, -5), 0);
    EXPECT_EQ(a.setBedUm(1, 0, 9000000), 4000000);
    EXPECT_EQ(a.setBedUm(2, 0, 2000000), 2000000);
    for (int k = 0; k < 4; ++k) { b.set(1, 0, k, true); if (k < 2) b.set(2, 0, k, true); }
    EXPECT_EQ(RockColumns(a).bytes(), RockColumns(b).bytes());
    EXPECT_EQ(Hybrid(Config{}, Config3{}, a, TierConfig{}).stateHash(), Hybrid(Config{}, Config3{}, b, TierConfig{}).stateHash());
    a.setBedUm(3, 0, 1400000);
    EXPECT_NE(Hybrid(Config{}, Config3{}, a, TierConfig{}).stateHash(), Hybrid(Config{}, Config3{}, b, TierConfig{}).stateHash());
    a.set(3, 0, 1, true);
    EXPECT_EQ(a.bedUm(3, 0), 2000000);
}

// (#4903) The kept probes take a block only for tiles with a probe that is not dry: a 512 x 512 domain with a 24 x 24
// lake (4 tiles of 16) keeps 4 blocks, not a probe per column. Every kept probe is what probe() gives. A source set on a
// dry tile changes that column's dry probe: the probe the last evaluate decided on is kept until the next evaluate
// (the tile gets a block), which drops the block again (a source without water is the column's dry probe).
TEST(SweHybrid, ProbeBlocksOnlyForWetTiles) {
    const int n = 512, nz = 8, l0 = 100, l1 = 124;
    Terrain3 t(n, n, nz);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            t.set(i, j, 0, true);
            if (i < l0 || i >= l1 || j < l0 || j >= l1) t.set(i, j, 1, true);   // ground at 2 m, the pit's bed at 1 m
        }
    Config c2;
    c2.tileSize = 16;
    auto h = std::make_unique<Hybrid>(c2, Config3{}, t, TierConfig{});
    for (int j = l0; j < l1; ++j)
        for (int i = l0; i < l1; ++i) h->setDepthUm(i, j, 500000);
    const int64_t m0 = h->totalUm();
    auto keptExact = [&](const char* when) {
        int bad = 0;
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i)
                if (!SameProbe(h->probe(i, j), h->lastProbe(i, j)) && bad++ < 3)
                    ADD_FAILURE() << when << ": kept probe (" << i << "," << j << ") differs";
        return bad;
    };
    const int T = (n / 16) * (n / 16);
    const size_t dense = (size_t)n * n * sizeof(ColumnProbe), index = (size_t)T * (sizeof(void*) + sizeof(int32_t));
    const size_t block = 256 * sizeof(ColumnProbe);
    h->evaluate();
    EXPECT_EQ(h->probeBlocks(), 4) << "the lake's 2 x 2 tiles";
    EXPECT_EQ(h->probeBytes(), index + 4 * block);
    EXPECT_EQ(keptExact("set-up"), 0);
    for (int k = 0; k < 8; ++k) h->tick();
    EXPECT_EQ(h->probeBlocks(), 4);
    EXPECT_EQ(h->probeBytes(), index + 4 * block);
    EXPECT_EQ(keptExact("at rest"), 0);
    EXPECT_EQ(h->totalUm(), m0);
    EXPECT_EQ(h->massErrorUm(), 0);
    std::printf("[ swe hybrid ] kept probes of a %d x %d domain with a %d x %d lake: %zu B in %d blocks; %zu B as one "
                "per column (%.2f B / column, %.1f before)\n", n, n, l1 - l0, l1 - l0, h->probeBytes(), h->probeBlocks(),
                dense, (double)h->probeBytes() / ((double)n * n), (double)dense / ((double)n * n));
    // a source on a dry tile, then off, without a step: only the flag of its probe changes
    const int si = 400, sj = 400;
    h->setSourceMm3s(si, sj, 1000000);
    EXPECT_EQ(h->probeBlocks(), 5) << "the tile keeps the probes the last evaluate decided on";
    EXPECT_FALSE(h->lastProbe(si, sj).source);
    h->evaluate();
    EXPECT_TRUE(h->lastProbe(si, sj).source);
    EXPECT_EQ(h->probeBlocks(), 4) << "a source without water is its column's dry probe: no block";
    EXPECT_EQ(keptExact("source on"), 0);
    h->setSourceMm3s(si, sj, 0);
    EXPECT_EQ(h->probeBlocks(), 5);
    EXPECT_TRUE(h->lastProbe(si, sj).source);
    h->evaluate();
    EXPECT_FALSE(h->lastProbe(si, sj).source);
    EXPECT_EQ(h->probeBlocks(), 4) << "dry again: no block";
    EXPECT_EQ(h->probeBytes(), index + 4 * block);
    EXPECT_EQ(keptExact("source off"), 0);
}

// ---- Sites (#4903, region unit B): one Hybrid per water site ----

// a flat open world (bed at 0, 4 layers) with a dam of `depthUm` over each [x0, x1) x [y0, y1) given
void Dams(Sites& w, const std::vector<std::array<int, 4>>& dams, int32_t depthUm) {
    for (const auto& d : dams)
        for (int j = d[1]; j < d[3]; ++j)
            for (int i = d[0]; i < d[2]; ++i) w.setDepthUm(i, j, depthUm);
    w.evaluate();
}

Config SitesGrid() {
    Config c2;
    c2.tileSize = 16;
    return c2;
}

// One site covering the whole world is the Hybrid over that world: the scene of EvaluateCachesBitIdentical run through
// Sites gives its pinned hash at 1, 4 and 8 threads (the ruling: single-site hashes unchanged).
TEST(SweSites, SingleSiteKeepsPinnedHash) {
    auto run = [](JobSystem* js) {
        Terrain3 t = LakeTerrain(64, 8);
        for (int j = 40; j < 52; ++j)
            for (int i = 40; i < 52; ++i) t.set(i, j, 6, true);
        Sites w(SitesGrid(), Config3{}, t, TierConfig{});
        w.setJobs(js);
        w.cover(0, 0, 63, 63);
        EXPECT_EQ(w.count(), 1);
        EXPECT_TRUE(w.rect(0) == (Sites::Rect{ 0, 0, 64, 64 }));
        for (int j = 0; j < 64; ++j)
            for (int i = 0; i < 64; ++i) w.setDepthUm(i, j, (int32_t)std::max<int64_t>(0, 3500000 - w.site(0).bedUm(i, j)));
        w.evaluate();
        for (int k = 0; k < 600; ++k) {
            if (k == 4) w.receiveDrop(24, 24, 25, 25, 800000);
            if (k == 10) w.setSourceMm3s(44, 44, 40000000);
            if (k == 300) w.setSourceMm3s(44, 44, 0);
            w.tick();
        }
        EXPECT_EQ(w.count(), 1);
        EXPECT_EQ(w.grows() + w.merges(), 0) << "a site that is the world never grows";
        EXPECT_EQ(w.site(0).worstLedgerUm(), 0);
        EXPECT_GT(w.site(0).rebuilds(), 0);
        return w.stateHash();
    };
    JobSystem js4(4), js8(8);
    const uint64_t a = run(nullptr), b = run(&js4), c = run(&js8);
    std::printf("[ swe sites ] one site = the world: hash 1 thread %016llx, 4 %016llx, 8 %016llx\n", (unsigned long long)a,
                (unsigned long long)b, (unsigned long long)c);
    EXPECT_EQ(a, 0x2cb05e569a3cfc10ull) << std::hex << "pinned (EvaluateCachesBitIdentical, #6647: the along-edge speed); got 0x" << a;
    EXPECT_EQ(b, a);
    EXPECT_EQ(c, a);
}

// Hybrid::absorb at offset 0 into a fresh Hybrid of the same size copies the whole state: the hash is the same at once,
// and a 2D run steps on bit-identically (every tile is processed in the first substep after, as sleep is exact).
TEST(SweSites, AbsorbAtZeroOffsetStepsOnBitIdentical) {
    const Terrain3 t(64, 64, 4);
    auto fresh = [&]() { return std::make_unique<Hybrid>(SitesGrid(), Config3{}, t, TierConfig{}); };
    auto a = fresh();
    for (int j = 10; j < 26; ++j)
        for (int i = 10; i < 26; ++i) a->setDepthUm(i, j, 400000);     // under K1's 0.5 m: stays 2D
    a->setSourceMm3s(50, 50, 3000000);                                   // a source with a carried fraction
    a->evaluate();
    for (int k = 0; k < 30; ++k) a->tick();
    auto b = fresh();
    b->absorb(*a, 0, 0);
    EXPECT_EQ(b->stateHash(), a->stateHash());
    EXPECT_EQ(b->totalUm(), a->totalUm());
    EXPECT_EQ(b->massErrorUm(), 0);
    int differ = 0;
    for (int k = 0; k < 200; ++k) {
        a->tick();
        b->tick();
        if (b->stateHash() != a->stateHash() && differ++ == 0) ADD_FAILURE() << "differs at tick " << k;
    }
    EXPECT_FALSE(a->hasBox());
    EXPECT_EQ(differ, 0);
    EXPECT_EQ(b->g.ledger().sourced, a->g.ledger().sourced) << "the source's carried fraction came along";
}

// A Hybrid with a box absorbed at an offset into a larger one (growth): the mass, the mass ledger and the seam ledger
// carry over exactly, the box with it, and the run goes on with the ledgers exact.
TEST(SweSites, AbsorbWithBoxAtOffsetKeepsMassAndLedgers) {
    auto a = Lake(3500000);
    for (int k = 0; k < 4; ++k) a->tick();
    a->receiveDrop(24, 24, 25, 25, 800000);
    for (int k = 0; k < 12; ++k) a->tick();
    ASSERT_TRUE(a->hasBox());
    ASSERT_NE(a->g.ledger().seam, 0) << "water went to the box";
    const Terrain3 lake = LakeTerrain(64, 8);
    Terrain3 big(128, 96, 8);
    for (int j = 0; j < 96; ++j)
        for (int i = 0; i < 128; ++i) {
            const bool in = i >= 32 && i < 96 && j >= 16 && j < 80;
            for (int k = 0; k < 8; ++k)
                if (in ? lake.solid(i - 32, j - 16, k) : k < 2) big.set(i, j, k, true);
        }
    Hybrid b(SitesGrid(), Config3{}, big, TierConfig{});
    b.absorb(*a, 32, 16);
    EXPECT_EQ(b.totalUm(), a->totalUm());
    EXPECT_EQ(b.massErrorUm(), 0);
    EXPECT_EQ(b.seamErrorUm(), 0);
    EXPECT_EQ(b.boxCount(), a->boxCount());
    EXPECT_EQ(b.boxX(), a->boxX() + 32);
    EXPECT_EQ(b.boxY(), a->boxY() + 16);
    EXPECT_EQ(b.mask.count(Tier::D3), a->mask.count(Tier::D3));
    EXPECT_EQ(b.tickNo(), a->tickNo());
    for (int k = 0; k < 200; ++k) b.tick();
    EXPECT_EQ(b.worstLedgerUm(), 0);
    EXPECT_EQ(b.totalUm(), a->totalUm()) << "closed: the water is all still there";
}

// A dam break down a long channel: the site grows before the water comes near its edge (the ruling: an
// inner site edge is a wall water never reaches), early (water anywhere in the margin band), does not shrink here and never
// grows the same side again before the water has crossed the new band. Mass exact every tick; the same growth and the
// same state at 1 and 4 threads.
TEST(SweSites, GrowsBeforeWaterReachesEdge) {
    struct R { uint64_t hash; std::vector<Sites::Change> log; };
    auto run = [](JobSystem* js) {
        // a channel 640 m long, 32 m wide (its sides are the world's), a reservoir 0.45 m deep over its first 96 m
        const Terrain3 t(640, 32, 4);
        Sites w(SitesGrid(), Config3{}, t, TierConfig{});
        w.setJobs(js);
        w.setGrowCheck(true);   // (slice 2) the cached margin scan against the full one, every tick
        Dams(w, { { 0, 0, 96, 32 } }, 450000);
        EXPECT_EQ(w.count(), 1);
        EXPECT_TRUE(w.rect(0) == (Sites::Rect{ 0, 0, 128, 32 })) << "covered as the reservoir was filled: 2 site tiles past it";
        const int64_t tot = w.totalUm();
        int wetEdge = 0, lost = 0;
        const int grows0 = w.grows();   // the covers while the reservoir was filled (tick 0)
        for (int k = 0; k < 4800; ++k) {
            w.tick();
            if (w.edgeWaterUm() != 0 && wetEdge++ == 0) ADD_FAILURE() << "water on an inner site edge at tick " << k;
            if ((w.totalUm() + w.ledger().evaporated != tot || w.massErrorUm() != 0) && lost++ == 0) ADD_FAILURE() << "mass at tick " << k;
        }
        EXPECT_EQ(w.count(), 1);
        EXPECT_GE(w.grows() - grows0, 2) << "the front keeps the site growing";
        EXPECT_EQ(w.merges(), 0);
        EXPECT_EQ(w.site(0).worstLedgerUm(), 0);
        const auto& log = w.changes();
        int64_t lastEast = -1;
        for (size_t c = 1; c < log.size(); ++c) {
            const Sites::Rect &p = log[c - 1].r, &q = log[c].r;
            EXPECT_TRUE(q.x0 <= p.x0 && q.y0 <= p.y0 && q.x1 >= p.x1 && q.y1 >= p.y1) << "a site only grows";
            if (log[c].tick == 0 || q.x1 <= p.x1) continue;
            // the east side grew again: the front crossed growTiles - marginTiles site tiles (32 m) first
            if (lastEast >= 0) EXPECT_GE(log[c].tick - lastEast, 40) << "east grew again within 1 s";
            lastEast = log[c].tick;
        }
        EXPECT_GT(w.growChecks(), 0);
        EXPECT_EQ(w.growMismatches(), 0) << "the cached margin scan decides as the full scan";
        EXPECT_LT(w.scannedColumns() * 4, w.fullScanColumns()) << "the cached scan reads fewer columns";
        std::printf("[ swe sites ] dam break: %d growths, final site x [%d, %d); ticks:", w.grows(), w.rect(0).x0, w.rect(0).x1);
        for (const auto& c : log) std::printf(" %lld", (long long)c.tick);
        std::printf("; hash %016llx; margin scan: %lld sides checked, %lld mismatches, columns read %lld cached vs %lld full\n",
                    (unsigned long long)w.stateHash(), (long long)w.growChecks(), (long long)w.growMismatches(),
                    (long long)w.scannedColumns(), (long long)w.fullScanColumns());
        return R{ w.stateHash(), log };
    };
    JobSystem js4(4);
    const R a = run(nullptr), b = run(&js4);
    EXPECT_EQ(a.hash, 0x7e1a453cf64b19b5ull) << std::hex << "pinned (#5365; growth ticks as slice 1's); got 0x" << a.hash;
    EXPECT_EQ(b.hash, a.hash) << "4 threads";
    ASSERT_EQ(b.log.size(), a.log.size());
    for (size_t c = 0; c < a.log.size(); ++c) {
        EXPECT_EQ(b.log[c].tick, a.log[c].tick);
        EXPECT_TRUE(b.log[c].r == a.log[c].r);
    }
}

// Two sites: the multi-site hash is the fold of the sites' rectangles and hashes in (y0, x0) order (independent of the
// order the sites were made in and of the thread count); the two dam breaks grow their sites into each other and they
// merge, with the mass exact and no water on an inner edge at any tick.
TEST(SweSites, TwoSitesHashFoldThenMerge) {
    const Terrain3 t(320, 64, 4);
    const std::array<int, 4> A{ 64, 16, 80, 48 }, B{ 224, 16, 240, 48 };
    auto make = [&](bool bFirst, JobSystem* js) {
        auto w = std::make_unique<Sites>(SitesGrid(), Config3{}, t, TierConfig{});
        w->setJobs(js);
        if (bFirst) Dams(*w, { B, A }, 400000);
        else Dams(*w, { A, B }, 400000);
        return w;
    };
    {
        auto w = make(false, nullptr);
        ASSERT_EQ(w->count(), 2);
        EXPECT_TRUE(w->rect(0) == (Sites::Rect{ 16, 0, 128, 64 }));
        EXPECT_TRUE(w->rect(1) == (Sites::Rect{ 176, 0, 288, 64 }));
        uint64_t x = Mix(0xcbf29ce484222325ull, 2);
        for (int k = 0; k < 2; ++k) {
            const Sites::Rect r = w->rect(k);
            x = Mix(x, (uint64_t)(uint32_t)r.x0 | (uint64_t)(uint32_t)r.y0 << 32);
            x = Mix(x, (uint64_t)(uint32_t)r.x1 | (uint64_t)(uint32_t)r.y1 << 32);
            x = Mix(x, w->site(k).stateHash());
        }
        EXPECT_EQ(w->stateHash(), x) << "the fold of the sites in (y0, x0) order";
        EXPECT_EQ(make(true, nullptr)->stateHash(), x) << "independent of the order the sites were made in";
    }
    struct R { uint64_t early, end; int merges, count; };
    auto run = [&](JobSystem* js) {
        auto w = make(false, js);
        w->setGrowCheck(true);
        const int64_t tot = w->totalUm();
        int wetEdge = 0, lost = 0;
        R r{};
        for (int k = 0; k < 800; ++k) {
            w->tick();
            if (k == 40) { r.early = w->stateHash(); EXPECT_EQ(w->count(), 2) << "still apart after 1 s"; }
            if (w->edgeWaterUm() != 0 && wetEdge++ == 0) ADD_FAILURE() << "water on an inner site edge at tick " << k;
            if ((w->totalUm() + w->ledger().evaporated != tot || w->massErrorUm() != 0) && lost++ == 0) ADD_FAILURE() << "mass at tick " << k;
        }
        r.end = w->stateHash();
        r.merges = w->merges();
        r.count = w->count();
        EXPECT_GT(w->growChecks(), 0);
        EXPECT_EQ(w->growMismatches(), 0) << "the cached margin scan decides as the full scan";
        std::printf("[ swe sites ] two dams: %d growths, %d merges, %d site(s) at 20 s; hash %016llx; margin scan: %lld sides, "
                    "%lld mismatches, columns read %lld cached vs %lld full\n", w->grows(), w->merges(), w->count(),
                    (unsigned long long)r.end, (long long)w->growChecks(), (long long)w->growMismatches(),
                    (long long)w->scannedColumns(), (long long)w->fullScanColumns());
        return r;
    };
    JobSystem js4(4), js8(8);
    const R a = run(nullptr), b = run(&js4), c = run(&js8);
    EXPECT_GE(a.merges, 1);
    EXPECT_EQ(a.count, 1) << "merged into one site";
    for (const R* r : { &b, &c }) {
        EXPECT_EQ(r->early, a.early) << "two-site hash: 1, 4, 8 threads";
        EXPECT_EQ(r->end, a.end) << "after the merge: 1, 4, 8 threads";
        EXPECT_EQ(r->merges, a.merges);
    }
    EXPECT_EQ(a.end, 0x84f9e3c9dc8d34e3ull) << std::hex << "pinned (#5365); got 0x" << a.end;
}

// (slice 2) Three sites well apart tick in parallel on the pool (one part per site, each Hybrid's passes nested): the
// state hash, the growth log and the mass are the same at 1, 4 and 8 threads, and with the full margin scan; one site
// holds a box (a drop) so the 3D passes nest too. Mass exact every tick, no water on an inner edge.
TEST(SweSites, ThreeSitesParallelSameHash) {
    const Terrain3 t(768, 160, 4);
    struct R { uint64_t early, end; std::vector<Sites::Change> log; int maxSites, maxBoxes; int64_t total; };
    auto run = [&](JobSystem* js, bool cache) {
        Sites w(SitesGrid(), Config3{}, t, TierConfig{});
        w.setJobs(js);
        w.setGrowCache(cache);
        w.setGrowCheck(true);
        Dams(w, { { 64, 48, 80, 64 }, { 352, 48, 368, 64 }, { 640, 48, 656, 64 } }, 400000);
        EXPECT_EQ(w.count(), 3);
        R r{};
        r.maxSites = w.count();
        int64_t tot = w.totalUm();
        int wetEdge = 0, lost = 0;
        for (int k = 0; k < 600; ++k) {
            if (k == 4) w.receiveDrop(358, 54, 359, 55, 800000);
            w.tick();
            if (k == 9) {   // the drop applied (receipt + eventDelayTicks): 4 columns of 0.8 m more
                EXPECT_EQ(w.totalUm(), tot + 4 * 800000);
                tot = w.totalUm();
            }
            if (k > 9 && w.totalUm() + w.ledger().evaporated != tot && lost++ == 0) ADD_FAILURE() << "mass at tick " << k;
            if (w.massErrorUm() != 0 && lost++ == 0) ADD_FAILURE() << "mass ledger at tick " << k;
            if (w.edgeWaterUm() != 0 && wetEdge++ == 0) ADD_FAILURE() << "water on an inner site edge at tick " << k;
            int boxes = 0;
            for (int s = 0; s < w.count(); ++s) boxes += w.site(s).boxCount();
            r.maxBoxes = std::max(r.maxBoxes, boxes);
            r.maxSites = std::max(r.maxSites, w.count());
            if (k == 40) { r.early = w.stateHash(); EXPECT_EQ(w.count(), 3) << "still apart after 1 s"; }
        }
        for (int s = 0; s < w.count(); ++s) EXPECT_EQ(w.site(s).worstLedgerUm(), 0);
        EXPECT_GT(w.growChecks(), 0);
        EXPECT_EQ(w.growMismatches(), 0);
        r.end = w.stateHash();
        r.log = w.changes();
        r.total = w.totalUm();
        std::printf("[ swe sites ] three dams (%s, %s scan): %d growths, %d merges, %d site(s) at 15 s, most boxes %d; hash "
                    "early %016llx end %016llx; columns read %lld (full %lld)\n", js ? "pool" : "1 thread",
                    cache ? "cached" : "full", w.grows(), w.merges(), w.count(), r.maxBoxes, (unsigned long long)r.early,
                    (unsigned long long)r.end, (long long)w.scannedColumns(), (long long)w.fullScanColumns());
        return r;
    };
    JobSystem js4(4), js8(8);
    const R a = run(nullptr, true), b = run(&js4, true), c = run(&js8, true), d = run(nullptr, false);
    EXPECT_EQ(a.maxSites, 3);
    EXPECT_EQ(a.end, 0x0ec27ca9d2bfc3a4ull) << std::hex << "pinned (#5478); got 0x" << a.end;
    EXPECT_GE(a.maxBoxes, 1) << "the drop made a box: the 3D passes nest in a site's part";
    for (const R* r : { &b, &c, &d }) {
        EXPECT_EQ(r->early, a.early) << "three-site hash";
        EXPECT_EQ(r->end, a.end);
        EXPECT_EQ(r->total, a.total);
        ASSERT_EQ(r->log.size(), a.log.size());
        for (size_t k = 0; k < a.log.size(); ++k) {
            EXPECT_EQ(r->log[k].tick, a.log[k].tick);
            EXPECT_TRUE(r->log[k].r == a.log[k].r);
        }
    }
}


// (slice 3) A flat world, bed 1 m, with wells: single columns with their bed at 0. Water under 1 m deep in a well stays
// in it and leaves no film anywhere, so a test decides exactly which tiles hold water.
Terrain3 WellWorld(int nx, int ny, const std::vector<std::array<int, 2>>& wells) {
    Terrain3 t(nx, ny, 4);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) t.set(i, j, 0, true);
    for (const auto& w : wells) t.set(w[0], w[1], 0, false);
    return t;
}

void ExpectSameLog(const std::vector<Sites::Change>& a, const std::vector<Sites::Change>& b, const char* what) {
    ASSERT_EQ(a.size(), b.size()) << what;
    for (size_t k = 0; k < a.size(); ++k) {
        EXPECT_EQ(a[k].tick, b[k].tick) << what << ", change " << k;
        EXPECT_TRUE(a[k].r == b[k].r) << what << ", change " << k;
        EXPECT_EQ(a[k].members, b[k].members) << what << ", change " << k;
        EXPECT_TRUE(a[k].what == b[k].what) << what << ", change " << k;
    }
}

// (slice 3) Hybrid::crop: the kept columns step on bit-identically (2D, with a running source and its carried fraction),
// the ledgers come along whole; with a box the mass and the ledgers are exact.
TEST(SweSites, CropStepsOnBitIdentical) {
    const Terrain3 t(160, 96, 4);
    Hybrid a(SitesGrid(), Config3{}, t, TierConfig{});
    for (int j = 40; j < 56; ++j)
        for (int i = 72; i < 88; ++i) a.setDepthUm(i, j, 400000);      // under K1's 0.5 m: stays 2D
    a.setSourceMm3s(90, 48, 3000000);
    a.evaluate();
    for (int k = 0; k < 30; ++k) a.tick();
    const int X0 = 32, Y0 = 16, W = 96, H = 64;
    Hybrid b(SitesGrid(), Config3{}, Terrain3(W, H, 4), TierConfig{});
    ASSERT_TRUE(b.crop(a, X0, Y0));
    EXPECT_EQ(b.totalUm(), a.totalUm());
    EXPECT_EQ(b.massErrorUm(), 0);
    EXPECT_EQ(b.tickNo(), a.tickNo());
    int differ = 0;
    for (int k = 0; k < 120; ++k) {
        a.tick();
        b.tick();
        for (int j = 0; j < H; ++j)
            for (int i = 0; i < W; ++i)
                if (b.g.depthUm(i, j) != a.g.depthUm(i + X0, j + Y0) || b.g.qxE9(i, j) != a.g.qxE9(i + X0, j + Y0) ||
                    b.g.qyE9(i, j) != a.g.qyE9(i + X0, j + Y0)) {
                    if (differ++ == 0) ADD_FAILURE() << "differs at tick " << k << " column " << i << ", " << j;
                }
    }
    EXPECT_EQ(differ, 0);
    EXPECT_FALSE(a.hasBox());
    EXPECT_EQ(b.totalUm(), a.totalUm());
    EXPECT_EQ(b.g.ledger().sourced, a.g.ledger().sourced) << "the source's carried fraction came along";

    // a deep dam with a box in the middle of a dry plain
    Hybrid c(SitesGrid(), Config3{}, t, TierConfig{});
    for (int j = 40; j < 56; ++j)
        for (int i = 72; i < 88; ++i) c.setDepthUm(i, j, 400000);
    c.evaluate();
    c.receiveDrop(78, 46, 79, 47, 800000);
    for (int k = 0; k < 12; ++k) c.tick();
    ASSERT_TRUE(c.hasBox());
    Hybrid d(SitesGrid(), Config3{}, Terrain3(W, H, 4), TierConfig{});
    ASSERT_TRUE(d.crop(c, X0, Y0));
    EXPECT_EQ(d.totalUm(), c.totalUm());
    EXPECT_EQ(d.massErrorUm(), 0);
    EXPECT_EQ(d.seamErrorUm(), 0);
    EXPECT_EQ(d.boxCount(), c.boxCount());
    EXPECT_EQ(d.boxX(), c.boxX() - X0);
    EXPECT_EQ(d.boxY(), c.boxY() - Y0);
    const int64_t tot = d.totalUm();
    for (int k = 0; k < 120; ++k) d.tick();
    EXPECT_EQ(d.worstLedgerUm(), 0);
    EXPECT_EQ(d.totalUm(), tot);
}

// (slice 3) Hybrid::crop refuses to cut off anything: 1 um of water, a sink, a pending drop, a box, a face's velocity in
// a dry column (inside the part cut and on the cut itself), a rectangle off the tile grid, another terrain.
TEST(SweSites, CropRefusesToLoseAnything) {
    const Terrain3 t(128, 64, 4);
    auto refused = [&](const char* what, int x0, auto&& put) {
        Hybrid a(SitesGrid(), Config3{}, t, TierConfig{});
        a.setDepthUm(20, 20, 300000);
        put(a);
        Hybrid b(SitesGrid(), Config3{}, Terrain3(64, 64, 4), TierConfig{});
        EXPECT_FALSE(b.crop(a, x0, 0)) << what;
    };
    {
        Hybrid a(SitesGrid(), Config3{}, t, TierConfig{});
        a.setDepthUm(20, 20, 300000);
        Hybrid b(SitesGrid(), Config3{}, Terrain3(64, 64, 4), TierConfig{});
        EXPECT_TRUE(b.crop(a, 0, 0)) << "the control: nothing outside";
        EXPECT_EQ(b.totalUm(), 300000);
    }
    refused("1 um of water", 0, [](Hybrid& a) { a.setDepthUm(127, 63, 1); });
    refused("the water west of the cut", 32, [](Hybrid&) {});
    refused("a sink", 0, [](Hybrid& a) { a.setSourceMm3s(100, 10, -1000); });
    refused("a source", 0, [](Hybrid& a) { a.setSourceMm3s(100, 10, 1000); });
    refused("a pending drop", 0, [](Hybrid& a) { a.receiveDrop(60, 10, 64, 10, 1000); });
    refused("a velocity past the cut", 0, [](Hybrid& a) { a.g.setFaceVelE9(0, 100, 10, 5); });
    refused("a velocity on the cut", 0, [](Hybrid& a) { a.g.setFaceVelE9(0, 64, 10, 5); });
    refused("a 3D tile", 0, [](Hybrid& a) { a.mask.forceTier(a.mask.tileOf(100, 10), Tier::D3); });
    refused("a box", 0, [](Hybrid& a) {
        a.setDepthUm(100, 10, 300000);
        a.evaluate();
        a.receiveDrop(100, 10, 100, 10, 1000);
        a.tick();
        EXPECT_TRUE(a.hasBox());
    });
    refused("off the tile grid", 8, [](Hybrid&) {});
    Hybrid a(SitesGrid(), Config3{}, t, TierConfig{});
    Hybrid b(SitesGrid(), Config3{}, WellWorld(64, 64, {}), TierConfig{});
    EXPECT_FALSE(b.crop(a, 0, 0)) << "another terrain";
}

// (slice 3) A site is dropped only after dropHoldTicks ticks without water or anything that makes it: a well drained by
// its sink keeps its site while the sink is there, a drop received during the hold and 2 mm put in later each start the
// hold again. The ledgers stay exact and whole across the drop; a later edit makes the site again. 1, 4, 8 threads agree.
TEST(SweSites, DropsDrySiteAfterHold) {
    const std::array<int, 2> A{ 56, 56 }, B{ 312, 56 };
    const Terrain3 t = WellWorld(384, 112, { A, B });
    struct R { uint64_t held, end; std::vector<Sites::Change> log; };
    auto run = [&](JobSystem* js) {
        Sites w(SitesGrid(), Config3{}, t, TierConfig{});
        w.setJobs(js);
        w.setGrowCheck(true);
        const int hold = SiteConfig{}.dropHoldTicks;
        w.setDepthUm(A[0], A[1], 500000);
        w.setDepthUm(B[0], B[1], 700000);
        w.evaluate();
        EXPECT_EQ(w.count(), 2);
        int bad = 0;
        auto ticks = [&](int n) {
            for (int k = 0; k < n; ++k) {
                w.tick();
                const Ledger l = w.ledger();
                if ((w.massErrorUm() != 0 || w.seamErrorUm() != 0 || w.edgeWaterUm() != 0 ||
                     w.totalUm() != l.edits + l.sourced - l.sunk - l.leftEdges + l.seam - l.evaporated) && bad++ == 0)
                    ADD_FAILURE() << "mass or edge at tick " << w.tickNo();
            }
        };
        w.setSourceMm3s(A[0], A[1], -200000000);          // 0.2 m/s: dry in 2.5 s
        ticks(120 + 2 * hold);
        EXPECT_EQ(w.totalUm(), 700000) << "well A is dry";
        EXPECT_EQ(w.ledger().sunk, 500000);
        EXPECT_EQ(w.count(), 2) << "a sink keeps its site";
        w.setSourceMm3s(A[0], A[1], 0);
        ticks(hold - 1);
        EXPECT_EQ(w.count(), 2) << "one tick short of the hold";
        R r{};
        r.held = w.stateHash();
        w.receiveDrop(A[0], A[1], A[0], A[1], kFilmDryUm);  // no film: it stays; due 4 ticks from now
        ticks(3);
        EXPECT_EQ(w.count(), 2) << "a pending drop keeps the site";
        EXPECT_EQ(w.totalUm(), 700000);
        ticks(5);
        EXPECT_EQ(w.totalUm(), 700000 + kFilmDryUm);
        ticks(2 * hold);
        EXPECT_EQ(w.count(), 2) << "water that is no film keeps the site";
        w.setDepthUm(A[0], A[1], 0);
        ticks(hold - 1);
        EXPECT_EQ(w.count(), 2);
        EXPECT_EQ(w.drops(), 0);
        ticks(1);
        EXPECT_EQ(w.count(), 1) << "dry for the whole hold";
        EXPECT_EQ(w.drops(), 1);
        EXPECT_EQ(w.siteAt(A[0], A[1]), -1);
        EXPECT_TRUE(w.changes().back().what == Sites::What::Dropped);
        EXPECT_EQ(w.totalUm(), 700000);
        EXPECT_EQ(w.ledger().sunk, 500000) << "the dropped site's ledger is kept";
        ticks(2 * hold);
        EXPECT_EQ(w.count(), 1) << "no edit: the site stays gone";
        w.setDepthUm(A[0], A[1], 300000);
        ticks(2 * hold);
        EXPECT_EQ(w.count(), 2) << "an edit makes it again";
        EXPECT_EQ(w.totalUm(), 1000000);
        w.setDepthUm(A[0], A[1], 0);
        w.setDepthUm(B[0], B[1], 0);
        ticks(hold);
        EXPECT_EQ(w.count(), 0) << "no water: no site";
        EXPECT_EQ(w.totalUm(), 0);
        ticks(2);
        EXPECT_EQ(w.drops(), 3);
        EXPECT_EQ(w.shrinks() + w.grows() + w.merges(), 0);
        EXPECT_EQ(w.worstLedgerUm(), 0);
        EXPECT_GT(w.growChecks(), 0);
        EXPECT_EQ(w.growMismatches(), 0);
        EXPECT_GT(w.shrinkChecks(), 0);
        EXPECT_EQ(w.shrinkMismatches(), 0);
        r.end = w.stateHash();
        r.log = w.changes();
        std::printf("[ swe sites ] drop: hash in the hold %016llx, no site %016llx; %d drops at ticks", (unsigned long long)r.held,
                    (unsigned long long)r.end, w.drops());
        for (const auto& c : r.log) if (c.what == Sites::What::Dropped) std::printf(" %lld", (long long)c.tick);
        std::printf("\n");
        return r;
    };
    JobSystem js4(4), js8(8);
    const R a = run(nullptr), b = run(&js4), c = run(&js8);
    EXPECT_EQ(a.held, 0x5496f6fc3cc2de8aull) << std::hex << "pinned (slice 3); got 0x" << a.held;
    EXPECT_EQ(a.end, 0xaf63bd49fd1c5dbbull) << std::hex << "pinned (slice 3); got 0x" << a.end;
    EXPECT_EQ(b.held, a.held);
    EXPECT_EQ(c.held, a.held);
    EXPECT_EQ(b.end, a.end);
    EXPECT_EQ(c.end, a.end);
    ExpectSameLog(a.log, b.log, "4 threads");
    ExpectSameLog(a.log, c.log, "8 threads");
}

// Films dry up (swe.h, kFilmDryUm) and their site goes with them: rain that wets an area 0.9 mm deep and is then left
// alone dries in the windows after it, tiles asleep, and the site is dropped after its hold; a site with a well next to
// a film loses the film and keeps the well. The gate is water + evaporated = what was put in, every tick, across the
// drop. A site made at tick 150, while the first runs, dries at the same ticks. 1, 4, 8 threads and the full scans agree.
TEST(SweSites, FilmDriesAndAbandonedSiteDrops) {
    const std::array<int, 2> W{ 312, 56 };
    const Terrain3 t = WellWorld(384, 112, { W });
    struct R { uint64_t mid, end; std::vector<Sites::Change> log; };
    auto run = [&](JobSystem* js, bool cache) {
        Sites w(SitesGrid(), Config3{}, t, TierConfig{});
        w.setJobs(js);
        w.setGrowCache(cache);
        w.setGrowCheck(true);
        const int win = (int)(kFilmDryWindowUs / 25000), loss = (int)(kFilmDryUmPerS * kFilmDryWindowUs / 1000000);
        w.receiveDrop(50, 50, 61, 61, 900);
        R r{};
        int bad = 0;
        int64_t put = 0;
        const int gone = win * (1 + (900 + loss - 1) / loss);              // the film's last window end
        for (int k = 1; k <= gone + SiteConfig{}.dropHoldTicks + 10; ++k) {
            if (k == 151) {
                w.setDepthUm(W[0], W[1], 700000);
                w.setDepthUm(W[0] + 6, W[1], 900);
            }
            w.tick();
            if (k == 5) put += 144 * 900;
            if (k == 151) put += 700900;
            if ((w.totalUm() + w.ledger().evaporated != put || w.massErrorUm() != 0 || w.seamErrorUm() != 0 || w.edgeWaterUm() != 0) && bad++ == 0)
                ADD_FAILURE() << "mass or edge at tick " << k << ": " << w.totalUm() + w.ledger().evaporated - put;
            if (k == 2 * win - 1) EXPECT_EQ(w.ledger().evaporated, 0) << "not in the first window";
            if (k == 2 * win) EXPECT_EQ(w.ledger().evaporated, 145 * loss) << "both sites' films at the same tick";
            if (k == 4 * win + 7) r.mid = w.stateHash();
            if (k == gone - 1) EXPECT_GT(w.totalUm(), 700000);
            if (k == gone) EXPECT_EQ(w.totalUm(), 700000) << "all films gone, the well untouched";
            if (k == gone + SiteConfig{}.dropHoldTicks - 2) EXPECT_EQ(w.count(), 2) << "the hold runs from the last film";
        }
        EXPECT_EQ(w.count(), 1);
        EXPECT_EQ(w.drops(), 1);
        EXPECT_EQ(w.siteAt(55, 55), -1) << "the abandoned site is gone";
        EXPECT_GE(w.siteAt(W[0], W[1]), 0);
        EXPECT_EQ(w.ledger().evaporated, 145 * 900) << "the dropped site's part is kept";
        EXPECT_EQ(w.worstLedgerUm(), 0);
        EXPECT_EQ(w.growMismatches(), 0);
        EXPECT_EQ(w.shrinkMismatches(), 0);
        r.end = w.stateHash();
        r.log = w.changes();
        return r;
    };
    JobSystem js4(4), js8(8);
    const R a = run(nullptr, true), b = run(&js4, true), c = run(&js8, true), d = run(nullptr, false);
    std::printf("[ swe sites ] films: hash while drying %016llx, end %016llx\n", (unsigned long long)a.mid, (unsigned long long)a.end);
    EXPECT_EQ(a.mid, 0x5e61cb160e497352ull) << std::hex << "pinned (films); got 0x" << a.mid;
    EXPECT_EQ(a.end, 0x98727c9a39484929ull) << std::hex << "pinned (films); got 0x" << a.end;
    for (const R* r : { &b, &c, &d }) {
        EXPECT_EQ(r->mid, a.mid);
        EXPECT_EQ(r->end, a.end);
        ExpectSameLog(a.log, r->log, r == &b ? "4 threads" : r == &c ? "8 threads" : "full scans");
    }
}

// A sheet spread by a source on flat ground: its site stays while it is fed and nothing of it dries; once the source stops
// it stalls, dries completely and its site goes. The ledger is exact every tick; 1, 4 and 8 threads agree.
TEST(SweSites, SheetDriesAfterItsSourceStopsAndSiteDrops) {
    struct R { uint64_t mid = 0, end = 0; int dryTick = 0; std::vector<Sites::Change> log; };
    auto run = [](JobSystem* js) {
        const Terrain3 t(192, 192, 4);
        Sites w(SitesGrid(), Config3{}, t, TierConfig{});
        w.setJobs(js);
        w.setSourceMm3s(96, 96, 1000000);                     // 1 L/s for 60 s
        R r;
        int bad = 0;
        auto tick = [&] {
            w.tick();
            if ((w.massErrorUm() != 0 || w.edgeWaterUm() != 0) && bad++ == 0) ADD_FAILURE() << "mass or edge at tick " << w.tickNo();
        };
        for (int k = 0; k < 2400; ++k) tick();
        EXPECT_EQ(w.ledger().evaporated, 0) << "fed";
        EXPECT_EQ(w.count(), 1);
        const int64_t put = w.ledger().sourced;
        EXPECT_EQ(w.totalUm(), put);
        w.setSourceMm3s(96, 96, 0);
        for (; r.dryTick < 48000 && w.totalUm() > 0; ++r.dryTick) {
            tick();
            if (r.dryTick == 4000) r.mid = w.stateHash();
        }
        EXPECT_EQ(w.totalUm(), 0);
        EXPECT_EQ(w.ledger().evaporated, put);
        EXPECT_EQ(w.count(), 1) << "the hold";
        for (int k = 0; k < SiteConfig{}.dropHoldTicks + 10; ++k) tick();
        EXPECT_EQ(w.count(), 0);
        EXPECT_EQ(w.drops(), 1);
        EXPECT_EQ(w.ledger().evaporated, put) << "the dropped site's part is kept";
        r.end = w.stateHash();
        r.log = w.changes();
        return r;
    };
    JobSystem js4(4), js8(8);
    const R a = run(nullptr), b = run(&js4), c = run(&js8);
    std::printf("[ swe sites ] sheet: dry %d s after the source stopped, hash while drying %016llx\n", a.dryTick / 40, (unsigned long long)a.mid);
    for (const R* r : { &b, &c }) {
        EXPECT_EQ(r->mid, a.mid);
        EXPECT_EQ(r->end, a.end);
        EXPECT_EQ(r->dryTick, a.dryTick);
        ExpectSameLog(a.log, r->log, r == &b ? "4 threads" : "8 threads");
    }
}

// The films' clock and marks come along when a site is rebuilt: a Hybrid copied by absorb and one by crop in the middle of a
// window (100 ticks in, one film touched 50 ticks before) dry the same films at the same ticks as the one left alone.
TEST(SweSites, FilmClockAndMarksSurviveAbsorbAndCrop) {
    const Terrain3 t(96, 64, 4);
    Hybrid a(SitesGrid(), Config3{}, t, TierConfig{});
    a.setDepthUm(20, 20, 900);
    a.setDepthUm(30, 20, 900);
    a.evaluate();
    const int win = (int)(kFilmDryWindowUs / 25000);
    for (int k = 0; k < win + 100; ++k) {
        if (k == win + 50) a.setDepthUm(30, 20, 850);
        a.tick();
    }
    Hybrid b(SitesGrid(), Config3{}, t, TierConfig{}), c(SitesGrid(), Config3{}, Terrain3(64, 48, 4), TierConfig{});
    ASSERT_TRUE(b.absorb(a, 0, 0));
    ASSERT_TRUE(c.crop(a, 0, 0));
    int differ = 0;
    for (int k = win + 101; k <= 4 * win; ++k) {
        a.tick(); b.tick(); c.tick();
        if (b.stateHash() != a.stateHash() || c.g.depthUm(20, 20) != a.g.depthUm(20, 20) || c.g.depthUm(30, 20) != a.g.depthUm(30, 20) ||
            c.g.ledger().evaporated != a.g.ledger().evaporated)
            if (differ++ == 0) ADD_FAILURE() << "differs at tick " << k;
        if (k == 2 * win) { EXPECT_EQ(a.g.depthUm(20, 20), 800); EXPECT_EQ(a.g.depthUm(30, 20), 850) << "touched in this window"; }
    }
    EXPECT_EQ(differ, 0);
    EXPECT_EQ(a.g.depthUm(20, 20), 600);
    EXPECT_EQ(a.g.depthUm(30, 20), 650);
    EXPECT_EQ(c.massErrorUm(), 0);
}

// (slice 3) Shrinking has a hold and a band: water that comes and goes faster than the hold keeps the site as it is; once
// gone for the hold the side gives back, once, to growTiles rows beyond the water; water anywhere short of the margin
// then neither grows nor shrinks it, whatever it does; water in the margin grows it, and that growth does not start a
// shrink. Mass exact, no water on an inner edge at any tick; 1, 4, 8 threads agree.
TEST(SweSites, ShrinksWithoutFlipFlop) {
    // well 0 always holds water; the site around wells 0 and 1 spans x [0, 448) (the world's west edge on its side)
    const std::vector<std::array<int, 2>> wells{ { 40, 56 }, { 392, 56 }, { 72, 56 }, { 88, 56 } };
    const Terrain3 t = WellWorld(512, 112, wells);
    struct R { uint64_t held, end; std::vector<Sites::Change> log; };
    auto run = [&](JobSystem* js) {
        const int hold = SiteConfig{}.shrinkHoldTicks;
        Sites w(SitesGrid(), Config3{}, t, TierConfig{});
        w.setJobs(js);
        w.setGrowCheck(true);
        w.cover(wells[0][0], 56, wells[1][0], 56);
        auto put = [&](int k, int32_t d) { w.setDepthUm(wells[(size_t)k][0], wells[(size_t)k][1], d); };
        put(0, 500000);
        put(1, 500000);
        w.evaluate();
        EXPECT_EQ(w.count(), 1);
        const Sites::Rect r0 = w.rect(0);
        EXPECT_TRUE(r0 == (Sites::Rect{ 0, 0, 448, 112 }));
        int bad = 0;
        auto ticks = [&](int n) {
            for (int k = 0; k < n; ++k) {
                w.tick();
                if ((w.massErrorUm() != 0 || w.seamErrorUm() != 0 || w.edgeWaterUm() != 0) && bad++ == 0)
                    ADD_FAILURE() << "mass or edge at tick " << w.tickNo();
            }
        };
        const size_t log0 = w.changes().size();
        // the far well wet and dry in turn, dry for one tick less than the hold each time
        for (int k = 0; k < 4; ++k) {
            put(1, 0);
            ticks(hold - 1);
            put(1, 500000);
            ticks(1);
        }
        EXPECT_EQ(w.changes().size(), log0) << "never dry for the hold: no change";
        put(1, 0);
        ticks(hold - 1);
        EXPECT_TRUE(w.rect(0) == r0);
        R r{};
        r.held = w.stateHash();
        ticks(1);
        // the wet well is in site tile 2: 4 rows stay beyond it
        const Sites::Rect r1{ 0, 0, 112, 112 };
        EXPECT_EQ(w.shrinks(), 1);
        EXPECT_TRUE(w.rect(0) == r1) << w.rect(0).x1;
        EXPECT_EQ(w.totalUm(), 500000);
        ticks(3 * hold);
        EXPECT_TRUE(w.rect(0) == r1) << "at rest: no more change";
        // site tile 4 is short of the margin (tiles 5, 6): water coming and going there, at any pace, changes nothing
        for (int k = 0; k < 3; ++k) {
            put(2, 500000);
            ticks(k == 1 ? hold + 10 : 7);
            put(2, 0);
            ticks(k == 1 ? hold + 10 : 7);
        }
        EXPECT_EQ(w.changes().size(), log0 + 1) << "no flip-flop short of the margin";
        // water in the margin (put into the site itself: Sites::setDepthUm would cover it first)
        w.site(0).setDepthUm(wells[3][0], wells[3][1], 500000);
        ticks(1);
        const Sites::Rect r2{ 0, 0, 176, 112 };
        EXPECT_EQ(w.grows(), 1);
        EXPECT_TRUE(w.rect(0) == r2) << w.rect(0).x1;
        ticks(3 * hold);
        EXPECT_TRUE(w.rect(0) == r2) << "a growth does not start a shrink";
        put(3, 0);
        ticks(hold - 1);
        EXPECT_TRUE(w.rect(0) == r2);
        ticks(1);
        EXPECT_TRUE(w.rect(0) == r1);
        ticks(2 * hold);
        EXPECT_TRUE(w.rect(0) == r1);
        EXPECT_EQ(w.shrinks(), 2);
        EXPECT_EQ(w.changes().size(), log0 + 3);
        EXPECT_EQ(w.count(), 1);
        EXPECT_EQ(w.totalUm(), 500000);
        EXPECT_EQ(w.worstLedgerUm(), 0);
        EXPECT_GT(w.growChecks(), 0);
        EXPECT_EQ(w.growMismatches(), 0);
        EXPECT_GT(w.shrinkChecks(), 0);
        EXPECT_EQ(w.shrinkMismatches(), 0);
        r.end = w.stateHash();
        r.log = w.changes();
        std::printf("[ swe sites ] shrink: hash in the hold %016llx, end %016llx; %d shrinks, %d growths; %lld sides checked, "
                    "columns read %lld to grow, %lld to shrink\n", (unsigned long long)r.held, (unsigned long long)r.end, w.shrinks(),
                    w.grows(), (long long)(w.growChecks() + w.shrinkChecks()), (long long)w.scannedColumns(), (long long)w.shrinkColumns());
        return r;
    };
    JobSystem js4(4), js8(8);
    const R a = run(nullptr), b = run(&js4), c = run(&js8);
    EXPECT_EQ(a.held, 0x93008ac36804d7e6ull) << std::hex << "pinned (slice 3); got 0x" << a.held;
    EXPECT_EQ(a.end, 0x4d472a0cac806f63ull) << std::hex << "pinned (slice 3); got 0x" << a.end;
    EXPECT_EQ(b.held, a.held);
    EXPECT_EQ(c.held, a.held);
    EXPECT_EQ(b.end, a.end);
    EXPECT_EQ(c.end, a.end);
    ExpectSameLog(a.log, b.log, "4 threads");
    ExpectSameLog(a.log, c.log, "8 threads");
}

// (slice 3) Moving water: two dam breaks and a drop with a box in one wide site, and a second site that never has water. The wide site grows on
// its y0 side early, the dry site is dropped after its hold, the wide site shrinks on both x sides while its water
// spreads, and grows on its y1 side much later as the front gets there; exactly these changes, in this order. No side
// turns here, so the holds between a side's turns are not exercised. Exact mass, no water on an inner edge; the same
// state and log at 1, 4 and 8 threads and with the full scans.
TEST(SweSites, ShrinkDropMovingWaterSameHash) {
    const Terrain3 t(960, 160, 4);
    struct R { uint64_t mid, end; std::vector<Sites::Change> log; int64_t total; };
    auto run = [&](JobSystem* js, bool cache) {
        const int hold = SiteConfig{}.shrinkHoldTicks;
        Sites w(SitesGrid(), Config3{}, t, TierConfig{});
        w.setJobs(js);
        w.setGrowCache(cache);
        w.setGrowCheck(true);
        w.cover(48, 80, 560, 80);                        // x [0, 624)
        w.cover(800, 80, 800, 80);
        Dams(w, { { 240, 72, 256, 88 }, { 304, 72, 320, 88 } }, 400000);
        EXPECT_EQ(w.count(), 2);
        const int64_t tot = w.totalUm();
        int bad = 0, boxTicks = 0;
        R r{};
        for (int k = 0; k < 1600; ++k) {
            if (k == 4) w.receiveDrop(246, 78, 247, 79, 800000);
            w.tick();
            for (int s = 0; s < w.count(); ++s)
                if (w.site(s).boxCount() > 0) { ++boxTicks; break; }
            const int64_t want = tot + (k >= 8 ? 4 * 800000 : 0);
            if ((w.totalUm() + w.ledger().evaporated != want || w.massErrorUm() != 0 || w.seamErrorUm() != 0 || w.edgeWaterUm() != 0) && bad++ == 0)
                ADD_FAILURE() << "mass or edge at tick " << k << ": " << w.totalUm() + w.ledger().evaporated - want;
            if (k == hold + 20) r.mid = w.stateHash();
        }
        EXPECT_GT(boxTicks, 0) << "the drop's box";
        EXPECT_EQ(w.drops(), 1) << "the covered site that never had water";
        EXPECT_EQ(w.shrinks(), 1);
        EXPECT_EQ(w.grows(), 2);
        EXPECT_EQ(w.count(), 1);
        const auto& log = w.changes();
        // every change after the two covers (tick 0)
        const Sites::Change want[] = { { 12, { 0, 0, 624, 144 }, 1 },                               // grows on y0
                                       { 400, { 752, 32, 864, 144 }, 0, Sites::What::Dropped },     // the dry site
                                       { 411, { 144, 0, 416, 144 }, 1, Sites::What::Shrunk },       // both x sides
                                       { 1254, { 144, 0, 416, 160 }, 1 } };                         // grows on y1 (1250 before #5478)
        std::vector<Sites::Change> later;
        for (const auto& c : log)
            if (c.tick) later.push_back(c);
        ExpectSameLog({ std::begin(want), std::end(want) }, later, "the expected changes");
        EXPECT_EQ(w.worstLedgerUm(), 0);
        EXPECT_GT(w.growChecks(), 0);
        EXPECT_EQ(w.growMismatches(), 0);
        EXPECT_GT(w.shrinkChecks(), 0);
        EXPECT_EQ(w.shrinkMismatches(), 0);
        r.end = w.stateHash();
        r.log = log;
        r.total = w.totalUm();
        std::printf("[ swe sites ] moving water (%s, %s scan): hash mid %016llx end %016llx; %d shrinks, %d growths, %d drops:",
                    js ? "pool" : "1 thread", cache ? "cached" : "full", (unsigned long long)r.mid, (unsigned long long)r.end,
                    w.shrinks(), w.grows(), w.drops());
        for (const auto& c : log)
            if (c.tick) std::printf(" %lld:%s x [%d, %d) y [%d, %d)", (long long)c.tick, c.what == Sites::What::Placed ? "place" :
                                    c.what == Sites::What::Shrunk ? "shrink" : "drop", c.r.x0, c.r.x1, c.r.y0, c.r.y1);
        std::printf("; columns read %lld to grow, %lld to shrink\n", (long long)w.scannedColumns(), (long long)w.shrinkColumns());
        return r;
    };
    JobSystem js4(4), js8(8);
    const R a = run(nullptr, true), b = run(&js4, true), c = run(&js8, true), d = run(nullptr, false);
    EXPECT_EQ(a.mid, 0xf8910bf7a19f024aull) << std::hex << "pinned (#5478); got 0x" << a.mid;
    EXPECT_EQ(a.end, 0x332dc597769d10a8ull) << std::hex << "pinned (#5478); got 0x" << a.end;
    for (const R* r : { &b, &c, &d }) {
        EXPECT_EQ(r->mid, a.mid);
        EXPECT_EQ(r->end, a.end);
        EXPECT_EQ(r->total, a.total);
        ExpectSameLog(a.log, r->log, r == &b ? "4 threads" : r == &c ? "8 threads" : "full scans");
    }
}

// ---- True beds in Hybrid and Sites (#5334, slice 3) ----

// Beds rising sx along x and sy along y (m per m) with up to noiseUm of noise: most lie inside a layer.
Terrain3 TrueBedTerrain(int nx, int ny, int nz, double sx, double sy, int noiseUm) {
    Terrain3 t(nx, ny, nz);
    uint32_t s = 11u;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            s = s * 1664525u + 1013904223u;
            t.setBedUm(i, j, (int64_t)std::llround((sx * i + sy * j) * 1e6) + (s >> 8) % (uint32_t)noiseUm);
        }
    return t;
}
std::unique_ptr<Hybrid> TrueBedLake(int64_t levelUm, const TierConfig& tc = TierConfig{}) {
    Config c2;
    c2.tileSize = 16;
    auto h = std::make_unique<Hybrid>(c2, Config3{}, TrueBedTerrain(64, 64, 8, 0.0625, 0.02, 400000), tc);
    for (int j = 0; j < 64; ++j)
        for (int i = 0; i < 64; ++i) h->setDepthUm(i, j, (int32_t)std::max<int64_t>(0, levelUm - h->bedUm(i, j)));
    h->evaluate();
    return h;
}

// Gate: LakeRoundTripBitExact on a true bed with a shore: 2D -> 3D -> 2D gives every depth and the grid's hash back.
TEST(SweHybrid, TrueBedLakeRoundTripBitExact) {
    const int64_t level = 3456789;
    auto h = TrueBedLake(level);
    for (int t = 0; t < 4; ++t) h->tick();
    ASSERT_FALSE(h->hasBox()) << "a lake at rest triggers nothing";
    const uint64_t h2 = h->g.stateHash();
    const int64_t tot = h->totalUm();
    std::vector<int32_t> depth;
    for (int j = 0; j < 64; ++j)
        for (int i = 0; i < 64; ++i) depth.push_back(h->g.depthUm(i, j));
    h->receiveDrop(20, 20, 21, 21, 0);
    h->tick();
    ASSERT_TRUE(h->hasBox());
    int thin = 0;
    for (int t = 0; t < 40; ++t) h->tick();
    ASSERT_TRUE(h->hasBox());
    for (int j = 0; j < 64; ++j)
        for (int i = 0; i < 64; ++i) {
            ASSERT_EQ(h->columnWaterUm(i, j), depth[(size_t)j * 64 + i]) << i << ", " << j;
            const ColumnProbe p = h->probe(i, j);
            if (p.depthUm > 0) { ASSERT_EQ(p.surfUm(), level) << i << ", " << j; }
            thin += h->boxAt(i, j) >= 0 && p.depthUm > 0 && p.bedUm % 1000000 != 0;
        }
    EXPECT_GT(thin, 500) << "wet 3D columns with a part-metre bed";
    int ticks3 = 0;
    while (h->hasBox() && ticks3 < 2000) { h->tick(); ++ticks3; }
    EXPECT_FALSE(h->hasBox()) << "the lake demotes after the window";
    EXPECT_EQ(h->worstLedgerUm(), 0);
    EXPECT_EQ(h->g.ledger().seam, 0);
    EXPECT_EQ(h->totalUm(), tot);
    for (int j = 0; j < 64; ++j)
        for (int i = 0; i < 64; ++i) ASSERT_EQ(h->g.depthUm(i, j), depth[(size_t)j * 64 + i]) << i << ", " << j;
    EXPECT_EQ(h->g.stateHash(), h2);
}

// Gate: a drop into that lake, with a source, water crossing box edges over part-metre beds: exact mass and seam ledger
// every substep; one hash on 1, 4 and 8 threads, with the evaluate caches off, and from the full walks.
TEST(SweHybrid, TrueBedDropMassAndThreads) {
    auto run = [](JobSystem* js, bool cache) {
        auto h = TrueBedLake(3456789);
        h->setJobs(js);
        h->setEvalCache(cache);
        h->setSourceMm3s(5, 60, 200000000);
        const int64_t tot = h->totalUm();
        h->receiveDrop(24, 24, 25, 25, 800000);
        int64_t across = 0;
        for (int t = 0; t < 400; ++t) {
            h->tick();
            for (int b = 0; b < h->boxCount(); ++b) {
                const Cells& c = *h->cells(b);
                for (int q = 0; q < c.portCount(); ++q) {
                    int i, j, k; PortDir d;
                    c.portFace(q, &i, &j, &k, &d);
                    if (c.shareUm(i, j, k) > 0) across += std::llabs(c.portTransferUm(q));
                }
            }
        }
        EXPECT_GT(across, 0) << "water crossed the box's edge through cells with a share";
        EXPECT_GT(h->totalUm(), tot);
        EXPECT_EQ(h->worstLedgerUm(), 0);
        EXPECT_EQ(h->stateHash(), h->stateHashFull());
        return h->stateHash();
    };
    JobSystem js4(4), js8(8);
    const uint64_t a = run(nullptr, true);
    EXPECT_EQ(run(&js4, true), a) << "4 threads";
    EXPECT_EQ(run(&js8, true), a) << "8 threads";
    EXPECT_EQ(run(nullptr, false), a) << "every column probed every tick";
}

// Gate (#5334's defect): 2 m^3/s down a valley (128 x 24 m, side slope 0.5) of 1:5, 1:10 and 1:40. On whole-metre beds
// 92 / 94 / 73% of its wet columns stood in 3D boxes after 80 s; on the true bed the triggers alone gave 0%. Under 5% here,
// counted over the last 10 s, with exact mass.
TEST(SweHybrid, TrueBedHillsideStreamStays2D) {
    for (int inv : { 5, 10, 40 }) {
        const int nx = 128, ny = 24;
        const double slope = 1.0 / inv;
        Terrain3 t(nx, ny, (int)(1 + nx * slope + 0.5 * ny / 2) + 6);
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i)
                t.setBedUm(i, j, (int64_t)std::llround(1e6 * (1 + (nx - 1 - i) * slope + 0.5 * std::abs(j - ny / 2 + 0.5))));
        Config c2;
        c2.tileSize = 8;
        c2.edge[East] = Edge::ManningOutflow;
        c2.edgeSlopeE6[East] = (int)(1e6 * slope);
        TierConfig tc;
        tc.tileSize = 8;
        Hybrid h(c2, Config3{}, t, tc);
        for (int j = ny / 2 - 2; j < ny / 2 + 2; ++j) h.setSourceMm3s(1, j, 500000000);
        h.evaluate();
        int64_t wet = 0, in3 = 0;
        for (int k = 0; k < 3200; ++k) {
            h.tick();
            if (k < 2800 || k % 20) continue;
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i)
                    if (h.columnWaterUm(i, j) > 20000) { ++wet; in3 += h.boxAt(i, j) >= 0; }
        }
        std::printf("[ swe hybrid ] 2 m3/s down 1:%d on the true bed: %.1f%% of %lld wet columns in 3D, %d rebuilds\n", inv,
                    wet ? 100.0 * in3 / wet : 0.0, (long long)wet, h.rebuilds());
        EXPECT_GT(wet, 20 * 100) << "the stream runs the valley";
        EXPECT_LT(in3 * 20, wet) << "1:" << inv;
        EXPECT_EQ(h.worstLedgerUm(), 0);
    }
}

// Gate: Sites carry the true beds: one site over the world is its Hybrid (same hash), and a flood down a slope, with a box in
// it, grows its site with every bed the world's, exact mass and one hash on 1 and 4 threads.
TEST(SweSites, TrueBedsSurviveGrowth) {
    {
        const Terrain3 t = TrueBedTerrain(64, 64, 8, 0.0625, 0.02, 400000);
        auto h = TrueBedLake(3456789);
        Sites w(SitesGrid(), Config3{}, t, TierConfig{});
        w.cover(0, 0, 63, 63);
        ASSERT_EQ(w.count(), 1);
        for (int j = 0; j < 64; ++j)
            for (int i = 0; i < 64; ++i) w.setDepthUm(i, j, (int32_t)std::max<int64_t>(0, 3456789 - t.bedUm(i, j)));
        w.evaluate();
        h->receiveDrop(24, 24, 25, 25, 800000);
        w.receiveDrop(24, 24, 25, 25, 800000);
        for (int k = 0; k < 40; ++k) { h->tick(); w.tick(); }
        EXPECT_TRUE(h->hasBox());
        EXPECT_EQ(w.stateHash(), h->stateHash());
    }
    auto run = [](JobSystem* js) {
        const int nx = 256, ny = 32;
        const Terrain3 up = TrueBedTerrain(nx, ny, 8, 0.02, 0.0, 200000);
        Terrain3 t(nx, ny, 8);                                     // the same, falling to the east
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) t.setBedUm(i, j, up.bedUm(nx - 1 - i, j));
        Sites w(SitesGrid(), Config3{}, t, TierConfig{});
        w.setJobs(js);
        w.setGrowCheck(true);
        Dams(w, { { 0, 0, 32, 32 } }, 1000000);
        w.receiveDrop(20, 14, 23, 17, 500000);
        const int grows0 = w.grows();
        int boxTicks = 0, lost = 0;
        for (int k = 0; k < 600; ++k) {
            w.tick();
            for (int q = 0; q < w.count(); ++q) boxTicks += w.site(q).hasBox();
            lost += w.massErrorUm() != 0 || w.seamErrorUm() != 0 || w.edgeWaterUm() != 0;
        }
        EXPECT_EQ(lost, 0) << "mass, seam, and no water on an inner edge";
        EXPECT_GT(boxTicks, 0);
        EXPECT_GT(w.grows(), grows0);
        EXPECT_EQ(w.growMismatches(), 0);
        EXPECT_EQ(w.worstLedgerUm(), 0);
        for (int q = 0; q < w.count(); ++q) {
            const Sites::Rect r = w.rect(q);
            for (int j = r.y0; j < r.y1; ++j)
                for (int i = r.x0; i < r.x1; ++i) EXPECT_EQ(w.site(q).bedUm(i - r.x0, j - r.y0), t.bedUm(i, j));
        }
        std::printf("[ swe sites ] flood on a true bed: %d growths, a box in %d of 600 ticks\n", w.grows() - grows0, boxTicks);
        return w.stateHash();
    };
    JobSystem js4(4);
    const uint64_t a = run(nullptr);
    EXPECT_EQ(run(&js4), a) << "4 threads";
}

// ---- take and pour (#4176) ----

int64_t GridAndBoxSpeedMmS(const Hybrid& h) {                    // the fastest water at least 1 cm deep
    int64_t v = 0;
    for (int j = 0; j < h.g.ny(); ++j)
        for (int i = 0; i < h.g.nx(); ++i) {
            const int b = h.boxAt(i, j);
            if (b < 0) { if (h.g.depthUm(i, j) >= 10000) v = std::max<int64_t>(v, h.g.speedMmS(i, j)); continue; }
            const Cells& c = *h.cells(b);
            for (int k = 0; k < c.nz(); ++k)
                for (int a = 0; a < 3 && c.fillUm(i - h.boxX(b), j - h.boxY(b), k) >= 10000; ++a)
                    v = std::max<int64_t>(v, std::llabs(c.velE9(i - h.boxX(b), j - h.boxY(b), k, a)) / 1000000);
        }
    return v;
}

// Gate: the same amounts come out of and go into a column in 2D and in a 3D box, exactly, booked in edits and nowhere else.
TEST(SweHybrid, TakePourExactInBothTiers) {
    for (bool box : { false, true }) {
        SCOPED_TRACE(box ? "3D box" : "2D");
        auto h = TrueBedLake(3456789);
        for (int t = 0; t < 4; ++t) h->tick();
        if (box) { h->receiveDrop(20, 20, 21, 21, 0); h->tick(); }
        ASSERT_EQ(h->boxAt(20, 20) >= 0, box);
        std::vector<uint8_t> marks;
        h->takeWaterTiles(marks);
        const uint64_t before = h->stateHash();
        EXPECT_EQ(h->takeUm(20, 20, 0), 0);
        EXPECT_EQ(h->takeUm(20, 20, -5), 0);
        EXPECT_EQ(h->pourUm(20, 20, -5), 0);
        EXPECT_EQ(h->takeUm(-1, 20, 5), 0);
        EXPECT_EQ(h->pourUm(20, 64, 5), 0);
        EXPECT_EQ(h->stateHash(), before) << "nothing asked, nothing changed";
        h->takeWaterTiles(marks);
        EXPECT_EQ(std::count(marks.begin(), marks.end(), 1), 0);

        const int64_t tot = h->totalUm(), w = h->columnWaterUm(20, 20), beside = h->columnWaterUm(21, 20);
        const int64_t edits = h->massLedger().edits, seam = h->massLedger().seam;
        ASSERT_GT(w, 1500000);
        EXPECT_EQ(h->columnWaterAboveUm(20, 20, 0), w);
        EXPECT_EQ(h->columnWaterAboveUm(20, 20, 3456789 - 1234567), 1234567);
        EXPECT_EQ(h->columnWaterAboveUm(20, 20, 3456789), 0);
        EXPECT_EQ(h->takeUm(20, 20, 1234567), 1234567) << "across a cell's floor";
        EXPECT_EQ(h->columnWaterUm(20, 20), w - 1234567);
        EXPECT_EQ(h->columnWaterAboveUm(20, 20, 3456789 - 1234567), 0) << "taken from the top";
        EXPECT_EQ(h->pourUm(20, 20, 1234567), 1234567);
        EXPECT_EQ(h->stateHash(), before) << "a lake at rest gets the same water back in the same cells";
        EXPECT_EQ(h->takeUm(20, 20, w + 999), w) << "only what is there";
        EXPECT_EQ(h->takeUm(20, 20, 1), 0) << "dry";
        EXPECT_EQ(h->pourUm(20, 20, 7), 7) << "onto the dry bed";
        EXPECT_EQ(h->columnWaterUm(20, 20), 7);
        EXPECT_EQ(h->columnWaterUm(21, 20), beside);
        EXPECT_EQ(h->totalUm(), tot - w + 7);
        EXPECT_EQ(h->massLedger().edits, edits - w + 7);
        EXPECT_EQ(h->massLedger().seam, seam);
        EXPECT_EQ(h->massErrorUm(), 0);
        EXPECT_EQ(h->stateHash(), h->stateHashFull()) << "the edits marked their rows and blocks";
        h->takeWaterTiles(marks);
        EXPECT_EQ(std::count(marks.begin(), marks.end(), 1), 1);
        EXPECT_EQ(marks[(size_t)h->mask.tileOf(20, 20)], 1);
        for (int t = 0; t < 40; ++t) h->tick();
        EXPECT_EQ(h->totalUm(), tot - w + 7);
        EXPECT_EQ(h->worstLedgerUm(), 0);
        EXPECT_GT(h->columnWaterUm(20, 20), w / 2) << "the lake closed the hole";
    }
}

// A pour never goes over a roof or the top layer, and rock takes none, so it cannot make a pressure spike.
TEST(SweHybrid, PourStopsAtTheRoof) {
    for (bool box : { false, true }) {
        SCOPED_TRACE(box ? "3D box" : "2D");
        Terrain3 t(48, 48, 8);
        for (int j = 0; j < 48; ++j)
            for (int i = 0; i < 48; ++i) t.setBedUm(i, j, 1250000);
        t.set(20, 20, 4, true);                                  // a rock over the bed: open from 1.25 to 4 m
        for (int k = 0; k < 8; ++k) t.set(24, 24, k, true);      // a pillar
        Config c2;
        c2.tileSize = 16;
        Hybrid h(c2, Config3{}, t, TierConfig{});
        EXPECT_EQ(h.pourUm(28, 28, 100000), 100000);             // an event makes a box only where water is near
        h.evaluate();
        if (box) { h.receiveDrop(20, 20, 24, 24, 0); h.tick(); }
        ASSERT_EQ(h.boxAt(20, 20) >= 0, box);
        EXPECT_EQ(h.pourUm(20, 20, 2000000), 2000000);
        EXPECT_EQ(h.pourUm(20, 20, 2000000), 750000) << "up to the roof";
        EXPECT_EQ(h.pourUm(20, 20, 1), 0);
        EXPECT_EQ(h.pourUm(24, 24, 1000000), 0) << "rock";
        EXPECT_EQ(h.pourUm(26, 20, INT64_MAX), 6750000) << "up to the top layer";
        EXPECT_EQ(h.totalUm(), 100000 + 2750000 + 6750000);
        EXPECT_EQ(h.massErrorUm(), 0);
        for (int b = 0; b < h.boxCount(); ++b) {
            const Cells& c = *h.cells(b);
            for (int k = 0; k < c.nz(); ++k)
                for (int j = 0; j < c.ny(); ++j)
                    for (int i = 0; i < c.nx(); ++i) ASSERT_LE(c.fillUm(i, j, k), c.solid(i, j, k) ? 0 : c.openUm(i, j, k));
        }
        for (int q = 0; q < 40; ++q) h.tick();
        EXPECT_EQ(h.totalUm(), 100000 + 2750000 + 6750000);
        EXPECT_EQ(h.worstLedgerUm(), 0);
    }
}

// Gate: pumps and outlets for 10 s, small ones and one that empties its column every tick, in a kept 3D box, across its
// edge and in 2D: exact mass every substep, no water faster than a fall from the box's top (sqrt(2 g 8 m) = 12.5 m/s) allows
// plus a dam break's 2 sqrt(g h) of the lake, calm again after 60 s; one hash on 1, 4 and 8 threads and with the
// evaluate caches off.
TEST(SweHybrid, PumpsMassSpeedAndThreads) {
    auto run = [](JobSystem* js, bool cache, bool settle) {
        TierConfig tc;
        tc.regionHoldTicks = 100000; tc.steadyCloseTicks = 0;                             // the box stays: both tiers are pumped all the time
        auto h = TrueBedLake(3456789, tc);
        h->setJobs(js);
        h->setEvalCache(cache);
        h->receiveDrop(8, 8, 9, 9, 0);
        h->tick();
        EXPECT_GE(h->boxAt(10, 10), 0);
        EXPECT_LT(h->boxAt(40, 10), 0);
        const int64_t tot = h->totalUm();
        int64_t taken = 0, poured = 0, worst = 0;
        for (int t = 0; t < 400; ++t) {
            int64_t a = h->takeUm(10, 10, 50000);                // 2 m^3/s in the box ...
            a += h->takeUm(41, 10, 50000);                       // ... and in 2D
            a += h->takeUm(20, 24, INT64_MAX);                   // a column emptied every tick
            taken += a;
            poured += h->pourUm(12, 22, 50000) + h->pourUm(41, 30, 50000) + h->pourUm(33, 8, 20000);
            EXPECT_EQ(h->totalUm(), tot - taken + poured);
            h->tick();
            worst = std::max(worst, GridAndBoxSpeedMmS(*h));
        }
        EXPECT_GE(h->boxAt(10, 10), 0);
        EXPECT_GT(poured, 400 * 100000);
        const uint64_t end = h->stateHash();
        EXPECT_EQ(end, h->stateHashFull());
        EXPECT_LT(worst, 12500 + 11600);
        EXPECT_EQ(h->worstLedgerUm(), 0);
        EXPECT_EQ(h->massErrorUm(), 0);
        if (!settle) return end;
        for (int t = 0; t < 2400; ++t) h->tick();
        const int64_t calm = GridAndBoxSpeedMmS(*h);
        std::printf("[ swe hybrid ] pumps: %.1f m^3 out, %.1f in; fastest %.2f m/s, %.3f m/s 60 s later\n", taken * 1e-6, poured * 1e-6,
                    worst * 1e-3, calm * 1e-3);
        EXPECT_LT(calm, 500);
        EXPECT_EQ(h->totalUm(), tot - taken + poured - h->massLedger().evaporated) << "films left alone dry up, booked";
        EXPECT_EQ(h->worstLedgerUm(), 0);
        EXPECT_EQ(h->massErrorUm(), 0);
        return end;
    };
    JobSystem js4(4), js8(8);
    const uint64_t a = run(nullptr, true, true);
    EXPECT_EQ(run(&js4, true, false), a) << "4 threads";
    EXPECT_EQ(run(&js8, true, false), a) << "8 threads";
    EXPECT_EQ(run(nullptr, false, false), a) << "every column probed every tick";
}

// ---- The steady close and the cap on 3D cells (#4176) ----

// 2 m^3/s down a valley falling 1:50 (nx x ny m, side slope `side`), with pits 1 m deep in its bed: the ground after the
// digging. A dig is then an empty event on the pit's column and, as it lands, the taking of the metre of water that a
// fresh pit does not hold yet (Hybrid's terrain never changes).
struct DigStream {
    std::unique_ptr<Hybrid> h;
    std::vector<std::array<int64_t, 3>> due;                     // tick, i, j
    int64_t taken = 0;
    DigStream(int nx, int ny, double side, const std::vector<std::array<int, 2>>& pits, const TierConfig& tc, JobSystem* js, int roofAt = -1, bool skip = true) {
        Terrain3 t(nx, ny, (int)(2 + nx * 0.02 + side * ny / 2) + 4);
        auto bed = [&](int i, int j) { return 2 + (nx - 1 - i) * 0.02 + side * std::abs(j - ny / 2 + 0.5); };
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) t.setBedUm(i, j, (int64_t)std::llround(1e6 * bed(i, j)));
        for (const auto& p : pits) t.setBedUm(p[0], p[1], (int64_t)std::llround(1e6 * (bed(p[0], p[1]) - 1)));
        // (their water is there from the start: the stream's front falling into dry pits would open boxes)
        if (roofAt >= 0)                                         // a deck: over the pits' row, its underside in reach of the water
            t.set(roofAt, ny / 2, t.groundK(roofAt, ny / 2) + 1, true);
        Config c2;
        c2.tileSize = 16;
        c2.edge[East] = Edge::ManningOutflow;
        c2.edgeSlopeE6[East] = 20000;
        Config3 c3;
        c3.skipDryLayers = skip;
        h = std::make_unique<Hybrid>(c2, c3, t, tc);
        h->setJobs(js);
        for (int i = 0; i < nx; ++i)
            for (int j = ny / 2 - 2; j < ny / 2 + 2; ++j)
                h->setDepthUm(i, j, (int32_t)std::max<int64_t>(0, (int64_t)std::llround(1e6 * (bed(i, ny / 2) + 0.4)) - h->bedUm(i, j)));
        for (int j = ny / 2 - 2; j < ny / 2 + 2; ++j) h->setSourceMm3s(1, j, 500000000);
        h->evaluate();
    }
    void dig(int i, int j) { due.push_back({ h->receiveDrop(i, j, i, j, 0), i, j }); }
    void tick() {
        for (const auto& d : due)
            if (d[0] == h->tickNo()) taken += h->takeUm((int)d[1], (int)d[2], 1000000);
        due.erase(std::remove_if(due.begin(), due.end(), [&](const auto& d) { return d[0] <= h->tickNo(); }), due.end());
        h->tick();
    }
};

// Gate (board 7970, 1 and 2): one block dug in a 1:50 stream opens one box, which closes once, after about 60 s of steady
// flow, and stays closed for 2 minutes more; exact mass; one hash on 1, 4 and 8 threads. Without the rule the box stays.
TEST(SweHybrid, DigInStreamOpensOnceClosesOnce) {
    auto run = [](JobSystem* js, int closeTicks, bool print, bool skip = true) {
        TierConfig tc;
        tc.steadyCloseTicks = closeTicks;
        DigStream s(128, 32, 0.25, { { 64, 16 } }, tc, js, -1, skip);
        Hybrid& h = *s.h;
        for (int k = 0; k < 1600; ++k) h.tick();
        EXPECT_FALSE(h.hasBox()) << "the stream over the finished pit needs no 3D";
        s.dig(64, 16);
        int opens = 0, closes = 0;
        int64_t opened = -1, closed = -1;
        double moved = 0;                                        // the largest change of a box column in 1 s, from 20 s on
        std::vector<int64_t> was;
        const int64_t t0 = h.tickNo();
        int64_t cells = 0;
        for (int k = 0; k < 40 * (closeTicks ? 300 : 100); ++k) {
            const bool had = h.hasBox();
            s.tick();
            if (!had && h.hasBox()) { ++opens; opened = h.tickNo(); }
            cells = std::max(cells, h.cells3());
            if (had && !h.hasBox()) { ++closes; closed = h.tickNo(); }
            if (print && h.hasBox() && k >= 800 && k % 40 == 0) {
                std::vector<int64_t> now;
                for (int j = 0; j < 32; ++j) for (int i = 0; i < 128; ++i) now.push_back(h.boxAt(i, j) >= 0 ? h.columnWaterUm(i, j) : 0);
                if (now.size() == was.size()) for (size_t q = 0; q < now.size(); ++q) moved = std::max(moved, std::abs(now[q] - was[q]) * 1e-3);
                was = now;
            }
            if (closed >= 0 && h.tickNo() - closed >= (closeTicks < 2400 ? 400 : 40 * 120)) break;
        }
        if (print) {
            double step = 0;
            for (int j = 0; j < 32; ++j)
                for (int i = 41; i < 88; ++i) {
                    const ColumnProbe a = h.probe(i, j), b = h.probe(i - 1, j);
                    if (a.depthUm > 10000 && b.depthUm > 10000) step = std::max(step, std::abs(a.surfUm() - b.surfUm()) * 1e-6);
                }
            std::printf("[ swe hybrid ] dig in a 1:50 stream, close after %d ticks: opened %d (%.1f s after the dig), closed %d (%.1f s), "
                        "boxes at the end %d, steady %lld ticks; box columns moved up to %.2f mm in a second; largest step %.3f m; rebuilds %d; at most %lld cells\n",
                        closeTicks, opens, (opened - t0) / 40.0, closes, closed < 0 ? -1.0 : (closed - t0) / 40.0, h.boxCount(),
                        h.hasBox() ? (long long)h.steadyTicks(0) : 0ll, moved, step, h.rebuilds(), (long long)cells);
        }
        EXPECT_EQ(s.taken, 1000000);
        EXPECT_EQ(opens, 1);
        if (closeTicks) {
            EXPECT_EQ(closes, 1);
            EXPECT_EQ(h.steadyCloses(), 1);
            EXPECT_FALSE(h.hasBox());
            EXPECT_GE(closed - opened, closeTicks);
            EXPECT_LE(closed - opened, closeTicks + 40 * 60) << "the clock starts within a minute, once the pit has filled";
            EXPECT_GE(h.tickNo() - closed, closeTicks < 2400 ? 400 : 40 * 120) << "watched for 2 minutes more";
        } else {
            EXPECT_EQ(closes, 0) << "a 1:50 stream falls 2 cm a column: over the 1 cm step gate for good";
        }
        EXPECT_EQ(h.worstLedgerUm(), 0);
        EXPECT_EQ(h.massErrorUm(), 0);
        EXPECT_EQ(h.seamErrorUm(), 0);
        return h.stateHash();
    };
    JobSystem js4(4), js8(8);
    run(&js4, 0, true);
    run(&js4, TierConfig{}.steadyCloseTicks, true);
    const uint64_t a = run(nullptr, 400, false);                 // the same on a 10 s clock: one hash
    EXPECT_EQ(run(&js4, 400, false), a) << "4 threads";
    EXPECT_EQ(run(&js8, 400, false), a) << "8 threads";
    EXPECT_EQ(run(&js4, 400, false, false), a) << "every layer computed (Config3::skipDryLayers off)";
}

// (#6647) A box in a steady current at an angle to its edges, against no box. Flat bed, 1.1 m depth, 128 x 48
// columns, all edges walls, no cell cap, steadyCloseTicks 0 and regionHoldTicks 100000: the box opens once and never
// closes. Straight flow: sources down the west column, equal sinks down the east. Angled flow: the same plus sources
// down the south row (i = 1..126) and equal sinks down the north row, so the current runs at about 34 degrees to the
// box edges. No ramp: the face velocities start at rate / depth (x faces 0.3 / 1.1 m/s, y faces 0.2 / 1.1 m/s in the
// angled case) and the sources run at full rate from tick 1, then 400 ticks before the box opens. Checkpoints +500
// and +1000 average the last 36 ticks. Speeds are compared inside the box, and outside beyond the first ring next to
// it (the ring is left out: probe() there averages a face that is a wall for the grid, so it reads half). Line: 0.03 m/s.
TEST(SweHybrid, ABoxKeepsAnAngledCurrent) {
    constexpr int nx = 128, ny = 48;
    constexpr int bx0 = 48, bx1 = 79, by0 = 16, by1 = 47; // the box: 32 x 32 = 1024 columns, on tile borders; by1 = 47
    // is the last row, so the box touches the north wall and the outside set has three sides only
    constexpr int preTicks = 400;
    constexpr int cps[2] = { 500, 1000 };
    struct Avgs { std::vector<double> u, v; };
    auto run = [&](bool box, bool angled, int maxK = 1000) {
        TierConfig tc;
        tc.maxCells3 = 0;           // no cap
        tc.steadyCloseTicks = 0;    // a box never closes by itself
        tc.regionHoldTicks = 100000;
        Terrain3 t(nx, ny, 16);
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) t.setBedUm(i, j, 0); // flat bed
        Config c2;
        c2.tileSize = 16; // all edges walls (the default)
        Config3 c3;
        auto h = std::make_unique<Hybrid>(c2, c3, t, tc);
        JobSystem js(1);
        h->setJobs(&js);
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) h->setDepthUm(i, j, 1100000); // 1.1 m
        // start moving: rate / depth in E9 (rate * 1e6 / depthUm), on the interior faces only
        for (int j = 0; j < ny; ++j)
            for (int i = 1; i < nx; ++i) h->g.setFaceVelE9(0, i, j, 300000000LL * 1000000LL / 1100000LL);
        if (angled)
            for (int j = 1; j < ny; ++j)
                for (int i = 1; i < nx - 1; ++i) h->g.setFaceVelE9(1, i, j, 200000000LL * 1000000LL / 1100000LL);
        h->evaluate();
        auto setForcing = [&] {
            for (int j = 0; j < ny; ++j) {
                h->setSourceMm3s(0, j, 300000000LL);         // west: eastward flow
                h->setSourceMm3s(nx - 1, j, -300000000LL);   // east: equal sink
            }
            if (angled) {
                for (int i = 1; i < nx - 1; ++i) {
                    h->setSourceMm3s(i, 0, 200000000LL);     // south: northward flow
                    h->setSourceMm3s(i, ny - 1, -200000000LL); // north: equal sink
                }
            }
        };
        for (int k = 1; k <= preTicks; ++k) { setForcing(); h->tick(); }
        double mean0 = 0; // no-box mean speed inside the box rectangle, at the start of the measured phase
        if (!box) {
            for (int j = by0; j <= by1; ++j)
                for (int i = bx0; i <= bx1; ++i) {
                    const ColumnProbe p = h->probe(i, j);
                    mean0 += std::hypot(p.uMmS * 1e-3, p.vMmS * 1e-3);
                }
            mean0 /= (double)(bx1 - bx0 + 1) * (by1 - by0 + 1);
        }
        std::vector<std::array<int, 2>> cols;
        if (box)
            for (int j = by0; j <= by1; ++j)
                for (int i = bx0; i <= bx1; ++i) cols.push_back({ i, j });
        std::vector<std::array<int, 2>> inside, outside;
        for (int j = by0; j <= by1; ++j)
            for (int i = bx0; i <= bx1; ++i) inside.push_back({ i, j });
        for (int j = std::max(0, by0 - 3); j <= std::min(ny - 1, by1 + 3); ++j)
            for (int i = std::max(0, bx0 - 3); i <= std::min(nx - 1, bx1 + 3); ++i)
                if (i < bx0 - 1 || i > bx1 + 1 || j < by0 - 1 || j > by1 + 1) outside.push_back({ i, j });
        bool allCovered = true;
        int firstBadTick = -1, firstBadCovered = -1, maxOutsideInBox = 0;
        std::map<int, std::pair<Avgs, Avgs>> av; // checkpoint -> (inside, outside)
        for (int k = 1; k <= maxK; ++k) {
            if (box) {
                h->openCellarBoxes(cols); // forced every tick: a box left alone demotes during the tick
                int covered = 0;
                for (const auto& c : inside) if (h->boxAt(c[0], c[1]) >= 0) ++covered;
                if (covered != (int)inside.size()) {
                    allCovered = false;
                    if (firstBadTick < 0) {
                        firstBadTick = k; firstBadCovered = covered;
                        std::printf("[ swe hybrid ] #6647 coverage: first tick with < 1024 covered: k=%d covered=%d boxCount=%d\n",
                                    k, covered, h->boxCount());
                        for (int b = 0; b < h->boxCount(); ++b) {
                            int x1 = h->boxX(b), y1 = h->boxY(b);
                            for (int j = 0; j < ny; ++j)
                                for (int i = 0; i < nx; ++i)
                                    if (h->boxAt(i, j) == b) { x1 = std::max(x1, i); y1 = std::max(y1, j); }
                            std::printf("[ swe hybrid ] #6647 coverage: box %d rect x %d..%d y %d..%d\n",
                                        b, h->boxX(b), x1, h->boxY(b), y1);
                        }
                    }
                }
                int outsideInBox = 0;
                for (const auto& c : outside) if (h->boxAt(c[0], c[1]) >= 0) ++outsideInBox;
                maxOutsideInBox = std::max(maxOutsideInBox, outsideInBox);
            }
            setForcing(); // full rate through the measured ticks
            h->tick();
            for (const int cp : cps) {
                if (k < cp - 35 || k > cp) continue;
                auto& e = av[cp];
                if (e.first.u.empty()) {
                    e.first.u.assign(inside.size(), 0); e.first.v.assign(inside.size(), 0);
                    e.second.u.assign(outside.size(), 0); e.second.v.assign(outside.size(), 0);
                }
                for (size_t q = 0; q < inside.size(); ++q) {
                    const ColumnProbe p = h->probe(inside[q][0], inside[q][1]);
                    e.first.u[q] += p.uMmS * 1e-3; e.first.v[q] += p.vMmS * 1e-3;
                }
                for (size_t q = 0; q < outside.size(); ++q) {
                    const ColumnProbe p = h->probe(outside[q][0], outside[q][1]);
                    e.second.u[q] += p.uMmS * 1e-3; e.second.v[q] += p.vMmS * 1e-3;
                }
            }
        }
        for (auto& [cp, e] : av)
            for (auto* a : { &e.first, &e.second })
                for (size_t q = 0; q < a->u.size(); ++q) { a->u[q] /= 36; a->v[q] /= 36; }
        return std::tuple<std::map<int, std::pair<Avgs, Avgs>>, bool, int64_t, double, int>(
            std::move(av), allCovered, h->massErrorUm(), mean0, maxOutsideInBox);
    };
    auto meanDiff = [](const Avgs& a, const Avgs& b) {
        double sum = 0;
        for (size_t q = 0; q < a.u.size(); ++q) sum += std::hypot(a.u[q] - b.u[q], a.v[q] - b.v[q]);
        return sum / (double)a.u.size();
    };
    auto meanUV = [](const Avgs& a) {
        double u = 0, v = 0;
        for (size_t q = 0; q < a.u.size(); ++q) { u += a.u[q]; v += a.v[q]; }
        return std::pair<double, double>(u / (double)a.u.size(), v / (double)a.u.size());
    };
    const auto [avNA, covNA, massNA, mean0A, outNA] = run(false, true);
    const auto [avBA, covBA, massBA, mean0BA, outBA] = run(true, true);
    const auto [avNS, covNS, massNS, mean0S, outNS] = run(false, false, 500); // straight pair only needs +500
    const auto [avBS, covBS, massBS, mean0BS, outBS] = run(true, false, 500);
    (void)covNA; (void)covNS; (void)mean0BA; (void)mean0BS; (void)outNA; (void)outNS;
    std::printf("[ swe hybrid ] #6647 coverage: angled box max outside columns in a box %d, straight box %d\n", outBA, outBS);
    EXPECT_EQ(outBA, 0) << "angled: an outside comparison column lies in a box";
    EXPECT_EQ(outBS, 0) << "straight: an outside comparison column lies in a box";
    auto meanSpeed = [](const Avgs& a) {
        double s = 0;
        for (size_t q = 0; q < a.u.size(); ++q) s += std::hypot(a.u[q], a.v[q]);
        return s / (double)a.u.size();
    };
    std::printf("[ swe hybrid ] #6647 no-box mean speed inside: angled 0 %.4f, +500 %.4f, +1000 %.4f m/s; straight 0 %.4f, +500 %.4f m/s\n",
                mean0A, meanSpeed(avNA.at(500).first), meanSpeed(avNA.at(1000).first),
                mean0S, meanSpeed(avNS.at(500).first));
    EXPECT_TRUE(covBA) << "angled: the box did not cover all columns on every tick";
    EXPECT_TRUE(covBS) << "straight: the box did not cover all columns on every tick";
    EXPECT_EQ(massNA, 0) << "angled no-box mass error";
    EXPECT_EQ(massBA, 0) << "angled box mass error";
    EXPECT_EQ(massNS, 0) << "straight no-box mass error";
    EXPECT_EQ(massBS, 0) << "straight box mass error";
    const auto [uA, vA] = meanUV(avNA.at(1000).first);
    std::printf("[ swe hybrid ] #6647 angled: no-box mean inside u %.4f v %.4f m/s at +1000\n", uA, vA);
    const double steadyA = 0.5 * (meanDiff(avNA.at(500).first, avNA.at(1000).first) +
                                  meanDiff(avNA.at(500).second, avNA.at(1000).second));
    std::printf("[ swe hybrid ] #6647 steady: angled no-box +500 vs +1000 %.4f m/s\n", steadyA);
    EXPECT_LE(steadyA, 0.01) << "control (a): angled no-box flow is not steady";
    const double dStraightIn = meanDiff(avNS.at(500).first, avBS.at(500).first);
    const double dStraightOut = meanDiff(avNS.at(500).second, avBS.at(500).second);
    std::printf("[ swe hybrid ] #6647 straight: inside %.4f m/s, outside beyond ring %.4f m/s at +500\n", dStraightIn, dStraightOut);
    EXPECT_LE(dStraightIn, 0.03) << "control (b): straight flow, inside";
    EXPECT_LE(dStraightOut, 0.03) << "control (b): straight flow, outside beyond ring";
    const double dAngledIn = meanDiff(avNA.at(1000).first, avBA.at(1000).first);
    const double dAngledOut = meanDiff(avNA.at(1000).second, avBA.at(1000).second);
    std::printf("[ swe hybrid ] #6647 angled: inside %.4f m/s, outside beyond ring %.4f m/s at +1000\n", dAngledIn, dAngledOut);
    // where the rest sits: inside columns on the box's edge rows/columns vs the interior
    double edgeSum = 0, coreSum = 0; int nEdge = 0, nCore = 0;
    const Avgs& aIn = avNA.at(1000).first, & bIn = avBA.at(1000).first;
    for (int j = by0; j <= by1; ++j)
        for (int i = bx0; i <= bx1; ++i) {
            const size_t q = (size_t)(j - by0) * (bx1 - bx0 + 1) + (i - bx0);
            const double d = std::hypot(aIn.u[q] - bIn.u[q], aIn.v[q] - bIn.v[q]);
            if (i == bx0 || i == bx1 || j == by0 || j == by1) { edgeSum += d; ++nEdge; }
            else { coreSum += d; ++nCore; }
        }
    std::printf("[ swe hybrid ] #6647 angled inside: edge columns %.4f m/s, interior %.4f m/s at +1000\n",
                edgeSum / nEdge, coreSum / nCore);
    EXPECT_LE(dAngledIn, 0.03) << "angled flow, inside the box";
    EXPECT_LE(dAngledOut, 0.03) << "angled flow, outside beyond the first ring";
}

// Gate: the steady close (10 s here) leaves a box alone while a pump runs in it, and for good while a deck stands within
// 1 m of the water; with the pump off the box without a deck closes.
TEST(SweHybrid, SteadyCloseNotUnderAPumpOrADeck) {
    for (const bool deck : { false, true }) {
        TierConfig tc;
        tc.steadyCloseTicks = 400;
        DigStream s(128, 32, 0.25, { { 64, 16 } }, tc, nullptr, deck ? 70 : -1);
        Hybrid& h = *s.h;
        for (int k = 0; k < 1600; ++k) h.tick();
        if (!deck) { ASSERT_FALSE(h.hasBox()); }
        s.dig(64, 16);
        for (int k = 0; k < 1600; ++k) {
            s.tick();
            if (!deck && k > 8) h.takeUm(60, 16, 500);
            ASSERT_TRUE(h.hasBox()) << "tick " << k << (deck ? " deck" : " pump");
        }
        for (int k = 0; k < 1600; ++k) h.tick();
        EXPECT_EQ(h.hasBox(), deck);
        EXPECT_EQ(h.steadyCloses(), deck ? 0 : 1);
        EXPECT_EQ(h.worstLedgerUm(), 0);
    }
}

// Gate (board 7970, 3 and 4): 200 blocks dug down a stream in one minute. The boxes never hold more than maxCells3 cells,
// digs that find no room are counted and stay on 2D water, the mass is exact, and the state is one on 1, 4 and 8 threads.
// (The digs run ahead of the water that refills the pits, so no box is steady here; CapClosesTheLongestSteadyFirst has that.)
TEST(SweHybrid, TwoHundredDigsStayUnderTheCap) {
    auto run = [](JobSystem* js, bool print) {
        std::vector<std::array<int, 2>> pits;
        for (int q = 0; q < 200; ++q) pits.push_back({ 40 + 2 * q, 15 + q % 3 });
        TierConfig tc;
        tc.maxCells3 = 5000;
        DigStream s(480, 32, 0.25, pits, tc, js);
        Hybrid& h = *s.h;
        for (int k = 0; k < 1600; ++k) h.tick();
        const int before = h.boxCount();
        const Ledger l0 = h.massLedger();
        const int64_t tot0 = h.totalUm();
        int64_t most = 0;
        double worst = 0, sum = 0;
        for (int k = 0; k < 2400 + 400; ++k) {
            if (k % 12 == 0 && k / 12 < 200) s.dig(pits[(size_t)k / 12][0], pits[(size_t)k / 12][1]);
            const auto t0 = std::chrono::steady_clock::now();
            s.tick();
            const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            worst = std::max(worst, ms); sum += ms;
            most = std::max(most, h.cells3());
            EXPECT_LE(h.cells3(), tc.maxCells3) << "tick " << k;
        }
        if (print)
            std::printf("[ swe hybrid ] 200 digs in a minute: at most %lld cells (cap %lld), %lld boxes closed for room, %lld after a steady minute, "
                        "%lld digs on 2D water only, %.1f m^3 taken, %d boxes before, %d after, %d rebuilds; worst tick %.1f ms, mean %.1f ms\n",
                        (long long)most, (long long)tc.maxCells3, (long long)h.capCloses(), (long long)h.steadyCloses(),
                        (long long)h.capRefusedEdits(), s.taken * 1e-6, before, h.boxCount(), h.rebuilds(), worst, sum / 2800);
        EXPECT_GT(most, tc.maxCells3 / 3) << "digs do open boxes";
        EXPECT_GT(h.capRefusedEdits(), 0);
        EXPECT_LT(h.capRefusedEdits(), 200);
        const Ledger l = h.massLedger();
        EXPECT_EQ(l.edits - l0.edits, -s.taken) << "nothing but the digs' own takes";
        EXPECT_EQ(h.totalUm() - tot0, (l.sourced - l0.sourced) - (l.sunk - l0.sunk) - (l.leftEdges - l0.leftEdges)
                                          - (l.evaporated - l0.evaporated) - s.taken);
        EXPECT_EQ(h.worstLedgerUm(), 0);
        EXPECT_EQ(h.massErrorUm(), 0);
        EXPECT_EQ(h.seamErrorUm(), 0);
        EXPECT_EQ(h.stateHash(), h.stateHashFull());
        return h.stateHash();
    };
    JobSystem js4(4), js8(8);
    const uint64_t a = run(&js4, true);
    EXPECT_EQ(run(nullptr, false), a) << "1 thread against 4";
    EXPECT_EQ(run(&js8, false), a) << "8 threads against 4";
}

// Gate (board 7970, 3): room for two boxes and a third dig: the box that has been steady longest closes, the other stays.
TEST(SweHybrid, CapClosesTheLongestSteadyFirst) {
    TierConfig tc;
    JobSystem js4(4);
    {
        DigStream one(480, 32, 0.25, { { 56, 16 } }, tc, &js4);
        for (int k = 0; k < 1600; ++k) one.h->tick();
        one.dig(56, 16);
        one.tick();
        ASSERT_EQ(one.h->boxCount(), 1);
        tc.maxCells3 = one.h->cells3() * 5 / 2;                  // room for two of them
    }
    DigStream s(480, 32, 0.25, { { 56, 16 }, { 232, 16 }, { 424, 16 } }, tc, &js4);
    Hybrid& h = *s.h;
    for (int k = 0; k < 1600; ++k) h.tick();
    ASSERT_FALSE(h.hasBox());
    s.dig(56, 16);
    for (int k = 0; k < 200; ++k) s.tick();
    s.dig(232, 16);
    for (int k = 0; k < 1800; ++k) s.tick();
    ASSERT_EQ(h.boxCount(), 2);
    const int64_t a = h.steadyTicks(h.boxAt(56, 16)), b = h.steadyTicks(h.boxAt(232, 16));
    std::printf("[ swe hybrid ] cap: two boxes, %lld cells, steady for %lld and %lld ticks\n", (long long)h.cells3(), (long long)a, (long long)b);
    ASSERT_GT(std::min(a, b), 0);
    ASSERT_NE(a, b);
    const int first = a > b ? 56 : 232, second = a > b ? 232 : 56;
    s.dig(424, 16);
    s.tick();
    EXPECT_LT(h.boxAt(first, 16), 0) << "the longest steady went";
    EXPECT_GE(h.boxAt(second, 16), 0);
    EXPECT_GE(h.boxAt(424, 16), 0) << "for the new dig";
    EXPECT_EQ(h.capCloses(), 1);
    EXPECT_EQ(h.capRefusedEdits(), 0);
    EXPECT_LE(h.cells3(), tc.maxCells3);
    for (int k = 0; k < 40; ++k) s.tick();
    EXPECT_LT(h.boxAt(first, 16), 0) << "and stays away";
    EXPECT_EQ(h.worstLedgerUm(), 0);
    EXPECT_EQ(h.massErrorUm(), 0);
    EXPECT_EQ(h.seamErrorUm(), 0);
}

// Gate: an edit whose box alone is over the cap (a blast across a lake) opens none, and its water all lands on the 2D water.
TEST(SweHybrid, EditOverTheCapLandsOn2D) {
    TierConfig tc;
    tc.maxCells3 = 15350;                                        // 9/10: 13,815. An edit's 3 x 3 tiles: 48 x 48 x 6 = 13,824
    auto h = Lake(3500000, tc);
    const int64_t tot = h->totalUm();
    h->receiveDrop(24, 24, 25, 25, 800000);
    for (int k = 0; k < 8; ++k) { h->tick(); ASSERT_FALSE(h->hasBox()) << k; }
    EXPECT_EQ(h->capRefusedEdits(), 1);
    EXPECT_EQ(h->totalUm(), tot + 4 * 800000);
    EXPECT_EQ(h->worstLedgerUm(), 0);
    tc.maxCells3 = 15360;                                        // 9/10: 13,824
    h = Lake(3500000, tc);
    h->receiveDrop(24, 24, 25, 25, 0);
    h->tick();
    EXPECT_EQ(h->cells3(), 48 * 48 * 6) << "4 layers of water and two over them: it opens";
    EXPECT_EQ(h->capRefusedEdits(), 0);
    // water rising into the next layer takes the open box over the cap: it closes, busy as it is, and stays under it
    const int64_t tot2 = h->totalUm();
    int64_t put = 0;
    for (int j = 0; j < 48; ++j) put += h->pourUm(36, j, 600000);
    EXPECT_GT(h->cells3(), tc.maxCells3);
    h->tick();
    EXPECT_FALSE(h->hasBox());
    EXPECT_EQ(h->capCloses(), 1);
    for (int k = 0; k < 80; ++k) { h->tick(); ASSERT_LE(h->cells3(), tc.maxCells3) << k; }
    EXPECT_EQ(h->totalUm(), tot2 + put);
    EXPECT_EQ(h->worstLedgerUm(), 0);
    EXPECT_EQ(h->seamErrorUm(), 0);
}

// (#6588) A river with a 1.5 m fall every 48 columns, one group of fall tiles far over maxCells3, a source at its head.
namespace {
struct FallRiver {
    static constexpr int kNx = 448, kNy = 48, kStep = 48, kDigJ = 30;
    TierConfig tc;
    std::unique_ptr<Hybrid> h;
    explicit FallRiver(JobSystem* js, int64_t cap = 20000) {
        const int steps = (kNx - 1) / kStep;
        Terrain3 t(kNx, kNy, (int)(1.5 * steps) + 10);
        auto bed = [&](int i, int j) { return 2 + 1.5 * (steps - i / kStep) + (j >= 20 && j < 28 ? 0.0 : 3.0); };
        for (int j = 0; j < kNy; ++j)
            for (int i = 0; i < kNx; ++i) t.setBedUm(i, j, (int64_t)std::llround(1e6 * bed(i, j)));
        Config c2;
        c2.tileSize = 16;
        c2.edge[East] = Edge::ManningOutflow;
        c2.edgeSlopeE6[East] = 20000;
        tc.plainIn2D = true;
        tc.fallTicks = 40;
        tc.maxCells3 = cap;                               // (#6626) the test's own cap, low enough for two boxes to reach it
        h = std::make_unique<Hybrid>(c2, Config3{}, t, tc);
        h->setJobs(js);
        for (int j = 20; j < 28; ++j) {
            for (int i = 0; i < kNx; ++i) h->setDepthUm(i, j, 500000);
            h->setSourceMm3s(1, j, 800000000);
        }
        h->evaluate();
    }
    std::vector<uint8_t> threeD() const {
        std::vector<uint8_t> v;
        for (int n = 0; n < h->mask.tileCount(); ++n) v.push_back(h->mask.tier(n) == Tier::D3);
        return v;
    }
    void dig(int i) { h->receiveDrop(i, kDigJ, i, kDigJ, 0); }
    void ledgersExact() const {
        EXPECT_EQ(h->worstLedgerUm(), 0);
        EXPECT_EQ(h->massErrorUm(), 0);
        EXPECT_EQ(h->seamErrorUm(), 0);
        EXPECT_EQ(h->stateHash(), h->stateHashFull());
    }
};
} // namespace

// The group's strongest falls go 3D within the cap and stay; a dig in the bank beside it, after they did, opens its box and
// is not refused. A fall's box is cut down for it, at the dig's tick, and only tiles of such a box go back to 2D.
// (#6588 need-first) a roofed tile beside a 1 m surface step: the step's tiles and their halo form a group far over the
// join limit, the roofed tile alone fits. It goes 3D and the rest stay 2D; a need set over the limit on its own is refused whole.
TEST(SweHybrid, NeedFirstRoofedTileJoinsAloneOverTheCap) {
    auto run = [](int S, int64_t cap, JobSystem* js) {
        Terrain3 t(64, 64, 8);
        for (int j = 0; j < 64; ++j)
            for (int i = 0; i < 64; ++i) t.setBedUm(i, j, i < 32 ? 0 : 1000000);
        const int tx = 32 / S - 1;                               // the tile just west of the step, rows 2..3
        for (int j = 2 * S; j < 4 * S; ++j)
            for (int i = tx * S; i < (tx + 1) * S; ++i) t.set(i, j, 3, true); // lid at 3 m over the roofed tiles
        Config c2; c2.tileSize = S;
        TierConfig tc; tc.tileSize = S; tc.maxCells3 = cap; tc.steadyCloseTicks = 0; tc.slopeTicks = 1;
        auto h = std::make_unique<Hybrid>(c2, Config3{}, t, tc);
        h->setJobs(js);
        for (int j = 0; j < 64; ++j)
            for (int i = 0; i < 64; ++i) h->setDepthUm(i, j, (int32_t)(i < 32 ? 2600000 : 600000));
        h->evaluate();
        for (int k = 0; k < 4; ++k) h->tick();
        return h;
    };
    for (int S : { 8, 16 }) {
        std::unique_ptr<Hybrid> hp = run(S, S == 8 ? 1000 : 4000, nullptr);
        Hybrid& h = *hp;
        const int TX = 64 / S;
        int needTiles = 0;
        for (int t = 0; t < TX * TX; ++t) if (h.mask.needs3D(t)) ++needTiles;
        EXPECT_GT(needTiles, 0) << "the roofed tiles are need";
        EXPECT_GT(h.mask.count(Tier::D3), 0) << "a need tile joins although the group is over the join limit";
        EXPECT_EQ(h.mask.count(Tier::D3), needTiles) << "only the need tiles: the halo and step tiles stay 2D";
        EXPECT_EQ(h.massErrorUm(), 0);
        EXPECT_EQ(h.worstLedgerUm(), 0);
    }
    {   // a need set alone over the join limit: refused whole, no tile of it goes 3D
        std::unique_ptr<Hybrid> hp = run(8, 200, nullptr);
        Hybrid& h = *hp;
        EXPECT_EQ(h.mask.count(Tier::D3), 0) << "the need set alone is over the join limit";
    }
    {   // (#6588) need-first acts at a fixed setup: the hash is the same on 1, 4 and 16 threads
        JobSystem js1(1), js4(4), js16(16);
        const uint64_t a = run(8, 1000, nullptr)->stateHash();
        EXPECT_EQ(run(8, 1000, &js1)->stateHash(), a) << "1 thread";
        EXPECT_EQ(run(8, 1000, &js4)->stateHash(), a) << "4 threads";
        EXPECT_EQ(run(8, 1000, &js16)->stateHash(), a) << "16 threads";
    }
}

TEST(SweHybrid, NeedFirstTwoSetsOnlyTheFirstFits) {
    // two need sets (roof pairs) in one group via the step's K1 tiles; cap admits the first set only
    Terrain3 t(64, 64, 8);
    for (int j = 0; j < 64; ++j)
        for (int i = 0; i < 64; ++i) t.setBedUm(i, j, i < 32 ? 0 : 1000000);
    const int tx = 32 / 8 - 1;
    for (int j0 : { 16, 40 })                       // rows 2..3 and 5..6: two roof pairs, one tile apart
        for (int j = j0; j < j0 + 16; ++j)
            for (int i = tx * 8; i < (tx + 1) * 8; ++i) t.set(i, j, 3, true);
    Config c2; c2.tileSize = 8;
    TierConfig tc; tc.tileSize = 8; tc.maxCells3 = 1000; tc.steadyCloseTicks = 0; tc.slopeTicks = 1;
    Hybrid h(c2, Config3{}, t, tc);
    for (int j = 0; j < 64; ++j)
        for (int i = 0; i < 64; ++i) h.setDepthUm(i, j, (int32_t)(i < 32 ? 2600000 : 600000));
    h.evaluate();
    for (int k = 0; k < 4; ++k) h.tick();
    const int TX = 64 / 8;
    int first = 0, second = 0, other = 0;
    for (int ty = 0; ty < TX; ++ty)
        for (int tx2 = 0; tx2 < TX; ++tx2) {
            const int tile = ty * TX + tx2;
            if (h.mask.tier(tile) != Tier::D3) continue;
            if (tx2 == tx && ty < 4) ++first; else if (tx2 == tx && ty >= 5) ++second; else ++other;
        }
    EXPECT_EQ(first + second, 2) << "one need set joins whole";
    EXPECT_TRUE((first == 2 && second == 0) || (first == 0 && second == 2)) << "the other set does not fit with it";
    EXPECT_EQ(other, 0) << "halo and step tiles stay 2D";
    EXPECT_EQ(h.massErrorUm(), 0);
    EXPECT_EQ(h.worstLedgerUm(), 0);
}

// (#6588) A river with a 1.5 m fall every 48 columns, one group of fall tiles far over maxCells3, a source at its head.

// The group's strongest falls go 3D within the cap and stay; a dig in the bank beside it, after they did, opens its box and
// is not refused. A fall's box is cut down for it, at the dig's tick, and only tiles of such a box go back to 2D.
TEST(SweHybrid, ADigBesideFallsOverTheCapOpensItsBox) {
    constexpr int kDigI = 200;
    auto run = [](JobSystem* js, bool print) {
        FallRiver r(js);
        Hybrid& h = *r.h;
        const int S = r.tc.tileSize, TX = h.mask.tilesX();
        const int64_t kept0 = gPrintStats.kept.load();
        for (int k = 0; k < 600; ++k) h.tick();
        const int before = h.boxCount();
        EXPECT_GT(before, 0) << "some falls are served";
        EXPECT_GT(gPrintStats.kept.load(), kept0) << "and not all: more than the cap holds";
        EXPECT_LE(h.cells3(), r.tc.maxCells3);
        const std::vector<uint8_t> was = r.threeD();
        std::vector<int> box(was.size(), -1);                    // the box of each tile before the dig
        std::vector<uint8_t> fallBox((size_t)before, 0);
        for (size_t n = 0; n < was.size(); ++n) {
            box[n] = h.boxAt((int)n % TX * S, (int)n / TX * S);
            if (box[n] >= 0 && (h.mask.why((int)n) & WhyG2)) fallBox[(size_t)box[n]] = 1;
        }
        const int64_t closes = h.capCloses();
        r.dig(kDigI);
        h.tick();
        EXPECT_GE(h.boxAt(kDigI, r.kDigJ), 0) << "the box at the dig, at once";
        std::vector<uint8_t> now = r.threeD();
        int dropped = 0;
        for (size_t n = 0; n < was.size(); ++n)
            if (was[n] && !now[n]) {
                ++dropped;
                EXPECT_TRUE(box[n] >= 0 && fallBox[(size_t)box[n]]) << "tile " << n << " was in no fall's box";
            }
        EXPECT_GT(dropped, 0) << "a fall's box was cut down for the dig";
        EXPECT_EQ(h.capCloses(), closes) << "cut, not closed";
        int later = 0;
        for (int k = 0; k < 300; ++k) {                          // inside the 10 s hold of the dig's box
            h.tick();
            EXPECT_LE(h.cells3(), r.tc.maxCells3) << "tick " << k;
            EXPECT_GE(h.boxAt(kDigI, r.kDigJ), 0) << "the box at the dig, tick " << k;
            const std::vector<uint8_t> next = r.threeD();
            for (size_t n = 0; n < now.size(); ++n) later += now[n] && !next[n];
            now = next;
        }
        EXPECT_EQ(later, 0) << "a tile served stays served";
        EXPECT_EQ(h.capRefusedEdits(), 0);
        r.ledgersExact();
        if (print)
            std::printf("[ swe hybrid ] falls over the cap: %d boxes before the dig, %d after, %lld cells, %lld closed for room, refused %lld\n",
                        before, h.boxCount(), (long long)h.cells3(), (long long)h.capCloses(), (long long)h.capRefusedEdits());
        return h.stateHash();
    };
    JobSystem js4(4), js16(16);
    const uint64_t a = run(nullptr, true);
    EXPECT_EQ(run(&js4, false), a) << "4 threads against 1";
    EXPECT_EQ(run(&js16, false), a) << "16 threads against 1";
}

// (#6626) Over the cap, a steady dig box closes last: a third dig needs room, the steady non-dig box (opened by
// takeUm alone, no event) goes, the dig box opened first and steady longest stays. The cap is the test's own:
// two boxes fit, three do not. Same hash on 1, 4 and 16 threads.
TEST(SweHybrid, DigBoxClosesLastOverCap) {
    auto run = [](JobSystem* js, bool print) {
        TierConfig tc;
        tc.maxCells3 = 3500;
        DigStream s(480, 32, 0.25, { { 56, 16 }, { 232, 16 }, { 424, 16 } }, tc, js);
        Hybrid& h = *s.h;
        for (int k = 0; k < 1600; ++k) h.tick();
        s.dig(56, 16);                                          // an edit opens the dig box
        for (int k = 0; k < 1800; ++k) s.tick();
        if (h.boxAt(56, 16) < 0) { ADD_FAILURE() << "the dig box did not open"; return (uint64_t)0; }
        EXPECT_EQ(h.takeUm(232, 16, 1000000), 1000000);         // no event: triggers open the other box
        for (int k = 0; k < 6000 && (h.boxAt(232, 16) < 0 || h.steadyTicks(h.boxAt(232, 16)) < 200); ++k) h.tick();
        if (h.boxAt(232, 16) < 0) { ADD_FAILURE() << "the trigger box did not open"; return (uint64_t)0; }
        EXPECT_GT(h.steadyTicks(h.boxAt(56, 16)), h.steadyTicks(h.boxAt(232, 16))) << "the dig box is steady longest";
        EXPECT_TRUE(h.mask.edited(h.mask.tileOf(56, 16))) << "the dig box's tile is edited";
        EXPECT_FALSE(h.mask.edited(h.mask.tileOf(232, 16))) << "the other box's tile is not";
        EXPECT_TRUE(h.isDigBox(h.boxAt(56, 16))) << "the dig box counts as a dig box";
        EXPECT_FALSE(h.isDigBox(h.boxAt(232, 16))) << "the trigger box does not";
        const int64_t closes = h.capCloses();
        s.dig(424, 16);                                         // room for three over the cap
        s.tick();
        EXPECT_LT(h.boxAt(232, 16), 0) << "the non-dig box closes";
        EXPECT_GE(h.boxAt(56, 16), 0) << "the dig box stays, steady longest";
        EXPECT_GE(h.boxAt(424, 16), 0) << "the new dig opens";
        EXPECT_EQ(h.capCloses(), closes + 1);
        EXPECT_LE(h.cells3(), tc.maxCells3);
        EXPECT_EQ(h.worstLedgerUm(), 0);
        EXPECT_EQ(h.massErrorUm(), 0);
        EXPECT_EQ(h.seamErrorUm(), 0);
        if (print)
            std::printf("[ swe hybrid ] dig box closes last: %lld cells, %lld closed for room\n",
                        (long long)h.cells3(), (long long)h.capCloses());
        return h.stateHash();
    };
    JobSystem js4(4), js16(16);
    const uint64_t a = run(nullptr, true);
    EXPECT_EQ(run(&js4, false), a) << "4 threads against 1";
    EXPECT_EQ(run(&js16, false), a) << "16 threads against 1";
}

// Two boxes over the cap by themselves, no new dig: the water rose. The dig box has the older grownAt, yet the other one
// closes and the dig box stays (the second sort, after the steady ones). The cap is lowered once both boxes stand.
TEST(SweHybrid, DigBoxWithOlderGrownAtStaysWhenWaterRises) {
    TierConfig tc;                                            // default cap: both boxes stand under it
    DigStream s(480, 32, 0.25, { { 56, 16 }, { 232, 16 }, { 424, 16 } }, tc, nullptr);
    Hybrid& h = *s.h;
    for (int k = 0; k < 1600; ++k) h.tick();
    s.dig(56, 16);                                            // an edit opens the dig box
    for (int k = 0; k < 200 && h.boxAt(56, 16) < 0; ++k) s.tick();
    if (h.boxAt(56, 16) < 0) { ADD_FAILURE() << "the dig box did not open"; return; }
    for (int k = 0; k < 200; ++k) s.tick();                   // let the dig box's grownAt freeze
    EXPECT_EQ(h.takeUm(232, 16, 1000000), 1000000);           // no event: triggers open the other box
    for (int k = 0; k < 200 && h.boxAt(232, 16) < 0; ++k) h.tick();
    if (h.boxAt(232, 16) < 0) { ADD_FAILURE() << "the trigger box did not open"; return; }
    const int db = h.boxAt(56, 16), tb = h.boxAt(232, 16);
    std::printf("[ swe hybrid ] grownAt dig %lld trigger %lld, steady dig %lld trigger %lld, cells dig %lld trigger %lld\n",
                (long long)h.grownAt(db), (long long)h.grownAt(tb), (long long)h.steadyTicks(db), (long long)h.steadyTicks(tb),
                (long long)h.cells(db)->activeCells(), (long long)h.cells(tb)->activeCells());
    EXPECT_LE(h.grownAt(db), h.grownAt(tb)) << "the dig box's grownAt is no newer: grownAt alone gives no preference";
    EXPECT_LT(h.steadyTicks(db), 120) << "the dig box is not steady, so the second sort decides";
    EXPECT_LT(h.steadyTicks(tb), 120) << "the trigger box is not steady either";
    EXPECT_TRUE(h.isDigBox(db)) << "the box that stays is a dig box";
    EXPECT_FALSE(h.isDigBox(tb)) << "the box that closes is no dig box";
    const int64_t cap = h.cells(db)->activeCells();           // fits with the dig box alone, not with both
    const int64_t closes = h.capCloses();
    h.mask.setMaxCells3ForTest(cap);
    h.evaluate();
    EXPECT_LT(h.boxAt(232, 16), 0) << "the non-dig box closes";
    EXPECT_GE(h.boxAt(56, 16), 0) << "the dig box stays, though its grownAt is older";
    EXPECT_EQ(h.capCloses(), closes + 1);
    EXPECT_LE(h.cells3(), cap);
    EXPECT_EQ(h.worstLedgerUm(), 0);
    EXPECT_EQ(h.massErrorUm(), 0);
    EXPECT_EQ(h.seamErrorUm(), 0);
}

// A steady dig box and a not-steady non-dig box, cap fits the dig box alone: the non-dig box closes first, though
// the dig box is the only steady one. (#6626 four-part order.)
TEST(SweHybrid, SteadyDigBoxYieldsToRestlessNonDig) {
    TierConfig tc;
    DigStream s(480, 32, 0.25, { { 56, 16 }, { 232, 16 }, { 424, 16 } }, tc, nullptr);
    Hybrid& h = *s.h;
    for (int k = 0; k < 1600; ++k) h.tick();
    s.dig(56, 16);
    for (int k = 0; k < 4000 && (h.boxAt(56, 16) < 0 || h.steadyTicks(h.boxAt(56, 16)) < 200); ++k) s.tick();
    if (h.boxAt(56, 16) < 0) { ADD_FAILURE() << "the dig box did not open"; return; }
    EXPECT_EQ(h.takeUm(232, 16, 1000000), 1000000);
    for (int k = 0; k < 200 && h.boxAt(232, 16) < 0; ++k) h.tick();
    if (h.boxAt(232, 16) < 0) { ADD_FAILURE() << "the trigger box did not open"; return; }
    const int db = h.boxAt(56, 16), tb = h.boxAt(232, 16);
    EXPECT_GE(h.steadyTicks(db), 120) << "the dig box is steady";
    EXPECT_LT(h.steadyTicks(tb), 120) << "the trigger box is not steady";
    EXPECT_TRUE(h.isDigBox(db)) << "the box that stays is a dig box";
    EXPECT_FALSE(h.isDigBox(tb)) << "the box that closes is no dig box";
    const int64_t cap = h.cells(db)->activeCells();           // fits with the dig box alone, not with both
    const int64_t closes = h.capCloses();
    h.mask.setMaxCells3ForTest(cap);
    h.evaluate();
    EXPECT_LT(h.boxAt(232, 16), 0) << "the non-dig box closes, though it is not steady";
    EXPECT_GE(h.boxAt(56, 16), 0) << "the steady dig box stays";
    EXPECT_EQ(h.capCloses(), closes + 1);
    EXPECT_LE(h.cells3(), cap);
    EXPECT_EQ(h.worstLedgerUm(), 0);
    EXPECT_EQ(h.massErrorUm(), 0);
    EXPECT_EQ(h.seamErrorUm(), 0);
}

// Same two boxes, room for neither: both close.
TEST(SweHybrid, SteadyDigAndRestlessNonDigBothCloseWhenNoRoom) {
    TierConfig tc;
    DigStream s(480, 32, 0.25, { { 56, 16 }, { 232, 16 }, { 424, 16 } }, tc, nullptr);
    Hybrid& h = *s.h;
    for (int k = 0; k < 1600; ++k) h.tick();
    s.dig(56, 16);
    for (int k = 0; k < 4000 && (h.boxAt(56, 16) < 0 || h.steadyTicks(h.boxAt(56, 16)) < 200); ++k) s.tick();
    if (h.boxAt(56, 16) < 0) { ADD_FAILURE() << "the dig box did not open"; return; }
    EXPECT_EQ(h.takeUm(232, 16, 1000000), 1000000);
    for (int k = 0; k < 200 && h.boxAt(232, 16) < 0; ++k) h.tick();
    if (h.boxAt(232, 16) < 0) { ADD_FAILURE() << "the trigger box did not open"; return; }
    EXPECT_GE(h.steadyTicks(h.boxAt(56, 16)), 120) << "the dig box is steady";
    EXPECT_LT(h.steadyTicks(h.boxAt(232, 16)), 120) << "the trigger box is not steady";
    const int64_t closes = h.capCloses();
    h.mask.setMaxCells3ForTest(1);                            // room for neither
    h.evaluate();
    EXPECT_LT(h.boxAt(232, 16), 0) << "the non-dig box closes";
    EXPECT_LT(h.boxAt(56, 16), 0) << "the dig box closes too";
    EXPECT_EQ(h.capCloses(), closes + 2);
    EXPECT_EQ(h.worstLedgerUm(), 0);
    EXPECT_EQ(h.massErrorUm(), 0);
    EXPECT_EQ(h.seamErrorUm(), 0);
}

// Only dig boxes left, and the cap takes them: the closes count as cap closes (the log line itself is checked by eye).
TEST(SweHybrid, CapTakesDigBoxesWhenNothingElseIsLeft) {
    TierConfig tc;
    DigStream s(480, 32, 0.25, { { 56, 16 }, { 232, 16 }, { 424, 16 } }, tc, nullptr);
    Hybrid& h = *s.h;
    for (int k = 0; k < 1600; ++k) h.tick();
    s.dig(56, 16);
    for (int k = 0; k < 200 && h.boxAt(56, 16) < 0; ++k) s.tick();
    if (h.boxAt(56, 16) < 0) { ADD_FAILURE() << "the first dig box did not open"; return; }
    s.dig(232, 16);
    for (int k = 0; k < 200 && h.boxAt(232, 16) < 0; ++k) s.tick();
    if (h.boxAt(232, 16) < 0) { ADD_FAILURE() << "the second dig box did not open"; return; }
    EXPECT_TRUE(h.isDigBox(h.boxAt(56, 16))) << "first box is a dig box";
    EXPECT_TRUE(h.isDigBox(h.boxAt(232, 16))) << "second box is a dig box";
    const int64_t closes = h.capCloses();
    h.mask.setMaxCells3ForTest(1);                    // room for nothing: the cap must take dig boxes
    h.evaluate();
    EXPECT_LT(h.boxAt(56, 16), 0) << "the first dig box is taken";
    EXPECT_LT(h.boxAt(232, 16), 0) << "the second dig box is taken";
    EXPECT_GE(h.capCloses(), closes + 2) << "both closes count as cap closes";
    EXPECT_EQ(h.worstLedgerUm(), 0);
    EXPECT_EQ(h.massErrorUm(), 0);
    EXPECT_EQ(h.seamErrorUm(), 0);
}

// (#6626) a box much larger than its dig: the dig edits one tile, the box grows over tiles without an edit. In every
// tile row of the box the last tile is not edited, so the old overwriting loop (last tile of a row decides) would miss
// the dig; isDigBox must still see it. Red with that loop put back into isDigBox.
TEST(SweHybrid, DigBoxMuchLargerThanItsDig) {
    constexpr int kDigI = 248;
    FallRiver r(nullptr);
    Hybrid& h = *r.h;
    const int S = r.tc.tileSize, TX = h.mask.tilesX();
    for (int k = 0; k < 600; ++k) h.tick();
    r.dig(kDigI);
    bool grown = false;
    for (int k = 0; k < 3000 && !grown; ++k) {
        h.tick();
        const int b = h.boxAt(kDigI, r.kDigJ);
        if (b < 0) continue;
        const std::array<int, 4> dr = h.boxRect(b);
        grown = false;
        for (int y = dr[1] / S; y <= (dr[3] - 1) / S && !grown; ++y)
            for (int x = dr[0] / S; x <= (dr[2] - 1) / S; ++x)
                if (!h.mask.edited(y * TX + x)) grown = true;   // the box holds a tile without an edit
    }
    const int b = h.boxAt(kDigI, r.kDigJ);
    ASSERT_GE(b, 0) << "no box at the dig";
    const std::array<int, 4> dr = h.boxRect(b);
    std::printf("[ swe hybrid ] large dig box rect %d %d %d %d, edited tile %d\n", dr[0], dr[1], dr[2], dr[3], h.mask.tileOf(kDigI, r.kDigJ));
    ASSERT_TRUE(grown) << "the box never grew over unedited tiles";
    for (int y = dr[1] / S; y <= (dr[3] - 1) / S; ++y) {
        const int last = (dr[2] - 1) / S;
        EXPECT_FALSE(h.mask.edited(y * TX + last)) << "row " << y << ": last tile " << last << " is edited, so this row does not test the old loop";
    }
    EXPECT_TRUE(h.isDigBox(b)) << "the dig box counts as a dig box though no row's last tile is edited";
}

// A second dig elsewhere, 25 s after the first, when the falls have filled the cap again: a fall's box holds the first dig's
// tiles, and cutting it for the second takes none of them.
TEST(SweHybrid, ASecondDigBesideFallsTakesNothingOfTheFirst) {
    constexpr int kDigI = 248, kDig2I = 152;
    JobSystem js(4);
    FallRiver r(&js);
    Hybrid& h = *r.h;
    const int S = r.tc.tileSize, TX = h.mask.tilesX();
    for (int k = 0; k < 600; ++k) h.tick();
    r.dig(kDigI);
    for (int k = 0; k < 1000; ++k) h.tick();
    const std::vector<uint8_t> first = r.threeD();
    ASSERT_GE(h.boxAt(kDigI, r.kDigJ), 0);
    const int64_t closes = h.capCloses();
    r.dig(kDig2I);
    h.tick();
    const std::vector<uint8_t> dug = r.threeD();
    int dropped = 0;
    for (size_t n = 0; n < first.size(); ++n) dropped += first[n] && !dug[n];
    EXPECT_GT(dropped, 0) << "a box was cut down for the second dig";
    EXPECT_EQ(h.capCloses(), closes) << "cut, not closed";
    for (int k = 0; k < 250; ++k) {
        const std::vector<uint8_t> now = r.threeD();
        ASSERT_GE(h.boxAt(kDigI, r.kDigJ), 0) << "the box at the first dig, tick " << k;
        ASSERT_GE(h.boxAt(kDig2I, r.kDigJ), 0) << "the box at the second dig, tick " << k;
        // the first dig's own tiles: those its event reached
        for (int y = (r.kDigJ - S) / S; y <= std::min((r.kDigJ + S) / S, h.mask.tilesY() - 1); ++y)
            for (int x = (kDigI - S) / S; x <= (kDigI + S) / S; ++x) {
                const size_t n = (size_t)y * TX + x;
                ASSERT_TRUE(!first[n] || now[n]) << "tile " << n << " of the first dig, tick " << k;
            }
        h.tick();
        ASSERT_LE(h.cells3(), r.tc.maxCells3) << "tick " << k;
    }
    EXPECT_EQ(h.capRefusedEdits(), 0);
    r.ledgersExact();
}

// (#4176) A study, skipped unless SWE_BOX_COST is set: what a tick of one 48 x 48 box costs by its layers and its water's
// depth (a flat lake kept sloshing, so no row sleeps), to pick TierConfig::maxCells3. Only an -O3 run on a quiet machine
// says anything about time.
TEST(SweHybrid, BoxCostStudy) {
    if (!std::getenv("SWE_BOX_COST")) GTEST_SKIP() << "a study: SWE_BOX_COST=1";
    for (const auto& [layers, depth] : std::vector<std::array<int, 2>>{ { 8, 1 }, { 16, 1 }, { 32, 1 }, { 64, 1 }, { 64, 4 }, { 64, 8 }, { 16, 8 } }) {
        double best[2] = { 1e30, 1e30 }, grid = 1e30;
        int64_t cells = 0, wet = 0, subs = 0;
        for (int rep = 0; rep < 3; ++rep)
            for (int th = 0; th < 3; ++th) {                     // the box on 1 and 4 threads; the same lake all 2D on 4
                TierConfig tc; tc.windowTicks = 1000000000; tc.steadyCloseTicks = 0; tc.maxCells3 = 0;
                Config c2; c2.tileSize = 16;
                Hybrid h(c2, Config3{}, Terrain3(80, 80, layers), tc);
                JobSystem js(4);
                if (th) h.setJobs(&js);
                for (int j = 0; j < 80; ++j)
                    for (int i = 0; i < 80; ++i) h.setDepthUm(i, j, depth * 1000000 - 500000 + (i < 16 ? 100000 : 0));
                h.evaluate();
                if (th < 2) h.receiveDrop(39, 39, 40, 40, 0);
                for (int k = 0; k < 80; ++k) h.tick();
                if (th < 2) { ASSERT_EQ(h.boxCount(), 1); }
                const int64_t s0 = h.hasBox() ? h.cells()->substeps() : 0;
                const auto t0 = std::chrono::steady_clock::now();
                for (int k = 0; k < 80; ++k) h.tick();
                const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() / 80;
                if (th == 2) { grid = std::min(grid, ms); continue; }
                best[th] = std::min(best[th], ms);
                const Cells& c = *h.cells();
                subs = c.substeps() - s0;
                cells = c.activeCells();
                wet = 0;
                for (int k = 0; k < c.nz(); ++k)
                    for (int j = 0; j < c.ny(); ++j)
                        for (int i = 0; i < c.nx(); ++i) wet += c.fillUm(i, j, k) > 0;
            }
        std::printf("[ swe hybrid ] box cost: %lld cells computed (of %d layers), %lld wet, %.2f substeps a tick: %.3f ms a tick on 1 thread, %.3f on 4 "
                    "(the same lake all 2D on 4: %.3f)\n", (long long)cells, layers, (long long)wet, subs / 80.0, best[0], best[1], grid);
    }
}

// (#5334) A study, skipped unless SWE_SEED42_LAKE is set: a real seed-42 lake over 8 m deep (game radius 60 km), 96 x 48 m
// of its bed round the deepest sample in the Hybrid (whole-metre beds, the study sets none; the window's edges are
// walls), a 4 x 4 m block of water 0.8 m deep dropped in to make a 3D box. Run once with the tier rules as they are and
// once with the box kept, to read its speed at 60 s. Asserts the ledger and mass only.
TEST(SweHybrid, Seed42DeepLakeStudy) {
    if (!std::getenv("SWE_SEED42_LAKE")) GTEST_SKIP() << "a study: SWE_SEED42_LAKE=1";
    PlanetField f(42u, 60000.0f, false);
    const RiverNetwork* net = f.rivers();
    ASSERT_NE(net, nullptr);
    std::vector<int> ids;
    for (int q = 0; q < 4000000; ++q) { // a Fibonacci lattice, about 100 m apart
        const float y = 1.0f - 2.0f * (q + 0.5f) / 4000000.0f, rr = sqrtf(std::max(0.0f, 1.0f - y * y));
        const float a = (float)std::fmod(q * 2.399963229728653, 6.283185307179586);
        float level, outside; int id = -1;
        if (net->lakeAt({ rr * cosf(a), y, rr * sinf(a) }, level, outside, id) && outside <= 0.0f) ids.push_back(id);
    }
    std::printf("SEED42 lake samples %zu, lake cells %d, cell %.0f m\n", ids.size(), net->stats().lakeCells, net->cellSize());
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    std::vector<int> deep;
    for (int id : ids) if (net->lakeInfo(id).depth > 8.0f && net->lakeInfo(id).depth <= 30.0f) deep.push_back(id);
    // the biggest first; the first whose real ground lies 8 to 20 m under its level at its deepest (deeper ones cost more
    // time than a study needs)
    std::sort(deep.begin(), deep.end(), [&](int a, int b) { return net->lakeInfo(a).cells != net->lakeInfo(b).cells ?
                                                                  net->lakeInfo(a).cells > net->lakeInfo(b).cells : a < b; });
    std::printf("SEED42 lakes found: %zu, over 8 m deep: %zu\n", ids.size(), deep.size());
    const float R = f.radius;
    auto off = [R](Vector3 d, Vector3 t, float m) { return Vector3Normalize(Vector3Add(d, Vector3Scale(t, m / R))); };
    Vector3 mid{}, e{}, n{};
    float level = 0, deepest = 0;
    int lake = -1;
    for (int id : deep) {
        const RiverNetwork::LakeInfo& li = net->lakeInfo(id);
        e = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, li.dir));
        n = Vector3CrossProduct(li.dir, e);
        const float step = std::max(4.0f, li.r / 100.0f);
        for (float y = -li.r; y <= li.r; y += step)
            for (float x = -li.r; x <= li.r; x += step) {
                const Vector3 d = off(off(li.dir, e, x), n, y);
                float l, o; int q = -1;
                if (!net->lakeAt(d, l, o, q) || q != id || o > 0.0f) continue;
                const float depth = l - f.elevation(d);
                if (depth > deepest) { deepest = depth; mid = d; level = l; }
            }
        if (deepest > 8.0f && deepest <= 20.0f) { lake = id; break; }
        deepest = 0;
    }
    ASSERT_GE(lake, 0) << "no lake over 8 m on the real ground";
    const RiverNetwork::LakeInfo& li = net->lakeInfo(lake);
    constexpr int nx = 96, ny = 48;
    std::vector<double> bed((size_t)nx * ny);
    double lo = 1e30, hi = -1e30;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const double z = f.elevation(off(off(mid, e, i + 0.5f - nx * 0.5f), n, j + 0.5f - ny * 0.5f));
            bed[(size_t)j * nx + i] = z;
            lo = std::min(lo, z); hi = std::max(hi, z);
        }
    const double datum = std::floor(lo) - 1.0;
    const int64_t levelUm = llround((level - datum) * 1e6);
    const int nz = (int)std::ceil(levelUm * 1e-6) + 3;
    Terrain3 t(nx, ny, nz);
    int wet = 0, over8 = 0;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const int k1 = std::min<int>(nz, (int)llround(bed[(size_t)j * nx + i] - datum));
            for (int k = 0; k < k1; ++k) t.set(i, j, k, true);
            wet += levelUm > k1 * 1000000ll;
            over8 += levelUm - k1 * 1000000ll > 8000000;
        }
    std::printf("SEED42 lake id=%d radius_m=%.0f cells=%d bake_depth_m=%.1f deepest_sample_m=%.2f window=96x48 ground_m=%.2f..%.2f level_m=%.2f "
                "layers=%d wet_columns=%d columns_over_8m=%d\n", lake, li.r, li.cells, li.depth, deepest, lo - level, hi - level, level, nz, wet, over8);
    // SWE_SEED42_LAKE=1: the tier rules as they are; 2: the box kept (one run per value, each fits a sandbox call)
    for (const bool keep : { std::atoi(std::getenv("SWE_SEED42_LAKE")) == 2 }) {
        std::fflush(stdout);
        const auto t0 = std::chrono::steady_clock::now();
        Config c2; c2.tileSize = 16;
        TierConfig tc;
        if (keep) { tc.windowTicks = 1000000000; tc.steadyCloseTicks = 0; }
        Hybrid h(c2, Config3{}, t, tc);
        JobSystem js(6);
        h.setJobs(&js);
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) h.setDepthUm(i, j, (int32_t)std::max<int64_t>(0, levelUm - h.bedUm(i, j)));
        h.evaluate();
        for (int s = 0; s < 4; ++s) h.tick();
        std::printf("SEED42 keep=%d boxes before the drop: %d\n", keep, h.boxCount());
        h.receiveDrop(46, 22, 49, 25, 800000);
        int64_t boxTicks = 0, lastBox = -1, deepBox = 0;
        int widest = 0, mostWetLayers = 0;
        for (int s = 1; s <= 60 * 40; ++s) {
            h.tick();
            if (h.hasBox()) { ++boxTicks; lastBox = s; }
            if (s % 40 && s != 1) continue;
            double v3 = 0, v2 = 0;
            int columns = 0;
            for (int b = 0; b < h.boxCount(); ++b) {
                const Cells& c = *h.cells(b);
                columns += c.nx() * c.ny();
                for (int j = 0; j < c.ny(); ++j)
                    for (int i = 0; i < c.nx(); ++i) {
                        int layers = 0;
                        for (int k = 0; k < c.nz(); ++k) {
                            layers += c.fillUm(i, j, k) > 0;
                            if (c.fillUm(i, j, k) < 10000) continue;
                            double q = 0;
                            for (int a = 0; a < 3; ++a) { const double v = c.velE9(i, j, k, a) * 1e-9; q += v * v; }
                            v3 = std::max(v3, std::sqrt(q));
                        }
                        mostWetLayers = std::max(mostWetLayers, layers);
                        deepBox = std::max(deepBox, h.columnWaterUm(h.boxX(b) + i, h.boxY(b) + j));
                    }
            }
            widest = std::max(widest, columns);
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i)
                    if (h.boxAt(i, j) < 0 && h.g.depthUm(i, j) >= 10000) v2 = std::max(v2, h.g.speedMmS(i, j) * 1e-3);
            if (s == 1 || s % 40 == 0) {
                std::printf("SEED42 keep=%d t_s=%.1f boxes=%d box_columns=%d speed_3d=%.5f speed_2d=%.3f deepest_in_box_m=%.2f wet_layers=%d wall_s=%.0f\n", keep, s / 40.0,
                            h.boxCount(), columns, v3, v2, deepBox * 1e-6, mostWetLayers, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
                std::fflush(stdout);
            }
        }
        std::printf("SEED42 keep=%d box_ticks=%lld last_box_s=%.1f deepest_water_in_box_m=%.2f wet_layers=%d widest_box_columns=%d rebuilds=%d "
                    "ledger=%lld seam=%lld mass=%lld\n", keep, (long long)boxTicks, lastBox / 40.0, deepBox * 1e-6, mostWetLayers, widest,
                    h.rebuilds(), (long long)h.worstLedgerUm(), (long long)h.seamErrorUm(), (long long)h.massErrorUm());
        std::fflush(stdout);
        EXPECT_EQ(h.worstLedgerUm(), 0);
        EXPECT_EQ(h.massErrorUm(), 0);
    }
}

// (#6651) A box opened over columns whose box closed in the tick just before starts with its water at standstill:
// rebuild hands a leaving column's speed to the grid as face velocities, but the columns that enter a box take their
// speed from velXMmS / velYMmS, which read the discharges the grid's next substep has not computed yet.
// Flat-bed channel, 11 m of water, source ramped up at the west, matched sink spread over the east tile, a box over
// the middle tile that closes by itself (short holds), then opened again over the same columns.
struct ReopenChannel {
    static constexpr int nx = 48, ny = 16, nz = 16;
    std::unique_ptr<Hybrid> h;
    explicit ReopenChannel(const TierConfig& tc) {
        TierConfig t = tc;
        t.regionHoldTicks = 20;
        t.steadyCloseTicks = 20;   // the box closes by itself, 20 ticks after it settles
        t.windowTicks = 20;
        t.plainIn2D = true;        // a plain channel's slope alone opens no box; openCellarBoxes does
        t.steadyUm = 12000000;     // above any depth change: the steady close is the close path
        Terrain3 terr(nx, ny, nz); // flat bed 0 everywhere
        Config c2; c2.tileSize = 16;
        h = std::make_unique<Hybrid>(c2, Config3{}, terr, t);
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) h->setDepthUm(i, j, 11000000); // 11 m
        h->evaluate();
    }
    // one tick with the source ramped toward target and the matched sink at the east
    void step(int k, int64_t target) {
        const int64_t rate = target * std::min(k + 1, 400) / 400;
        for (int j = 0; j < ny; ++j) {
            h->setSourceMm3s(0, j, rate);
            for (int i = nx - 16; i < nx; ++i) h->takeUm(i, j, (int64_t)(rate / 640000)); // matched sink: 16 x rate/640000 = rate/40000 um per row per tick, as the source adds
        }
        h->tick();
    }
    int64_t boxMomentum() const { // x-momentum of every box, Cells::totalMomentum's units (um * 1e-9 m/s)
        int64_t s = 0;
        for (int b = 0; b < h->boxCount(); ++b) s += h->cells(b)->totalMomentum(0);
        return s;
    }
    int64_t faceMomentum(int x0, int y0, int x1, int y1) const { // east face velocity x column water, over the rect
        int64_t s = 0;
        for (int j = y0; j < y1; ++j)
            for (int i = x0; i < x1; ++i) s += (int64_t)h->g.depthUm(i, j) * h->g.faceVelE9(0, i + 1, j);
        return s;
    }
};

struct ReopenResult {
    int64_t beforeBox = 0;     // box x-momentum on the last tick it was open
    int64_t afterFace = 0;     // face x-momentum of the same columns right after the closing
    int64_t reopened = 0;      // box x-momentum right after opening again, before any tick
    int64_t massError = 0;
    int perColumnOk = 0;       // columns whose reopened x-speed is within 5% of the grid's face-mean speed after the closing
    int perColumnN = 0;
    std::vector<int64_t> colFace, colReopen;   // per box column, row-major
    uint64_t reopenedHash = 0; // grid state hash right after the reopening
    bool openedThenClosed = false;
    bool reopenedAll = false;
};

bool within5(int64_t got, int64_t want);

ReopenResult runReopenChannel(int gapTicks, bool saveInGap = false) { // gapTicks: ticks run between the closing and the reopening
    std::unique_ptr<ReopenChannel> chPtr = std::make_unique<ReopenChannel>(TierConfig{});
    ReopenChannel& ch = *chPtr;
    Hybrid* h = ch.h.get();
    const int64_t target = 3000000000LL; // 3 m^3/s per row: 11 m deep at ~0.25 m/s
    for (int k = 0; k < 800; ++k) ch.step(k, target);
    EXPECT_TRUE(h->openCellarBoxes({ { 20, 8 }, { 21, 8 } })) << "the box over the middle tile";
    h->tick();
    EXPECT_EQ(h->boxCount(), 1);
    const int x0 = h->boxX(), y0 = h->boxY(), x1 = x0 + h->cells()->nx(), y1 = y0 + h->cells()->ny();
    ReopenResult r;
    for (int k = 0; k < 200 && h->hasBox(); ++k) {
        r.beforeBox = ch.boxMomentum();
        ch.step(800 + k, target);
    }
    r.openedThenClosed = !h->hasBox();
    r.afterFace = ch.faceMomentum(x0, y0, x1, y1);
    // the speed the grid holds for each column right after the closing: the mean of its two faces
    for (int j = y0; j < y1; ++j)
        for (int i = x0; i < x1; ++i) r.colFace.push_back((h->g.faceVelE9(0, i, j) + h->g.faceVelE9(0, i + 1, j)) / 2);
    if (saveInGap) {   // save and load in the gap, into a fresh Hybrid over the same ground, then open
        std::vector<uint8_t> buf;
        h->captureState(buf);
        chPtr = std::make_unique<ReopenChannel>(TierConfig{});
        EXPECT_TRUE(chPtr->h->restoreState(buf.data(), buf.size()));
        h = chPtr->h.get();
    }
    for (int k = 0; k < gapTicks; ++k) chPtr->step(1000 + k, target);
    std::vector<std::array<int, 2>> cols;
    for (int j = y0; j < y1; ++j) for (int i = x0; i < x1; ++i) cols.push_back({ i, j });
    EXPECT_TRUE(h->openCellarBoxes(cols)) << "opened again over the same columns";
    r.reopenedAll = true;
    for (const auto& c : cols) r.reopenedAll = r.reopenedAll && h->boxAt(c[0], c[1]) >= 0;
    r.reopened = chPtr->boxMomentum();
    r.reopenedHash = h->g.stateHash();
    auto columnSpeeds = [&](std::vector<int64_t>& out) {
        out.clear();
        const Cells& c = *h->cells();
        for (int j = 0; j < c.ny(); ++j)
            for (int i = 0; i < c.nx(); ++i) {
                int64_t mom = 0, fill = 0;
                for (int k = 0; k < c.nz(); ++k) { mom += c.momentum(i, j, k, 0); fill += std::max(0, c.fillUm(i, j, k)); }
                out.push_back(fill > 0 ? mom / fill : 0);
            }
    };
    columnSpeeds(r.colReopen);
    r.perColumnN = (int)std::min(r.colFace.size(), r.colReopen.size());
    for (int q = 0; q < r.perColumnN; ++q)
        if (within5(r.colReopen[q], r.colFace[q])) ++r.perColumnOk;
    r.massError = h->massErrorUm();
    return r;
}

bool within5(int64_t got, int64_t want) { return (__int128)std::llabs(got - want) * 20 <= (__int128)std::llabs(want); }

// (#6651) Measured on staging: beforeBox 729863660021350328, afterFace 718237376651256586 (98.4%), reopened 0,
// massError 0. The closing keeps the momentum in the face velocities; the box opened in the same tick gap takes
// none of it. Red until rebuild writes the discharge of the faces it just wrote.
TEST(SweHybrid, ReopenInTheSameTickGapKeepsTheCurrent) {
    const ReopenResult r = runReopenChannel(0);
    std::printf("[ swe hybrid ] reopen in the same tick gap: before %lld, face after closing %lld, reopened %lld, mass %lld, per-column %d/%d\n",
                (long long)r.beforeBox, (long long)r.afterFace, (long long)r.reopened, (long long)r.massError, r.perColumnOk, r.perColumnN);
    EXPECT_TRUE(r.openedThenClosed) << "the box was open, then closed by itself";
    EXPECT_TRUE(r.reopenedAll) << "all of the box's columns are covered again";
    EXPECT_TRUE(within5(r.afterFace, r.beforeBox)) << "the closing keeps the x-momentum in the face velocities";
    EXPECT_TRUE(within5(r.reopened, r.beforeBox)) << "the reopened box keeps the current";
    EXPECT_EQ(r.perColumnOk, r.perColumnN) << "every column keeps the speed the grid holds right after the closing";
    EXPECT_EQ(r.massError, 0);
}

// (#6651) A save and load in the tick gap, then the same reopening: the discharge is in the save, so the state
// after reopening is the same as without the save.
TEST(SweHybrid, ReopenAfterLoadInTheGapKeepsTheCurrent) {
    const ReopenResult plain = runReopenChannel(0);
    const ReopenResult loaded = runReopenChannel(0, true);
    EXPECT_EQ(loaded.reopened, plain.reopened) << "a load in the gap changes nothing";
    EXPECT_EQ(loaded.reopenedHash, plain.reopenedHash) << "the grid state after the reopening is the same";
    EXPECT_EQ(loaded.massError, 0);
}

// (#6651) Counter-case: one tick run between the closing and the reopening, and the grid's substep has refreshed
// the discharges, so the reopened box keeps the current. Green on staging: only the tick gap is at fault.
TEST(SweHybrid, ReopenAfterOneTickKeepsTheCurrent) {
    const ReopenResult r = runReopenChannel(1);
    std::printf("[ swe hybrid ] reopen after one tick: before %lld, face after closing %lld, reopened %lld, mass %lld\n",
                (long long)r.beforeBox, (long long)r.afterFace, (long long)r.reopened, (long long)r.massError);
    ASSERT_TRUE(r.openedThenClosed) << "the box was open, then closed by itself";
    ASSERT_TRUE(r.reopenedAll) << "all of the box's columns are covered again";
    EXPECT_TRUE(within5(r.afterFace, r.beforeBox)) << "the closing keeps the x-momentum in the face velocities";
    EXPECT_TRUE(within5(r.reopened, r.beforeBox)) << "after one tick the reopened box keeps the current";
    EXPECT_EQ(r.massError, 0);
}

} // namespace

// (#6588) 3D boxes in 8 x 8 pieces. Each scene runs with the old sizes (tiles of 16 with a tile of margin) and the new ones
// (tiles of 8, none round an edit or a roof), and the two mixes.
namespace {
struct Sizes { int tile, margin; };
constexpr Sizes kSizes[] = { { 16, 1 }, { 16, 0 }, { 8, 1 }, { 8, 0 } };

// boxes opened (none of the tick before overlaps it) and closed (none of this tick's overlaps it), and the most cells
struct BoxChurn {
    std::vector<std::array<int, 4>> prev;
    int opened = 0, closed = 0;
    int64_t peak = 0;
    void see(const Hybrid& h) {
        std::vector<std::array<int, 4>> now;
        for (int b = 0; b < h.boxCount(); ++b)
            now.push_back({ h.boxX(b), h.boxY(b), h.boxX(b) + h.cells(b)->nx(), h.boxY(b) + h.cells(b)->ny() });
        auto meets = [](const std::array<int, 4>& a, const std::vector<std::array<int, 4>>& v) {
            for (const auto& q : v)
                if (a[0] < q[2] && q[0] < a[2] && a[1] < q[3] && q[1] < a[3]) return true;
            return false;
        };
        for (const auto& a : now) opened += !meets(a, prev);
        for (const auto& a : prev) closed += !meets(a, now);
        prev = std::move(now);
        peak = std::max(peak, h.cells3());
    }
};

// 64 x 64 x 16, the bed on layer 4, a lake to 7 m, no source
std::unique_ptr<Hybrid> PiecesLake(const Sizes& z, JobSystem* js = nullptr) {
    Terrain3 t(64, 64, 16);
    for (int j = 0; j < 64; ++j)
        for (int i = 0; i < 64; ++i)
            for (int k = 0; k < 4; ++k) t.set(i, j, k, true);
    Config c2;
    c2.tileSize = 16;
    TierConfig tc;
    tc.tileSize = z.tile;
    tc.margin = z.margin;
    tc.maxCells3 = 20000;
    auto h = std::make_unique<Hybrid>(c2, Config3{}, t, tc);
    h->setJobs(js);
    for (int j = 0; j < 64; ++j)
        for (int i = 0; i < 64; ++i) h->setDepthUm(i, j, 3000000);
    h->evaluate();
    return h;
}

// the box an event over [i0, i1] x [j0, j1] opens: x0, y0, x1, y1, cells
std::array<int64_t, 5> OpenedBy(const Sizes& z, int i0, int j0, int i1, int j1) {
    auto h = PiecesLake(z);
    h->receiveDrop(i0, j0, i1, j1, 0);
    h->tick();
    EXPECT_EQ(h->boxCount(), 1);
    if (h->boxCount() != 1) return {};
    return { h->boxX(), h->boxY(), h->boxX() + h->cells()->nx(), h->boxY() + h->cells()->ny(), h->cells3() };
}

// a box, a 50 cm bump, a second drop one piece east, then quiet
void GrowShrink(Hybrid& h, int k) {
    if (k == 0) h.receiveDrop(20, 20, 21, 21, 500000);
    if (k == 60) h.receiveDrop(28, 20, 29, 21, 0);
    h.tick();
}
} // namespace

TEST(SwePieces, DropBoxIsSmall) {
    using A = std::array<int64_t, 5>;
    EXPECT_EQ(OpenedBy({ 16, 1 }, 20, 20, 20, 20), (A{ 0, 0, 48, 48, 11520 }));
    EXPECT_EQ(OpenedBy({ 16, 0 }, 20, 20, 20, 20), (A{ 16, 16, 32, 32, 1280 }));
    EXPECT_EQ(OpenedBy({ 8, 1 }, 20, 20, 20, 20), (A{ 8, 8, 32, 32, 2880 }));
    EXPECT_EQ(OpenedBy({ 8, 0 }, 20, 20, 20, 20), (A{ 16, 16, 24, 24, 320 }));
}

TEST(SwePieces, EditRectWithNoMarginOpensTheTilesOnly) {
    using A = std::array<int64_t, 5>;
    EXPECT_EQ(OpenedBy({ 16, 0 }, 14, 14, 26, 18), (A{ 0, 0, 32, 32, 5120 }));
    EXPECT_EQ(OpenedBy({ 8, 0 }, 14, 14, 26, 18), (A{ 8, 8, 32, 24, 1920 }));
}

TEST(SwePieces, LakeRoundTripBitExact) {
    for (const Sizes z : kSizes) {
        SCOPED_TRACE(z.tile * 10 + z.margin);
        auto h = PiecesLake(z);
        h->receiveDrop(20, 20, 20, 20, 0);
        int k = 0;
        for (h->tick(); h->hasBox() && k < 3000; ++k) h->tick();
        ASSERT_FALSE(h->hasBox());
        int off = 0;
        for (int j = 0; j < 64; ++j)
            for (int i = 0; i < 64; ++i) off += h->g.depthUm(i, j) != 3000000;
        EXPECT_EQ(off, 0);
        EXPECT_EQ(h->massErrorUm(), 0);
        EXPECT_EQ(h->seamErrorUm(), 0);
    }
}

TEST(SwePieces, GrowShrinkWhileMoving) {
    for (const Sizes z : kSizes) {
        SCOPED_TRACE(z.tile * 10 + z.margin);
        auto h = PiecesLake(z);
        BoxChurn churn;
        const int T = h->mask.tileCount();
        std::vector<int> tier(T, 0), at(T, -1000000);
        int64_t total = 0;
        int flips = 0;
        for (int k = 0; k < 2000; ++k) {
            GrowShrink(*h, k);
            churn.see(*h);
            if (k == 10) total = h->totalUm();
            if (k > 10) ASSERT_EQ(h->totalUm(), total) << k;
            for (int t = 0; t < T; ++t) {
                const int now = h->mask.tier(t) == Tier::D3;
                if (now == tier[t]) continue;
                flips += k - at[t] < 400;
                tier[t] = now; at[t] = k;
            }
        }
        EXPECT_EQ(flips, 0) << "a tile changed tier twice within 10 s";
        EXPECT_EQ(h->worstLedgerUm(), 0);
        EXPECT_EQ(h->massErrorUm(), 0);
        EXPECT_EQ(h->seamErrorUm(), 0);
        std::printf("[ swe pieces ] bump tile %d margin %d: peak %lld cells, per 1000 ticks %.1f boxes opened, %.1f closed, %.1f rebuilds, "
                    "box at the end %d\n", z.tile, z.margin, (long long)churn.peak, churn.opened / 2.0, churn.closed / 2.0,
                    h->rebuilds() / 2.0, (int)h->hasBox());
    }
}

TEST(SwePieces, StateStepsOnBitIdentical) {
    auto h = PiecesLake({ 8, 0 });
    for (int k = 0; k < 90; ++k) GrowShrink(*h, k);
    ASSERT_TRUE(h->hasBox());
    std::vector<uint8_t> bytes;
    h->captureState(bytes);
    auto n = PiecesLake({ 8, 0 });
    ASSERT_TRUE(n->restoreState(bytes.data(), bytes.size()));
    for (int k = 90; k < 190; ++k) {
        GrowShrink(*h, k);
        GrowShrink(*n, k);
        ASSERT_EQ(n->stateHash(), h->stateHash()) << k;
    }
}

TEST(SwePieces, HashThreads) {
    auto run = [](JobSystem* js) {
        auto h = PiecesLake({ 8, 0 }, js);
        for (int k = 0; k < 600; ++k) GrowShrink(*h, k);
        return h->stateHash();
    };
    JobSystem js4(4), js16(16);
    const uint64_t a = run(nullptr);
    EXPECT_EQ(run(&js4), a);
    EXPECT_EQ(run(&js16), a);
}

#endif
