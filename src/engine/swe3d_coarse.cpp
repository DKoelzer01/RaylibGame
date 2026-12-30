// (#6504 step 3) DIAG, stand-alone: see swe3d_coarse.h.
#include "swe3d_coarse.h"
#include "jobsystem.h"

#include <algorithm>
#include <chrono>
#include <random>
#include <cmath>
#include <cstdio>
#include <cstring>
#if defined(__x86_64__)
#include <immintrin.h>
#endif

namespace swe {
namespace {
double NowMs() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
inline void Pause() {
#if defined(__x86_64__)
    _mm_pause();
#else
    std::this_thread::yield();
#endif
}
constexpr int kChunk = 512;                            // cells a chunk; also the grain of every sum
constexpr int kDense = 48;                             // the last level is solved exactly up to this size
}

bool CoarseTeam::take() {
    uint64_t v = state.load(std::memory_order_acquire);
    for (;;) {
        const uint64_t next = v & 0xffff, n = v >> 16 & 0xffff;
        if (next >= n) return false;
        if (state.compare_exchange_weak(v, v + 1, std::memory_order_acq_rel, std::memory_order_acquire)) {
            call(arg, (int)next);                      // safe: the caller waits for this chunk before it sets the next loop
            done.fetch_add(1, std::memory_order_release);
            return true;
        }
    }
}
void CoarseTeam::start(Call c, const void* p, int chunks) {
    call = c; arg = p; done.store(0, std::memory_order_relaxed);
    state.store(++gen << 32 | (uint64_t)chunks << 16, std::memory_order_release);
    while (take()) {}
    while (done.load(std::memory_order_acquire) < chunks) Pause();
}

void CoarseBoxes(JobSystem* js, int threads, const std::vector<CoarseTeam*>& teams, const std::function<void(int)>& box) {
    const int n = (int)teams.size();
    const bool help = js && threads > 1;
    for (CoarseTeam* t : teams) t->shared = help;
    if (!help) { for (int b = 0; b < n; ++b) box(b); return; }
    struct Gang { std::atomic<int> next{ 0 }, done{ 0 }, inside{ 0 }; std::atomic<bool> closed{ false }; int n = 0; const std::vector<CoarseTeam*>* teams = nullptr; const std::function<void(int)>* box = nullptr; };
    auto g = std::make_shared<Gang>(); g->n = n; g->teams = &teams; g->box = &box;
    auto work = [](Gang& w) {
        for (int b; (b = w.next.fetch_add(1)) < w.n;) { (*w.box)(b); w.done.fetch_add(1); }
        while (w.done.load() < w.n) { bool any = false; for (CoarseTeam* t : *w.teams) any |= t->take(); if (!any) Pause(); }
    };
    for (int t = 1; t < threads; ++t) js->submit(0, [g, work] { g->inside.fetch_add(1); if (!g->closed.load()) work(*g); g->inside.fetch_sub(1); }, JobSystem::inBackgroundJob(), JobTag::Fluid);
    work(*g);
    g->closed.store(true);                             // a job that starts from here on touches only the shared counters
    while (g->inside.load() > 0) Pause();
}

template <class F> void CoarseSolver::each(int from, int to, const F& fn) {
    const int n = to - from, parts = (n + kChunk - 1) / kChunk;
    team.run(parts, [&](int c) { fn(from + c * kChunk, std::min(to, from + (c + 1) * kChunk)); });
}
template <class F> double CoarseSolver::most(const F& fn) {
    const int parts = (m + kChunk - 1) / kChunk;
    team.run(parts, [&](int c) { double w = 0; for (int i = c * kChunk; i < std::min(m, (c + 1) * kChunk); ++i) w = std::max(w, fn(i)); part[c] = w; });
    double w = 0; for (int c = 0; c < parts; ++c) w = std::max(w, part[c]);
    return w;
}
template <class F> double CoarseSolver::sum(const F& fn) {
    const int parts = (m + kChunk - 1) / kChunk;
    team.run(parts, [&](int c) { double w = 0; for (int i = c * kChunk; i < std::min(m, (c + 1) * kChunk); ++i) w += fn(i); part[c] = w; });
    double w = 0; for (int c = 0; c < parts; ++c) w += part[c];
    return w;
}

void CoarseSolver::setup(const CoarseSystem& s) {
    hasTall = false;
    if (!s.span.empty()) for (size_t c = 0; c < s.size(); ++c) if (s.on[c] && s.span[c] > 1) hasTall = true;
    if (!hasTall) { setup6(s); return; }   // (15115) no tall cell: the old six-slot path
    const size_t st[3] = { s.stride(0), s.stride(1), s.stride(2) };
    cellOf.clear(); nodeOf.assign(s.size(), -1); hasTall = false;
    std::vector<int> blk;
    auto isBottom = [&](size_t c) { return s.own.empty() || s.own[c] == (int)c; };
    // (15244) rule: one tall cell per column. Two in one column would share an (i + j) group and relax
    // at the same time on several threads. Count it as a fault, do not solve in silence.
    for (int j = 0; j < s.ny; ++j) for (int i = 0; i < s.nx; ++i) {
        int count = 0;
        for (int k = 0; k < s.nz; ++k) { const size_t c = (size_t)(k + 1) * st[2] + (size_t)(j + 1) * st[1] + i + 1; if (s.on[c] && isBottom(c) && !s.span.empty() && s.span[c] > 1) ++count; }
        if (count > 1) { ++tallColumnFaults; std::fprintf(stderr, "[ 5887 ] two tall cells in column (%d,%d)\n", i, j); }
    }
    for (int colour = 0; colour < 2; ++colour) {
        for (int k = 0; k < s.nz; ++k) for (int j = 0; j < s.ny; ++j) {
            size_t c = (size_t)(k + 1) * st[2] + (size_t)(j + 1) * st[1] + 1 + ((j + k + colour) & 1);
            for (int i = (j + k + colour) & 1; i < s.nx; i += 2, c += 2)
                if (s.on[c] && isBottom(c) && (s.span.empty() || s.span[c] == 1)) { nodeOf[c] = (int)cellOf.size(); cellOf.push_back((int)c); blk.push_back(i | j << 10 | k << 20); }
        }
        if (colour == 0) red = (int)cellOf.size();
    }
    tallFrom = (int)cellOf.size();
    for (int parity = 0; parity < 2; ++parity) {   // (15093 p.4) tall nodes in two groups by i+j parity
        for (int k = 0; k < s.nz; ++k) for (int j = 0; j < s.ny; ++j) for (int i = 0; i < s.nx; ++i) {
            const size_t c = (size_t)(k + 1) * st[2] + (size_t)(j + 1) * st[1] + i + 1;
            if (((i + j) & 1) == parity && s.on[c] && isBottom(c) && !s.span.empty() && s.span[c] > 1) { nodeOf[c] = (int)cellOf.size(); cellOf.push_back((int)c); blk.push_back(i | j << 10); hasTall = true; }   // (15093 p.5) tall blocks key on the 2x2 columns only
        }
        if (parity == 0) tallSplit = (int)cellOf.size();
    }
    m = (int)cellOf.size(); map0.assign(m, -1);
    // face lists: cubes get 6 entries (behind then ahead per axis, as before); a tall node one per layer slot
    faBeg.assign(m, 0); faCnt.assign(m, 0); faNb.clear(); faA.clear(); faF.clear(); faBehind.clear(); faJoined.clear(); faSlot.clear();
    for (int i = 0; i < m; ++i) {
        faBeg[i] = (int)faNb.size();
        const size_t c = cellOf[i]; const int sp = s.span.empty() ? 1 : s.span[c];
        for (int kk = 0; kk < sp; ++kk) { const size_t sl = c + (size_t)kk * st[2];
            for (int a = 0; a < 3; ++a) for (int behind = 1; behind >= 0; --behind) {
                const size_t f_ = behind ? sl : sl + st[a];
                if (s.own.empty() ? false : s.own[f_ - st[a]] == s.own[f_]) continue;   // inside one tall cell
                if (!(s.g[a][f_] > 0)) continue;
                const size_t oc = behind ? f_ - st[a] : f_;
                const int nbv = nodeOf[s.own.empty() ? oc : s.own[oc]];
                faNb.push_back(nbv < 0 ? m : nbv);
                faA.push_back(a); faF.push_back((int)f_); faBehind.push_back((uint8_t)behind);
                faJoined.push_back((uint8_t)(nbv >= 0 && (s.up[a][f_] > 0 || s.dn[a][f_] > 0)));   // joined only to a solved neighbour
                faSlot.push_back(Slot{});
            } }
        faCnt[i] = (int)faNb.size() - faBeg[i];
    }
    for (auto* v : { &f, &cc, &lo, &r, &rn }) v->assign(m, 0);
    for (auto* v : { &Y, &P, &Yn, &Pn }) v->assign(m + 1, 0);
    for (auto* v : { &a0, &ex, &inv }) v->assign(m, 0);
    for (auto* v : { &d, &z, &p, &Ap, &res }) v->assign(m + 1, 0);
    a.assign(faNb.size(), 0); aNew.assign(faNb.size(), 0); first = true;   // all written before they are read
    lv.assign(m, 0); act.assign(m + 1, 0);
    part.assign(m / kChunk + 2, 0);

    // blocks: cells of one 2x2x2 cube that faces join; two parts of one cube never touch, so cube parity colours every level
    // (15093 p.5) tall cells block only with tall cells over the same 2x2 columns; never with a cube
    L.clear();
    auto coarsen = [&](int n, const std::vector<int>& at, const std::vector<uint8_t>& kind, auto&& neighbours, std::vector<int>& map, std::vector<int>& to, size_t entries) {
        Level C;
        std::vector<int> stack, colour, cb; std::vector<uint8_t> kind_of;
        map.assign(n, -1);
        auto cube = [&](int i) { return (at[i] >> 1 & 0x1ff) | (at[i] >> 11 & 0x1ff) << 10 | (at[i] >> 21 & 0x1ff) << 20; };
        for (int i = 0; i < n; ++i) {
            if (map[i] >= 0) continue;
            bool any = false; neighbours(i, [&](int v, size_t) { if (kind[v] == kind[i]) any = true; });
            if (!any) continue;                          // joined to nothing of its kind: the sweeps solve it alone
            const int id = (int)cb.size(), q = cube(i);
            cb.push_back(q); kind_of.push_back(kind[i]); colour.push_back(((q & 0x3ff) + (q >> 10 & 0x3ff) + (q >> 20)) & 1);
            map[i] = id; stack.assign(1, i);
            while (!stack.empty()) { const int u = stack.back(); stack.pop_back(); neighbours(u, [&](int v, size_t) { if (map[v] < 0 && cube(v) == q && kind[v] == kind[u]) { map[v] = id; stack.push_back(v); } }); }
        }
        if (!splitBlocks) {                             // (test only) one block a cube, rock or not
            std::vector<std::pair<int, int>> by; for (int i = 0; i < (int)cb.size(); ++i) by.push_back({ cb[i], i });
            std::sort(by.begin(), by.end());
            std::vector<int> ren(cb.size()); std::vector<int> cb2, co2; std::vector<uint8_t> ko2;
            for (size_t i = 0; i < by.size(); ++i) { if (i == 0 || by[i].first != by[i - 1].first) { cb2.push_back(by[i].first); co2.push_back(colour[by[i].second]); ko2.push_back(kind_of[by[i].second]); } ren[by[i].second] = (int)cb2.size() - 1; }
            for (int& v : map) if (v >= 0) v = ren[v];
            cb = cb2; colour = co2; kind_of = ko2;
        }
        C.n = (int)cb.size();
        // (15093 p.5) four groups: red cubes, black cubes, tall (I+J) even, tall (I+J) odd; neighbours never share a group
        std::vector<int> grp(C.n); for (int j = 0; j < C.n; ++j) grp[j] = kind_of[j] ? 2 + colour[j] : colour[j];
        std::vector<int> ren(C.n); int at0 = 0;
        for (int w = 0; w < 4; ++w) { for (int j = 0; j < C.n; ++j) if (grp[j] == w) ren[j] = at0++; if (w == 0) C.red = at0; C.gB[w] = at0; }
        C.blk.resize(C.n); for (int i = 0; i < C.n; ++i) C.blk[ren[i]] = cb[i];
        C.tall.assign(C.n, 0); for (int i = 0; i < n; ++i) if (map[i] >= 0) C.tall[ren[map[i]]] = kind[i];   // (15093 p.5) every child of a block has the same kind
        C.childPtr.assign(C.n + 1, 0);
        for (int& v : map) if (v >= 0) { v = ren[v]; ++C.childPtr[v + 1]; }
        for (int i = 0; i < C.n; ++i) C.childPtr[i + 1] += C.childPtr[i];
        C.child.resize(C.childPtr[C.n]);
        { std::vector<int> w(C.childPtr.begin(), C.childPtr.end() - 1); for (int i = 0; i < n; ++i) if (map[i] >= 0) C.child[w[map[i]]++] = i; }
        to.assign(entries, -1); C.ptr.assign(C.n + 1, 0);
        std::vector<int> seen(C.n, -1);
        for (int I = 0; I < C.n; ++I) {
            const int from = (int)C.col.size();
            for (int q = C.childPtr[I]; q < C.childPtr[I + 1]; ++q) neighbours(C.child[q], [&](int v, size_t e) {
                const int J = map[v];
                if (J < 0) return;                 // (15115) neighbour with no block of its kind: to[e] stays -1 (no block)
                if (J == I) { to[e] = -2; return; }  // (15233) same block: inner face, cancels in the block sum; not -1

                if (seen[J] < from) { seen[J] = (int)C.col.size(); C.col.push_back(J); }
                to[e] = seen[J];
            });
            C.ptr[I + 1] = (int)C.col.size();
        }
        C.val.assign(C.col.size(), 0); for (auto* v : { &C.ex, &C.inv, &C.x, &C.b, &C.r }) v->assign(C.n, 0);
        L.push_back(std::move(C));
    };
    std::vector<uint8_t> kind(m, 0); for (int i = tallFrom; i < m; ++i) kind[i] = 1;
    coarsen(m, blk, kind, [&](int i, auto&& fn) { for (int q = faBeg[i]; q < faBeg[i] + faCnt[i]; ++q) if (faJoined[q]) fn(faNb[q], (size_t)q); }, map0, to0, faNb.size());
    const int denseLim = denseLimitOverride > 0 ? denseLimitOverride : kDense;   // (15233 test only)
    while (!L.empty() && L.back().n > denseLim && L.size() < 9) {
        const size_t l = L.size() - 1;
        std::vector<int> map, to;
        const std::vector<int> ptr = L[l].ptr, col = L[l].col, at = L[l].blk;
        const std::vector<uint8_t> bk = L[l].tall;
        coarsen(L[l].n, at, bk, [&](int i, auto&& fn) { for (int q = ptr[i]; q < ptr[i + 1]; ++q) fn(col[q], (size_t)q); }, map, to, col.size());
        L[l].map = map; L[l].to = to;
        if (L.back().n == 0 || L.back().n * 10 > L[l].n * 9) { L.pop_back(); break; }
    }
    if (!L.empty() && L.back().n > denseLim) L.back().map.clear();
}

void CoarseSolver::load(const CoarseSystem& s) {
    if (!hasTall) { load6(s); return; }
    cap = s.cap;
    const size_t st[3] = { s.stride(0), s.stride(1), s.stride(2) };
    htNode.assign(m, cap);
    for (int i = 0; i < m; ++i) if (!s.ht.empty()) htNode[i] = s.ht[cellOf[i]];
    each(0, m, [&](int from, int to) {
        for (int i = from; i < to; ++i) {
            const size_t c = cellOf[i];
            f[i] = s.f[c]; cc[i] = s.cc[c]; lv[i] = s.lvl[c]; lo[i] = s.lvl[c] ? s.sh[c] : 0; Y[i] = std::max(lo[i], s.Y[c]); P[i] = lv[i] ? std::max(0.0, Y[i] - htNode[i]) : Y[i];
            for (int q = faBeg[i]; q < faBeg[i] + faCnt[i]; ++q) {
                const int a_ = faA[q], f_ = faF[q]; const bool behind = faBehind[q];
                Slot& x = faSlot[q];
                x = { behind ? s.s0[a_][f_] : -s.s0[a_][f_], (float)s.g[a_][f_],
                      (float)(behind ? s.up[a_][f_] : s.dn[a_][f_]), (float)(behind ? s.dn[a_][f_] : s.up[a_][f_]), 0 };
                // (#5887 step 4 point 2) the constant part of headTerm (layer x 1e6, level cells on tall faces) into t0
                if (a_ < 2 && !s.span.empty()) {
                    const int oB = s.own[f_ - st[a_]], oA = s.own[f_];
                    if (s.span[oB] > 1 || s.span[oA] > 1) {
                        const double cb = s.lvl[oB] ? (double)(oB / st[2] + s.layerBase) * 1e6 : 0;
                        const double ca = s.lvl[oA] ? (double)(oA / st[2] + s.layerBase) * 1e6 : 0;
                        x.t0 += x.g * (behind ? (cb - ca) : (ca - cb));   // ahead faces feel the constant the other way round
                    }
                }
                if (faNb[q] == m && x.g > 0) {   // a cell not solved: its Y is a number
                    const int oc = behind ? (s.own.empty() ? (int)(f_ - st[a_]) : s.own[f_ - st[a_]]) : (s.own.empty() ? f_ : s.own[f_]);
                    x.t0 += x.g * (behind && a_ == 2 && s.lvl[oc] ? std::max(0.0, s.Y[oc] - (s.ht.empty() ? cap : s.ht[oc])) : s.Y[oc]);
                }
            }
        }
    });
}

// Leftovers at y (pt: what the face above feels); weights: also every slot's slope into a. Returns the worst.
double CoarseSolver::evaluate(const std::vector<double>& y, const std::vector<double>& pt, std::vector<double>& out, bool weights) {
    if (!hasTall) return evaluate6(y, pt, out, weights);
    const int parts = (m + kChunk - 1) / kChunk;
    team.run(parts, [&](int ch) {
        double worst = 0;
        for (int i = ch * kChunk, to = std::min(m, (ch + 1) * kChunk); i < to; ++i) {
            double rr = f[i] - (lv[i] ? std::min(y[i] - lo[i], cc[i]) : cc[i]);
            for (int q = faBeg[i]; q < faBeg[i] + faCnt[i]; ++q) {
                const Slot& s_ = faSlot[q]; const int nbq = faNb[q];
                const double t = s_.t0 + s_.g * ((faA[q] == 2 && faBehind[q] ? pt[nbq] : y[nbq]) - (faA[q] == 2 && !faBehind[q] ? pt[i] : y[i]));
                const double k = t > 0 || (t == 0 && !faBehind[q]) ? s_.in : s_.out;            // at 0 both sides must pick the same
                rr += t * k;
                if (weights) aNew[q] = (float)(s_.g * k);
            }
            out[i] = rr;
            worst = std::max(worst, y[i] <= lo[i] && rr < 0 ? 0 : std::fabs(rr));
        }
        part[ch] = worst;
    });
    double worst = 0; for (int c = 0; c < parts; ++c) worst = std::max(worst, part[c]);
    return worst;
}

// The linear system at Y: cells on their bound out, slopes of this piece in; then the blocks' sums.
void CoarseSolver::linearise() {
    if (!hasTall) { linearise6(); return; }
    const double t0 = NowMs();
    auto brim = [&](int i) { return lv[i] && (Y[i] > htNode[i] || (Y[i] == htNode[i] && r[i] > 0)); };          // full to the cell's top: holds no more, pushes on the face above
    each(0, m, [&](int from, int to) { for (int i = from; i < to; ++i) act[i] = Y[i] > lo[i] || r[i] > 0; });
    const int parts = (m + kChunk - 1) / kChunk;
    team.run(parts, [&](int ch) {
        int any = 0;
        thread_local std::vector<float> w;   // (15115) one work array per thread, not one heap vector per cell
        for (int i = ch * kChunk, to = std::min(m, (ch + 1) * kChunk); i < to; ++i) {
            w.assign(faCnt[i], 0); float e = 0, sum_ = 0;
            if (act[i]) {
                const bool top = brim(i);
                e = lv[i] && !top ? 1 : 0;
                for (int q = faBeg[i]; q < faBeg[i] + faCnt[i]; ++q) w[q - faBeg[i]] = aNew[q];
                if (lv[i] && !top) for (int q = faBeg[i]; q < faBeg[i] + faCnt[i]; ++q) if (faA[q] == 2 && !faBehind[q]) w[q - faBeg[i]] = 0;   // the face above feels pt, not Y
                for (int q = faBeg[i]; q < faBeg[i] + faCnt[i]; ++q) {
                    const int nbq = faNb[q];
                    if (!act[nbq] || (faA[q] == 2 && faBehind[q] && lv[nbq] && !brim(nbq))) { e += w[q - faBeg[i]]; w[q - faBeg[i]] = 0; }
                    else sum_ += w[q - faBeg[i]];
                }
            }
            any += ex[i] != e || std::memcmp(w.data(), &a[faBeg[i]], w.size() * sizeof(float)) != 0;
            std::memcpy(&a[faBeg[i]], w.data(), w.size() * sizeof(float));
            ex[i] = e; a0[i] = e + sum_; inv[i] = a0[i] > 1e-12f ? 1 / a0[i] : 0;
        }
        part[ch] = any;
    });
    for (int c = 0; c < parts; ++c) changedSince += (int)part[c];
    if (!first && changedSince <= stale * m) { refresh += NowMs() - t0; return; }                                                   
    ++refreshes; first = false; changedSince = 0;
    for (size_t l = 0; l < L.size(); ++l) {
        Level& C = L[l];
        const std::vector<int>& to_ = l == 0 ? to0 : L[l - 1].to;
        each(0, C.n, [&](int from, int to) {
            for (int I = from; I < to; ++I) {
                for (int q = C.ptr[I]; q < C.ptr[I + 1]; ++q) C.val[q] = 0;
                float e = 0;
                for (int h = C.childPtr[I]; h < C.childPtr[I + 1]; ++h) {
                    const int c = C.child[h];
                    if (l == 0) { e += ex[c]; for (int q = faBeg[c]; q < faBeg[c] + faCnt[c]; ++q) { if (to_[q] >= 0) C.val[to_[q]] += a[q]; else if (to_[q] == -1) e += a[q]; } }   // (15233) only -1 (no block) keeps its weight in the diagonal; -2 (same block) cancels
                    else { const Level& F = L[l - 1]; e += F.ex[c]; for (int q = F.ptr[c]; q < F.ptr[c + 1]; ++q) { if (to_[q] >= 0) C.val[to_[q]] += F.val[q]; else if (to_[q] == -1) e += F.val[q]; } }
                }
                float dg = e; for (int q = C.ptr[I]; q < C.ptr[I + 1]; ++q) dg += C.val[q];
                C.ex[I] = e; C.inv[I] = dg > 1e-12f ? 1 / dg : 0;
            }
        });
    }
    factor();
    refresh += NowMs() - t0;
}

void CoarseSolver::factor() {
    if (!hasTall) { factor6(); return; }
    chol.clear();
    if (L.empty() || L.back().n > (denseLimitOverride > 0 ? denseLimitOverride : kDense) || L.back().n == 0) return;
    const Level& C = L.back(); const int n = C.n;
    chol.assign((size_t)n * n, 0); cholInv.assign(n, 0); cholX.assign(n, 0);
    std::vector<double> dg(n);
    for (int i = 0; i < n; ++i) { dg[i] = C.ex[i]; for (int q = C.ptr[i]; q < C.ptr[i + 1]; ++q) dg[i] += C.val[q]; chol[i * n + i] = dg[i]; for (int q = C.ptr[i]; q < C.ptr[i + 1]; ++q) if (C.col[q] < i) chol[i * n + C.col[q]] = -C.val[q]; }
    for (int j = 0; j < n; ++j) {
        double v = chol[j * n + j]; for (int k = 0; k < j; ++k) v -= chol[j * n + k] * chol[j * n + k];
        cholInv[j] = v > 1e-10 * dg[j] && v > 0 ? 1 / std::sqrt(v) : 0;                               // a room shut on all sides: one value free, held at 0
        for (int i = j + 1; i < n; ++i) { double w = chol[i * n + j]; for (int k = 0; k < j; ++k) w -= chol[i * n + k] * chol[j * n + k]; chol[i * n + j] = w * cholInv[j]; }
    }
}

// L[l].x = about A^-1 L[l].b, the same forwards and backwards (conjugate gradients need that)
void CoarseSolver::cycle(size_t l) {
    if (!hasTall) { cycle6(l); return; }
    Level& C = L[l];
    if (l + 1 == L.size() && !chol.empty()) {
        const int n = C.n;
        for (int i = 0; i < n; ++i) { double w = C.b[i]; for (int k = 0; k < i; ++k) w -= chol[i * n + k] * cholX[k]; cholX[i] = w * cholInv[i]; }
        for (int i = n; i-- > 0;) { double w = cholX[i]; for (int k = i + 1; k < n; ++k) w -= chol[k * n + i] * cholX[k]; cholX[i] = w * cholInv[i]; C.x[i] = (float)cholX[i]; }
        return;
    }
    auto gs = [&](int from, int to) { each(from, to, [&](int u, int v) { for (int i = u; i < v; ++i) { float w = C.b[i]; for (int q = C.ptr[i]; q < C.ptr[i + 1]; ++q) w += C.val[q] * C.x[C.col[q]]; C.x[i] = w * C.inv[i]; } }); };
    // (15204) first group = b * inv, the rest 0, as in precondition(): the way there mirrors the way back.
    auto fwd = [&]() { each(0, C.n, [&](int u, int v) { for (int i2 = u; i2 < v; ++i2) C.x[i2] = 0; }); each(0, C.gB[0], [&](int u, int v) { for (int i2 = u; i2 < v; ++i2) C.x[i2] = C.b[i2] * C.inv[i2]; }); gs(C.gB[0], C.gB[1]); gs(C.gB[1], C.gB[2]); gs(C.gB[2], C.n); };
    auto back = [&]() { gs(C.gB[2], C.n); gs(C.gB[1], C.gB[2]); gs(C.gB[0], C.gB[1]); gs(0, C.gB[0]); };
    fwd();
    if (l + 1 == L.size()) { hitLastLevelNoDense = true; for (int t = 0; t < 7; ++t) { gs(0, C.gB[0]); gs(C.gB[0], C.gB[1]); gs(C.gB[1], C.gB[2]); gs(C.gB[2], C.n); } for (int t = 0; t < 8; ++t) back(); return; }   // (15233) fwd() + 7 forwards = (0123)^8, then (3210)^8 = 8 back(); nothing after
    Level& N = L[l + 1]; const float ov = (float)over;
    for (int t = 0; t < cycleTimes; ++t) {
        if (t > 0) { gs(0, C.gB[0]); gs(C.gB[0], C.gB[1]); gs(C.gB[1], C.gB[2]); gs(C.gB[2], C.n); }   // (15204) forward groups, as cycle6
        each(0, C.n, [&](int u, int v) { for (int i = u; i < v; ++i) { float w = C.b[i]; for (int q = C.ptr[i]; q < C.ptr[i + 1]; ++q) w += C.val[q] * C.x[C.col[q]]; C.r[i] = C.inv[i] > 0 ? w - C.x[i] / C.inv[i] : 0; } });
        each(0, N.n, [&](int u, int v) { for (int I = u; I < v; ++I) { float w = 0; for (int h = N.childPtr[I]; h < N.childPtr[I + 1]; ++h) w += C.r[N.child[h]]; N.b[I] = w; } });
        cycle(l + 1);
        each(0, C.n, [&](int u, int v) { for (int i = u; i < v; ++i) if (C.map[i] >= 0 && C.inv[i] > 0) C.x[i] += ov * N.x[C.map[i]]; });   // (15204) all cells: the leftover came from all cells
        back();
    }
}

// z = about A^-1 res
void CoarseSolver::precondition() {
    if (!hasTall) { precondition6(); return; }
    auto gs = [&](int from, int to) { each(from, to, [&](int u, int v) { for (int i = u; i < v; ++i) { float s_ = res[i]; for (int q = faBeg[i]; q < faBeg[i] + faCnt[i]; ++q) s_ += a[q] * z[faNb[q]]; z[i] = s_ * inv[i]; } }); };
    // (15204) red = res * inv, all other cells 0: the way there must be the mirror of the way back. Starting
    // every cell at res * inv is history-free, but black and tall even then read tall start values that are not
    // their own, and the backward pass ends with the red cells only. 0 is as history-free as res * inv.
    each(0, m, [&](int u, int v) { for (int i = u; i < v; ++i) z[i] = 0; });
    each(0, red, [&](int u, int v) { for (int i = u; i < v; ++i) z[i] = res[i] * inv[i]; });
    gs(red, tallFrom); gs(tallFrom, tallSplit); gs(tallSplit, m);   // (15093 p.4) four groups, forwards
    if (!noCoarse && !L.empty() && L[0].n > 0) {
        Level& N = L[0]; const float ov = (float)over;
        // (15093 p.4) with tall cells the "black cells are exact now" shortcut does not hold: full leftover
        each(0, N.n, [&](int u, int v) {
            for (int I = u; I < v; ++I) {
                float s = 0;
                for (int h = N.childPtr[I]; h < N.childPtr[I + 1]; ++h) { const int i = N.child[h]; if (inv[i] <= 0) continue;   // (15204) the prolongation below skips inv == 0 too: restriction must be its transpose
                    s += res[i] - a0[i] * z[i]; for (int q = faBeg[i]; q < faBeg[i] + faCnt[i]; ++q) s += a[q] * z[faNb[q]]; }
                N.b[I] = s;
            }
        });
        cycle(0);
        each(0, m, [&](int u, int v) { for (int i = u; i < v; ++i) if (map0[i] >= 0 && inv[i] > 0) z[i] += ov * N.x[map0[i]]; });
    }
    gs(tallSplit, m); gs(tallFrom, tallSplit); gs(red, tallFrom); gs(0, red);   // backwards
}

CoarseStats CoarseSolver::solve(CoarseSystem& s, double tol, int maxSteps) {
    if (!hasTall) return solve6(s, tol, maxSteps);
    CoarseStats out;
    const double t0 = NowMs();
    load(s);
    const double t1 = NowMs();
    refresh = 0; refreshes = 0;
    double worst = evaluate(Y, P, r, true);
    out.cells = m; out.levels = (int)L.size(); out.coarse = L.empty() ? 0 : L[0].n;
    double least = worst;
    int dared = 0; bool careful = false;
    for (; worst > tol && out.steps < maxSteps; ++out.steps) {
        linearise();
        const double t2 = NowMs();
        each(0, m, [&](int u, int v) { for (int i = u; i < v; ++i) { d[i] = 0; res[i] = act[i] && inv[i] > 0 ? (float)r[i] : 0; } });
        const double stop = std::max(0.3 * tol, inner * worst);
        double rz = 0; bool cgRan = false;
        for (int it = 0; it < 100; ++it) {
            precondition();
            const double rz1 = sum([&](int i) { return (double)res[i] * z[i]; });
            if (!(rz1 > 0)) break;
            const double beta = it == 0 ? 0 : rz1 / rz;
            rz = rz1;
            // the cycle ends with the red cells solved, so A z is res there: only the black half is worked out
            const double pAp = sum([&](int i) {
                float az = res[i];
                if (i >= red) { float s_ = 0; for (int q = faBeg[i]; q < faBeg[i] + faCnt[i]; ++q) s_ += a[q] * z[faNb[q]]; az = a0[i] * z[i] - s_; }
                p[i] = it == 0 ? z[i] : z[i] + (float)beta * p[i]; Ap[i] = it == 0 ? az : az + (float)beta * Ap[i];
                return (double)p[i] * Ap[i];
            });
            if (!(pAp > 0)) break;
            const double al = rz / pAp;
            cgRan = true; ++out.rounds;
            if (most([&](int i) { d[i] += (float)al * p[i]; res[i] -= (float)al * Ap[i]; return (double)std::fabs(res[i]); }) <= stop) break;
        }
        const double t3 = NowMs(); out.linearMs += t3 - t2;
        const double g0 = sum([&](int i) { return r[i] * d[i]; });
        double t = 1, now = worst;
        bool took = false, back = false;
        // CG broke before any round (rz1 or pAp not positive): d is still 0, a line search would "take" the zero step forever.
        // Fall through to the relaxOne passes below instead.
        for (int h = 0; cgRan && h < 12; ++h) {
            each(0, m, [&](int u, int v) { for (int i = u; i < v; ++i) { Yn[i] = std::max(lo[i], Y[i] + t * d[i]); Pn[i] = lv[i] ? std::max(0.0, Yn[i] - htNode[i]) : Yn[i]; } });
            now = evaluate(Yn, Pn, rn, true);
            const double g1 = sum([&](int i) { return rn[i] * (Yn[i] - Y[i]); });
            if (g1 >= 0 || now <= tol || now <= 0.5 * least) { took = true; if (h == 0) careful = false; if (dared) ++out.dares; dared = 0; break; }   // the function cannot have risen; or half the least leftover so far (can happen only so often)
            // One-way faces (water may enter a falling column, not leave it) open and shut together: a cut step stops at the first of
            // them, a full one lands on the right set. So go on from the full step, up to `dare` times, and compare with where that began.
            if (h == 0 && !careful && dare > 0) {
                if (dared == 0) { Yref = Y; took = true; dared = 1; break; }
                if (sum([&](int i) { return rn[i] * (Yn[i] - Yref[i]); }) >= 0) { took = true; dared = 0; ++out.dares; break; }
                if (dared < dare) { took = true; ++dared; break; }
                back = true; break;
            }
            ++out.halvings;
            t *= std::min(0.8, std::max(0.1, g0 > 0 ? g0 / (g0 - g1 / t) : 0.5));
        }
        if (trace) {
            int bound = 0, turned = 0, freed = 0, brimmed = 0, landed = 0; double far = 0;
            for (int i = 0; i < m; ++i) {
                bound += !act[i]; landed += act[i] && Y[i] + d[i] < lo[i]; far = std::max(far, std::fabs((double)d[i])); freed += Yn[i] > lo[i] && Y[i] <= lo[i];
                brimmed += lv[i] && (Yn[i] > htNode[i]) != (Y[i] > htNode[i]);
                for (int q = faBeg[i]; q < faBeg[i] + faCnt[i]; ++q) if (!faBehind[q] && faNb[q] < m) {
                    const Slot& w = faSlot[q]; const int e = faNb[q];
                    auto T = [&](const std::vector<double>& y, const std::vector<double>& pt) { return w.t0 + w.g * (y[e] - (faA[q] == 2 ? pt[i] : y[i])) > 0; };
                    turned += w.in != w.out && T(Y, P) != T(Yn, Pn);
                }
            }
            std::printf("  step %2d: leftover %.4g -> %.4g um, part %.4g, cg so far %d, on their bound %d, sent below it %d, freed %d, brim crossed %d, faces turned %d, longest change %.4g um, g0 %.3g\n", out.steps + 1, worst, now, took ? t : 0, out.rounds, bound, landed, freed, brimmed, turned, far, g0);
        }
        if (back) {                                      // no luck: back to where it began, cut steps from there until a full one holds
            Y = Yref; each(0, m, [&](int u, int v) { for (int i = u; i < v; ++i) P[i] = lv[i] ? std::max(0.0, Y[i] - htNode[i]) : Y[i]; });
            worst = evaluate(Y, P, r, true); dared = 0; careful = true; ++out.backs; out.checkMs += NowMs() - t3; continue;
        }
        out.checkMs += NowMs() - t3; least = std::min(least, now);
        if (took) { Y.swap(Yn); P.swap(Pn); r.swap(rn); worst = now; continue; }
        for (int q = 0; q < 10; ++q) { each(0, red, [&](int u, int v) { for (int i = u; i < v; ++i) relaxOne(i, 1); }); each(red, tallFrom, [&](int u, int v) { for (int i = u; i < v; ++i) relaxOne(i, 1); }); each(tallFrom, tallSplit, [&](int u, int v) { for (int i = u; i < v; ++i) relaxOne(i, 1); }); each(tallSplit, m, [&](int u, int v) { for (int i = u; i < v; ++i) relaxOne(i, 1); }); ++out.sweeps; }   // (15204) four groups: black and tall cells touch each other, so they may not relax together in parallel
        worst = evaluate(Y, P, r, true);
    }
    for (int i = 0; i < m; ++i) s.Y[cellOf[i]] = Y[i];
    out.left = worst; out.ok = worst <= tol; out.loadMs = t1 - t0; out.solveMs = NowMs() - t1; out.refreshMs = refresh; out.refreshes = refreshes;
    return out;
}

// One cell solved exactly, the others held (the prototype's relaxFixed)
double CoarseSolver::relaxOne(int i, double omega) {
    if (!hasTall) return relaxOne6(i, omega);
    thread_local std::vector<double> S;   // (15115) one work array per thread, not one heap vector per cell
    S.assign(faCnt[i], 0);
    for (int q = faBeg[i]; q < faBeg[i] + faCnt[i]; ++q) S[q - faBeg[i]] = faSlot[q].t0 + faSlot[q].g * (faA[q] == 2 && faBehind[q] ? P[faNb[q]] : Y[faNb[q]]);
    auto eval = [&](double y, double& slope) {
        double rr = f[i] - (lv[i] ? std::min(y - lo[i], cc[i]) : cc[i]);
        slope = lv[i] && y < htNode[i] ? -1 : 0;
        for (int q = faBeg[i]; q < faBeg[i] + faCnt[i]; ++q) {
            const bool top = faA[q] == 2 && !faBehind[q] && lv[i];
            const double t = S[q - faBeg[i]] - faSlot[q].g * (top ? std::max(0.0, y - htNode[i]) : y),
                         w = t > 0 || (t == 0 && !faBehind[q]) ? faSlot[q].in : faSlot[q].out;
            rr += t * w;
            if (!top || y >= htNode[i]) slope -= faSlot[q].g * w;
        }
        return rr;
    };
    const double y0 = Y[i];
    double y = y0, first = 0;
    for (int it = 0; it < 24; ++it) {
        double sl; const double rr = eval(y, sl);
        if (it == 0) first = y <= lo[i] && rr < 0 ? 0 : std::fabs(rr);
        if (std::fabs(rr) < 1e-3 || (y <= lo[i] && rr < 0)) break;
        const double to = sl < -1e-12 ? y - rr / sl : rr > 0 ? 1e18 : -1e18;
        double stop = rr > 0 ? 1e18 : lo[i];
        auto bend = [&](double v) { if (rr > 0 && v > y && v < stop) stop = v; if (rr < 0 && v < y && v > stop) stop = v; };
        if (lv[i]) bend(htNode[i]);
        for (int q = faBeg[i]; q < faBeg[i] + faCnt[i]; ++q) if (faSlot[q].g > 0) { const double v = S[q - faBeg[i]] / faSlot[q].g; if (faA[q] == 2 && !faBehind[q] && lv[i]) { if (v > 0) bend(htNode[i] + v); } else bend(v); }
        if (rr > 0) { if (to > stop) y = stop + 1e-3; else if (to > 1e17) break; else y = to; }
        else y = to < stop ? std::max(lo[i], stop - 1e-3) : to;
    }
    const double brim = lv[i] ? htNode[i] : 0;
    if (y0 > brim && y > brim && omega != 1) y = std::max(brim, y0 + omega * (y - y0));
    Y[i] = y; P[i] = lv[i] ? std::max(0.0, y - htNode[i]) : y;
    return first;
}

int CoarseSolver::sweep(CoarseSystem& s, double tol, int mostSweeps, bool overRelax, double& left) {
    if (!hasTall) return sweep6(s, tol, mostSweeps, overRelax, left);
    load(s);
    const double rho = std::cos(3.14159265358979 / (2 * s.nz + 1)), rho2 = rho * rho;
    double omega = 1; int n = 0;
    for (left = 1e300; n < mostSweeps && left > tol; ++n) {
        left = 0;
        // (15093 p.4) four groups, forwards: red cubes, black cubes, tall i+j even, tall i+j odd; no two of a group touch
        const int grp[4][2] = { { 0, red }, { red, tallFrom }, { tallFrom, tallSplit }, { tallSplit, m } };
        for (int w = 0; w < 4; ++w) {
            const int from = grp[w][0], to = grp[w][1], parts = (to - from + kChunk - 1) / kChunk;
            team.run(parts, [&](int c) { double v = 0; for (int i = from + c * kChunk; i < std::min(to, from + (c + 1) * kChunk); ++i) v = std::max(v, relaxOne(i, omega)); part[c] = v; });
            for (int c = 0; c < parts; ++c) left = std::max(left, part[c]);
            if (overRelax) omega = n == 0 && w == 0 ? 1 / (1 - rho2 / 2) : 1 / (1 - rho2 * omega / 4);
        }
    }
    for (int i = 0; i < m; ++i) s.Y[cellOf[i]] = Y[i];
    return n;
}



// (15115) the six-slot path, kept for boxes without a tall cell; the face-list versions above run when hasTall.
void CoarseSolver::setup6(const CoarseSystem& s) {
    const size_t st[3] = { s.stride(0), s.stride(1), s.stride(2) };
    cellOf.clear(); nodeOf.assign(s.size(), -1);
    std::vector<int> blk;
    for (int colour = 0; colour < 2; ++colour) {
        for (int k = 0; k < s.nz; ++k) for (int j = 0; j < s.ny; ++j) {
            size_t c = (size_t)(k + 1) * st[2] + (size_t)(j + 1) * st[1] + 1 + ((j + k + colour) & 1);
            for (int i = (j + k + colour) & 1; i < s.nx; i += 2, c += 2) if (s.on[c]) { nodeOf[c] = (int)cellOf.size(); cellOf.push_back((int)c); blk.push_back(i | j << 10 | k << 20); }
        }
        if (colour == 0) red = (int)cellOf.size();
    }
    m = (int)cellOf.size();
    nb.assign((size_t)m * 6, m); map0.assign(m, -1);
    std::vector<uint8_t> joined((size_t)m * 6, 0);
    for (int i = 0; i < m; ++i) for (int a = 0; a < 3; ++a) {
        const size_t c = cellOf[i], e = c + st[a];
        if (s.g[a][c] > 0 && nodeOf[c - st[a]] >= 0) { nb[i * 6 + 2 * a] = nodeOf[c - st[a]]; joined[i * 6 + 2 * a] = s.up[a][c] > 0 || s.dn[a][c] > 0; }
        if (s.g[a][e] > 0 && nodeOf[e] >= 0) { nb[i * 6 + 2 * a + 1] = nodeOf[e]; joined[i * 6 + 2 * a + 1] = s.up[a][e] > 0 || s.dn[a][e] > 0; }
    }
    for (auto* v : { &f, &cc, &lo, &r, &rn }) v->assign(m, 0);
    for (auto* v : { &Y, &P, &Yn, &Pn }) v->assign(m + 1, 0);
    for (auto* v : { &a0, &ex, &inv }) v->assign(m, 0);
    for (auto* v : { &d, &z, &p, &Ap, &res }) v->assign(m + 1, 0);
    a.resize((size_t)m * 6); aNew.resize((size_t)m * 6); first = true; slot.resize((size_t)m * 6);   // all written before they are read
    lv.assign(m, 0); act.assign(m + 1, 0);
    part.assign(m / kChunk + 2, 0);

    // blocks: cells of one 2x2x2 cube that faces join; two parts of one cube never touch, so cube parity colours every level
    L.clear();
    auto coarsen = [&](int n, const std::vector<int>& at, auto&& neighbours, std::vector<int>& map, std::vector<int>& to, size_t entries) {
        Level C;
        std::vector<int> stack, colour, cb;
        map.assign(n, -1);
        auto cube = [&](int i) { return (at[i] >> 1 & 0x1ff) | (at[i] >> 11 & 0x1ff) << 10 | (at[i] >> 21 & 0x1ff) << 20; };
        for (int i = 0; i < n; ++i) {
            if (map[i] >= 0) continue;
            bool any = false; neighbours(i, [&](int, size_t) { any = true; });
            if (!any) continue;                          // joined to nothing: the sweeps solve it alone
            const int id = (int)cb.size(), q = cube(i);
            cb.push_back(q); colour.push_back(((q & 0x3ff) + (q >> 10 & 0x3ff) + (q >> 20)) & 1);
            map[i] = id; stack.assign(1, i);
            while (!stack.empty()) { const int u = stack.back(); stack.pop_back(); neighbours(u, [&](int v, size_t) { if (map[v] < 0 && cube(v) == q) { map[v] = id; stack.push_back(v); } }); }
        }
        if (!splitBlocks) {                             // (test only) one block a cube, rock or not
            std::vector<std::pair<int, int>> by; for (int i = 0; i < (int)cb.size(); ++i) by.push_back({ cb[i], i });
            std::sort(by.begin(), by.end());
            std::vector<int> ren(cb.size()); std::vector<int> cb2, co2;
            for (size_t i = 0; i < by.size(); ++i) { if (i == 0 || by[i].first != by[i - 1].first) { cb2.push_back(by[i].first); co2.push_back(colour[by[i].second]); } ren[by[i].second] = (int)cb2.size() - 1; }
            for (int& v : map) if (v >= 0) v = ren[v];
            cb = cb2; colour = co2;
        }
        C.n = (int)cb.size();
        std::vector<int> ren(C.n); int at0 = 0;
        for (int w = 0; w < 2; ++w) { for (int i = 0; i < C.n; ++i) if (colour[i] == w) ren[i] = at0++; if (w == 0) C.red = at0; }
        C.blk.resize(C.n); for (int i = 0; i < C.n; ++i) C.blk[ren[i]] = cb[i];
        C.childPtr.assign(C.n + 1, 0);
        for (int& v : map) if (v >= 0) { v = ren[v]; ++C.childPtr[v + 1]; }
        for (int i = 0; i < C.n; ++i) C.childPtr[i + 1] += C.childPtr[i];
        C.child.resize(C.childPtr[C.n]);
        { std::vector<int> w(C.childPtr.begin(), C.childPtr.end() - 1); for (int i = 0; i < n; ++i) if (map[i] >= 0) C.child[w[map[i]]++] = i; }
        to.assign(entries, -1); C.ptr.assign(C.n + 1, 0);
        std::vector<int> seen(C.n, -1);
        for (int I = 0; I < C.n; ++I) {
            const int from = (int)C.col.size();
            for (int q = C.childPtr[I]; q < C.childPtr[I + 1]; ++q) neighbours(C.child[q], [&](int v, size_t e) {
                const int J = map[v];
                if (J == I) return;
                if (seen[J] < from) { seen[J] = (int)C.col.size(); C.col.push_back(J); }
                to[e] = seen[J];
            });
            C.ptr[I + 1] = (int)C.col.size();
        }
        C.val.assign(C.col.size(), 0); for (auto* v : { &C.ex, &C.inv, &C.x, &C.b, &C.r }) v->assign(C.n, 0);
        L.push_back(std::move(C));
    };
    coarsen(m, blk, [&](int i, auto&& fn) { for (int q = i * 6; q < i * 6 + 6; ++q) if (joined[q]) fn(nb[q], (size_t)q); }, map0, to0, (size_t)m * 6);
    while (L.back().n > kDense && L.size() < 9) {
        const size_t l = L.size() - 1;
        std::vector<int> map, to;
        const std::vector<int> ptr = L[l].ptr, col = L[l].col, at = L[l].blk;
        coarsen(L[l].n, at, [&](int i, auto&& fn) { for (int q = ptr[i]; q < ptr[i + 1]; ++q) fn(col[q], (size_t)q); }, map, to, col.size());
        L[l].map = map; L[l].to = to;
        if (L.back().n == 0 || L.back().n * 10 > L[l].n * 9) { L.pop_back(); break; }
    }
    if (L.back().n > kDense) L.back().map.clear();
}

void CoarseSolver::load6(const CoarseSystem& s) {
    cap = s.cap;
    const size_t st[3] = { s.stride(0), s.stride(1), s.stride(2) };
    each(0, m, [&](int from, int to) {
        for (int i = from; i < to; ++i) {
            const size_t c = cellOf[i];
            f[i] = s.f[c]; cc[i] = s.cc[c]; lv[i] = s.lvl[c]; lo[i] = s.lvl[c] ? s.sh[c] : 0; Y[i] = std::max(lo[i], s.Y[c]); P[i] = lv[i] ? std::max(0.0, Y[i] - cap) : Y[i];
            for (int a_ = 0; a_ < 3; ++a_) {
                const size_t b = c - st[a_], e = c + st[a_];
                Slot& x = slot[i * 6 + 2 * a_]; Slot& w = slot[i * 6 + 2 * a_ + 1];
                x = { s.s0[a_][c], (float)s.g[a_][c], (float)s.up[a_][c], (float)s.dn[a_][c], 0 };
                w = { -s.s0[a_][e], (float)s.g[a_][e], (float)s.dn[a_][e], (float)s.up[a_][e], 0 };
                if (nb[i * 6 + 2 * a_] == m && x.g > 0) x.t0 += x.g * (a_ == 2 && s.lvl[b] ? std::max(0.0, s.Y[b] - cap) : s.Y[b]);   // a cell not solved: its Y is a number
                if (nb[i * 6 + 2 * a_ + 1] == m && w.g > 0) w.t0 += w.g * s.Y[e];
            }
        }
    });
}

double CoarseSolver::evaluate6(const std::vector<double>& y, const std::vector<double>& pt, std::vector<double>& out, bool weights) {
    const int parts = (m + kChunk - 1) / kChunk;
    team.run(parts, [&](int ch) {
        double worst = 0;
        for (int i = ch * kChunk, to = std::min(m, (ch + 1) * kChunk); i < to; ++i) {
            const Slot* s = &slot[(size_t)i * 6]; const int* n = &nb[(size_t)i * 6]; float* w = &aNew[(size_t)i * 6];
            double rr = f[i] - (lv[i] ? std::min(y[i] - lo[i], cc[i]) : cc[i]);
            for (int q = 0; q < 6; ++q) {
                const double t = s[q].t0 + s[q].g * ((q == 4 ? pt[n[q]] : y[n[q]]) - (q == 5 ? pt[i] : y[i]));
                const double k = t > 0 || (t == 0 && (q & 1)) ? s[q].in : s[q].out;            // at 0 both sides must pick the same
                rr += t * k;
                if (weights) w[q] = (float)(s[q].g * k);
            }
            out[i] = rr;
            worst = std::max(worst, y[i] <= lo[i] && rr < 0 ? 0 : std::fabs(rr));
        }
        part[ch] = worst;
    });
    double worst = 0; for (int c = 0; c < parts; ++c) worst = std::max(worst, part[c]);
    return worst;
}

void CoarseSolver::linearise6() {
    const double t0 = NowMs();
    auto brim = [&](int i) { return lv[i] && (Y[i] > cap || (Y[i] == cap && r[i] > 0)); };          // full to the cube's top: holds no more, pushes on the face above
    each(0, m, [&](int from, int to) { for (int i = from; i < to; ++i) act[i] = Y[i] > lo[i] || r[i] > 0; });
    const int parts = (m + kChunk - 1) / kChunk;
    team.run(parts, [&](int ch) {
        int any = 0;
        for (int i = ch * kChunk, to = std::min(m, (ch + 1) * kChunk); i < to; ++i) {
            const int* n = &nb[(size_t)i * 6];
            float w[6], e = 0, sum_ = 0;
            if (act[i]) {
                const bool top = brim(i);
                e = lv[i] && !top ? 1 : 0;
                for (int q = 0; q < 6; ++q) w[q] = aNew[(size_t)i * 6 + q];
                if (lv[i] && !top) w[5] = 0;
                for (int q = 0; q < 6; ++q) if (!act[n[q]] || (q == 4 && lv[n[q]] && !brim(n[q]))) { e += w[q]; w[q] = 0; } else sum_ += w[q];
            } else for (float& v : w) v = 0;
            any += ex[i] != e || std::memcmp(w, &a[(size_t)i * 6], sizeof w) != 0;
            std::memcpy(&a[(size_t)i * 6], w, sizeof w);
            ex[i] = e; a0[i] = e + sum_; inv[i] = a0[i] > 1e-12f ? 1 / a0[i] : 0;
        }
        part[ch] = any;
    });
    for (int c = 0; c < parts; ++c) changedSince += (int)part[c];
    if (!first && changedSince <= stale * m) { refresh += NowMs() - t0; return; }                                                   
    ++refreshes; first = false; changedSince = 0;
    for (size_t l = 0; l < L.size(); ++l) {
        Level& C = L[l];
        const std::vector<int>& to_ = l == 0 ? to0 : L[l - 1].to;
        each(0, C.n, [&](int from, int to) {
            for (int I = from; I < to; ++I) {
                for (int q = C.ptr[I]; q < C.ptr[I + 1]; ++q) C.val[q] = 0;
                float e = 0;
                for (int h = C.childPtr[I]; h < C.childPtr[I + 1]; ++h) {
                    const int c = C.child[h];
                    if (l == 0) { e += ex[c]; for (int q = c * 6; q < c * 6 + 6; ++q) if (to_[q] >= 0) C.val[to_[q]] += a[q]; }
                    else { const Level& F = L[l - 1]; e += F.ex[c]; for (int q = F.ptr[c]; q < F.ptr[c + 1]; ++q) if (to_[q] >= 0) C.val[to_[q]] += F.val[q]; }
                }
                float dg = e; for (int q = C.ptr[I]; q < C.ptr[I + 1]; ++q) dg += C.val[q];
                C.ex[I] = e; C.inv[I] = dg > 1e-12f ? 1 / dg : 0;
            }
        });
    }
    factor();
    refresh += NowMs() - t0;
}

void CoarseSolver::factor6() {
    chol.clear();
    if (L.empty() || L.back().n > kDense || L.back().n == 0) return;
    const Level& C = L.back(); const int n = C.n;
    chol.assign((size_t)n * n, 0); cholInv.assign(n, 0); cholX.assign(n, 0);
    std::vector<double> dg(n);
    for (int i = 0; i < n; ++i) { dg[i] = C.ex[i]; for (int q = C.ptr[i]; q < C.ptr[i + 1]; ++q) dg[i] += C.val[q]; chol[i * n + i] = dg[i]; for (int q = C.ptr[i]; q < C.ptr[i + 1]; ++q) if (C.col[q] < i) chol[i * n + C.col[q]] = -C.val[q]; }
    for (int j = 0; j < n; ++j) {
        double v = chol[j * n + j]; for (int k = 0; k < j; ++k) v -= chol[j * n + k] * chol[j * n + k];
        cholInv[j] = v > 1e-10 * dg[j] && v > 0 ? 1 / std::sqrt(v) : 0;                               // a room shut on all sides: one value free, held at 0
        for (int i = j + 1; i < n; ++i) { double w = chol[i * n + j]; for (int k = 0; k < j; ++k) w -= chol[i * n + k] * chol[j * n + k]; chol[i * n + j] = w * cholInv[j]; }
    }
}

void CoarseSolver::cycle6(size_t l) {
    Level& C = L[l];
    if (l + 1 == L.size() && !chol.empty()) {
        const int n = C.n;
        for (int i = 0; i < n; ++i) { double w = C.b[i]; for (int k = 0; k < i; ++k) w -= chol[i * n + k] * cholX[k]; cholX[i] = w * cholInv[i]; }
        for (int i = n; i-- > 0;) { double w = cholX[i]; for (int k = i + 1; k < n; ++k) w -= chol[k * n + i] * cholX[k]; cholX[i] = w * cholInv[i]; C.x[i] = (float)cholX[i]; }
        return;
    }
    auto gs = [&](int from, int to) { each(from, to, [&](int u, int v) { for (int i = u; i < v; ++i) { float w = C.b[i]; for (int q = C.ptr[i]; q < C.ptr[i + 1]; ++q) w += C.val[q] * C.x[C.col[q]]; C.x[i] = w * C.inv[i]; } }); };
    each(0, C.red, [&](int u, int v) { for (int i = u; i < v; ++i) C.x[i] = C.b[i] * C.inv[i]; });
    gs(C.red, C.n);
    if (l + 1 == L.size()) { for (int t = 0; t < 8; ++t) { gs(0, C.red); gs(C.red, C.n); } for (int t = 0; t < 8; ++t) { gs(C.red, C.n); gs(0, C.red); } gs(0, C.red); return; }
    Level& N = L[l + 1]; const float ov = (float)over;
    for (int t = 0; t < cycleTimes; ++t) {
        if (t > 0) { gs(0, C.red); gs(C.red, C.n); }
        each(0, C.n, [&](int u, int v) { for (int i = u; i < v; ++i) { float w = C.b[i]; for (int q = C.ptr[i]; q < C.ptr[i + 1]; ++q) w += C.val[q] * C.x[C.col[q]]; C.r[i] = C.inv[i] > 0 ? w - C.x[i] / C.inv[i] : 0; } });
        each(0, N.n, [&](int u, int v) { for (int I = u; I < v; ++I) { float w = 0; for (int h = N.childPtr[I]; h < N.childPtr[I + 1]; ++h) w += C.r[N.child[h]]; N.b[I] = w; } });
        cycle(l + 1);
        each(0, C.red, [&](int u, int v) { for (int i = u; i < v; ++i) if (C.map[i] >= 0 && C.inv[i] > 0) C.x[i] += ov * N.x[C.map[i]]; });
        gs(C.red, C.n); gs(0, C.red);
    }
}

void CoarseSolver::precondition6() {
    auto gs = [&](int from, int to) { each(from, to, [&](int u, int v) { for (int i = u; i < v; ++i) { const float* w = &a[(size_t)i * 6]; const int* n = &nb[(size_t)i * 6]; z[i] = (res[i] + w[0] * z[n[0]] + w[1] * z[n[1]] + w[2] * z[n[2]] + w[3] * z[n[3]] + w[4] * z[n[4]] + w[5] * z[n[5]]) * inv[i]; } }); };
    each(0, red, [&](int u, int v) { for (int i = u; i < v; ++i) z[i] = res[i] * inv[i]; });
    gs(red, m);
    if (!L.empty() && L[0].n > 0) {
        Level& N = L[0]; const float ov = (float)over;
        // black cells are exact now, red ones miss just what the black ones gave
        each(0, N.n, [&](int u, int v) {
            for (int I = u; I < v; ++I) {
                float s = 0;
                for (int h = N.childPtr[I]; h < N.childPtr[I + 1]; ++h) { const int i = N.child[h]; if (i >= red) break; const float* w = &a[(size_t)i * 6]; const int* n = &nb[(size_t)i * 6]; for (int q = 0; q < 6; ++q) s += w[q] * z[n[q]]; }
                N.b[I] = s;
            }
        });
        cycle(0);
        each(0, red, [&](int u, int v) { for (int i = u; i < v; ++i) if (map0[i] >= 0 && inv[i] > 0) z[i] += ov * N.x[map0[i]]; });
    }
    gs(red, m); gs(0, red);
}

CoarseStats CoarseSolver::solve6(CoarseSystem& s, double tol, int maxSteps) {
    CoarseStats out;
    const double t0 = NowMs();
    load(s);
    const double t1 = NowMs();
    refresh = 0; refreshes = 0;
    double worst = evaluate(Y, P, r, true);
    out.cells = m; out.levels = (int)L.size(); out.coarse = L.empty() ? 0 : L[0].n;
    double least = worst;
    int dared = 0; bool careful = false;
    for (; worst > tol && out.steps < maxSteps; ++out.steps) {
        linearise();
        const double t2 = NowMs();
        each(0, m, [&](int u, int v) { for (int i = u; i < v; ++i) { d[i] = 0; res[i] = act[i] && inv[i] > 0 ? (float)r[i] : 0; } });
        const double stop = std::max(0.3 * tol, inner * worst);
        double rz = 0;
        for (int it = 0; it < 100; ++it) {
            precondition();
            const double rz1 = sum([&](int i) { return (double)res[i] * z[i]; });
            if (!(rz1 > 0)) break;
            const double beta = it == 0 ? 0 : rz1 / rz;
            rz = rz1;
            // the cycle ends with the red cells solved, so A z is res there: only the black half is worked out
            const double pAp = sum([&](int i) {
                float az = res[i];
                if (i >= red) { const float* w = &a[(size_t)i * 6]; const int* n = &nb[(size_t)i * 6]; az = a0[i] * z[i] - (w[0] * z[n[0]] + w[1] * z[n[1]] + w[2] * z[n[2]] + w[3] * z[n[3]] + w[4] * z[n[4]] + w[5] * z[n[5]]); }
                p[i] = it == 0 ? z[i] : z[i] + (float)beta * p[i]; Ap[i] = it == 0 ? az : az + (float)beta * Ap[i];
                return (double)p[i] * Ap[i];
            });
            if (!(pAp > 0)) break;
            const double al = rz / pAp;
            ++out.rounds;
            if (most([&](int i) { d[i] += (float)al * p[i]; res[i] -= (float)al * Ap[i]; return (double)std::fabs(res[i]); }) <= stop) break;
        }
        const double t3 = NowMs(); out.linearMs += t3 - t2;
        const double g0 = sum([&](int i) { return r[i] * d[i]; });
        double t = 1, now = 0;
        bool took = false, back = false;
        for (int h = 0; h < 12; ++h) {
            each(0, m, [&](int u, int v) { for (int i = u; i < v; ++i) { Yn[i] = std::max(lo[i], Y[i] + t * d[i]); Pn[i] = lv[i] ? std::max(0.0, Yn[i] - cap) : Yn[i]; } });
            now = evaluate(Yn, Pn, rn, true);
            const double g1 = sum([&](int i) { return rn[i] * (Yn[i] - Y[i]); });
            if (g1 >= 0 || now <= tol || now <= 0.5 * least) { took = true; if (h == 0) careful = false; if (dared) ++out.dares; dared = 0; break; }   // the function cannot have risen; or half the least leftover so far (can happen only so often)
            // One-way faces (water may enter a falling column, not leave it) open and shut together: a cut step stops at the first of
            // them, a full one lands on the right set. So go on from the full step, up to `dare` times, and compare with where that began.
            if (h == 0 && !careful && dare > 0) {
                if (dared == 0) { Yref = Y; took = true; dared = 1; break; }
                if (sum([&](int i) { return rn[i] * (Yn[i] - Yref[i]); }) >= 0) { took = true; dared = 0; ++out.dares; break; }
                if (dared < dare) { took = true; ++dared; break; }
                back = true; break;
            }
            ++out.halvings;
            t *= std::min(0.8, std::max(0.1, g0 > 0 ? g0 / (g0 - g1 / t) : 0.5));
        }
        if (trace) {
            int bound = 0, turned = 0, freed = 0, brimmed = 0, landed = 0; double far = 0;
            for (int i = 0; i < m; ++i) {
                bound += !act[i]; landed += act[i] && Y[i] + d[i] < lo[i]; far = std::max(far, std::fabs((double)d[i])); freed += Yn[i] > lo[i] && Y[i] <= lo[i];
                brimmed += lv[i] && (Yn[i] > cap) != (Y[i] > cap);
                for (int q = 1; q < 6; q += 2) if (nb[(size_t)i * 6 + q] < m) {
                    const Slot& w = slot[(size_t)i * 6 + q]; const int e = nb[(size_t)i * 6 + q];
                    auto T = [&](const std::vector<double>& y, const std::vector<double>& pt) { return w.t0 + w.g * (y[e] - (q == 5 ? pt[i] : y[i])) > 0; };
                    turned += w.in != w.out && T(Y, P) != T(Yn, Pn);
                }
            }
            std::printf("  step %2d: leftover %.4g -> %.4g um, part %.4g, cg so far %d, on their bound %d, sent below it %d, freed %d, brim crossed %d, faces turned %d, longest change %.4g um, g0 %.3g\n", out.steps + 1, worst, now, took ? t : 0, out.rounds, bound, landed, freed, brimmed, turned, far, g0);
        }
        if (back) {                                      // no luck: back to where it began, cut steps from there until a full one holds
            Y = Yref; each(0, m, [&](int u, int v) { for (int i = u; i < v; ++i) P[i] = lv[i] ? std::max(0.0, Y[i] - cap) : Y[i]; });
            worst = evaluate(Y, P, r, true); dared = 0; careful = true; ++out.backs; out.checkMs += NowMs() - t3; continue;
        }
        out.checkMs += NowMs() - t3; least = std::min(least, now);
        if (took) { Y.swap(Yn); P.swap(Pn); r.swap(rn); worst = now; continue; }
        for (int q = 0; q < 10; ++q) { for (int w = 0; w < 2; ++w) each(w ? red : 0, w ? m : red, [&](int u, int v) { for (int i = u; i < v; ++i) relaxOne(i, 1); }); ++out.sweeps; }
        worst = evaluate(Y, P, r, true);
    }
    for (int i = 0; i < m; ++i) s.Y[cellOf[i]] = Y[i];
    out.left = worst; out.ok = worst <= tol; out.loadMs = t1 - t0; out.solveMs = NowMs() - t1; out.refreshMs = refresh; out.refreshes = refreshes;
    return out;
}

double CoarseSolver::relaxOne6(int i, double omega) {
    const Slot* s = &slot[(size_t)i * 6]; const int* n = &nb[(size_t)i * 6];
    double S[6];
    for (int q = 0; q < 6; ++q) S[q] = s[q].t0 + s[q].g * (q == 4 ? P[n[q]] : Y[n[q]]);
    auto eval = [&](double y, double& slope) {
        double rr = f[i] - (lv[i] ? std::min(y - lo[i], cc[i]) : cc[i]);
        slope = lv[i] && y < cap ? -1 : 0;
        for (int q = 0; q < 6; ++q) {
            const bool top = q == 5 && lv[i];
            const double t = S[q] - s[q].g * (top ? std::max(0.0, y - cap) : y), w = t > 0 || (t == 0 && (q & 1)) ? s[q].in : s[q].out;
            rr += t * w;
            if (!top || y >= cap) slope -= s[q].g * w;
        }
        return rr;
    };
    const double y0 = Y[i];
    double y = y0, first = 0;
    for (int it = 0; it < 24; ++it) {
        double sl; const double rr = eval(y, sl);
        if (it == 0) first = y <= lo[i] && rr < 0 ? 0 : std::fabs(rr);
        if (std::fabs(rr) < 1e-3 || (y <= lo[i] && rr < 0)) break;
        const double to = sl < -1e-12 ? y - rr / sl : rr > 0 ? 1e18 : -1e18;
        double stop = rr > 0 ? 1e18 : lo[i];
        auto bend = [&](double v) { if (rr > 0 && v > y && v < stop) stop = v; if (rr < 0 && v < y && v > stop) stop = v; };
        if (lv[i]) bend(cap);
        for (int q = 0; q < 6; ++q) if (s[q].g > 0) { const double v = S[q] / s[q].g; if (q == 5 && lv[i]) { if (v > 0) bend(cap + v); } else bend(v); }
        if (rr > 0) { if (to > stop) y = stop + 1e-3; else if (to > 1e17) break; else y = to; }
        else y = to < stop ? std::max(lo[i], stop - 1e-3) : to;
    }
    const double brim = lv[i] ? cap : 0;
    if (y0 > brim && y > brim && omega != 1) y = std::max(brim, y0 + omega * (y - y0));
    Y[i] = y; P[i] = lv[i] ? std::max(0.0, y - cap) : y;
    return first;
}

int CoarseSolver::sweep6(CoarseSystem& s, double tol, int mostSweeps, bool overRelax, double& left) {
    load(s);
    const double rho = std::cos(3.14159265358979 / (2 * s.nz + 1)), rho2 = rho * rho;
    double omega = 1; int n = 0;
    for (left = 1e300; n < mostSweeps && left > tol; ++n) {
        left = 0;
        for (int w = 0; w < 2; ++w) {
            const int from = w ? red : 0, to = w ? m : red, parts = (to - from + kChunk - 1) / kChunk;
            team.run(parts, [&](int c) { double v = 0; for (int i = from + c * kChunk; i < std::min(to, from + (c + 1) * kChunk); ++i) v = std::max(v, relaxOne(i, omega)); part[c] = v; });
            for (int c = 0; c < parts; ++c) left = std::max(left, part[c]);
            if (overRelax) omega = n == 0 && w == 0 ? 1 / (1 - rho2 / 2) : 1 / (1 - rho2 * omega / 4);
        }
    }
    for (int i = 0; i < m; ++i) s.Y[cellOf[i]] = Y[i];
    return n;
}
void CoarseSolver::applyA(const std::vector<double>& v, std::vector<double>& out) const {
    out.assign(m, 0);
    for (int i = 0; i < m; ++i) { double s_ = 0; for (int q = faBeg[i]; q < faBeg[i] + faCnt[i]; ++q) if (faNb[q] < m) s_ += a[q] * v[faNb[q]]; out[i] = a0[i] * v[i] - s_; }
}

double CoarseSolver::symmetryError(const CoarseSystem& s) {
    load(s);
    std::vector<double> r_(m);
    evaluate(Y, P, r_, true);
    linearise();
    std::vector<double> x(m), y(m), Ax, Ay;
    for (int i = 0; i < m; ++i) { x[i] = std::sin(1.7 * i + 0.3); y[i] = std::cos(0.9 * i + 0.1); }
    applyA(x, Ax); applyA(y, Ay);
    double xy = 0, yx = 0;
    for (int i = 0; i < m; ++i) { xy += x[i] * Ay[i]; yx += y[i] * Ax[i]; }
    return std::fabs(xy - yx) / std::max(1.0, std::fabs(xy) + std::fabs(yx));
}

double CoarseSolver::preconditionSymmetryError(const CoarseSystem& s, bool withCoarse) {
    load(s);
    std::vector<double> r_(m);
    evaluate(Y, P, r_, true);
    linearise();
    noCoarse = !withCoarse;
    std::mt19937 rng(12345);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    double worst = 0;
    for (int pair = 0; pair < 20; ++pair) {
        std::vector<double> u(m), v(m);
        for (int i = 0; i < m; ++i) { u[i] = dist(rng); v[i] = dist(rng); }
        auto applyM = [&](const std::vector<double>& w, std::vector<double>& out) {
            each(0, m, [&](int a, int b) { for (int i = a; i < b; ++i) res[i] = (float)w[i]; });
            precondition();
            out.assign(m, 0);
            for (int i = 0; i < m; ++i) out[i] = z[i];
        };
        std::vector<double> Mu, Mv;
        applyM(u, Mu); applyM(v, Mv);
        double uMu = 0, vMv = 0, uMv = 0, vMu = 0;
        for (int i = 0; i < m; ++i) { uMu += u[i] * Mu[i]; vMv += v[i] * Mv[i]; uMv += u[i] * Mv[i]; vMu += v[i] * Mu[i]; }
        if (!(uMu > 0) || !(vMv > 0)) worst = std::max(worst, 1.0);   // not positive: worse than any asymmetry
        else worst = std::max(worst, std::fabs(uMv - vMu) / std::sqrt(uMu * vMv));
    }
    noCoarse = false;
    return worst;
}

double CoarseSolver::blockDiagError(const CoarseSystem& s) {
    if (!hasTall) return -1;
    load(s);
    std::vector<double> r_(m);
    evaluate(Y, P, r_, true);
    linearise();
    if (L.empty()) return -1;
    const Level& C = L[0];
    double worst = -1;
    for (int I = 0; I < C.n; ++I) {
        bool outside = false; double sumVal = 0;
        for (int q = C.ptr[I]; q < C.ptr[I + 1]; ++q) sumVal += C.val[q];
        for (int h = C.childPtr[I]; h < C.childPtr[I + 1] && !outside; ++h) {
            const int c = C.child[h];
            if (ex[c] != 0) outside = true;   // ex is part of e, so dg != sum(C.val) by design
            // geometry, not to[]: a face is outside only to an unsolved node or a node with no block;
            // a face to the same block (internal) or to another block (in C.val) is not outside.
            for (int q = faBeg[c]; q < faBeg[c] + faCnt[c] && !outside; ++q) if (faNb[q] == m || map0[faNb[q]] < 0) outside = true;
        }
        if (outside || sumVal <= 0) continue;
        const double dg = C.ex[I] + sumVal;
        worst = std::max(worst, std::fabs(dg - sumVal) / sumVal);
    }
    return worst;
}

double CoarseSolver::cycleSymmetryError(const CoarseSystem& s) {
    load(s);
    std::vector<double> r_(m);
    evaluate(Y, P, r_, true);
    linearise();
    if (L.empty()) return -1;
    std::mt19937 rng(777);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    double worst = 0;
    for (int pair = 0; pair < 20; ++pair) {
        std::vector<double> u(L[0].n), v(L[0].n);
        for (int i = 0; i < L[0].n; ++i) { u[i] = dist(rng); v[i] = dist(rng); }
        auto applyC = [&](const std::vector<double>& w, std::vector<double>& out) {
            for (int i = 0; i < L[0].n; ++i) L[0].b[i] = (float)w[i];
            cycle(0);
            out.assign(L[0].n, 0);
            for (int i = 0; i < L[0].n; ++i) out[i] = L[0].x[i];
        };
        std::vector<double> Cu, Cv;
        applyC(u, Cu); applyC(v, Cv);
        double uCu = 0, vCv = 0, uCv = 0, vCu = 0;
        for (int i = 0; i < L[0].n; ++i) { uCu += u[i] * Cu[i]; vCv += v[i] * Cv[i]; uCv += u[i] * Cv[i]; vCu += v[i] * Cu[i]; }
        if (!(uCu > 0) || !(vCv > 0)) worst = std::max(worst, 1.0);
        else worst = std::max(worst, std::fabs(uCv - vCu) / std::sqrt(uCu * vCv));
    }
    return worst;
}

} // namespace swe
