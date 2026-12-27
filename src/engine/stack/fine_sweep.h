#ifndef STACK_FINE_SWEEP_H
#define STACK_FINE_SWEEP_H

// (#2516 new stack, board 13985) The slides and creep of the 10 m pass (fine_erosion.h) and the rock's hardness there, made
// cheap: the SAME WHOLE NUMBERS as FineErosion::give and RockHard, bit for bit (tests Stack.SweepRowsAsGive, .QuickRockAsRockHard).
//
// - Each link's flow is worked out once, for both its ends, a row at a time in plain loops the compiler puts into vectors.
// - A division of two whole numbers is one of doubles, cut off: if the number above is under 2^53, a quotient that is not whole
//   lies further below the next whole number than the rounding reaches, so the cut-off value is the whole-number division's.
//   Every other step on doubles here is a product or a sum of whole numbers under 2^53, so exact.
// - Built for the least x86-64 and once more for AVX2, picked at run time. Both give the same bits, as IEEE doubles must.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>
#include "rock.h"

#if defined(__GNUC__) && defined(__x86_64__)
#define STACK_SWEEP_AVX2 1
#define STACK_SWEEP_INLINE inline __attribute__((always_inline))
#else
#define STACK_SWEEP_INLINE inline
#endif

namespace stack {

constexpr int kSweepPad = 16; // the row loops run on to a whole vector: every field and row has this many values more

// The ground of a sweep, w values a row. tag: 1, flows count (both ends of a link need it), 2, the node moves.
struct SweepField {
    int w = 0, bend = 0, left = 0, right = 0; // columns left .. right - 1 may move
    const int32_t *tag = nullptr, *stand = nullptr, *creep = nullptr, *top = nullptr;
    static bool Fits(int bend, int64_t creepMost) { return bend > 0 && bend <= 150 && creepMost < 8192; } // else a product could pass 2^53
};

struct SweepRow { std::vector<int32_t> most[2]; std::vector<double> creep, all[2], part[2]; }; // what a node gives, straight [0] and diagonal [1]
struct SweepRows { // one thread's
    SweepRow at[2];
    std::vector<int32_t> e, s[2], se[2], sw[2], wet, z, lo; // flows from a node to the four ahead of it; se, sw, s of this row and the one before
    explicit SweepRows(int w) {
        const size_t n = (size_t)w + 2 * kSweepPad;
        for (SweepRow& r : at) { r.creep.assign(n, 0); for (int k = 0; k < 2; ++k) { r.most[k].assign(n, 0); r.all[k].assign(n, 0); r.part[k].assign(n, 0); } }
        for (std::vector<int32_t>* v : { &e, &s[0], &s[1], &se[0], &se[1], &sw[0], &sw[1], &wet, &z, &lo }) v->assign(n, 0);
    }
};

// What the nodes of a row can give: how steep they stand, and creep's limit squared (`all`), with `part` = creep x (all >> 8).
STACK_SWEEP_INLINE void ReadyBody(int n, int bend, const int32_t* __restrict stand, const int32_t* __restrict creep, int diagonal, int32_t* __restrict most, double* __restrict all, double* __restrict part, double* __restrict cr) {
    n = (n + 7) & ~7;
    for (int x = 0; x < n; ++x) {
        const int32_t m = diagonal ? stand[x] * 1448 >> 10 : stand[x], limit = m * bend / 100, a = limit * limit;
        most[x] = m; all[x] = (double)a; part[x] = (double)creep[x] * (double)(a >> 8); cr[x] = (double)creep[x];
    }
}

// FineErosion::give over the links from the nodes a to the nodes b: from a to b above 0, from b to a under it.
STACK_SWEEP_INLINE void FlowBody(int n, int shift, const int32_t* __restrict za, const int32_t* __restrict zb, const int32_t* __restrict ta, const int32_t* __restrict tb,
                                 const int32_t* __restrict ma, const int32_t* __restrict mb, const double* __restrict aa, const double* __restrict ab,
                                 const double* __restrict pa, const double* __restrict pb, const double* __restrict ca, const double* __restrict cb, int32_t* __restrict out) {
    n = (n + 7) & ~7;
    const double down = shift == 3 ? 1.0 / 65536 : 1.0 / 131072;
    for (int x = 0; x < n; ++x) {
        const int32_t d = za[x] - zb[x], back = d >> 31, f = (d ^ back) - back; // back: -1, b is the higher
        const double F = (double)f, D = (double)d;
        const double a0 = aa[x], a1 = ab[x], p0 = pa[x], p1 = pb[x], c0 = ca[x], c1 = cb[x]; // read before the choice, or the loop is not vectorised
        const double all = D > 0 ? a0 : a1, part = D > 0 ? p0 : p1, creep = D > 0 ? c0 : c1;
        const double rest = all - F * F, some = rest > 256 ? rest : 256, over = (double)(int32_t)(some * (1.0 / 256)); // rest >> 8
        const double steep = 4 * F * creep, slope = F * part / over, bent = rest * 4 <= all ? steep : slope, cap = F * (65536 / 12);
        const int32_t slow = (int32_t)((bent < cap ? bent : cap) * down);
        const int32_t most = (ma[x] & ~back) | (mb[x] & back), slide = f - most, fall = (slide & ~(slide >> 31)) >> shift;
        const int32_t flow = (slow + fall) & -(ta[x] & tb[x] & 1);
        out[x] = (flow ^ back) - back;
    }
}

STACK_SWEEP_INLINE void MoveBody(int n, const int32_t* __restrict z, const int32_t* __restrict lo, const int32_t* __restrict tag, const int32_t* __restrict top, const int32_t* __restrict wet,
                                 const int32_t* __restrict e, const int32_t* __restrict s, const int32_t* __restrict sp, const int32_t* __restrict se, const int32_t* __restrict sep,
                                 const int32_t* __restrict sw, const int32_t* __restrict swp, int32_t* __restrict zn, int32_t* __restrict ln) {
    for (int x = 0; x < n; ++x) {
        const int32_t v = e[x - 1] - e[x] + sp[x] - s[x] + sep[x - 1] - se[x] + swp[x + 1] - sw[x] + wet[x], to = z[x] + v, most = top[x], low = to < most ? to : most;
        const int32_t go = -(tag[x] >> 1 & 1), at = (low & go) | (z[x] & ~go), left = lo[x] + at - z[x];
        zn[x] = at; ln[x] = left & ~(left >> 31);
    }
}

// The rows y0 .. y1 - 1 of one sweep from the heights z, with a row before and after them; span(y, a, b): columns a .. b - 1 hold all nodes of row y with a tag; into to and lo (to may be z: a row is
// written when no later one reads it any more). shore(y, wet): adds what the row's nodes give to water beside them.
template <class Span, class Shore>
STACK_SWEEP_INLINE void SweepBody(const SweepField& g, int y0, int y1, const int32_t* z, int32_t* to, int32_t* lo, SweepRows& r, Span&& span, Shore&& shore) {
    const int w = g.w; const size_t bytes = ((size_t)w + 2 * kSweepPad) * sizeof(int32_t);
    constexpr int P = kSweepPad; // so that e[-1] is there
    int now = 0; // which of the two rows is this one's
    auto ready = [&](int slot, int y, int a, int b) {
        SweepRow& q = r.at[slot]; const size_t o = (size_t)y * w + a;
        for (int k = 0; k < 2; ++k) ReadyBody(b - a, g.bend, g.stand + o, g.creep + o, k, q.most[k].data() + a, q.all[k].data() + a, q.part[k].data() + a, q.creep.data() + a);
    };
    auto flow = [&](int y, int a, int b, int step, int shift, bool same, std::vector<int32_t>& out) { // to the node `step` ahead, in this row or the next
        const SweepRow &p = r.at[now], &q = r.at[same ? now : now ^ 1]; const int k = shift - 3; const size_t c = (size_t)y * w + a, o = c + (same ? 0 : w) + step;
        FlowBody(b - a, shift, z + c, z + o, g.tag + c, g.tag + o, p.most[k].data() + a, q.most[k].data() + a + step, p.all[k].data() + a, q.all[k].data() + a + step,
                 p.part[k].data() + a, q.part[k].data() + a + step, p.creep.data() + a, q.creep.data() + a + step, out.data() + P + a);
    };
    auto ahead = [&](int y, int a, int b) { // the flows of row y to the next one
        memset(r.s[now].data(), 0, bytes); memset(r.se[now].data(), 0, bytes); memset(r.sw[now].data(), 0, bytes);
        if (a >= b) return;
        flow(y, a, b, 0, 3, false, r.s[now]); flow(y, a, b, 1, 4, false, r.se[now]); flow(y, std::max(1, a), b, -1, 4, false, r.sw[now]);
    };
    auto wide = [&](int y, int& a, int& b) { a = w; b = 0; for (int q = y - 1; q <= y + 1; ++q) { int u, v; span(q, u, v); if (u < v) { a = std::min(a, std::max(0, u - 1)); b = std::max(b, v + 1); } } };
    int a, b;
    wide(y0 - 1, a, b); if (a < b) ready(now, y0 - 1, a, b);
    wide(y0, a, b); if (a < b) ready(now ^ 1, y0, a, b);
    span(y0 - 1, a, b); ahead(y0 - 1, a, b);
    for (int y = y0; y < y1; ++y) {
        now ^= 1;
        wide(y + 1, a, b); if (a < b) ready(now ^ 1, y + 1, a, b);
        span(y, a, b); ahead(y, a, b);
        if (a >= b) continue;
        memset(r.e.data(), 0, bytes); flow(y, std::max(0, a - 1), b, 1, 3, true, r.e);
        memset(r.wet.data(), 0, bytes); shore(y, r.wet.data());
        a = std::max(a, g.left); b = std::min(b, g.right); if (a >= b) continue;
        const size_t o = (size_t)y * w + a; const int u = P + a, v = now ^ 1;
        MoveBody(b - a, z + o, lo + o, g.tag + o, g.top + o, r.wet.data() + a, r.e.data() + u, r.s[now].data() + u, r.s[v].data() + u, r.se[now].data() + u, r.se[v].data() + u, r.sw[now].data() + u, r.sw[v].data() + u, r.z.data(), r.lo.data());
        memcpy(to + o, r.z.data(), (size_t)(b - a) * sizeof(int32_t)); memcpy(lo + o, r.lo.data(), (size_t)(b - a) * sizeof(int32_t));
    }
}

#ifdef STACK_SWEEP_AVX2
template <class Span, class Shore>
__attribute__((target("avx2"), noinline)) void SweepWide(const SweepField& g, int y0, int y1, const int32_t* z, int32_t* to, int32_t* lo, SweepRows& r, const Span& span, const Shore& shore) { SweepBody(g, y0, y1, z, to, lo, r, span, shore); }
#endif
template <class Span, class Shore>
inline void SweepPlain(const SweepField& g, int y0, int y1, const int32_t* z, int32_t* to, int32_t* lo, SweepRows& r, const Span& span, const Shore& shore) { SweepBody(g, y0, y1, z, to, lo, r, span, shore); }

// 1: AVX2, 0: the least x86-64. RAYLIBGAME_STACK_AVX2=0 asks for the second; no byte depends on it.
inline int& SweepVectors() {
    static int on = [] {
#ifdef STACK_SWEEP_AVX2
        const char* v = getenv("RAYLIBGAME_STACK_AVX2"); return !(v && v[0] == '0') && __builtin_cpu_supports("avx2") ? 1 : 0;
#else
        return 0;
#endif
    }();
    return on;
}
template <class Span, class Shore>
inline void Sweep(const SweepField& g, int y0, int y1, const int32_t* z, int32_t* to, int32_t* lo, SweepRows& r, const Span& span, const Shore& shore) {
    if (y0 >= y1) return;
#ifdef STACK_SWEEP_AVX2
    if (SweepVectors()) { SweepWide(g, y0, y1, z, to, lo, r, span, shore); return; }
#endif
    SweepPlain(g, y0, y1, z, to, lo, r, span, shore);
}

// RockHard of one column at many heights, for cells of 10 m and more: what does not depend on the height is worked out once.
// Columns within reach of a contact between two rocks go through RockHard itself.
struct QuickRock {
    enum : int32_t { kBeds, kSame, kAsk };
    int32_t kind = kAsk, bed = 0, broken = 0, seq = 0; // broken: Broken's permille; kSame: seq is the hardness

    QuickRock() = default;
    explicit QuickRock(const Column& c) {
        const int32_t reach = GRANITE_LEAN * 10; // the most the height moves the granite field (GraniteAt)
        const int32_t d = std::abs(c.fault);
        broken = c.faultw <= 0 || d >= 225 ? 0 : std::min(c.faultw, 1000) * std::min(150, 225 - d) / 150;
        bed = c.bed;
        if (c.basalt >= BASALT_AT + CONTACT) { kind = kSame; seq = Broken(c, kRockHard[kBasalt]); return; }
        if (c.basalt > BASALT_AT - CONTACT) return;
        if (c.granite - reach >= GRANITE_AT + CONTACT) { kind = kSame; seq = Broken(c, kRockHard[kGranite]); return; }
        if (c.granite + reach > MARBLE_AT - CONTACT) return;
        if (c.karst >= KARST_AT + CONTACT) { kind = kSame; seq = Broken(c, kRockHard[kLimestone]); return; }
        if (c.karst > KARST_AT - CONTACT || std::abs((int64_t)c.bed) > 100000000) return;
        kind = kBeds; seq = Sequences::Step(c.seq);
    }
    int32_t at(const Column& c, int32_t h, int cell) const {
        if (kind == kSame) return seq;
        const int64_t span = cell > 10 ? (int64_t)cell * 200 : 0, tall = (int64_t)Sequences::TALL * 1000;
        if (kind == kAsk || span >= tall || h > 100000000 || h < -100000000) return RockHard(c, h, cell);
        const Sequences& b = Beds();
        const uint32_t from = (uint32_t)((int64_t)h - bed - span / 2 + 1024 * tall) % (uint32_t)tall; // over 0 and under 2^32
        const uint32_t m = from / 1000; int32_t hard = b.hard[seq][m];
        if (span) {
            uint32_t to = from + (uint32_t)span; int64_t sum = 0;
            if (to >= (uint32_t)tall) { to -= (uint32_t)tall; sum = b.sum[seq][Sequences::TALL]; }
            const uint32_t n = to / 1000;
            sum = (sum + b.sum[seq][n] - b.sum[seq][m]) * 1000 + (int64_t)b.hard[seq][n] * (to - n * 1000) - (int64_t)hard * (from - m * 1000);
            hard = (int32_t)((double)sum / (double)span); // whole numbers under 2^53, see the head of this file
        }
        return broken ? std::max(120, hard - hard * broken / 1000 * 65 / 100) : hard;
    }
};

} // namespace stack

#endif // STACK_FINE_SWEEP_H
