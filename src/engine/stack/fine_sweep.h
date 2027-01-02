#ifndef STACK_FINE_SWEEP_H
#define STACK_FINE_SWEEP_H

// (#2516 new stack, board 13985) The slides and creep of the 10 m pass (fine_erosion.h) and the rock's hardness there, made
// cheap: the SAME WHOLE NUMBERS as FineErosion::give and RockHard, bit for bit (tests Stack.SweepRowsAsGive, .QuickRockAsRockHard).
//
// - Each link's flow is worked out once, for both its ends, a row at a time and several links at once.
// - A node gives as loose ground only through the loose depth it has (board 14163; FineErosion::Shares, the closing sweeps' rule).
//   First every link by its giver's top ground: loose where any lies there, else rock. Where a node's loose flows then ask for more
//   than lies there (it is "short"), its links are done again: each its share of the loose depth, the rest by the rock's rule.
// - A division of two whole numbers is one of doubles, cut off: if the number above is under 2^53, a quotient that is not whole
//   lies further below the next whole number than the rounding reaches, so the cut-off value is the whole-number division's.
//   Every other step on doubles here is a product or a sum of whole numbers under 2^53, so exact.
// - The inner loops have builds of their own: plain (other machines, and what the others are tested against), SSE2 (every x86-64)
//   and AVX2, picked at run time; the flows (SweepFlow) all three, the other loops one vector form or none beside the plain one.
//   All give the same bits. Written out, as the compiler did not vectorise the plain loop.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>
#include "rock.h"

#if defined(__GNUC__) && defined(__x86_64__)
#define STACK_SWEEP_X86 1
#include <immintrin.h>
#endif

namespace stack {

constexpr int kSweepPad = 16; // the row loops run on to a whole vector: every field and row has this many values more

struct SweepRow { // what a node gives, straight [0] and diagonal [1]
    std::vector<int32_t> most[2]; std::vector<double> creep, all[2], part[2];
    void size(size_t n) { creep.assign(n, 0); for (int k = 0; k < 2; ++k) { most[k].assign(n, 0); all[k].assign(n, 0); part[k].assign(n, 0); } }
};
// The ground of a sweep, w values a row; no node of the first and last row and column has a tag. tag: 1, flows count (both ends of a
// link need it), 2, the node moves.
struct SweepField {
    int w = 0, d = 0, bend = 0;
    const int32_t *tag = nullptr, *top = nullptr;
    const SweepRow* rock = nullptr; // what each node gives as bare rock (SweepReady)
    int32_t soilStand = 0; const double* soil = nullptr; // the loose ground's: how steep it stands, its creep at each node
    static bool Fits(int bend, int64_t creepMost) { return bend > 0 && bend <= 150 && creepMost < 8192; } // else a product could pass 2^53
};

struct SweepRows { // one thread's. Row y is in place y % 2, its flows to the next row in y % 3
    SweepRow at[2];
    std::vector<int32_t> e[2], s[3], se[3], sw[3], wet[2], ask[2], z, lo; // e .. sw: flows from a node to the four ahead of it; ask: a short node's loose flows, else 0
    explicit SweepRows(int w) {
        const size_t n = (size_t)w + 2 * kSweepPad;
        for (SweepRow& r : at) r.size(n);
        for (auto* v : { &e[0], &e[1], &s[0], &s[1], &s[2], &se[0], &se[1], &se[2], &sw[0], &sw[1], &sw[2], &wet[0], &wet[1], &ask[0], &ask[1], &z, &lo }) v->assign(n, 0);
    }
};

// What the nodes of a row can give: how steep they stand, and creep's limit squared (`all`), with `part` = creep x (all >> 8).
inline void SweepReady(int n, int bend, const int32_t* __restrict stand, const int32_t* __restrict creep, int diagonal, int32_t* __restrict most, double* __restrict all, double* __restrict part, double* __restrict cr) {
    n = (n + 7) & ~7;
    for (int x = 0; x < n; ++x) {
        const int32_t m = diagonal ? stand[x] * 1448 >> 10 : stand[x], limit = m * bend / 100, a = limit * limit;
        most[x] = m; all[x] = (double)a; part[x] = (double)creep[x] * (double)(a >> 8); cr[x] = (double)creep[x];
    }
}

// One end of a row of links: heights, tags and what each node gives.
struct SweepEnd { const int32_t *z, *tag, *most; const double *all, *part, *creep; };

// FineErosion::give over the links from the nodes a to the nodes b: from a to b above 0, from b to a under it.
inline void SweepFlow(int n, int shift, const SweepEnd& a, const SweepEnd& b, int32_t* out) {
    const double down = shift == 3 ? 1.0 / 65536 : 1.0 / 131072;
    for (int x = 0; x < n; ++x) {
        const int32_t d = a.z[x] - b.z[x], back = d >> 31, f = (d ^ back) - back; // back: -1, b is the higher
        const SweepEnd& g = back ? b : a;
        const double F = (double)f, rest = g.all[x] - F * F, over = (double)(int32_t)(std::max(rest, 256.0) * (1.0 / 256)); // rest >> 8
        const double bent = rest * 4 <= g.all[x] ? 4 * F * g.creep[x] : F * g.part[x] / over;
        const int32_t slow = (int32_t)(std::min(bent, F * (65536 / 12)) * down), slide = std::max(0, f - g.most[x]) >> shift;
        const int32_t flow = (slow + slide) & -(a.tag[x] & b.tag[x] & 1);
        out[x] = (flow ^ back) - back;
    }
}

// The links of short nodes done again. out: as SweepFlow left it, by the loose ground's rule.
struct SweepDeep { const int32_t *lo, *ask; }; // of the nodes a and b
inline void SweepShort(int n, int shift, const SweepEnd& a, const SweepEnd& b, const SweepDeep& p, const SweepDeep& q, int32_t* out) {
    const double down = shift == 3 ? 1.0 / 65536 : 1.0 / 131072;
    for (int x = 0; x < n; ++x) {
        const int32_t d = a.z[x] - b.z[x], back = d >> 31; const SweepDeep& r = back ? q : p;
        if (!r.ask[x] || !(a.tag[x] & b.tag[x] & 1)) continue;
        const SweepEnd& g = back ? b : a; const int32_t deep = r.lo[x], ask = r.ask[x], loose = (out[x] ^ back) - back, f = std::max(0, (d ^ back) - back - deep);
        const double F = (double)f, rest = g.all[x] - F * F, over = (double)(int32_t)(std::max(rest, 256.0) * (1.0 / 256));
        const double bent = rest * 4 <= g.all[x] ? 4 * F * g.creep[x] : F * g.part[x] / over;
        const int32_t rock = (int32_t)(std::min(bent, F * (65536 / 12)) * down) + (std::max(0, f - g.most[x]) >> shift);
        const int32_t flow = (int32_t)((double)loose * deep / ask) + (int32_t)((double)rock * (ask - deep) / ask);
        out[x] = (flow ^ back) - back;
    }
}

struct SweepMove { const int32_t *z, *lo, *tag, *top, *wet, *e, *s, *sp, *se, *sep, *sw, *swp; };
inline void SweepStep(int n, const SweepMove& m, int32_t* zn, int32_t* ln, int x = 0) {
    for (; x < n; ++x) {
        const int32_t v = m.e[x - 1] - m.e[x] + m.sp[x] - m.s[x] + m.sep[x - 1] - m.se[x] + m.swp[x + 1] - m.sw[x] + m.wet[x];
        const int32_t at = m.tag[x] & 2 ? std::min(m.z[x] + v, m.top[x]) : m.z[x];
        zn[x] = at; ln[x] = std::max(0, m.lo[x] + at - m.z[x]);
    }
}

// Which nodes are short: ask, their loose flows' sum, else 0. True: at least one is.
inline bool SweepAsks(int n, const SweepMove& m, int32_t* ask, int x = 0) {
    int32_t any = 0; auto pos = [](int32_t v) { return std::max(v, 0); };
    for (; x < n; ++x) {
        const int32_t sum = pos(m.e[x]) + pos(m.s[x]) + pos(m.se[x]) + pos(m.sw[x]) + pos(-m.e[x - 1]) + pos(-m.sp[x]) + pos(-m.sep[x - 1]) + pos(-m.swp[x + 1]) - m.wet[x];
        ask[x] = m.lo[x] > 0 && sum > m.lo[x] ? sum : 0; any |= ask[x];
    }
    return any != 0;
}
// What a row's nodes give by their top ground: the loose ground's numbers where any lies there, else the rock's.
struct SweepSoil { int32_t most; double all, by; }; // by: all >> 8
inline void SweepTop(int n, const int32_t* lo, const double* soil, const SweepSoil (&k)[2], const SweepRow& rock, size_t o, SweepRow& to, int a, int x = 0) {
    for (; x < n; ++x) {
        const bool deep = lo[x] > 0; const size_t c = o + x; const int t = a + x;
        to.creep[t] = deep ? soil[x] : rock.creep[c];
        for (int i = 0; i < 2; ++i) { to.most[i][t] = deep ? k[i].most : rock.most[i][c]; to.all[i][t] = deep ? k[i].all : rock.all[i][c]; to.part[i][t] = deep ? soil[x] * k[i].by : rock.part[i][c]; }
    }
}

#ifdef STACK_SWEEP_X86
inline bool SweepAsksSse2(int n, const SweepMove& m, int32_t* ask) {
    auto at = [](const int32_t* p) { return _mm_loadu_si128((const __m128i*)p); };
    const __m128i none = _mm_setzero_si128(); __m128i any = none; int x = 0;
    auto out = [&](const int32_t* p) { const __m128i v = at(p); return _mm_andnot_si128(_mm_srai_epi32(v, 31), v); };
    auto in = [&](const int32_t* p) { const __m128i v = at(p); return _mm_sub_epi32(none, _mm_and_si128(_mm_srai_epi32(v, 31), v)); };
    for (; x + 4 <= n; x += 4) {
        const __m128i lo = at(m.lo + x), ahead = _mm_add_epi32(_mm_add_epi32(out(m.e + x), out(m.s + x)), _mm_add_epi32(out(m.se + x), out(m.sw + x)));
        const __m128i behind = _mm_add_epi32(_mm_add_epi32(in(m.e + x - 1), in(m.sp + x)), _mm_add_epi32(in(m.sep + x - 1), in(m.swp + x + 1)));
        const __m128i sum = _mm_sub_epi32(_mm_add_epi32(ahead, behind), at(m.wet + x)), lacks = _mm_and_si128(_mm_and_si128(_mm_cmpgt_epi32(lo, none), _mm_cmpgt_epi32(sum, lo)), sum);
        _mm_storeu_si128((__m128i*)(ask + x), lacks); any = _mm_or_si128(any, lacks);
    }
    const bool rest = SweepAsks(n, m, ask, x);
    return _mm_movemask_epi8(_mm_cmpeq_epi32(any, none)) != 0xffff || rest;
}
__attribute__((target("avx2"))) inline void SweepTopAvx2(int n, const int32_t* lo, const double* soil, const SweepSoil (&k)[2], const SweepRow& rock, size_t o, SweepRow& to, int a) {
    int x = 0;
    for (; x + 4 <= n; x += 4) {
        const __m128i deep = _mm_cmpgt_epi32(_mm_loadu_si128((const __m128i*)(lo + x)), _mm_setzero_si128()); const __m256d wide = _mm256_castsi256_pd(_mm256_cvtepi32_epi64(deep));
        const __m256d s = _mm256_loadu_pd(soil + x); const size_t c = o + x, t = (size_t)a + x;
        _mm256_storeu_pd(&to.creep[t], _mm256_blendv_pd(_mm256_loadu_pd(&rock.creep[c]), s, wide));
        for (int i = 0; i < 2; ++i) {
            _mm_storeu_si128((__m128i*)&to.most[i][t], _mm_blendv_epi8(_mm_loadu_si128((const __m128i*)&rock.most[i][c]), _mm_set1_epi32(k[i].most), deep));
            _mm256_storeu_pd(&to.all[i][t], _mm256_blendv_pd(_mm256_loadu_pd(&rock.all[i][c]), _mm256_set1_pd(k[i].all), wide));
            _mm256_storeu_pd(&to.part[i][t], _mm256_blendv_pd(_mm256_loadu_pd(&rock.part[i][c]), _mm256_mul_pd(s, _mm256_set1_pd(k[i].by)), wide));
        }
    }
    SweepTop(n, lo, soil, k, rock, o, to, a, x);
}
__attribute__((target("avx2"))) inline void SweepShortAvx2(int n, int shift, const SweepEnd& a, const SweepEnd& b, const SweepDeep& p, const SweepDeep& q, int32_t* out) {
    const __m256d down = _mm256_set1_pd(shift == 3 ? 1.0 / 65536 : 1.0 / 131072), least = _mm256_set1_pd(256), part = _mm256_set1_pd(1.0 / 256), four = _mm256_set1_pd(4), cap = _mm256_set1_pd(65536 / 12), unit = _mm256_set1_pd(1);
    const __m128i one = _mm_set1_epi32(1), none = _mm_setzero_si128(), by = _mm_cvtsi32_si128(shift);
    #define STACK_AT(v) _mm_loadu_si128((const __m128i*)((v) + x))
    for (int x = 0; x < n; x += 4) {
        const __m128i d = _mm_sub_epi32(STACK_AT(a.z), STACK_AT(b.z)), back = _mm_srai_epi32(d, 31), ask = _mm_blendv_epi8(STACK_AT(p.ask), STACK_AT(q.ask), back);
        const __m128i does = _mm_and_si128(_mm_cmpgt_epi32(ask, none), _mm_cmpeq_epi32(_mm_and_si128(_mm_and_si128(STACK_AT(a.tag), STACK_AT(b.tag)), one), one));
        if (!_mm_movemask_epi8(does)) continue;
        const __m128i deep = _mm_blendv_epi8(STACK_AT(p.lo), STACK_AT(q.lo), back), was = STACK_AT(out), f = _mm_max_epi32(_mm_sub_epi32(_mm_abs_epi32(d), deep), none);
        const __m256d m = _mm256_castsi256_pd(_mm256_cvtepi32_epi64(back)), F = _mm256_cvtepi32_pd(f);
        const __m256d all = _mm256_blendv_pd(_mm256_loadu_pd(a.all + x), _mm256_loadu_pd(b.all + x), m), rest = _mm256_sub_pd(all, _mm256_mul_pd(F, F));
        const __m256d over = _mm256_cvtepi32_pd(_mm256_cvttpd_epi32(_mm256_mul_pd(_mm256_max_pd(rest, least), part)));
        const __m256d slope = _mm256_div_pd(_mm256_mul_pd(F, _mm256_blendv_pd(_mm256_loadu_pd(a.part + x), _mm256_loadu_pd(b.part + x), m)), over);
        const __m256d steep = _mm256_mul_pd(_mm256_mul_pd(four, F), _mm256_blendv_pd(_mm256_loadu_pd(a.creep + x), _mm256_loadu_pd(b.creep + x), m));
        const __m256d bent = _mm256_blendv_pd(slope, steep, _mm256_cmp_pd(_mm256_mul_pd(rest, four), all, _CMP_LE_OQ));
        const __m128i slow = _mm256_cvttpd_epi32(_mm256_mul_pd(_mm256_min_pd(bent, _mm256_mul_pd(F, cap)), down));
        const __m128i fall = _mm_srl_epi32(_mm_max_epi32(_mm_sub_epi32(f, _mm_blendv_epi8(STACK_AT(a.most), STACK_AT(b.most), back)), none), by);
        // where nothing is short ask is 0: by 1 there, the result is not taken
        const __m256d asks = _mm256_blendv_pd(unit, _mm256_cvtepi32_pd(ask), _mm256_castsi256_pd(_mm256_cvtepi32_epi64(does)));
        const __m128i soil = _mm256_cvttpd_epi32(_mm256_div_pd(_mm256_mul_pd(_mm256_cvtepi32_pd(_mm_abs_epi32(was)), _mm256_cvtepi32_pd(deep)), asks));
        const __m128i rock = _mm256_cvttpd_epi32(_mm256_div_pd(_mm256_mul_pd(_mm256_cvtepi32_pd(_mm_add_epi32(slow, fall)), _mm256_cvtepi32_pd(_mm_sub_epi32(ask, deep))), asks));
        const __m128i flow = _mm_add_epi32(soil, rock);
        _mm_storeu_si128((__m128i*)(out + x), _mm_blendv_epi8(was, _mm_sub_epi32(_mm_xor_si128(flow, back), back), does));
    }
    #undef STACK_AT
}
inline void SweepFlowSse2(int n, int shift, const SweepEnd& a, const SweepEnd& b, int32_t* out) {
    const __m128d down = _mm_set1_pd(shift == 3 ? 1.0 / 65536 : 1.0 / 131072), least = _mm_set1_pd(256), part = _mm_set1_pd(1.0 / 256), four = _mm_set1_pd(4), cap = _mm_set1_pd(65536 / 12);
    const __m128i one = _mm_set1_epi32(1), none = _mm_setzero_si128(), by = _mm_cvtsi32_si128(shift);
    auto at = [](const int32_t* p) { return _mm_loadu_si128((const __m128i*)p); };
    auto pick = [](__m128d m, __m128d p, __m128d q) { return _mm_or_pd(_mm_andnot_pd(m, p), _mm_and_pd(m, q)); };
    for (int x = 0; x < n; x += 4) {
        const __m128i d = _mm_sub_epi32(at(a.z + x), at(b.z + x)), back = _mm_srai_epi32(d, 31), f = _mm_sub_epi32(_mm_xor_si128(d, back), back);
        __m128i slow[2];
        for (int k = 0; k < 2; ++k) {
            const int o = x + 2 * k;
            const __m128d m = _mm_castsi128_pd(k ? _mm_unpackhi_epi32(back, back) : _mm_unpacklo_epi32(back, back)), F = _mm_cvtepi32_pd(k ? _mm_unpackhi_epi64(f, f) : f);
            const __m128d all = pick(m, _mm_loadu_pd(a.all + o), _mm_loadu_pd(b.all + o)), rest = _mm_sub_pd(all, _mm_mul_pd(F, F));
            const __m128d over = _mm_cvtepi32_pd(_mm_cvttpd_epi32(_mm_mul_pd(_mm_max_pd(rest, least), part)));
            const __m128d slope = _mm_div_pd(_mm_mul_pd(F, pick(m, _mm_loadu_pd(a.part + o), _mm_loadu_pd(b.part + o))), over);
            const __m128d steep = _mm_mul_pd(_mm_mul_pd(four, F), pick(m, _mm_loadu_pd(a.creep + o), _mm_loadu_pd(b.creep + o)));
            slow[k] = _mm_cvttpd_epi32(_mm_mul_pd(_mm_min_pd(pick(_mm_cmple_pd(_mm_mul_pd(rest, four), all), slope, steep), _mm_mul_pd(F, cap)), down));
        }
        const __m128i slide = _mm_sub_epi32(f, _mm_or_si128(_mm_andnot_si128(back, at(a.most + x)), _mm_and_si128(back, at(b.most + x))));
        const __m128i fall = _mm_srl_epi32(_mm_andnot_si128(_mm_srai_epi32(slide, 31), slide), by), counts = _mm_sub_epi32(none, _mm_and_si128(_mm_and_si128(at(a.tag + x), at(b.tag + x)), one));
        const __m128i flow = _mm_and_si128(_mm_add_epi32(_mm_unpacklo_epi64(slow[0], slow[1]), fall), counts);
        _mm_storeu_si128((__m128i*)(out + x), _mm_sub_epi32(_mm_xor_si128(flow, back), back));
    }
}
inline void SweepStepSse2(int n, const SweepMove& m, int32_t* zn, int32_t* ln) {
    auto at = [](const int32_t* p) { return _mm_loadu_si128((const __m128i*)p); };
    int x = 0;
    for (; x + 4 <= n; x += 4) {
        const __m128i in = _mm_add_epi32(_mm_add_epi32(_mm_add_epi32(at(m.e + x - 1), at(m.sp + x)), _mm_add_epi32(at(m.sep + x - 1), at(m.swp + x + 1))), at(m.wet + x));
        const __m128i gone = _mm_add_epi32(_mm_add_epi32(at(m.e + x), at(m.s + x)), _mm_add_epi32(at(m.se + x), at(m.sw + x)));
        const __m128i z = at(m.z + x), top = at(m.top + x), to = _mm_add_epi32(z, _mm_sub_epi32(in, gone)), high = _mm_cmpgt_epi32(to, top);
        const __m128i low = _mm_or_si128(_mm_andnot_si128(high, to), _mm_and_si128(high, top)), go = _mm_srai_epi32(_mm_slli_epi32(at(m.tag + x), 30), 31);
        const __m128i now = _mm_or_si128(_mm_andnot_si128(go, z), _mm_and_si128(go, low)), left = _mm_add_epi32(at(m.lo + x), _mm_sub_epi32(now, z));
        _mm_storeu_si128((__m128i*)(zn + x), now); _mm_storeu_si128((__m128i*)(ln + x), _mm_andnot_si128(_mm_srai_epi32(left, 31), left));
    }
    SweepStep(n, m, zn, ln, x);
}
__attribute__((target("avx2"))) inline void SweepFlowAvx2(int n, int shift, const SweepEnd& a, const SweepEnd& b, int32_t* out) {
    const __m256d down = _mm256_set1_pd(shift == 3 ? 1.0 / 65536 : 1.0 / 131072), least = _mm256_set1_pd(256), part = _mm256_set1_pd(1.0 / 256), four = _mm256_set1_pd(4), cap = _mm256_set1_pd(65536 / 12);
    const __m128i one = _mm_set1_epi32(1), none = _mm_setzero_si128(), by = _mm_cvtsi32_si128(shift);
    for (int x = 0; x < n; x += 4) {
        const __m128i d = _mm_sub_epi32(_mm_loadu_si128((const __m128i*)(a.z + x)), _mm_loadu_si128((const __m128i*)(b.z + x))), back = _mm_srai_epi32(d, 31), f = _mm_abs_epi32(d);
        const __m256d m = _mm256_castsi256_pd(_mm256_cvtepi32_epi64(back)), F = _mm256_cvtepi32_pd(f);
        const __m256d all = _mm256_blendv_pd(_mm256_loadu_pd(a.all + x), _mm256_loadu_pd(b.all + x), m), rest = _mm256_sub_pd(all, _mm256_mul_pd(F, F));
        const __m256d over = _mm256_cvtepi32_pd(_mm256_cvttpd_epi32(_mm256_mul_pd(_mm256_max_pd(rest, least), part)));
        const __m256d slope = _mm256_div_pd(_mm256_mul_pd(F, _mm256_blendv_pd(_mm256_loadu_pd(a.part + x), _mm256_loadu_pd(b.part + x), m)), over);
        const __m256d steep = _mm256_mul_pd(_mm256_mul_pd(four, F), _mm256_blendv_pd(_mm256_loadu_pd(a.creep + x), _mm256_loadu_pd(b.creep + x), m));
        const __m256d bent = _mm256_blendv_pd(slope, steep, _mm256_cmp_pd(_mm256_mul_pd(rest, four), all, _CMP_LE_OQ));
        const __m128i slow = _mm256_cvttpd_epi32(_mm256_mul_pd(_mm256_min_pd(bent, _mm256_mul_pd(F, cap)), down));
        const __m128i most = _mm_blendv_epi8(_mm_loadu_si128((const __m128i*)(a.most + x)), _mm_loadu_si128((const __m128i*)(b.most + x)), back);
        const __m128i fall = _mm_srl_epi32(_mm_max_epi32(_mm_sub_epi32(f, most), none), by);
        const __m128i counts = _mm_sub_epi32(none, _mm_and_si128(_mm_and_si128(_mm_loadu_si128((const __m128i*)(a.tag + x)), _mm_loadu_si128((const __m128i*)(b.tag + x))), one));
        const __m128i flow = _mm_and_si128(_mm_add_epi32(slow, fall), counts);
        _mm_storeu_si128((__m128i*)(out + x), _mm_sub_epi32(_mm_xor_si128(flow, back), back));
    }
}
#endif

// One sweep over the heights z and loose depths lo, in place (a row is written when no later one reads it any more). span(y, a, b):
// columns a .. b - 1 hold all nodes of row y with a tag. shore(y, wet, ask): takes from wet[column] what the row's nodes give to water
// beside them, first by their top ground (ask null), then once more for the short ones, where ask[column] is over 0.
// how: 0 plain, 1 SSE2, 2 AVX2.
template <class Span, class Shore>
inline void SweepBody(int how, const SweepField& g, int32_t* z, int32_t* lo, SweepRows& r, Span&& span, Shore&& shore) {
    const int w = g.w, d = g.d; const size_t bytes = ((size_t)w + 2 * kSweepPad) * sizeof(int32_t);
    constexpr int P = kSweepPad; // so that e[-1] is there
    SweepSoil soil[2]; for (int k = 0; k < 2; ++k) { const int32_t m = k ? g.soilStand * 1448 >> 10 : g.soilStand, limit = m * g.bend / 100, a = limit * limit; soil[k] = { m, (double)a, (double)(a >> 8) }; }
    bool lacks[2] = { false, false }; // a node of the row is short
    auto clear = [&](std::vector<int32_t>& v) { memset(v.data(), 0, bytes); };
    auto ready = [&](int y) { // the nodes of row y that a link of a tagged node reaches
        int a = w, b = 0; for (int q = y - 1; q <= y + 1; ++q) { int u, v; span(q, u, v); if (u < v) { a = std::min(a, std::max(0, u - 1)); b = std::max(b, v + 1); } }
        if (y >= d || a >= b) return;
        const size_t o = (size_t)y * w + a; const int n = (b - a + 3) & ~3;
#ifdef STACK_SWEEP_X86
        if (how == 2) return SweepTopAvx2(n, lo + o, g.soil + o, soil, *g.rock, o, r.at[y & 1], a);
#endif
        SweepTop(n, lo + o, g.soil + o, soil, *g.rock, o, r.at[y & 1], a);
    };
    auto flow = [&](int y, int a, int b, int step, int shift, bool same, std::vector<int32_t>& out) { // to the node `step` ahead, in this row or the next
        const int k = shift - 3; const size_t c = (size_t)y * w + a, o = c + (same ? 0 : w) + step;
        auto end = [&](size_t c, const SweepRow& e, size_t x) { return SweepEnd{ z + c, g.tag + c, e.most[k].data() + x, e.all[k].data() + x, e.part[k].data() + x, e.creep.data() + x }; };
        const SweepEnd u = end(c, r.at[y & 1], (size_t)a), v = end(o, r.at[(same ? y : y + 1) & 1], (size_t)(a + step));
#ifdef STACK_SWEEP_X86
        if (how == 2) return SweepFlowAvx2(b - a, shift, u, v, out.data() + P + a);
        if (how == 1) return SweepFlowSse2(b - a, shift, u, v, out.data() + P + a);
#endif
        SweepFlow(b - a, shift, u, v, out.data() + P + a);
    };
    auto again = [&](int y, int a, int b, int step, int shift, bool same, std::vector<int32_t>& out) { // the same links, where the giver is short
        const int k = shift - 3; const size_t c = (size_t)y * w + a, o = c + (same ? 0 : w) + step; const SweepRow& e = *g.rock;
        auto end = [&](size_t c) { return SweepEnd{ z + c, g.tag + c, e.most[k].data() + c, e.all[k].data() + c, e.part[k].data() + c, e.creep.data() + c }; };
        const SweepDeep p{ lo + c, r.ask[y & 1].data() + a }, q{ lo + o, r.ask[(same ? y : y + 1) & 1].data() + a + step };
#ifdef STACK_SWEEP_X86
        if (how == 2) return SweepShortAvx2(b - a, shift, end(c), end(o), p, q, out.data() + P + a);
#endif
        SweepShort(b - a, shift, end(c), end(o), p, q, out.data() + P + a);
    };
    auto move = [&](int y, int a) {
        const size_t o = (size_t)y * w + a; const int u = P + a, n = y % 3, v = (y + 2) % 3;
        return SweepMove{ z + o, lo + o, g.tag + o, g.top + o, r.wet[y & 1].data() + a, r.e[y & 1].data() + u, r.s[n].data() + u, r.s[v].data() + u, r.se[n].data() + u, r.se[v].data() + u, r.sw[n].data() + u, r.sw[v].data() + u };
    };
    auto look = [&](int y) { // the flows of row y by the top ground, and which of its nodes are short
        const int n = y % 3, i = y & 1; int a, b; span(y, a, b);
        clear(r.s[n]); clear(r.se[n]); clear(r.sw[n]); clear(r.e[i]); clear(r.wet[i]); clear(r.ask[i]); lacks[i] = false;
        if (a >= b || y >= d - 1) return;
        flow(y, a, b, 0, 3, false, r.s[n]); flow(y, a, b, 1, 4, false, r.se[n]); flow(y, std::max(1, a), b, -1, 4, false, r.sw[n]);
        flow(y, std::max(0, a - 1), b, 1, 3, true, r.e[i]); shore(y, r.wet[i].data(), (const int32_t*)nullptr);
#ifdef STACK_SWEEP_X86
        if (how) lacks[i] = SweepAsksSse2(b - a, move(y, a), r.ask[i].data() + a); else
#endif
        lacks[i] = SweepAsks(b - a, move(y, a), r.ask[i].data() + a);
        if (!lacks[i]) return;
        shore(y, r.wet[i].data(), (const int32_t*)r.ask[i].data()); again(y, std::max(0, a - 1), b, 1, 3, true, r.e[i]);
    };
    clear(r.s[0]); clear(r.se[0]); clear(r.sw[0]); ready(1); ready(2); look(1);
    for (int y = 1; y < d - 1; ++y) {
        ready(y + 2); look(y + 1);
        int a, b; span(y, a, b); if (a >= b) continue;
        const int n = y % 3; if (lacks[0] || lacks[1]) { again(y, a, b, 0, 3, false, r.s[n]); again(y, a, b, 1, 4, false, r.se[n]); again(y, std::max(1, a), b, -1, 4, false, r.sw[n]); }
        const size_t o = (size_t)y * w + a; const SweepMove m = move(y, a);
#ifdef STACK_SWEEP_X86
        if (how) SweepStepSse2(b - a, m, r.z.data(), r.lo.data()); else
#endif
        SweepStep(b - a, m, r.z.data(), r.lo.data());
        memcpy(z + o, r.z.data(), (size_t)(b - a) * sizeof(int32_t)); memcpy(lo + o, r.lo.data(), (size_t)(b - a) * sizeof(int32_t));
    }
}

// The best this machine has. RAYLIBGAME_STACK_VECTORS=0 or 1 asks for less; no byte depends on it.
inline int& SweepVectors() {
    static int on = [] {
#ifdef STACK_SWEEP_X86
        const char* v = getenv("RAYLIBGAME_STACK_VECTORS"); return std::min(v && v[0] ? atoi(v) : 2, __builtin_cpu_supports("avx2") ? 2 : 1);
#else
        return 0;
#endif
    }();
    return on;
}
template <class Span, class Shore>
inline void Sweep(const SweepField& g, int32_t* z, int32_t* lo, SweepRows& r, const Span& span, const Shore& shore) { SweepBody(SweepVectors(), g, z, lo, r, span, shore); }

// a / b for whole numbers, b over 0: by doubles where that is exact, a third of the time of a 64-bit division.
inline int64_t QuickDiv(int64_t a, int64_t b) { return a < (int64_t)1 << 53 && a > -((int64_t)1 << 53) ? (int64_t)((double)a / (double)b) : a / b; }

// RockHard of one column at many heights, for cells of 10 m and more: what does not depend on the height is worked out once.
// kMixed: within reach of a contact between two rocks.
struct QuickRock {
    enum : int32_t { kBeds, kMixed, kSame, kAsk };
    int32_t kind = kAsk, bed = 0, broken = 0, seq = 0; // broken: Broken's permille; kSame: seq is the hardness

    QuickRock() = default;
    explicit QuickRock(const Column& c) {
        const int32_t reach = GRANITE_LEAN * 10; // the most the height moves the granite field (GraniteAt)
        const int32_t d = std::abs(c.fault);
        broken = c.faultw <= 0 || d >= 225 ? 0 : std::min(c.faultw, 1000) * std::min(150, 225 - d) / 150;
        bed = c.bed;
        const bool noBasalt = c.basalt <= BASALT_AT - CONTACT, noGranite = c.granite + reach <= MARBLE_AT - CONTACT;
        const int32_t same = c.basalt >= BASALT_AT + CONTACT ? kRockHard[kBasalt] : noBasalt && c.granite - reach >= GRANITE_AT + CONTACT ? kRockHard[kGranite] : noBasalt && noGranite && c.karst >= KARST_AT + CONTACT ? kRockHard[kLimestone] : 0;
        if (same) { kind = kSame; seq = Broken(c, same); return; }
        if (std::abs((int64_t)c.bed) > 100000000) return;
        kind = noBasalt && noGranite && c.karst <= KARST_AT - CONTACT ? kBeds : kMixed; seq = Sequences::Step(c.seq);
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
        if (kind == kMixed) { // as RockHard goes on
            const int32_t g = GraniteAt(c, h);
            hard = Contact(g, GRANITE_AT, Contact(g, MARBLE_AT, Contact(c.karst, KARST_AT, hard, kRockHard[kLimestone]), kRockHard[kMarble]), kRockHard[kGranite]);
            hard = Contact(c.basalt, BASALT_AT, hard, kRockHard[kBasalt]);
        }
        return broken ? std::max(120, hard - hard * broken / 1000 * 65 / 100) : hard;
    }
};

} // namespace stack

#endif // STACK_FINE_SWEEP_H
