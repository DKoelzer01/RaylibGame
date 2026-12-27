// Measuring only, never to merge (#2516, probe/reach-silt): why the bed of a joined reach rises. Prints; decides nothing.
#ifndef STACK_SILT_PROBE_H
#define STACK_SILT_PROBE_H
#include <cmath>
#include <cstdio>
#include <vector>
#include "fine_erosion.h"

namespace stack {
struct SiltProbe {
    using P = MovingRiver::Point; using Line = std::vector<P>;
    FineErosion& m; unsigned long long seed; Line was; double L0 = 0, valley = 0, valleyHalf = 0; int seen = 0;
    static double D(const P& a, const P& b) { return std::hypot((double)(a.x - b.x), (double)(a.y - b.y)) / 1024; }
    static std::vector<double> At(const Line& l) { std::vector<double> v(l.size(), 0); for (size_t k = 1; k < l.size(); ++k) v[k] = v[k - 1] + D(l[k], l[k - 1]); return v; }
    // the length of the line meaned over `far` m of way each way (less near the ends): the valley's way
    static double Valley(const Line& l, double far) {
        const std::vector<double> at = At(l); const size_t n = l.size(); double len = 0, px = 0, py = 0;
        for (size_t k = 0; k < n; ++k) {
            const double r = std::min({ far, at[k], at[n - 1] - at[k] }); double sx = 0, sy = 0, w = 0;
            for (size_t q = k; q < n && at[q] - at[k] <= r; ++q) { sx += l[q].x / 1024.0; sy += l[q].y / 1024.0; ++w; }
            for (size_t q = k; q-- > 0 && at[k] - at[q] <= r;) { sx += l[q].x / 1024.0; sy += l[q].y / 1024.0; ++w; }
            sx /= w; sy /= w; if (k) len += std::hypot(sx - px, sy - py); px = sx; py = sy;
        }
        return len;
    }
    static double Level(const Line& l, const std::vector<double>& at, double way) {
        size_t k = std::lower_bound(at.begin(), at.end(), way) - at.begin(); if (!k) return l[0].z / 1000.0; if (k >= l.size()) return l.back().z / 1000.0;
        return (l[k - 1].z + (l[k].z - l[k - 1].z) * (way - at[k - 1]) / std::max(1e-9, at[k] - at[k - 1])) / 1000.0;
    }
    SiltProbe(FineErosion& e, unsigned long long s) : m(e), seed(s), was(e.river.line) {
        L0 = At(was).back(); valley = Valley(was, 1000); valleyHalf = Valley(was, 500);
        m.river.probe = [this] { each(); const int n = m.river.s.steps, t = m.river.step + 1; if (t == 1 || t % (n / 10) == 0) step(t); if (seed == 3 && t % (n / 10) == 0) spots(t); };
    }
    // Rise at each 100 m of the first line, against: A, the first profile read at the share of the way the place has now;
    // B, the first local fall over the way added below it (what keeping every fall would ask for).
    void step(int t, bool table = false) {
        const Line& l = m.river.line; const std::vector<double> a0 = At(was), a1 = At(l); const double L1 = a1.back();
        const int n = std::max(2, (int)(L0 / 100)); std::vector<double> dz(n + 1), A(n + 1), B(n + 1), w0(n + 1), w1(n + 1); size_t k = 0, from = 0;
        for (int i = 0; i <= n; ++i) {
            w0[i] = L0 * i / n; while (k + 1 < was.size() && a0[k] < w0[i]) ++k;
            double best = 1e18; size_t to = from; for (size_t q = from; q < l.size(); ++q) { const double d = D(l[q], was[k]); if (d < best) { best = d; to = q; } } // never back up the line
            from = to; w1[i] = i == n ? L1 : a1[to]; dz[i] = (i == n ? l.back().z : l[to].z) / 1000.0 - Level(was, a0, w0[i]); A[i] = Level(was, a0, w1[i] / L1 * L0) - Level(was, a0, w0[i]);
        }
        B[n] = 0; for (int i = n - 1; i >= 0; --i) B[i] = B[i + 1] + (Level(was, a0, w0[i]) - Level(was, a0, w0[i + 1])) * ((w1[i + 1] - w1[i]) / (w0[i + 1] - w0[i]) - 1);
        auto corr = [&](const std::vector<double>& v) { double a = 0, b = 0, ab = 0, aa = 0, bb = 0, N = n + 1; for (int i = 0; i <= n; ++i) { a += dz[i]; b += v[i]; ab += dz[i] * v[i]; aa += dz[i] * dz[i]; bb += v[i] * v[i]; } return (ab - a * b / N) / std::sqrt(std::max(1e-12, (aa - a * a / N) * (bb - b * b / N))); };
        auto mean = [&](const std::vector<double>& v) { double s = 0; for (double x : v) s += x; return s / v.size(); };
        double off = 0, off2 = 0; int top = 0; for (int i = 0; i <= n; ++i) { off += std::abs(dz[i] - A[i]); off2 += std::abs(dz[i] - B[i]); if (dz[i] > dz[top]) top = i; }
        const double drop = (was[0].z - was.back().z) / 1000.0; const int wide = (int)m.river.width; int close = 0;
        for (size_t i = 0; i < l.size(); ++i) for (size_t j = i + 1; j < l.size(); ++j) if (a1[j] - a1[i] > 8 * wide && D(l[i], l[j]) < 2 * wide) { ++close; break; }
        if (t == 1) printf("SILT %llu steps: step | line km | over valley | cuts | fall m/km | extra way x first fall m | rise mean, most (at km) | A mean, r, off | B mean, r, off | points with a neck under 2 widths %%\n", seed);
        printf("SILT %llu step %d | %.2f | %.2f | %zu | %.2f | %.1f | %.2f %.2f (%.1f) | %.2f %.2f %.2f | %.2f %.2f %.2f | %.0f\n", seed, t, L1 / 1000, L1 / valley, m.river.loops.size(), (l[0].z - l.back().z) / L1, (L1 - L0) * drop / L0, mean(dz), dz[top], w0[top] / 1000, mean(A), corr(A), off / (n + 1), mean(B), corr(B), off2 / (n + 1), 100.0 * close / l.size());
        if (!table) return;
        printf("SILT %llu table: way then km | way now km | way now/then of this km | share then | now | level then | rise | A | B\n", seed);
        for (int i = 0; i <= n; i += 10) { const int q = std::min(n, i + 10); printf("SILT %llu km %.1f | %.1f | %.2f | %.3f | %.3f | %.1f | %+.1f | %+.1f | %+.1f\n", seed, w0[i] / 1000, w1[i] / 1000, q > i ? (w1[q] - w1[i]) / (w0[q] - w0[i]) : 0.0, w0[i] / L0, w1[i] / L1, Level(was, a0, w0[i]), dz[i], A[i], B[i]); }
    }
    struct Spot { int x, y; }; static constexpr Spot kSpots[8] = { { 3020, 8420 }, { 6020, 9380 }, { 5740, 9520 }, { 5480, 9430 }, { 6700, 10620 }, { 8240, 13150 }, { 8070, 13000 }, { 9640, 13940 } };
    void spots(int t) {
        const MovingRiver& r = m.river; if (r.tUp.empty()) return;
        for (const Spot& s : kSpots) { const int64_t x = s.x / 10 - r.i0, y = s.y / 10 - r.j0; if (x < 0 || y < 0 || x >= r.W || y >= r.D) continue; const size_t c = y * r.W + x;
            printf("SPOT step %d, %d %d: ground %.2f, rise %.2f silt %.2f bed %.2f; river %.0f m off at %.2f, under it %d\n", t, s.x, s.y, r.h[c] / 1000.0, r.tUp[c] / 1000.0, r.tSilt[c] / 1000.0, r.tBed[c] / 1000.0, r.nearD[c] == INT32_MAX ? -1.0 : r.nearD[c] / 10.0, r.nearZ[c] / 1000.0, (int)r.was[c]); }
    }
    int rising = 0, disorder = 0; double steepAll = 0;
    void each() { const Line& l = m.river.line; for (size_t k = 0; k + 1 < l.size(); ++k) rising += l[k + 1].z > l[k].z; const auto v = m.river.atPlaces(); for (size_t j = 1; j < v.size(); ++j) disorder += v[j] <= v[j - 1]; }
    void falls(const char* name, const Line& l) { // pieces of 12 widths: their fall over the least fall
        const std::vector<double> at = At(l); const double least = m.river.least / 1024.0, far = 12.0 * m.river.width; std::vector<double> q; int tight = 0, rise = 0, atOf = 0; double most = 0, mostAt = 0;
        for (size_t k = 0; k + 1 < l.size(); ++k) rise += l[k + 1].z > l[k].z;
        for (size_t a = 0; a + 1 < l.size();) { size_t b = a; while (b + 1 < l.size() && at[b] - at[a] < far) ++b; const double f = (l[a].z - l[b].z) / (at[b] - at[a]) / least; if (q.empty() || f < *std::min_element(q.begin(), q.end())) atOf = (int)at[a]; q.push_back(f); tight += f < 1.05; a = b; }
        for (size_t a = 0; a + 1 < l.size(); ++a) { size_t b = a; while (b + 1 < l.size() && at[b] - at[a] < 100) ++b; if ((l[a].z - l[b].z) / 1000.0 > most) { most = (l[a].z - l[b].z) / 1000.0; mostAt = at[a]; } }
        std::sort(q.begin(), q.end());
        printf("FALL %llu %s: least fall %.2f m/km, %zu pieces of 12 widths; fall / least: lowest %.2f (at %.1f km), tenth %.2f, middle %.2f; at the least (under 1.05) %d; levels rising downstream %d; steepest 100 m %.2f m at %.1f km; ends %.3f %.3f\n", seed, name, least, q.size(), q[0], atOf / 1000.0, q[q.size() / 10], q[q.size() / 2], tight, rise, most, mostAt / 1000, l[0].z / 1000.0, l.back().z / 1000.0);
    }
    // What a place's rise is made of: where it is read, the least fall, the rock and flow, and the rest (levels still on their way, cut-offs).
    void why() {
        MovingRiver& r = m.river; const Line& l = r.line; const int n = (int)l.size(); const auto held = r.atPlaces(); if (held.empty() || r.way.size() != was.size()) { printf("WHY %llu: none\n", seed); return; }
        std::vector<double> a1 = At(l), at(n), P(n), drop(n, 0), f(n, 0), lo(n, 0); int from = 0; double base = 0;
        auto span = [&](int to, double share) { for (int k = from; k <= to; ++k) at[k] = base + (a1[k] - a1[from]) * (share - base) / std::max(1e-9, a1[to] - a1[from]); from = to; base = share; };
        for (size_t j = 0; j < held.size(); ++j) span(held[j], (double)r.places[j].share); span(n - 1, 65536);
        auto read = [&](double s, auto&& v) { size_t q = std::upper_bound(r.way.begin(), r.way.end(), (int64_t)s) - r.way.begin(); q = std::clamp<size_t>(q, 1, was.size() - 1); return v(q - 1) + (v(q) - v(q - 1)) * std::clamp((s - r.way[q - 1]) / std::max<double>(1, (double)(r.way[q] - r.way[q - 1])), 0.0, 1.0); };
        for (int k = 0; k < n; ++k) P[k] = read(at[k], [&](size_t q) { return was[q].z / 1000.0; });
        for (int k = 0; k + 1 < n; ++k) { f[k] = (double)std::max<int64_t>(1, r.power(k)); lo[k] = r.fall(k) / 1000.0; }
        auto W = [&](size_t q) { return (double)r.work[q]; };
        auto levels = [&](bool rock) { std::vector<double> o(n, 0), z(n, 0); double all = 0, low = 0;
            for (int k = 0; k + 1 < n; ++k) { const double d = rock ? (read(at[k + 1], W) - read(at[k], W)) / (double)r.seg(k) * 65536 / f[k] / 1024 / 1000 : P[k] - P[k + 1]; o[k] = std::max(0.0, d - lo[k]); all += o[k]; low += lo[k]; }
            z[n - 1] = l[n - 1].z / 1000.0; const double part = ((l[0].z - l[n - 1].z) / 1000.0 - low) / all; for (int k = n - 2; k >= 0; --k) z[k] = z[k + 1] + lo[k] + o[k] * part;
            printf("WHY %llu %s: over the least falls %.2f, least falls %.2f of %.2f m, share %.3f\n", seed, rock ? "rock and flow" : "bare", all, low, (l[0].z - l[n - 1].z) / 1000.0, part); return z; };
        const auto bare = levels(false), full = levels(true); const auto a0 = At(was); double next = 0; size_t to0 = 0; double S[2][5] = {}; int N[2] = {};
        printf("WHY %llu: km of the first way | rise = place read + least fall + rock, flow + rest | rock now then | sides\n", seed);
        for (size_t k = 0; k < was.size(); ++k) { if (a0[k] < next) continue; const bool show = (int)(next / 100) % 10 == 0; next += 100; double best = 1e18; size_t to = to0; for (size_t q = to0; q < l.size(); ++q) { const double d = D(l[q], was[k]); if (d < best) { best = d; to = q; } } to0 = to;
            const double v[5] = { (l[to].z - was[k].z) / 1000.0, P[to] - was[k].z / 1000.0, bare[to] - P[to], full[to] - bare[to], l[to].z / 1000.0 - full[to] }; const int b = v[0] > 2; ++N[b]; for (int e = 0; e < 5; ++e) S[b][e] += v[e];
            if (show) printf("WHY %llu km %.1f | %+.2f = %+.2f %+.2f %+.2f %+.2f | rock %d %d\n", seed, a0[k] / 1000, v[0], v[1], v[2], v[3], v[4], (int)RockHard(r.column(std::max<int64_t>(0, r.cellAt(l[to].x, l[to].y))), l[to].z, 25), (int)RockHard(r.column(std::max<int64_t>(0, r.cellAt(was[k].x, was[k].y))), was[k].z, 25)); }
        for (int b = 0; b < 2; ++b) if (N[b]) printf("WHY %llu %d places %s 2 m, mean: %+.2f = place %+.2f, least fall %+.2f, rock and flow %+.2f, rest %+.2f\n", seed, N[b], b ? "over" : "under", S[b][0] / N[b], S[b][1] / N[b], S[b][2] / N[b], S[b][3] / N[b], S[b][4] / N[b]);
    }
    void done() {
        why(); falls("start", was); falls("end", m.river.line); printf("FALL %llu over all steps: levels rising downstream %d, places out of order %d; places %zu\n", seed, rising, disorder, m.river.places.size());
        { const Line& l = m.river.line; std::vector<double> dz; size_t from = 0; const auto a0 = At(was); double next = 0; for (size_t k = 0; k < was.size(); ++k) { if (a0[k] < next) continue; next += 100; double best = 1e18; size_t to = from; for (size_t q = from; q < l.size(); ++q) { const double d = D(l[q], was[k]); if (d < best) { best = d; to = q; } } from = to; dz.push_back((l[to].z - was[k].z) / 1000.0); }
          std::sort(dz.begin(), dz.end()); int over = 0; for (double v : dz) over += v > 2; printf("RISE %llu: median %.2f, lowest %.2f, most %.2f m; %d of %zu places over 2 m\n", seed, dz[dz.size() / 2], dz[0], dz.back(), over, dz.size()); }
        m.river.probe = nullptr; const MovingRiver& r = m.river; const std::vector<double> a0 = At(was); const double L1 = At(r.line).back(), chord = D(was[0], was.back()), v1 = Valley(r.line, 1000), wide = (double)r.width;
        step(r.s.steps + 1, true);
        double high = 0, rock = 0; int hn = 0, rn = 0; // the sides 150 m out over the water at the start; the rock at the first line
        for (size_t k = 5; k + 5 < was.size(); k += 5) for (int side = -1; side <= 1; side += 2) {
            const double tx = was[k + 3].x - was[k - 3].x, ty = was[k + 3].y - was[k - 3].y, tl = std::max(1.0, std::hypot(tx, ty)); const int64_t x = (int64_t)std::floor((was[k].x / 1024.0 + side * ty / tl * 150) / 10 + 0.5) - m.i0, y = (int64_t)std::floor((was[k].y / 1024.0 - side * tx / tl * 150) / 10 + 0.5) - m.j0;
            if (x >= 0 && y >= 0 && x < m.W && y < m.D) { high += std::max(0, m.first[y * m.W + x] - was[k].z) / 1000.0; ++hn; }
            const int64_t c = r.cellAt(was[k].x, was[k].y); if (side > 0 && c >= 0 && r.mask[c]) { rock += RockHard(r.column(c), was[k].z, 25); ++rn; }
        }
        int64_t floor_ = 0; for (uint8_t v : r.was) floor_ += v;
        printf("SINU %llu | way %.1f -> %.1f km | straight %.1f | valley (1 km mean) %.1f, (0.5 km) %.1f, of the last line %.1f | way/valley %.2f -> %.2f, by 0.5 km %.2f -> %.2f, last line over its own %.2f | way/straight %.2f -> %.2f | width %.0f m, way %.0f widths | %zu cut-offs | fall %.2f -> %.2f m/km | sides 150 m out %.1f m | rock %.0f | ground once under it %.1f widths wide\n", seed, L0 / 1000, L1 / 1000, chord / 1000, valley / 1000, valleyHalf / 1000, v1 / 1000, L0 / valley, L1 / valley, L0 / valleyHalf, L1 / valleyHalf, L1 / v1, L0 / chord, L1 / chord, wide, L0 / wide, r.loops.size(), (was[0].z - was.back().z) / L0, (r.line[0].z - r.line.back().z) / L1, high / std::max(1, hn), rock / std::max(1, rn), floor_ * 100.0 / L0 / wide);
        for (const auto& l : r.loops) printf("CUT %llu step %d, %lld %lld: %lld m = %.0f widths, neck %.2f widths\n", seed, l.step, (long long)l.x, (long long)l.y, (long long)l.length, l.length / wide, l.neck / wide);
        hollows();
    }
    // Ground that lies under its lowest way out after the pass, the deepest first, and that way node by node.
    void hollows() {
        const MovingRiver& r = m.river; const int W = m.W, H = m.D; const size_t N = (size_t)W * H;
        std::vector<int32_t> z(N), fill(N), out(N, -1); std::vector<uint8_t> on(N, 0); RadixQueue q; std::vector<uint8_t> rivers(N, 0); // ways out: the run's own river, the sea, the window's edge; not the other drawn channels
        for (const auto& l : m.left) if (l.type == FineErosion::kOut) rivers[l.g] = 1;
        for (size_t c = 0; c < N; ++c) { const int x = (int)(c % W), y = (int)(c / W); const bool end = !x || !y || x == W - 1 || y == H - 1; z[c] = m.type[c] == FineErosion::kOut ? m.level[c] : m.h[c]; if (end || rivers[c] || m.h[c] <= 0) { fill[c] = z[c]; on[c] = 1; q.push(z[c], (int32_t)c); } }
        while (!q.empty()) { const int32_t c = q.pop(); for (int k = 0; k < 8; ++k) { const int u = c % W + FineErosion::kDx[k], v = c / W + FineErosion::kDy[k]; if (u < 0 || v < 0 || u >= W || v >= H) continue; const int32_t o = v * W + u; if (on[o]) continue; on[o] = 1; out[o] = c; fill[o] = std::max(fill[c], z[o]); q.push(fill[o], o); } }
        std::vector<int32_t> best; std::vector<uint8_t> done_(N, 0); int count = 0;
        for (size_t s = 0; s < N; ++s) { if (done_[s] || m.label[s] != m.mine_ || fill[s] - z[s] <= 2000 || m.lakes[s]) continue;
            std::vector<int32_t> pool(1, (int32_t)s); done_[s] = 1; int32_t low = (int32_t)s; for (size_t g = 0; g < pool.size(); ++g) { const int32_t c = pool[g]; if (z[c] < z[low]) low = c; for (int k = 0; k < 8; ++k) { const int u = c % W + FineErosion::kDx[k], v = c / W + FineErosion::kDy[k]; if (u < 0 || v < 0 || u >= W || v >= H) continue; const int32_t o = v * W + u; if (!done_[o] && fill[o] > z[o]) { done_[o] = 1; pool.push_back(o); } } }
            ++count; best.push_back(low); }
        std::sort(best.begin(), best.end(), [&](int32_t a, int32_t b) { const int32_t u = fill[a] - z[a], v = fill[b] - z[b]; return u != v ? u > v : a < b; });
        { // the drawn side channels in the unit: how many the pass works on, how many stand still, and the river's flood over them
            size_t works = 0, still = 0, under = 0; for (size_t c = 0; c < N; ++c) { if (m.label[c] != m.mine_ || rivers[c] || m.h[c] <= 0) continue; if (m.side[c]) ++works; else if (m.type[c] == FineErosion::kOut && !m.wet0[c] && !m.lakes[c]) { ++still; const int64_t x = m.i0 + (int64_t)(c % W) - r.i0, y = m.j0 + (int64_t)(c / W) - r.j0; if (x >= 0 && y >= 0 && x < r.W && y < r.D && r.nearD[y * r.W + x] != INT32_MAX && r.nearZ[y * r.W + x] > m.level[c] + 1000) ++under; } }
            printf("SIDES %llu: drawn side channel cells the pass works on %zu, held as outlets at their first level %zu, of those now over 1 m under the river in its flood reach %zu\n", seed, works, still, under); }
        { // where side channels come within 30 m of the river's edge: the river's level now against theirs, + = the river stands higher
            for (int e = 0; e < 2; ++e) { std::vector<double> d; for (size_t c = 0; c < N; ++c) { if (m.label[c] != m.mine_ || rivers[c] || m.h[c] <= 0 || m.wet0[c] || m.lakes[c] || !(e ? m.side[c] != 0 : m.type[c] == FineErosion::kOut && !m.side[c])) continue; const int64_t x = m.i0 + (int64_t)(c % W) - r.i0, y = m.j0 + (int64_t)(c / W) - r.j0; if (x < 0 || y < 0 || x >= r.W || y >= r.D) continue; const size_t o = y * r.W + x; if (r.nearD[o] == INT32_MAX || r.nearD[o] > r.nearHalf[o] + 300 || r.wet(o)) continue; d.push_back((r.nearZ[o] - (e ? m.h[c] : m.level[c])) / 1000.0); }
                std::sort(d.begin(), d.end()); if (d.empty()) { printf("JOINS %llu %s: none\n", seed, e ? "worked" : "held"); continue; } int hi = 0, lo = 0; for (double v : d) { hi += v > 1; lo += v < -1; }
                printf("JOINS %llu %s: %zu cells, river minus side: %.2f / middle %.2f / %.2f m; river over 1 m higher at %d, over 1 m lower at %d\n", seed, e ? "worked (ground)" : "held (level)", d.size(), d[0], d[d.size() / 2], d.back(), hi, lo); } }
        printf("HOLLOW %llu: %d over 2 m deep in the reach's unit\n", seed, count);
        auto acc = [&](const std::vector<int32_t>& v, int32_t c) { const int64_t x = m.i0 + c % W - r.i0, y = m.j0 + c / W - r.j0; return v.empty() || x < 0 || y < 0 || x >= r.W || y >= r.D ? 0.0 : v[y * r.W + x] / 1000.0; };
        for (size_t b = 0; b < best.size() && b < 8; ++b) { const int32_t low = best[b]; printf("HOLLOW %llu #%zu at %lld %lld: ground %.2f, start %.2f, way out at %.2f, %.1f m deep, side channel %d, type %d, part %d near %d\n", seed, b, (long long)(m.i0 + low % W) * 10, (long long)(m.j0 + low / W) * 10, z[low] / 1000.0, m.first[low] / 1000.0, fill[low] / 1000.0, (fill[low] - z[low]) / 1000.0, (int)m.side[low], (int)m.type[low], m.tPart[low] & 3, m.tPart[low] >> 2 & 3);
            if (seed != 3 || b > 2) continue; int n = 0; bool over = false;
            for (int32_t c = low; c >= 0 && n < 400; c = out[c], ++n) { if (z[c] == fill[low]) over = true; const double up = acc(r.tUp, c), si = acc(r.tSilt, c), be = acc(r.tBed, c);
                if (n < 12 ? n % 3 == 0 : (n % 6 == 0 || z[c] == fill[low])) printf("  WAY %d, %lld %lld %c%c%c part %d near %d%s: start %.2f now %.2f (%+.2f): rise %+.2f silt %+.2f bed %+.2f slides, cut %+.2f\n", n, (long long)(m.i0 + c % W) * 10, (long long)(m.j0 + c / W) * 10, m.label[c] == m.mine_ ? 'o' : 'N', m.side[c] ? 's' : '-', m.type[c] == FineErosion::kOut ? 'R' : acc2(r, c) ? 'w' : '-', m.tPart[c] & 3, m.tPart[c] >> 2 & 3, m.tPart[c] & 16 ? " on reach" : "", m.first[c] / 1000.0, m.h[c] / 1000.0, (m.h[c] - m.first[c]) / 1000.0, up, si, be, (m.h[c] - m.first[c]) / 1000.0 - up - si - be);
                if (over && z[c] < fill[low] - 1000) break; if (rivers[c]) break; }

        }
    }
    bool acc2(const MovingRiver& r, int32_t c) const { const int64_t x = m.i0 + c % m.W - r.i0, y = m.j0 + c / m.W - r.j0; return x >= 0 && y >= 0 && x < r.W && y < r.D && r.was[y * r.W + x]; }
};
} // namespace stack
#endif
