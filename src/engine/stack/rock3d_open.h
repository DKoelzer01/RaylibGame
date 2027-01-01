#ifndef STACK_ROCK3D_OPEN_H
#define STACK_ROCK3D_OPEN_H

// (#2516, plan A3, docs/notes/terrain-a3-river.md) OFFLINE PROTOTYPE: the river page's rule round the wear of rock3d_bricks.h: where a bank is
// open and how strongly (Open), one level that never rises downstream (OneLevel), the water drawn from it on the new ground (OneWater), the
// averaged paint (MeanLoss), and the shape the rule asks for on one way out, without cells (Asked), which the stripe line compares with.
#include "rock3d_wall.h"

namespace stack::rock3d {

// A hard cell directly on a soft one at the ground's surface, on the straight way from the river's middle to one bank, within 40 m:
// the hard cell among the `deep` uppermost rock cells of its column (two, if not said: the surface cell and the one under it; one
// would miss contacts that jump half a metre between columns). The height of the lowest such boundary at or over `level`, mm;
// INT64_MAX: none.
inline int64_t LowestContact(const Ground& gr, const Place& t, int side, int64_t level, int deep = 2) {
    const double dx = (side ? t.uy : -t.uy) / 1024.0, dy = (side ? -t.ux : t.ux) / 1024.0; int64_t least = INT64_MAX;
    for (int q = 0; q <= 160; ++q) { // every 0.25 m
        const int64_t X = std::lround((t.p.x / 1000.0 + dx * q * 0.25) * 2), Y = std::lround((t.p.y / 1000.0 + dy * q * 0.25) * 2), g = gr.height(X, Y), top = FloorDiv(g - 1, CELL);
        const auto col = gr.column(X, Y);
        for (int64_t Z = top; Z > top - deep; --Z) {
            const int64_t b = Z * CELL - CELL / 2;
            if (b >= level && b < least && kHard[gr.code(col, Z * CELL)] >= 500 && kHard[gr.code(col, (Z - 1) * CELL)] < 500) least = b;
        }
    }
    return least;
}

inline std::vector<int64_t> NeverRising(const River& rv) { // the highest level from each metre downstream, mm, over the whole line the run knows
    std::vector<int64_t> v(rv.line.size()); int64_t most = INT64_MIN;
    for (size_t k = v.size(); k--;) { if (rv.line[k].wet) most = std::max(most, rv.line[k].level); v[k] = most; }
    return v;
}

inline void OneLevel(River& rv) { const std::vector<int64_t> v = NeverRising(rv); for (size_t k = 0; k < v.size(); ++k) if (v[k] != INT64_MIN) rv.line[k].level = v[k]; }

// The strength of every place and bank: 0 where closed, else 1/10 more a metre from the nearest closed place up to 1. The line's ends count as closed.
inline void Open(const Ground& gr, River& rv, const Set& s) {
    const int n = (int)rv.line.size();
    for (int side = 0; side < 2; ++side) {
        std::vector<int> d((size_t)n);
        for (int k = 0; k < n; ++k) { const Place& t = rv.line[(size_t)k]; const int64_t c = t.wet ? LowestContact(gr, t, side, t.level) : INT64_MAX; d[(size_t)k] = c != INT64_MAX && c <= t.flood(s) + s.openOver ? s.openFade : 0; }
        for (int k = 0; k < n; ++k) d[(size_t)k] = std::min(d[(size_t)k], (k ? d[(size_t)k - 1] : 0) + 1);
        for (int k = n; k--;) { d[(size_t)k] = std::min(d[(size_t)k], (k + 1 < n ? d[(size_t)k + 1] : 0) + 1); rv.line[(size_t)k].open[(size_t)side] = d[(size_t)k] * 1024 / s.openFade; }
    }
}

// The dry wear's ramp, 0 on a place whose own way out is not steep, full s.steepFade m inside a steep stretch. It only ever lessens: a column
// still needs steep ground on its own way. The line's ends count as not steep.
inline void Ramp(const Ground& gr, River& rv, const Set& s) {
    const int n = (int)rv.line.size(); auto h = [&](int64_t X, int64_t Y) -> int64_t { return gr.height(X, Y); };
    for (int side = 0; side < 2; ++side) {
        std::vector<int> d((size_t)n);
        for (int k = 0; k < n; ++k) { const Place& t = rv.line[(size_t)k]; d[(size_t)k] = SteepBank(h, t.p, side ? t.uy : -t.uy, side ? -t.ux : t.ux, s.bank).first >= 0 ? s.steepFade : 0; }
        for (int k = 0; k < n; ++k) d[(size_t)k] = std::min(d[(size_t)k], (k ? d[(size_t)k - 1] : 0) + 1);
        for (int k = n; k--;) { d[(size_t)k] = std::min(d[(size_t)k], (k + 1 < n ? d[(size_t)k + 1] : 0) + 1); rv.line[(size_t)k].steep[(size_t)side] = d[(size_t)k] * 1024 / s.steepFade; }
    }
}

// The water of the one level: every column whose top lies under the level of its nearest place and that is joined to the middle line by such
// columns. Beyond 45 m from the line the file's water stays.
inline void OneWater(Look& l) {
    std::vector<int32_t> w(l.high.size(), bakedfile::kNoLevel); std::vector<uint8_t> low(w.size()); std::vector<size_t> q;
    for (size_t c = 0; c < w.size(); ++c) {
        const int64_t X = l.all.x0 + (int64_t)(c % l.nx), Y = l.all.y0 + (int64_t)(c / l.nx);
        if (l.near[c] < 0) w[c] = l.gr.level(X * CELL, Y * CELL);
        else low[c] = WallLook::surface(l, X, Y) * 1000 < l.rv.line[(size_t)l.near[c]].level;
    }
    auto wet = [&](size_t c) { if (!low[c]) return; low[c] = 0; w[c] = (int32_t)l.rv.line[(size_t)l.near[c]].level; q.push_back(c); };
    for (const Place& p : l.rv.line) { const int64_t X = FloorDiv(p.p.x, CELL), Y = FloorDiv(p.p.y, CELL); if (X >= l.all.x0 && Y >= l.all.y0 && X < l.all.x1 && Y < l.all.y1) wet(l.col(X, Y)); }
    while (!q.empty()) { const size_t c = q.back(), x = c % l.nx, y = c / l.nx; q.pop_back(); if (x) wet(c - 1); if (x + 1 < (size_t)l.nx) wet(c + 1); if (y) wet(c - l.nx); if (y + 1 < (size_t)l.ny) wet(c + l.nx); }
    l.wet = std::move(w);
}

inline std::vector<float> MeanLoss(const Look& was, const Look& now) { // how far the surface came down, or up, averaged over 2 m, m
    std::vector<float> d(now.high.size(), 0), out(d.size(), 0);
    for (size_t c = 0; c < d.size(); ++c) if (now.has[c / now.nx / 8 * (now.nx / 8) + c % now.nx / 8]) { const int64_t X = now.all.x0 + (int64_t)(c % now.nx), Y = now.all.y0 + (int64_t)(c / now.nx); d[c] = (float)(WallLook::surface(was, X, Y) - WallLook::surface(now, X, Y)); }
    for (int y = 2; y + 2 < now.ny; ++y) for (int x = 2; x + 2 < now.nx; ++x) {
        float sum = 0; for (int v = -2; v <= 2; ++v) for (int u = -2; u <= 2; ++u) sum += d[(size_t)(y + v) * now.nx + x + u] * (std::abs(u) == 2 ? 0.5f : 1) * (std::abs(v) == 2 ? 0.5f : 1);
        out[(size_t)y * now.nx + x] = std::abs(sum / 16);
    }
    return out;
}

// The top of the ground the rule asks for on one way out, every 0.1 m out, if it worked without cells: at every height the same attacks,
// weakness and shade eat straight inwards from the old face. Nothing falls in it. `old`: the top before the cut, every 0.1 m.
inline std::vector<double> Asked(const Look& l, int k, int side, const WallLook::Way& w, const std::vector<double>& old) {
    const Place& t = *w.t; const Set& s = l.s; const Ground& gr = l.gr; const int n = (int)old.size(); const double level = t.level / 1000.0;
    std::vector<double> out(old); for (double& v : out) v = std::min(v, level);
    const int64_t steepEnd = (int64_t)w.bank.end * CELL, steepFirst = (int64_t)w.bank.first * CELL; const double high = *std::max_element(old.begin(), old.end());
    for (double z = level + 0.05; z < high; z += 0.1) {
        int c = 0; while (c < n && old[(size_t)c] < z) ++c;
        if (c == n) continue;
        const int64_t v = (int64_t)(z * 1000); double x = c * 0.1, from = x; // m out
        auto eat = [&](double a) { // a round's attack, mm
            while (a > 0 && x < (n - 1) * 0.1) {
                const double m = x + 0.025; if (old[(size_t)(m * 10)] < z) return; // through to the open air behind
                const uint8_t r = gr.code(gr.column(WallLook::atX(w, m * 2), WallLook::atY(w, m * 2)), v);
                const double f = Weakness(kHard[r]) / 1024.0 * std::exp2(-(x - from) / 2); // the shade: half every 2 m
                if (a * f < 50) { x += a * f / 1000; return; }
                x += 0.05; a -= 50 / f;
            }
        };
        for (int r = 0; r < s.wall; ++r) { const int64_t q = (int64_t)(x * 1000); if (w.bank.first >= 0 && q >= steepFirst && q < steepEnd) eat((double)((int64_t)s.dry * std::min<int64_t>(s.fade, steepEnd - q) / s.fade * t.open[(size_t)side] / 1024 * t.steep[(size_t)side] / 1024)); }
        from = x;
        for (int r = 0; r < s.rounds; ++r) {
            if (x > REACH) break;
            const int64_t d = (int64_t)(x * 1000); eat((double)std::max<int64_t>(v <= t.flood(s) ? t.attack(s, side) : 0, l.rv.fallOver(s, l.rv.fallAt(s, k, d * d), v) * t.open[(size_t)side] / 1024));
        }
        for (int i = (int)std::ceil(x * 10 - 1e-6); i < n; ++i) if (old[(size_t)i] >= z) out[(size_t)i] = std::min(old[(size_t)i], std::max(out[(size_t)i], z + 0.05));
    }
    if (s.thin) for (size_t i = 0; i < out.size(); ++i) out[i] = old[i] - Thinned(s, (int64_t)((old[i] - out[i]) * 1000)) / 1000.0;
    return out;
}

} // namespace stack::rock3d

#endif // STACK_ROCK3D_OPEN_H
