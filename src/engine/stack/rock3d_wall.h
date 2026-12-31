#ifndef STACK_ROCK3D_WALL_H
#define STACK_ROCK3D_WALL_H

// (#2516, plan A3, docs/notes/terrain-a3-rock.md sections 8 and 9) OFFLINE PROTOTYPE: what the wall step's trial is read by, beside
// rock3d_look.h: upright faces by the strict measure, the number for even stripes, the seam at the rim, the bed and the water line, and
// how much steep ground there is. Read along straight ways out from the river, one a metre, from the ground plus the bricks; the same
// measures as rock3d_wall.py takes on its sections. Between the columns the surface is read in straight lines, which smooths steps a little.
#include "rock3d_look.h"

namespace stack::rock3d {

struct Even { double uneven = 0, apart = 0, back = 0, read = 0; const char* says = ""; };
// Per stretch how far the surface came down, m, every half metre out. Against its own mean over 4 m: the root of the mean square; the
// spacing of 1.5 to 5 m at which most of it comes back, and that share. The page's limits: over 0.15 m and over 0.20 = missed.
inline Even Stripes(const std::vector<std::vector<double>>& parts) {
    std::vector<std::vector<double>> rest; Even e; double power = 0; size_t n = 0;
    for (const auto& d : parts) if (d.size() >= 16) {
        std::vector<double> r; for (size_t i = 4; i + 4 < d.size(); ++i) { double m = 0; for (size_t k = i - 4; k <= i + 4; ++k) m += d[k]; r.push_back(d[i] - m / 9); }
        for (double v : r) power += v * v;
        n += r.size(); e.read += d.size() / 2.0; rest.push_back(std::move(r));
    }
    if (n) {
        power /= n; e.uneven = std::sqrt(power); e.back = -1;
        for (size_t k = 3; k <= 10; ++k) {
            double sum = 0; size_t m = 0; for (const auto& r : rest) for (size_t i = 0; i + k < r.size(); ++i) { sum += r[i] * r[i + k]; ++m; }
            if (const double b = sum / std::max<size_t>(1, m) / std::max(power, 1e-9); b > e.back) { e.back = b; e.apart = k / 2.0; }
        }
    }
    e.says = e.read < 20 ? "too little to say" : e.uneven > 0.15 && e.back > 0.20 ? "MISSED" : e.uneven >= 0.10 && e.uneven <= 0.15 && e.back > 0.40 ? "near, look at the picture" : "met";
    return e;
}

// Steep ground beside places from..to of the middle line, m2 in plan: what the wall step works on, what it leaves out because it begins
// more than 40 m from the line; no wear in it.
struct Steep { double kept = 0, left = 0, nearest = 1e9, furthest = 0, end = 0; };
inline Steep SteepGround(const Ground& gr, const River& rv, const Set& s, int from, int to) {
    int64_t x0 = INT64_MAX, y0 = x0, x1 = INT64_MIN, y1 = x1; Steep o; from = std::max(0, from); to = std::min(to, (int)rv.line.size() - 1);
    for (int k = from; k <= to; ++k) { const Spot& p = rv.line[k].p; x0 = std::min(x0, p.x); x1 = std::max(x1, p.x); y0 = std::min(y0, p.y); y1 = std::max(y1, p.y); }
    auto h = [&](int64_t X, int64_t Y) -> int64_t { return gr.height(X, Y); };
    for (int64_t Y = y0 / CELL - 2 * OUTER; Y <= y1 / CELL + 2 * OUTER; ++Y) for (int64_t X = x0 / CELL - 2 * OUTER; X <= x1 / CELL + 2 * OUTER; ++X) {
        const Spot p{ X * CELL, Y * CELL }; int64_t best = (int64_t)OUTER * OUTER * 1000000 + 1; int k = -1;
        for (int q = 0; q < (int)rv.line.size(); ++q) { const Spot& l = rv.line[q].p; const int64_t d = (l.x - p.x) * (l.x - p.x) + (l.y - p.y) * (l.y - p.y); if (d < best) { best = d; k = q; } }
        if (k < from || k > to) continue;
        const Spot& q = rv.line[k].p; const Bank b = SteepBank(h, q, p.x - q.x, p.y - q.y, s.bank, OUTER * 1000); const int c = (int)(((int64_t)Isqrt((uint64_t)best) + CELL / 2) / CELL);
        if (b.first < 0 || c < b.first || c > b.end) continue;
        if (b.first <= 2 * REACH) { o.kept += 0.25; o.end = std::max(o.end, b.end / 2.0); }
        else { o.left += 0.25; o.nearest = std::min(o.nearest, b.first / 2.0); o.furthest = std::max(o.furthest, b.first / 2.0); }
    }
    return o;
}

class WallLook {
public:
    const Look &was, &now; // before any wear, and after
    WallLook(const Look& before, const Look& after) : was(before), now(after) {}
    struct Way { const Place* t; double x, y, wx, wy; Bank bank; }; // straight out from one place, to one bank
    Way way(int k, int side) const {
        const Place& t = now.rv.line[k]; const int64_t dx = side ? t.uy : -t.uy, dy = side ? -t.ux : t.ux; const double d = std::hypot((double)dx, (double)dy);
        return { &t, t.p.x / 500.0, t.p.y / 500.0, dx / d, dy / d, SteepBank([&](int64_t X, int64_t Y) -> int64_t { return now.gr.height(X, Y); }, t.p, dx, dy, now.s.bank) };
    }
    static double surface(const Look& l, int64_t X, int64_t Y) { // the highest rock of a column as the stored samples have it, m; so rounding is the same before and after
        const size_t c = l.col(X, Y); int64_t z = FloorDiv(l.high[c], CELL) + 2;
        if (l.has[(size_t)(c / l.nx / 8) * (l.nx / 8) + c % l.nx / 8]) z = std::max(z, l.zh);
        while (z > l.zl && !l.rock(X, Y, z)) --z;
        const int a = l.dist(X, Y, z), b = l.dist(X, Y, z + 1);
        return (z + (double)a / (a - b)) * 0.5;
    }
    template <class F> static double mix(const Way& w, double c, const F& f) { // at c half metres out, between the four columns round it
        const double x = w.x + w.wx * c, y = w.y + w.wy * c; const int64_t i = (int64_t)std::floor(x), j = (int64_t)std::floor(y); const double u = x - i, v = y - j;
        return (f(i, j) * (1 - u) + f(i + 1, j) * u) * (1 - v) + (f(i, j + 1) * (1 - u) + f(i + 1, j + 1) * u) * v;
    }
    static double top(const Look& l, const Way& w, double c) { return mix(w, c, [&](int64_t X, int64_t Y) { return surface(l, X, Y); }); }
    static double ground(const Look& l, const Way& w, double c) { return mix(w, c, [&](int64_t X, int64_t Y) { return l.high[l.col(X, Y)] / 1000.0; }); }
    static int64_t atX(const Way& w, double c) { return std::lround(w.x + w.wx * c); }
    static int64_t atY(const Way& w, double c) { return std::lround(w.y + w.wy * c); }

    // The first rock on the way out at level Z, half metres from the middle line; -1: none up to `limit`
    static double first(const Look& l, const Way& w, int64_t Z, int limit) {
        double a = 0;
        for (int c = 0; c <= limit; ++c) { const double b = mix(w, c, [&](int64_t X, int64_t Y) { return (double)l.dist(X, Y, Z); }); if (b > 0) return c ? c - b / (b - a) : 0; a = b; }
        return -1;
    }
    // The tallest upright face, strict: every metre of its height moves less than 1 / tan 60, back or forward. In hard rock (500 or more) or in any.
    struct Face { double high = 0, over = 0; };
    static Face upright(const Look& l, const Way& w, bool hard) {
        const int limit = w.bank.first >= 0 ? w.bank.end + 20 : 2 * REACH; // no steep ground: the river's reach
        struct Out { double q; bool ok; }; std::vector<Out> o; const int64_t z0 = FloorDiv(w.t->level, CELL) + 1; Face best;
        for (int64_t Z = z0; Z < z0 + 240; ++Z) {
            const double q = first(l, w, Z, limit); if (q < 0) break;
            bool block = false; const uint8_t k = l.code(atX(w, std::ceil(q)), atY(w, std::ceil(q)), Z, &block); o.push_back({ q, !block && (!hard || kHard[k] >= 500) });
        }
        for (size_t i = 0; i < o.size(); ++i) for (size_t k = i; k < o.size() && o[k].ok; ++k) {
            bool still = true; for (size_t q = std::max(i, k < 2 ? 0 : k - 2); q < k; ++q) still = still && std::abs(o[k].q - o[q].q) <= 1.1547;
            if (!still) break;
            const double h = (k - i + 1) / 2.0; if (k > i && o[k].q - o[i].q <= (k - i) / 1.732 && h > best.high) best = { h, ((z0 + (int64_t)k) * CELL + CELL / 2 - w.t->level) / 1000.0 };
        }
        return best;
    }

    // Steep ground over flood level, 5 m short of its upper end, with soft rock at the surface (or any)
    Even stripes(int side, bool soft) const {
        std::vector<std::vector<double>> parts;
        for (int k = now.rv.first; k <= now.rv.last; ++k) {
            const Way w = way(k, side); parts.emplace_back();
            for (int c = std::max(0, w.bank.first); w.bank.first >= 0 && c <= w.bank.end - now.s.fade / CELL; ++c) {
                const double h = ground(was, w, c); const int64_t X = atX(w, c), Y = atY(w, c);
                if (h * 1000 <= w.t->flood(now.s) || (soft && kHard[now.gr.code(now.gr.column(X, Y), FloorDiv((int64_t)(h * 1000), CELL) * CELL)] >= 500)) { parts.emplace_back(); continue; }
                parts.back().push_back(top(was, w, c) - top(now, w, c));
            }
        }
        return Stripes(parts);
    }

    // The most the surface moved past the steep ground's upper end (20 m on) and under the water, and how far the water's edge moved, m
    struct Edges { double seam = 0, bed = 0, shore = 0, shoreMean = 0; };
    Edges edges() const {
        Edges e; int n = 0;
        for (int k = now.rv.first; k <= now.rv.last; ++k) for (int side = 0; side < 2; ++side) {
            const Way w = way(k, side); const int end = w.bank.first >= 0 ? w.bank.end : 2 * REACH; double shore[2] = { -1, -1 }, last[2] = { 0, 0 }; const double level = w.t->level / 1000.0; bool wet = true;
            for (int c = 0; c <= end + 40; ++c) {
                const double a = top(was, w, c), b = top(now, w, c); const int32_t own = now.gr.level(atX(w, c) * CELL, atY(w, c) * CELL);
                wet = wet && ground(was, w, c) * 1000 <= std::max<double>(w.t->level, own == bakedfile::kNoLevel ? -1e9 : own);
                if (wet) e.bed = std::max(e.bed, std::abs(a - b));
                if (w.bank.first >= 0 && c > end) e.seam = std::max(e.seam, std::abs(a - b));
                for (int q = 0; q < 2; ++q) { const double v = (q ? b : a) - level; if (shore[q] < 0 && v > 0) shore[q] = c ? c - v / (v - last[q]) : 0; last[q] = v; }
            }
            if (shore[0] >= 0 && shore[1] >= 0) { const double d = std::abs(shore[1] - shore[0]) / 2; e.shore = std::max(e.shore, d); e.shoreMean += d; ++n; }
        }
        e.shoreMean /= std::max(1, n); return e;
    }

    void tell(const char* name) const {
        for (int side = 0; side < 2; ++side) {
            for (int hard = 1; hard >= 0; --hard) {
                int metres[2] = { 0, 0 }, at = 0; Face most;
                for (int k = now.rv.first; k <= now.rv.last; ++k) { const Way w = way(k, side); metres[0] += upright(was, w, hard).high >= 2; const Face f = upright(now, w, hard); metres[1] += f.high >= 2; if (f.high > most.high) { most = f; at = k - now.rv.first; } }
                printf("R3 %s upright faces, strict, %s rock, %s bank: 2 m or more on %d m before, %d m after; tallest %.1f m, its top %.1f m over the water, metre %d\n", name, hard ? "hard" : "any", side ? "right" : "left", metres[0], metres[1], most.high, most.over, at);
            }
            for (int soft = 1; soft >= 0; --soft) { const Even e = stripes(side, soft); printf("R3 %s even stripes, %s, %s bank: uneven %.3f m, %.2f of it comes back every %.1f m, %.0f m of profile read: %s\n", name, soft ? "soft rock" : "any rock", side ? "right" : "left", e.uneven, e.back, e.apart, e.read, soft ? e.says : "no limit"); }
        }
        const Edges e = edges(); printf("R3 %s seam past the steep ground %.2f m (line 0.5); under the water the surface moved %.2f m at most (rounding: 0.10); the water's edge moved %.2f m at most, %.2f m in the mean\n", name, e.seam, e.bed, e.shore, e.shoreMean);
    }
};

} // namespace stack::rock3d

#endif // STACK_ROCK3D_WALL_H
