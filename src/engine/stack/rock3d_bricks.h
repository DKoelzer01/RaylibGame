#ifndef STACK_ROCK3D_BRICKS_H
#define STACK_ROCK3D_BRICKS_H

// (#2516, plan A3, docs/notes/terrain-a3-rock.md) OFFLINE PROTOTYPE, read by nothing in the game or the export: stored 3D rock.
// A river wears the side faces it reaches (attack x weakness of the rock x shade), what no longer has rock on solid ground near
// enough falls, splits at beds and joints, slides and lies or is carried off. No shape is drawn anywhere.
// Cells of 0.5 m round the points (X, Y, Z) / 2 m; whole numbers only. Every tile works out itself plus a halo.
//
// Reading of the page where it leaves room: "whole cells into the rock" are steps through side faces at one height; blocks do not
// wear; a river site's attack goes 40 m from the middle line at most and starts 30 m above the site and ends 30 m below it; at the
// fall the river's own attack holds too and the larger of the two counts; a block is in the channel when it comes to rest under
// the flood's level; the thickness of a bed is what still stands of it over that place, so a roof's thin end carries less far.
//
// The wall step (page, section 8; Set::wall rounds of it, 0 = off, then nothing here differs from set 1): dry weathering of the steep
// ground beside the river, before the river's rounds. rock3d_wall.py is the same rule on one section. Read for 3D: "across the river" is
// straight away from the nearest place on the middle line; the steep ground is the first stretch on that way and begins within 40 m;
// scree is cell by cell and looks the eight ways blocks look. With it on, all rock that breaks is scree, in the river's rounds too
// (point 5), so there are no joint blocks; scree cells are held as BLOCK cells. Scree has no limit on its way, so tiles agree only
// while that way stays well under their halo: Counts::way says how far it went.
//
// The river page's rule (Set::river, off = nothing here differs): both attacks times the bank's strength, after the cap; no cell of a
// closed place or under its own column's water level is ever taken, and the stored samples keep the old rock there; the worn floor ends at
// the level or up to 1/16 m over it. Scree may still come to rest on a closed bank.
//
// The ribs' cure (Set::tops, section 18 of the river page, off = nothing here differs): a cell keeps its top, how high its rock stands in it, in
// steps of 4 mm in the 7 free bits of `lost`. `cell` says rock from over half full; the rock of a thinner rest is the ground's own. rock3d_ribs.py
// is the same rule on one section. Of the sides of a cell the one counts that takes most rock: attack x the strip's height.
#include <atomic>
#include <chrono>
#include <map>
#include <set>
#include <thread>
#include "rock3d_river.h"

namespace stack::rock3d {

constexpr uint8_t BLOCK = 0x80;        // a cell of a fallen block; the low bits are its rock

struct Brick3 { // version 3: one 4-bit distance per sample (1/16 m, > 0 rock, -8..7), and the rock of block samples
    int32_t x, y, z; // of 4 m
    std::array<int8_t, 512> dist;
    std::array<uint8_t, 512> rock; // 0: the column's own
    bool blocks() const { return std::any_of(rock.begin(), rock.end(), [](uint8_t v) { return v != 0; }); }
    bool operator==(const Brick3& o) const { return x == o.x && y == o.y && z == o.z && dist == o.dist && rock == o.rock; }
};
struct Counts { int64_t worn = 0, fell = 0, lying = 0, carried = 0, again = 0, pieces = 0, loose = 0, dry = 0, way = 0; }; // cells; `loose`: pieces in the air at the end; `dry`: worn by the wall step; `way`: scree's longest, mm
struct Built { std::vector<Brick3> bricks; Counts n; int64_t bytes = 0; std::array<double, 5> parts{}; }; // parts: seconds in columns and fill; the wear; support and scree; shade and tops; store (of one tile)
struct Rect { int64_t x0, y0, x1, y1; }; // cells, [x0, x1)

inline int8_t Quant(int64_t mm) { return (int8_t)(mm > 0 ? std::min<int64_t>(7, (mm * 2 + 124) / 125) : std::max<int64_t>(-8, -((-mm * 2) / 125))); }
inline int32_t Weakness(int32_t hard) { const int64_t v = 1100 - hard; return (int32_t)(v * v * v * 1024 / 857375000); }
inline int32_t Shade(int n) { constexpr int32_t f[4] = { 1024, 861, 724, 609 }; return f[n & 3] >> std::min(n >> 2, 12); }
inline int64_t Thinned(const Set& s, int64_t loss) { return !s.thin || loss >= 2 * s.thin ? loss : std::max<int64_t>(0, 2 * (loss - s.thin)); } // mm a top came down -> mm it does come down (Set::thin)
// The joint block a cell belongs to, along one axis: planes every `every` cells, each moved by -1, 0 or 1.
inline int64_t Joint(int64_t c, int axis, int every) {
    auto plane = [&](int64_t k) { return k * every + (int64_t)(Hash32(0xA3010ull + axis + ((uint64_t)k << 20)) % 3) - 1; };
    int64_t k = FloorDiv(c, every);
    if (c < plane(k)) --k; else if (c >= plane(k + 1)) ++k;
    return k;
}

// Set::hang: a sample the bed-edge rule itself turned into rock hangs on nothing if no chain of rock samples (by faces, 3 steps at most)
// leads from it to one that is rock without that rule too. at(sample): 0 air, 1 rock only by the rule, 2 rock without it as well. Nothing
// farther than 3 steps is read, so two tiles read it the same.
template <class F> bool Hangs(const std::array<int64_t, 3>& from, const F& at) {
    std::array<std::array<int64_t, 3>, 64> q{ { from } }; int done = 0, count = 1; // 63 samples lie within 3 steps
    for (int step = 0; step < 3; ++step) for (const int end = count; done < end; ++done) for (int d = 0; d < 6; ++d) {
        std::array<int64_t, 3> p = q[(size_t)done]; p[(size_t)(d / 2)] += d & 1 ? 1 : -1;
        if (std::find(q.begin(), q.begin() + count, p) != q.begin() + count) continue;
        const int v = at(p);
        if (v == 2) return false;
        if (v) q[(size_t)count++] = p;
    }
    return true;
}

class Tile3 {
public:
    Tile3(const Ground& ground, const River& river, const Set& set, const Rect& core, int halo) : gr(ground), rv(river), s(set), in(core) {
        at = { core.x0 - halo, core.y0 - halo, core.x1 + halo, core.y1 + halo };
        nx = (int)(at.x1 - at.x0); ny = (int)(at.y1 - at.y0); area = (size_t)nx * ny;
    }
    void run(int rounds, Built& out) {
        auto last = std::chrono::steady_clock::now();
        auto lap = [&](int k) { const auto now = std::chrono::steady_clock::now(); out.parts[(size_t)k] += std::chrono::duration<double>(now - last).count(); last = now; };
        if (!columns()) return;
        fill(); lap(0);
        if (s.wall) {
            dryStep = true; for (int r = 0; r < s.wall; ++r) { wear(); lap(1); lay(bits); calm(); lap(2); }
            dryStep = false; if (rounds) { if (s.tops) keepTops(); else steps([&](size_t c, int z) { const uint8_t k = cell[(size_t)z * area + c]; return k && !(k & BLOCK); }); } // the river's shade counts from the face the wall step leaves
            lap(3); for (int r = 0; r < rounds; ++r) { wear(); lap(1); calm(); lap(2); }
        } else for (int r = 0; r < rounds; ++r) { wear(); lap(1); fall(); lap(2); }
        store(out); lap(4);
    }

private:
    struct Column { int32_t attack = 0, fallAttack = 0, water = INT32_MAX, flood = INT32_MIN, stays = 0, dry = 0, clears = INT32_MIN, open = 0; bool cascade = false; }; // clears: what comes to rest up to here the river carries off (wall step)
    const Ground& gr; const River& rv; const Set& s; const Rect in; Rect at{};
    int nx = 0, ny = 0, nz = 0; size_t area = 0; int64_t z0 = 0; // z0: height of level 0, cells
    std::vector<int32_t> high; std::vector<Column> col;
    std::vector<int32_t> g0, g; // levels of solid rock from the bottom up: at the start, now
    std::vector<uint8_t> cell; std::vector<uint16_t> lost; std::vector<uint8_t> deep; // steps to the starting air, levels lo..hi
    std::vector<uint8_t> touched; std::vector<int32_t> list; // columns that changed
    int lo = 0, hi = 0; // levels the attack reaches
    Counts n;
    struct Loose { size_t c; uint8_t rock; bool operator<(const Loose& o) const { return c < o.c; } };
    bool dryStep = false; std::vector<Loose> bits; std::set<size_t> scree; // the wall step's: what a round took, what lies
    // Set::tops: levels of whole cells from the bottom up; columns whose tops or scree changed since calm() last looked; what is short of a whole cell of scree, 4 mm
    std::vector<int32_t> whole; std::vector<uint8_t> isFresh; std::vector<int32_t> fresh; std::vector<int16_t> wait; int64_t wornTops = 0;

    size_t id(int x, int y, int z) const { return (size_t)z * area + (size_t)y * nx + x; }
    int64_t mm(int z) const { return (z0 + z) * CELL; }
    void touch(size_t c) { if (!touched[c]) { touched[c] = 1; list.push_back((int32_t)c); } }

    int32_t attackAt(const Column& c, int z) const {
        const int64_t v = mm(z);
        int64_t a = v > c.water && v <= c.flood ? c.attack : 0;
        if (v > c.water) a = std::max(a, rv.fallOver(s, c.fallAttack, v) * c.open / 1024);
        return (int32_t)a;
    }

    bool may(size_t cell3) const { // with the river page's rule: rock of an open place, over its own water level
        if (!s.river) return true;
        const Column& c = col[cell3 % area]; return c.open && mm((int)(cell3 / area)) > c.water;
    }

    bool columns() {
        high.resize(area); col.assign(area, {});
        const int from = std::max(0, rv.first - s.runout), to = std::min((int)rv.line.size() - 1, rv.last + s.runout);
        const int64_t reach = (int64_t)REACH * REACH * 1000000, look = s.wall ? (int64_t)OUTER * OUTER * 1000000 : reach;
        for (int y = 0; y < ny; ++y) for (int x = 0; x < nx; ++x) high[(size_t)y * nx + x] = gr.height(at.x0 + x, at.y0 + y);
        int64_t least = INT64_MAX, most = INT64_MIN; bool any = false;
        for (int y = 0; y < ny; ++y) for (int x = 0; x < nx; ++x) {
            const size_t c = (size_t)y * nx + x; const int64_t X = at.x0 + x, Y = at.y0 + y; const Spot p{ X * CELL, Y * CELL };
            least = std::min<int64_t>(least, high[c]);
            int64_t best = look + 1; int k = -1;
            for (int q = 0; q < (int)rv.line.size(); ++q) { const Spot& l = rv.line[q].p; const int64_t d = (l.x - p.x) * (l.x - p.x) + (l.y - p.y) * (l.y - p.y); if (d < best) { best = d; k = q; } }
            Column& o = col[c];
            if (s.wall && k >= 0 && best <= reach) o.clears = (int32_t)rv.line[k].flood(s);
            if (k < from || k > to) continue;
            const Place& t = rv.line[k];
            const int32_t own = s.river ? bakedfile::kNoLevel : gr.level(p.x, p.y); // nothing goes from under the stored level; the river page's rule has one level
            const bool right = t.ux * (p.y - t.p.y) - t.uy * (p.x - t.p.x) < 0;
            o.water = (int32_t)std::max<int64_t>(t.level, own == bakedfile::kNoLevel ? INT32_MIN : own); o.open = t.open[right];
            if (s.wall && o.open && (o.dry = (int32_t)((int64_t)dryAt(t.p, p, best) * o.open / 1024 * t.steep[right] / 1024))) { any = true; most = std::max<int64_t>(most, high[c] + 2 * CELL); }
            if (best > reach) continue;
            o.attack = (int32_t)t.attack(s, right); o.flood = (int32_t)t.flood(s);
            o.stays = (int32_t)(t.depth * 3981 / 1000 * t.fall / 1000 / s.shields); o.cascade = t.fall >= s.cascade;
            if (rv.foot >= 0 && k >= rv.lip && k <= rv.foot + s.fallNone / 1000) {
                o.cascade = true; if (o.open) o.fallAttack = (int32_t)rv.fallAt(s, k, best);
            }
            any = any || o.attack || o.fallAttack; most = std::max(most, std::max<int64_t>(o.flood, o.fallAttack ? rv.footLevel + rv.drop / 2 : INT64_MIN));
        }
        if (!any) return false;
        z0 = FloorDiv(least, CELL) - 4; hi = (int)(FloorDiv(most, CELL) - z0) + 1; lo = hi;
        for (const Column& c : col) if (c.attack || c.fallAttack || c.dry) lo = std::min(lo, std::max(1, (int)(FloorDiv(c.water, CELL) - z0)));
        return true;
    }

    // The wall step's attack on the air side column p, whose nearest place on the middle line is q
    int32_t dryAt(const Spot& q, const Spot& p, int64_t square) const {
        auto h = [&](int64_t X, int64_t Y) -> int64_t { return X >= at.x0 && X < at.x1 && Y >= at.y0 && Y < at.y1 ? high[(size_t)((Y - at.y0) * nx + X - at.x0)] : gr.height(X, Y); };
        const Bank b = SteepBank(h, q, p.x - q.x, p.y - q.y, s.bank); const int c = (int)(((int64_t)Isqrt((uint64_t)square) + CELL / 2) / CELL);
        return b.first < 0 || c < b.first || c >= b.end ? 0 : (int32_t)((int64_t)s.dry * std::min(s.fade, (b.end - c) * CELL) / s.fade);
    }

    // Steps through side faces to the nearest cell that is not `solid`, at one height; back comes the highest ground so near to one, level.
    template <class S> int64_t steps(const S& solid) {
        deep.assign((size_t)(hi - lo + 1) * area, 0); int64_t top = 0; constexpr int FAR = 24;
        for (int z = lo; z <= hi; ++z) {
            uint8_t* d = &deep[(size_t)(z - lo) * area];
            for (size_t c = 0; c < area; ++c) d[c] = solid(c, z) ? FAR : 0;
            for (int y = 0; y < ny; ++y) for (int x = 0; x < nx; ++x) { uint8_t& v = d[(size_t)y * nx + x]; if (x) v = std::min<uint8_t>(v, (&v)[-1] + 1); if (y) v = std::min<uint8_t>(v, *(&v - nx) + 1); }
            for (int y = ny; y-- > 0;) for (int x = nx; x-- > 0;) { uint8_t& v = d[(size_t)y * nx + x]; if (x + 1 < nx) v = std::min<uint8_t>(v, (&v)[1] + 1); if (y + 1 < ny) v = std::min<uint8_t>(v, *(&v + nx) + 1); }
            for (size_t c = 0; c < area; ++c) if (d[c] < FAR) top = std::max<int64_t>(top, g0[c]);
        }
        return top;
    }

    void fill() {
        g0.resize(area);
        for (size_t c = 0; c < area; ++c) g0[c] = (int32_t)(FloorDiv(high[c] - 1, CELL) - z0) + 1; // solid while its point lies under the ground
        const int64_t top = steps([&](size_t c, int z) { return g0[c] > z; }); // to the starting air
        nz = (int)std::max<int64_t>(top, hi) + 3;
        cell.assign(area * nz, 0); lost.assign(area * nz, 0); touched.assign(area, 0);
        for (int y = 0; y < ny; ++y) for (int x = 0; x < nx; ++x) {
            const size_t c = (size_t)y * nx + x; const Ground::Col k = gr.column(at.x0 + x, at.y0 + y);
            for (int z = 0, m = std::min(nz, g0[c]); z < m; ++z) cell[(size_t)z * area + c] = gr.code(k, mm(z));
            g0[c] = std::min(g0[c], nz);
        }
        g = g0;
        if (!s.tops) return;
        whole.resize(area); isFresh.assign(area, 0); wait.assign(area, 0);
        for (size_t c = 0; c < area; ++c) {
            int z = g0[c]; while (z && begin(c, z - 1) < FULL) --z;
            whole[c] = z;
            for (int q = 0; q < nz; ++q) { const int v = begin(c, q); if (!v) break; lost[(size_t)q * area + c] = (uint16_t)(v << 9); }
        }
        keepTops();
    }

    // ---- Set::tops ----
    static constexpr int FULL = CELL / 4, LOST = 511; // a whole cell's top, 4 mm; the bits of `lost` that count the mm
    int begin(size_t c2, int z) const { const int64_t v = high[c2] - mm(z) + CELL / 2; return v <= 0 ? 0 : v >= CELL ? FULL : (int)((v + 1) / 4); } // the ground's own top; over half full exactly where the cell is rock
    int topOf(size_t c) const { return lost[c] >> 9; }
    void keepTops() { for (int z = lo; z <= hi; ++z) for (size_t c = 0; c < area; ++c) deep[(size_t)(z - lo) * area + c] = (uint8_t)topOf((size_t)z * area + c); } // the tops a step starts with, in the steps' own array
    void stir(size_t c2) { touch(c2); if (!isFresh[c2]) { isFresh[c2] = 1; fresh.push_back((int32_t)c2); } }
    uint8_t rockOf(size_t c) const { return cell[c] ? cell[c] : gr.code(gr.column(at.x0 + (int64_t)(c % area % nx), at.y0 + (int64_t)(c % area / nx)), mm((int)(c / area))); }
    int strip(size_t c) const { // how high the side against the lowest neighbour is
        const int x = (int)(c % area % nx), y = (int)(c % area / nx); int low = FULL;
        if (x) low = std::min(low, topOf(c - 1));
        if (x + 1 < nx) low = std::min(low, topOf(c + 1));
        if (y) low = std::min(low, topOf(c - nx));
        if (y + 1 < ny) low = std::min(low, topOf(c + nx));
        return std::max(0, topOf(c) - low);
    }
    int far(int z, int x, int y, int off) const { // steps at this height to the nearest column whose starting top lies no higher than `off`
        const uint8_t* d = &deep[(size_t)(z - lo) * area]; constexpr int FAR = 24;
        auto open = [&](int u, int v) { return u >= 0 && v >= 0 && u < nx && v < ny && d[(size_t)v * nx + u] <= off; };
        for (int k = 1; k < FAR; ++k) for (int i = 0; i < k; ++i) if (open(x + k - i, y + i) || open(x - i, y + k - i) || open(x - k + i, y - i) || open(x + i, y - k + i)) return k;
        return FAR;
    }
    struct Drop { size_t c; int top; };
    void lower(const std::vector<Drop>& to) { // sorted; what is left of a neighbour's strip that grows by it keeps its volume
        std::vector<std::pair<size_t, int>> was;
        auto in = [&](size_t c) { const auto it = std::lower_bound(to.begin(), to.end(), c, [](const Drop& a, size_t b) { return a.c < b; }); return it != to.end() && it->c == c; };
        for (const Drop& q : to) { const int x = (int)(q.c % area % nx), y = (int)(q.c % area / nx); auto note = [&](bool ok, size_t e) { if (ok && lost[e] & LOST && !in(e)) was.push_back({ e, strip(e) }); }; note(x > 0, q.c - 1); note(x + 1 < nx, q.c + 1); note(y > 0, q.c - nx); note(y + 1 < ny, q.c + nx); }
        for (const Drop& q : to) {
            lost[q.c] = (uint16_t)(q.top << 9); const size_t c2 = q.c % area;
            if (2 * q.top <= FULL && !(cell[q.c] & BLOCK)) cell[q.c] = 0;
            if (q.top < FULL) whole[c2] = std::min(whole[c2], (int32_t)(q.c / area));
            stir(c2);
        }
        std::sort(was.begin(), was.end()); was.erase(std::unique(was.begin(), was.end()), was.end());
        for (const auto& [e, old] : was) if (const int now = strip(e); old && old < now) lost[e] = (uint16_t)((lost[e] & ~LOST) | (lost[e] & LOST) * old / now);
    }
    void loose(std::vector<Drop>& took, std::vector<Loose>& b) { // rock off a cell, 4 mm: whole cells of scree; what is short of one waits in its column
        std::stable_sort(took.begin(), took.end(), [](const Drop& a, const Drop& c) { return a.c < c.c; });
        for (const Drop& q : took) { int16_t& w = wait[q.c % area]; w = (int16_t)(w + q.top); if (w >= FULL) { w = (int16_t)(w - FULL); b.push_back({ q.c, rockOf(q.c) }); } }
    }
    void wearTops() {
        struct Offer { size_t c; int32_t a; int16_t low; int8_t dir; int32_t worth; };
        static constexpr int dx[4] = { -1, 1, 0, 0 }, dy[4] = { 0, 0, -1, 1 };
        std::vector<Offer> now, next; std::vector<size_t> done; std::vector<Drop> to, took;
        auto offer = [&](std::vector<Offer>& l, size_t c, int32_t a, int low, int8_t dir) { if (const int t = topOf(c); t > low && !(cell[c] & BLOCK) && may(c)) l.push_back({ c, a, (int16_t)low, dir, a * (t - low) }); };
        sides([&](size_t c, int32_t a) { const int t = topOf(c); if (t < FULL) for (int d = 0; d < 4; ++d) offer(now, c - (ptrdiff_t)dy[d] * nx - dx[d], a, t, (int8_t)d); });
        while (!now.empty()) { // a pass: at most one strip of every cell, read from the state before it
            std::sort(now.begin(), now.end(), [](const Offer& a, const Offer& b) { return a.c != b.c ? a.c < b.c : a.worth != b.worth ? a.worth > b.worth : a.a != b.a ? a.a > b.a : a.dir < b.dir; });
            next.clear(); to.clear(); const size_t before = done.size(); std::vector<Offer> on;
            for (size_t k = 0; k < now.size(); ++k) {
                const Offer& o = now[k];
                if ((k && now[k - 1].c == o.c) || std::binary_search(done.begin(), done.begin() + (ptrdiff_t)before, o.c)) continue; // once a round, unless its strip was used up
                const size_t c2 = o.c % area; const int z = (int)(o.c / area), x = (int)(c2 % nx), y = (int)(c2 / nx), t = topOf(o.c), h = t - o.low, all = strip(o.c);
                const int64_t wf = (int64_t)Weakness(kHard[rockOf(o.c)]) * Shade(std::max(0, far(z, x, y, (t + o.low) / 2) - 1)), offered = o.a * wf >> 20;
                const int64_t gone = (int64_t)(lost[o.c] & LOST) * all, need = std::max<int64_t>(0, CELL - gone / h); // the volume lost counts, whichever side took it
                if (offered < need) { done.push_back(o.c); lost[o.c] = (uint16_t)(t << 9 | std::min<int64_t>(CELL - 1, (gone + offered * h) / all)); if (offered) touch(c2); continue; }
                to.push_back({ o.c, o.low }); took.push_back({ o.c, h }); wornTops += h;
                const int64_t left = o.a - ((need << 20) + wf - 1) / wf; const int x2 = x - dx[o.dir], y2 = y - dy[o.dir];
                if (left > 0 && x2 >= 0 && y2 >= 0 && x2 < nx && y2 < ny) on.push_back({ id(x2, y2, z), (int32_t)left, o.low, o.dir, 0 });
            }
            lower(to); for (const Offer& o : on) offer(next, o.c, o.a, o.low, o.dir);
            std::sort(done.begin(), done.end()); now.swap(next);
        }
        bits.clear(); if (dryStep) { loose(took, bits); n.dry += (int64_t)bits.size(); }
        n.worn = wornTops / FULL;
    }
    // What fell in a column since the last look: thin rests with neither whole rock nor scree under them. `f`: cells that fall anyway, sorted.
    void thinRests(const std::vector<size_t>& f, std::vector<Drop>& to) {
        std::sort(fresh.begin(), fresh.end());
        for (int32_t c2 : fresh) {
            isFresh[(size_t)c2] = 0; bool under = false; // the cell below has just gone
            for (int z = std::max(1, whole[(size_t)c2]); z < std::min(nz, g0[(size_t)c2] + 1); ++z) {
                const size_t c = (size_t)z * area + c2; const int t = topOf(c); const bool falls = std::binary_search(f.begin(), f.end(), c);
                const bool thin = t && 2 * t <= FULL && !(cell[c] & BLOCK) && !(cell[c - area] & BLOCK) && (under || topOf(c - area) < FULL);
                if (thin) to.push_back({ c, 0 });
                under = thin || (falls && !(cell[c] & BLOCK));
            }
        }
        fresh.clear();
    }

    // Every cell that may hold air beside rock and that the round works at, with its attack: over the water, over its own solid rock, and no
    // higher than the ground beside it ever stood.
    template <class F> void sides(const F& f) const {
        for (int y = 1; y + 1 < ny; ++y) for (int x = 1; x + 1 < nx; ++x) {
            const size_t c2 = (size_t)y * nx + x; const Column& k = col[c2];
            if (dryStep ? !k.dry : !k.attack && !k.fallAttack) continue;
            const int up = std::min(hi, std::max({ g0[c2 - 1], g0[c2 + 1], g0[c2 - nx], g0[c2 + nx] }) - (s.tops ? 0 : 1));
            for (int z = std::max({ lo, (int)(FloorDiv(k.water, CELL) - z0), s.tops ? whole[c2] : g[c2] }); z <= up; ++z) {
                const size_t c = (size_t)z * area + c2; if (cell[c] & BLOCK) continue;
                if (const int32_t a = !dryStep ? attackAt(k, z) : mm(z) > k.water ? k.dry : 0) f(c, a);
            }
        }
    }

    // One round: every open side face carries its attack inwards; what a cell does not use goes on into the one behind it.
    void wear() {
        if (s.tops) { wearTops(); return; }
        struct Offer { size_t c; int32_t a; int8_t dir; };
        static constexpr int dx[4] = { -1, 1, 0, 0 }, dy[4] = { 0, 0, -1, 1 }; // where the open air is
        std::vector<Offer> now, next; std::vector<size_t> done, gone;
        sides([&](size_t c, int32_t a) { // from the air's side: its column says how hard the water works
            if (!cell[c]) for (int d = 0; d < 4; ++d) { const size_t o = c - (ptrdiff_t)dy[d] * nx - dx[d]; if (cell[o] && !(cell[o] & BLOCK) && may(o)) now.push_back({ o, a, (int8_t)d }); }
        });
        while (!now.empty()) {
            std::sort(now.begin(), now.end(), [](const Offer& a, const Offer& b) { return a.c != b.c ? a.c < b.c : a.a != b.a ? a.a > b.a : a.dir < b.dir; });
            next.clear(); const std::vector<size_t> before = done;
            for (size_t k = 0; k < now.size(); ++k) {
                const Offer& o = now[k];
                if ((k && now[k - 1].c == o.c) || std::binary_search(before.begin(), before.end(), o.c)) continue; // once a round
                done.push_back(o.c);
                const size_t c2 = o.c % area; const int z = (int)(o.c / area), x = (int)(c2 % nx), y = (int)(c2 / nx);
                const int64_t wf = (int64_t)Weakness(kHard[cell[o.c]]) * Shade(std::max(0, deep[(size_t)(z - lo) * area + c2] - 1)), need = CELL - lost[o.c];
                const int64_t offered = o.a * wf >> 20;
                if (offered < need) { lost[o.c] = (uint16_t)(lost[o.c] + offered); if (offered) touch(c2); continue; }
                gone.push_back(o.c);
                const int64_t left = o.a - ((need << 20) + wf - 1) / wf;
                const int x2 = x - dx[o.dir], y2 = y - dy[o.dir];
                if (left <= 0 || x2 < 0 || y2 < 0 || x2 >= nx || y2 >= ny) continue;
                const size_t b = id(x2, y2, z);
                if (cell[b] && !(cell[b] & BLOCK) && may(b)) next.push_back({ b, (int32_t)left, o.dir });
            }
            std::sort(done.begin(), done.end()); now.swap(next);
        }
        bits.clear(); if (dryStep) { for (size_t c : gone) bits.push_back({ c, cell[c] }); n.dry += (int64_t)gone.size(); }
        for (size_t c : gone) { cell[c] = 0; lost[c] = 0; touch(c % area); ++n.worn; }
    }

    int32_t span(size_t c) const { // how far this cell may stand out: the root of 7 m x (hardness / 650)^2 x the bed's thickness, mm
        int t = 1; const uint8_t k = cell[c];
        if (s.wall && k & BLOCK) return 0; // scree holds nothing over air
        for (size_t q = c + area; q < cell.size() && cell[q] == k && t < s.thickest; q += area) ++t;
        for (size_t q = c; q >= area && cell[q - area] == k && t < s.thickest; q -= area) ++t;
        const int64_t h = kHard[k & 15];
        return (int32_t)Isqrt((uint64_t)(s.support * h * h * t * (CELL * 1000ll) / 422500));
    }

    // Cells that no longer have rock on solid ground within reach, or held rock under them.
    std::vector<size_t> unheld() {
        std::sort(list.begin(), list.end());
        std::vector<std::vector<int32_t>> level((size_t)nz); // columns of cells over air, by level
        for (int32_t c : list) {
            int z = 0; while (z < nz && cell[(size_t)z * area + c]) ++z;
            g[(size_t)c] = z;
            for (; z < nz; ++z) if (cell[(size_t)z * area + c]) level[(size_t)z].push_back(c);
        }
        constexpr int32_t NO = INT32_MAX / 2;
        std::vector<int32_t> dist(area, NO), under(area, NO); // of the held cells over air on this level and the one below
        std::vector<size_t> out;
        for (int z = 1; z < nz; ++z) {
            const auto& l = level[(size_t)z];
            std::vector<int32_t> most(l.size()); for (size_t k = 0; k < l.size(); ++k) most[k] = span((size_t)z * area + l[k]);
            auto held = [&](int64_t c) { return cell[(size_t)z * area + c] && g[(size_t)c] > z ? 0 : dist[(size_t)c]; }; // 0: on solid ground
            for (bool more = true; more;) {
                more = false;
                for (size_t k = 0; k < l.size(); ++k) {
                    const int32_t c = l[k]; const int x = c % nx, y = c / nx; int32_t d = under[(size_t)c]; const bool rests = d < NO;
                    if (x < 1 || y < 1 || x + 1 >= nx || y + 1 >= ny) { more = more || dist[(size_t)c] != 0; dist[(size_t)c] = 0; continue; } // the halo's rim
                    const int32_t e[4] = { held(c - 1), held(c + 1), held(c - nx), held(c + nx) };
                    for (int32_t v : e) d = std::min(d, v + CELL);
                    for (int q = 0; q < 4; ++q) if (e[q & 1] < NO || e[2 + (q >> 1)] < NO) d = std::min(d, held(c + (q & 1 ? 1 : -1) + (q >> 1 ? nx : -nx)) + 707); // round a corner, never over a mere edge
                    if (d < dist[(size_t)c] && (rests || d <= most[k])) { dist[(size_t)c] = d; more = true; }
                }
            }
            for (int32_t c : level[(size_t)z - 1]) under[(size_t)c] = NO;
            for (int32_t c : l) { if (dist[(size_t)c] >= NO) out.push_back((size_t)z * area + c); under[(size_t)c] = dist[(size_t)c]; dist[(size_t)c] = NO; }
        }
        return out;
    }

    void fall() {
        std::vector<size_t> f = unheld(); // sorted: by level, then y, then x
        if (f.empty()) return;
        struct Bit { int x, y, z; };
        struct Piece { std::vector<Bit> b; uint8_t rock; };
        std::vector<Piece> pieces; std::vector<uint8_t> seen(f.size(), 0);
        auto key = [&](const Bit& b) { return std::pair{ Joint(at.x0 + b.x, 0, s.joint), Joint(at.y0 + b.y, 1, s.joint) }; };
        for (size_t k = 0; k < f.size(); ++k) {
            if (seen[k]) continue;
            const uint8_t rock = cell[f[k]]; Piece p; p.rock = rock & 15;
            p.b.push_back({ (int)(f[k] % area % nx), (int)(f[k] % area / nx), (int)(f[k] / area) }); seen[k] = 1;
            const auto block = key(p.b[0]);
            for (size_t q = 0; q < p.b.size(); ++q)
                for (int d = 0; d < 6; ++d) {
                    Bit b = p.b[q]; (d < 2 ? b.x : d < 4 ? b.y : b.z) += d & 1 ? 1 : -1;
                    if (b.x < 0 || b.y < 0 || b.z < 0 || b.x >= nx || b.y >= ny || b.z >= nz) continue;
                    const size_t c = id(b.x, b.y, b.z), at2 = (size_t)(std::lower_bound(f.begin(), f.end(), c) - f.begin());
                    if (at2 < f.size() && f[at2] == c && !seen[at2] && cell[c] == rock && key(b) == block) { seen[at2] = 1; p.b.push_back(b); }
                }
            n.fell += (int64_t)p.b.size(); if (rock & BLOCK) n.again += (int64_t)p.b.size();
            pieces.push_back(std::move(p));
        }
        for (size_t c : f) { cell[c] = 0; lost[c] = 0; }
        for (Piece& p : pieces) {
            ++n.pieces;
            Bit o{ 0, 0, 0 }; // how far it has gone
            auto fits = [&](const Bit& d) {
                for (const Bit& b : p.b) { const int x = b.x + d.x, y = b.y + d.y, z = b.z + d.z; if (x < 0 || y < 0 || z < 0 || x >= nx || y >= ny || (z < nz && cell[id(x, y, z)])) return false; }
                return true;
            };
            auto drop = [&](Bit d) { for (;;) { --d.z; if (!fits(d)) { ++d.z; return d; } } };
            o = drop(o);
            for (int64_t gone = 0; gone < s.slide;) { // the steepest way down over the next four cells
                static constexpr int ex[8] = { 1, 1, 0, -1, -1, -1, 0, 1 }, ey[8] = { 0, 1, 1, 1, 0, -1, -1, -1 };
                Bit best = o; int64_t steepest = s.steep, went = 0;
                for (int d = 0; d < 8; ++d) {
                    Bit q = o; int k = 0;
                    for (; k < 4; ++k) { Bit t = q; t.x += ex[d]; t.y += ey[d]; if (!fits(t)) break; q = drop(t); }
                    const int64_t run = ex[d] && ey[d] ? 2828 : 2000, slope = (int64_t)(o.z - q.z) * CELL * 1000 / run;
                    if (k == 4 && slope > steepest && gone + run <= s.slide) { steepest = slope; best = q; went = run; }
                }
                if (!went) break;
                o = best; gone += went;
            }
            int64_t sx = 0, sy = 0; int least = INT32_MAX; const int64_t m = (int64_t)p.b.size();
            for (const Bit& b : p.b) { sx += b.x + o.x; sy += b.y + o.y; least = std::min(least, b.z + o.z); }
            const Column& c = col[(size_t)(sy / m) * nx + (size_t)(sx / m)];
            if (c.flood != INT32_MIN && mm(least) <= c.flood) { // in the channel only what the flood can't move, and only in cascades
                const bool stays = c.cascade && kHard[p.rock] >= 500 && m * CELL * CELL * CELL > (int64_t)c.stays * c.stays * c.stays;
                if (!stays) { n.carried += m; continue; }
            }
            for (const Bit& b : p.b) { const int z = b.z + o.z; if (z < nz) { cell[id(b.x + o.x, b.y + o.y, z)] = p.rock | BLOCK; touch((size_t)(b.y + o.y) * nx + b.x + o.x); } }
        }
    }

    // ---- the wall step's scree ----
    // Where a loose cell comes to rest from `c`: it drops, then goes the steepest way while that falls more than `steep` over the next four cells.
    size_t settle(size_t c, int64_t& way) const {
        static constexpr int ex[8] = { 1, 1, 0, -1, -1, -1, 0, 1 }, ey[8] = { 0, 1, 1, 1, 0, -1, -1, -1 };
        auto drop = [&](size_t q) { while (q >= area && !cell[q - area]) q -= area; return q; };
        c = drop(c); way = 0;
        for (;;) {
            size_t best = c; int64_t steepest = s.steep, went = 0; const int x0 = (int)(c % area % nx), y0 = (int)(c % area / nx);
            for (int d = 0; d < 8; ++d) {
                size_t q = c; int k = 0;
                for (; k < 4; ++k) {
                    const int x = x0 + ex[d] * (k + 1), y = y0 + ey[d] * (k + 1);
                    if (x < 0 || y < 0 || x >= nx || y >= ny || cell[q + ey[d] * (ptrdiff_t)nx + ex[d]]) break;
                    q = drop(q + ey[d] * (ptrdiff_t)nx + ex[d]);
                }
                const int64_t run = ex[d] && ey[d] ? 2828 : 2000, slope = ((int64_t)(c / area) - (int64_t)(q / area)) * CELL * 1000 / run;
                if (k == 4 && slope > steepest) { steepest = slope; best = q; went = run; }
            }
            if (!went) return c;
            c = best; way += went;
        }
    }
    void lay(std::vector<Loose>& b) { // lowest first; at rest under flood level within the river's reach: carried off
        std::sort(b.begin(), b.end());
        for (const Loose& l : b) {
            size_t from = l.c; if (s.tops) while (cell[from] && from + 2 * area < cell.size()) from += area; // off a cell that is still over half full
            int64_t way; const size_t c = s.bare ? from : settle(from, way), c2 = c % area; if (s.bare) { ++n.carried; continue; }
            n.way = std::max(n.way, way);
            if (mm((int)(c / area)) <= col[c2].clears) { ++n.carried; continue; }
            cell[c] = (l.rock & 15) | BLOCK; scree.insert(c); if (s.tops) stir(c2); else touch(c2);
        }
        b.clear();
    }
    void calm() { // support and scree until nothing moves; every move goes down, so it ends
        for (;;) {
            const std::vector<size_t> f = unheld(); std::vector<Loose> b; std::vector<Drop> to;
            if (s.tops) {
                thinRests(f, to); for (size_t c : f) if (!(cell[c] & BLOCK)) to.push_back({ c, 0 });
                std::sort(to.begin(), to.end(), [](const Drop& p, const Drop& q) { return p.c < q.c; });
                std::vector<Drop> took; for (const Drop& q : to) took.push_back({ q.c, topOf(q.c) });
                loose(took, b); n.fell += (int64_t)b.size(); lower(to);
                for (size_t c : f) if (cell[c] & BLOCK) { ++n.fell; ++n.again; scree.erase(c); b.push_back({ c, cell[c] }); cell[c] = 0; stir(c % area); }
            } else for (size_t c : f) {
                ++n.fell; if (cell[c] & BLOCK) { ++n.again; scree.erase(c); }
                b.push_back({ c, cell[c] }); cell[c] = 0; lost[c] = 0;
            }
            lay(b); bool moved = false;
            for (auto it = scree.begin(); it != scree.end();) { // the top cell of every pile, once more
                const size_t c = *it; const uint8_t rock = cell[c]; int64_t way;
                if (cell[c + area] & BLOCK) { ++it; continue; }
                cell[c] = 0;
                if (settle(c, way) == c) { cell[c] = rock; ++it; continue; }
                scree.erase(it); if (s.tops) stir(c % area); else touch(c % area); moved = true; b.push_back({ c, rock }); lay(b); it = scree.upper_bound(c);
            }
            if (f.empty() && to.empty() && !moved) return;
        }
    }

    std::vector<int32_t> fallen; std::vector<int16_t> mix; // Set::tops, while storing: mm a column's top came down; of CELL: 0 that top written directly, CELL as without the rule
    int64_t sample(size_t c2, int64_t Z, const std::vector<int16_t>& move) const { // the stored distance at height Z (cells) before it is rounded, mm
        const int64_t z = Z - z0, old = std::clamp<int64_t>(high[c2] - Z * CELL, -CELL, CELL) + (z >= 0 && z < nz ? FloorDiv(move[(size_t)z * area + c2], 32) : 0);
        if (!s.tops || mix[c2] == CELL) return old;
        return FloorDiv(old * mix[c2] + std::clamp<int64_t>(high[c2] - fallen[c2] - Z * CELL, -CELL, CELL) * (CELL - mix[c2]), CELL);
    }
    int standing(size_t c) const { return topOf(c) * 4 - strip(c) * 4 * (lost[c] & LOST) / CELL; } // mm of rock in a cell, its worn strip taken off over its whole width
    // Where neighbouring tops differ by less than a cell, before and after, the new top is written directly, from two cells on as without the rule,
    // between them both in part. With scree or a hollow beside: as without the rule.
    void writeTops() {
        fallen.assign(area, 0); mix.assign(area, CELL); std::vector<int32_t> down(area, 0); std::vector<uint8_t> odd(area, 0);
        for (int32_t c2 : list) for (int z = 0; z + 1 < nz; ++z) {
            const size_t c = (size_t)z * area + c2; const int t = topOf(c), b = begin((size_t)c2, z) * 4;
            if (cell[c] & BLOCK || (z && t && !(cell[c - area] & BLOCK) && topOf(c - area) < FULL)) odd[(size_t)c2] = 1;
            if (b) { fallen[(size_t)c2] += b - standing(c); down[(size_t)c2] += b - t * 4; } else if (!t) break;
        }
        for (const size_t c : scree) odd[c % area] = 1;
        auto most = [&](size_t c, size_t e) { return std::max(std::abs(high[c] - high[e]), std::abs(high[c] - down[c] - high[e] + down[e])); };
        for (int32_t q : list) for (int v0 = -1; v0 <= 1; ++v0) for (int u0 = -1; u0 <= 1; ++u0) {
            const int x = q % nx + u0, y = q / nx + v0; if (x < 2 || y < 2 || x + 2 >= nx || y + 2 >= ny) continue;
            const size_t c = (size_t)y * nx + x; if (mix[c] != CELL) continue;
            bool any = false; for (int v = -1; v <= 1; ++v) for (int u = -1; u <= 1; ++u) any = any || odd[c + (ptrdiff_t)v * nx + u];
            if (any) continue;
            int d = 0; for (int v = -2; v <= 2; ++v) for (int u = -2; u <= 2; ++u) { const size_t e = c + (ptrdiff_t)v * nx + u; if (u < 2) d = std::max(d, most(e, e + 1)); if (v < 2) d = std::max(d, most(e, e + nx)); }
            mix[c] = (int16_t)std::clamp(d - CELL, 0, CELL);
        }
    }

    // The river page's rule on one stored sample, at height Z (cells): no loss beside a closed place or under the water; the two samples round
    // the level hold the worn floor, at the level or up to 1/16 m over it.
    int8_t kept(size_t c2, int64_t Z, const std::vector<int16_t>& move) const {
        const Column& c = col[c2];
        auto own = [&](int64_t h) { return std::clamp<int64_t>(high[c2] - h * CELL, -CELL, CELL); };
        auto now = [&](int64_t h) { return Quant(sample(c2, h, move)); };
        const int8_t v = now(Z), was = Quant(own(Z));
        if (!c.open || c.water == INT32_MAX) return std::max(v, was);
        const int64_t L = FloorDiv(c.water, CELL); // the last sample at or under the level
        if (Z < L) return std::max(v, was);
        if (Z > L + 1) return v;
        int a = std::max(now(L), Quant(own(L))), b = now(L + 1); const int oa = Quant(own(L)), ob = Quant(own(L + 1)), up = (int)(((c.water - L * CELL) * 2 + 124) / 125);
        int ta = std::max(1, up), tb = ta - 8; if (ta > 7) { ta = 7; tb = 0; }
        auto under = [](int p, int q, int r, int t) { return p * (r - t) < r * (p - q); }; // where the surface runs, p/(p-q) against r/(r-t)
        if (oa <= 0) { ta = oa; tb = ob; } // the old ground lies under this sample: nothing of it goes
        else if (ob <= 0 && under(oa, ob, ta, tb)) { ta = oa; tb = ob; } // the old ground ends under the floor's height
        const int64_t z = L + 1 - z0; const bool cut = z >= 0 && z < nz && !cell[(size_t)z * area + c2] && (s.tops ? begin(c2, (int)z) && !topOf((size_t)z * area + c2) : z < g0[c2]);
        if (cut || a <= 0 || (b <= 0 && under(a, b, ta, tb))) { if (cut || ta > 0) { a = ta; b = tb; } else { a = std::max(a, ta); b = std::max(b, tb); } }
        return (int8_t)(Z == L ? a : b);
    }

    // ---- the second round's changes to the stored samples; nothing of the wear reads them ----
    struct Top { int32_t loss = 0, goal = 0; int z = -1; }; // mm the column's top came down, and what of it stays; the level of its highest rock sample; -1: left alone
    std::vector<Top> tops(const std::vector<int16_t>& move) const {
        std::vector<Top> t(area); std::vector<uint8_t> stirred(area, 0);
        for (int32_t c : list) { const int x = c % nx, y = c / nx; for (int v = -1; v <= 1; ++v) for (int u = -1; u <= 1; ++u) if (x + u >= 0 && y + v >= 0 && x + u < nx && y + v < ny) stirred[(size_t)(y + v) * nx + x + u] = 1; }
        for (size_t c = 0; c < area; ++c) if (stirred[c]) {
            auto now = [&](int z) { return std::clamp<int64_t>(high[c] - mm(z), -CELL, CELL) + FloorDiv(move[(size_t)z * area + c], 32); };
            int z = nz - 2; while (z > 1 && now(z) <= 0) --z;
            const int64_t a = now(z), b = now(z + 1), loss = high[c] - mm(z) - a * CELL / std::max<int64_t>(1, a - b);
            if (b <= 0 && loss > 0 && !(cell[(size_t)z * area + c] & BLOCK) && !(cell[(size_t)(z + 1) * area + c] & BLOCK)) t[c] = { (int32_t)loss, (int32_t)loss, z };
        }
        std::vector<int32_t> goal(area, 0);
        for (size_t c = 0; c < area; ++c) if (t[c].z >= 0) {
            const int x = (int)(c % nx), y = (int)(c / nx); int64_t d = 0;
            if (s.even && x > 1 && y > 1 && x + 2 < nx && y + 2 < ny && mm(t[c].z) > (int64_t)col[c].water + CELL) { // the worn floor at the water is even already
                static constexpr int w[5] = { 1, 2, 2, 2, 1 };
                for (int v = -2; v <= 2; ++v) for (int u = -2; u <= 2; ++u) d += (int64_t)t[c + (ptrdiff_t)v * nx + u].loss * w[u + 2] * w[v + 2];
                d = d / 64 - t[c].loss; const int64_t far = std::abs(d); // a whole cell is half a metre: the top is off by half of that at most
                if (far > CELL / 2) d = far >= CELL ? 0 : (d > 0 ? 1 : -1) * (int64_t)(CELL - far);
            }
            goal[c] = (int32_t)Thinned(s, std::max<int64_t>(0, t[c].loss + d));
        }
        for (size_t c = 0; c < area; ++c) t[c].goal = goal[c];
        return t;
    }
    int8_t second(size_t c2, int64_t Z, int8_t v, const std::vector<Top>& t, const std::vector<int16_t>& move, bool edges = true) const { // edges: false = without the bed-edge rule
        const Column& c = col[c2]; if (!c.open || c.water == INT32_MAX) return v;
        const int64_t z = Z - z0, own = std::clamp<int64_t>(high[c2] - Z * CELL, -CELL, CELL), L = FloorDiv(c.water, CELL); if (z < 1 || z + 1 >= nz) return v;
        const size_t e = (size_t)z * area + c2;
        if (!t.empty() && t[c2].z >= 0 && t[c2].goal != t[c2].loss && z >= t[c2].z - (cell[e] ? 1 : 0)) { // the top alone, never the air of a hollow under it
            if (!t[c2].goal) v = Quant(own);
            else if (Z > L + 1) v = std::min(Quant(own), Quant(own + FloorDiv(move[e], 32) + t[c2].loss - t[c2].goal));
        }
        if (edges && s.bedEdge && Z > L + 1) for (int up = 0; up < 2; ++up) { // this sample is the worn soft one, or the hard one over it
            const size_t a = e - (up ? area : 0); const int64_t za = z - up;
            if (Z - up <= L + 1 || cell[a] || za >= g0[c2] || !cell[a + area] || cell[a + area] & BLOCK || kHard[cell[a + area]] < 500) continue;
            const Ground::Col k = gr.column(at.x0 + (int64_t)(c2 % nx), at.y0 + (int64_t)(c2 / nx)); if (kHard[gr.code(k, mm((int)za))] >= 500) continue;
            const int64_t over = (FloorDiv(mm((int)za) - k.bed, 1000) + 1) * 1000 + k.bed - mm((int)za); // the boundary over the worn sample, 1 to 500 mm
            const int up16 = (int)std::clamp<int64_t>((over * 2 + 62) / 125, 1, 7);
            if (!up) return (int8_t)-up16;
            if (Quant(own) > 0) return std::min<int8_t>((int8_t)(8 - up16), Quant(own));
        }
        return v;
    }

    bool hangs(int x, int y, int64_t Z, const std::vector<Top>& t, const std::vector<int16_t>& move) const { // Hangs() on the stored samples, x and y of the tile
        return Hangs({ x, y, Z }, [&](const std::array<int64_t, 3>& p) {
            const size_t c2 = (size_t)p[1] * nx + (size_t)p[0]; const int8_t k = kept(c2, p[2], move);
            return second(c2, p[2], k, t, move) <= 0 ? 0 : second(c2, p[2], k, t, move, false) > 0 ? 2 : 1;
        });
    }

    bool mine(int x, int y) const { return at.x0 + x >= in.x0 && at.x0 + x < in.x1 && at.y0 + y >= in.y0 && at.y0 + y < in.y1; }

    // The bricks: the ground's own distance (up and down), moved by how much fuller or emptier the cells round a sample have
    // become (weights 1 2 1 each way). So a sample with no changed cell beside it is the ground's exactly: no seam.
    void store(Built& out) {
        int64_t wearing = 0; out.n = n; out.n.lying = 0; out.bytes = (int64_t)(cell.size() + lost.size() * 2 + deep.size() + area * (sizeof(Column) + 13));
        if (s.tops) { // what is left of the arrays by now; `deep` goes before the samples' own array comes
            const int64_t own = (int64_t)(area * (sizeof(Column) + 13 + 4 + 1 + 2)), held = (int64_t)(cell.size() + lost.size() * 2); wearing = held + (int64_t)deep.size() + own; std::vector<uint8_t>().swap(deep);
            out.bytes = held + own + (int64_t)area * 11; writeTops();
        }
        std::vector<int16_t> move(cell.size(), 0); out.bytes = std::max(wearing, out.bytes + (int64_t)move.size() * 2); // 64 x 500 at most
        auto start = [&](size_t c2, int z) { return z < g0[c2] ? CELL : 0; };
        for (int32_t c2 : list) for (int z = 1; z + 1 < nz; ++z) {
            const size_t c = (size_t)z * area + c2; const int x = c2 % nx, y = c2 / nx;
            if (cell[c] & BLOCK && mine(x, y)) ++out.n.lying;
            const int32_t d = !s.tops ? (cell[c] ? CELL - lost[c] : 0) - start((size_t)c2, z) : (cell[c] & BLOCK ? CELL : standing(c)) - begin((size_t)c2, z) * 4;
            if (!d || x < 1 || y < 1 || x + 1 >= nx || y + 1 >= ny) continue;
            for (int w = -1; w <= 1; ++w) for (int v = -1; v <= 1; ++v) for (int u = -1; u <= 1; ++u) move[c + (ptrdiff_t)w * (ptrdiff_t)area + v * nx + u] += (int16_t)(d * (2 - std::abs(u)) * (2 - std::abs(v)) * (2 - std::abs(w)));
        }
        const std::vector<Top> top = s.river && (s.thin || s.even) ? tops(move) : std::vector<Top>{};
        std::map<std::array<int64_t, 3>, Brick3> made;
        for (int z = 0; z < nz; ++z) for (int y = 0; y < ny; ++y) for (int x = 0; x < nx; ++x) {
            const size_t c = id(x, y, z);
            if ((!move[c] && !(s.river && ((z + 1 < nz && move[c + area]) || (z && move[c - area])))) || !mine(x, y)) continue;
            const int64_t X = at.x0 + x, Y = at.y0 + y, Z = z0 + z; const std::array<int64_t, 3> k{ FloorDiv(Z, 8), FloorDiv(Y, 8), FloorDiv(X, 8) };
            if (made.count(k)) continue;
            Brick3 b{ (int32_t)k[2], (int32_t)k[1], (int32_t)k[0], {}, {} }; bool differs = false;
            for (int q = 0; q < 512; ++q) {
                const int64_t bx = k[2] * 8 + (q & 7) - at.x0, by = k[1] * 8 + (q >> 3 & 7) - at.y0, bz = k[0] * 8 + (q >> 6) - z0;
                const int64_t own = std::clamp<int64_t>(high[(size_t)(by * nx + bx)] - (k[0] * 8 + (q >> 6)) * CELL, -CELL, CELL);
                const size_t e = bz >= 0 && bz < nz ? id((int)bx, (int)by, (int)bz) : SIZE_MAX;
                b.dist[(size_t)q] = Quant(sample((size_t)(by * nx + bx), k[0] * 8 + (q >> 6), move));
                if (s.river) {
                    const size_t c2 = (size_t)(by * nx + bx); const int64_t h = k[0] * 8 + (q >> 6); const int8_t held = kept(c2, h, move); int8_t v = second(c2, h, held, top, move);
                    if (s.tops && s.hang && v > 0) if (const int8_t without = second(c2, h, held, top, move, false); without <= 0 && hangs((int)bx, (int)by, h, top, move)) v = without;
                    b.dist[(size_t)q] = v;
                }
                if (e != SIZE_MAX && cell[e] & BLOCK) b.rock[(size_t)q] = cell[e] & 15;
                differs = differs || b.dist[(size_t)q] != Quant(own) || b.rock[(size_t)q];
            }
            made.emplace(k, b); if (!differs) made[k].x = INT32_MIN;
        }
        for (const auto& [k, b] : made) if (b.x != INT32_MIN) out.bricks.push_back(b);
    }
};

// A region in tiles of `tile` cells (0: one tile), shifted by `shift`; bricks in z, y, x order.
inline Built Build(const Ground& gr, const River& rv, const Set& s, const Rect& all, int rounds, int threads = 1, int tile = 0, int shift = 0, bool backwards = false) {
    std::vector<Rect> tiles;
    if (!tile) tiles.push_back(all);
    else for (int64_t y = FloorDiv(all.y0 - shift, tile) * tile + shift; y < all.y1; y += tile)
        for (int64_t x = FloorDiv(all.x0 - shift, tile) * tile + shift; x < all.x1; x += tile)
            tiles.push_back({ std::max(x, all.x0), std::max(y, all.y0), std::min(x + tile, all.x1), std::min(y + tile, all.y1) });
    if (backwards) std::reverse(tiles.begin(), tiles.end());
    std::vector<Built> part(tiles.size()); std::atomic<size_t> next{ 0 };
    auto work = [&] { for (size_t k; (k = next++) < tiles.size();) Tile3(gr, rv, s, tiles[k], tile ? 152 : 16).run(rounds, part[k]); };
    std::vector<std::thread> pool; for (int k = 1; k < threads; ++k) pool.emplace_back(work);
    work(); for (std::thread& t : pool) t.join();
    Built out;
    for (Built& p : part) { // the counts of worn, fallen and carried cells hold for one tile only: halos count twice
        out.bricks.insert(out.bricks.end(), p.bricks.begin(), p.bricks.end()); out.n = p.n; out.bytes = std::max(out.bytes, p.bytes); out.parts = p.parts;
    }
    std::sort(out.bricks.begin(), out.bricks.end(), [](const Brick3& a, const Brick3& b) { return std::array{ a.z, a.y, a.x } < std::array{ b.z, b.y, b.x }; });
    return out;
}

// The stored bytes: brick number (3 x int16 from the first brick), 512 x 4 bits of distance; then, for bricks holding blocks, the
// brick's index and 512 x 4 bits of rock.
inline std::vector<uint8_t> Bytes(const std::vector<Brick3>& b) {
    std::vector<uint8_t> out;
    auto put = [&](int64_t v, int size) { for (int k = 0; k < size; ++k) out.push_back((uint8_t)(v >> (8 * k))); };
    size_t blocks = 0; for (const Brick3& q : b) blocks += q.blocks();
    put((int64_t)b.size(), 4); put((int64_t)blocks, 4);
    if (b.empty()) return out;
    put(b[0].x, 4); put(b[0].y, 4); put(b[0].z, 4);
    for (const Brick3& q : b) { put(q.x - b[0].x, 2); put(q.y - b[0].y, 2); put(q.z - b[0].z, 2); }
    for (const Brick3& q : b) for (int k = 0; k < 512; k += 2) out.push_back((uint8_t)((q.dist[(size_t)k] & 15) | (q.dist[(size_t)k + 1] & 15) << 4));
    for (size_t i = 0; i < b.size(); ++i) if (b[i].blocks()) { put((int64_t)i, 4); for (int k = 0; k < 512; k += 2) out.push_back((uint8_t)(b[i].rock[(size_t)k] | b[i].rock[(size_t)k + 1] << 4)); }
    return out;
}

} // namespace stack::rock3d

#endif // STACK_ROCK3D_BRICKS_H
