#ifndef STACK_LAYERS_PLATES_H
#define STACK_LAYERS_PLATES_H

// (#2516 new stack, board 11579) Layer 1 from plates: the same outputs as rock400 (layers_rock.h), but ranges, rifts, faults,
// volcanoes and the rock regions follow from plates instead of independent noise fields.
//
// One shot, no motion over time. Every value is a function of (place, seed) only, so any tile order gives the same bits.
//   PLATES  a jittered lattice of cells 62 km apart; some cells join a neighbour, so plates are uneven. Places are read through
//           a warp (Bent), which bends every border, fault and range alike.
//   BORDERS every pair of cells has a signed distance s to the line between them, and a mask that fades where that line is not
//           a real border. All shapes are functions of s times the mask, combined by max or sum, so nothing jumps at a corner.
//           The type is three weights (collide, rift, slide) from the plates' relative movement. A line between two cells of
//           the SAME plate may be an old border: a worn-down range.
//   LAVA    vents (rows behind collisions, rifts, hot spots) send flow lines down the start relief; ground lower than the
//           flow's surface, which sinks away from the line, is covered. So a flow fills valleys and ends at contour lines.
#include "rock.h"

namespace stack {
namespace plates {

constexpr int64_t CELL = 62000;     // m between plate cells
constexpr int64_t ONE = 1024;       // weights
constexpr int64_t FADE = 9000;      // m past the end of a real border over which its shapes fade
constexpr int64_t REACH = 30000;    // m from a border: nothing of it is left (every shape must be 0 by here, at any width)
constexpr int64_t VENT_REACH = 22000; // m from a vent: nothing of it is left
constexpr int64_t BEND = 16000;     // m that Bent can move a place at warp 100, the most allowed (the noise reaches 44000 of 32768)
constexpr int64_t PIECE = 19000, OVERLAP = 1800, TAPER = 5000; // m: a rift is pieces this long, each set off to a side

enum Kind : int32_t { kNone = 0, kCollide = 1, kRift = 2, kSlide = 3, kOld = 4 };

inline int64_t Clamp01(int64_t v) { return std::clamp<int64_t>(v, 0, ONE); }
inline int64_t Smooth(int64_t v) { v = Clamp01(v); return v * v * (3 * ONE - 2 * v) / (ONE * ONE); }
// 1 at the middle, 0 from `half` on
inline int64_t Bump(int64_t x, int64_t middle, int64_t half) { return Smooth(ONE - std::abs(x - middle) * ONE / half); }
inline uint32_t Roll(uint64_t seed, int64_t a, int64_t b, int use) {
    return Hash32(seed ^ ((uint64_t)a * 0x9e3779b185ebca87ull) ^ ((uint64_t)b * 0xc2b2ae3d27d4eb4full) ^ ((uint64_t)use * 0x165667b19e3779f9ull));
}
inline int64_t Wave(int64_t x, int64_t y, int64_t period, uint64_t seed, int use) { return TurnedNoise(x, y, period, seed + use, use); }
inline void Direction(uint32_t k, int64_t& x, int64_t& y) { // one of 32, length 1024
    static const int c[9] = { 1024, 1004, 946, 851, 724, 569, 392, 200, 0 };
    k &= 31; const int q = k >> 3, r = k & 7; const int64_t a = c[r], b = c[8 - r];
    x = q == 0 ? a : q == 1 ? -b : q == 2 ? -a : b;
    y = q == 0 ? b : q == 1 ? a : q == 2 ? -b : -a;
}

// Piece k of the rift on the border with this roll: how far it is set off to a side (m, added to s).
inline int64_t PieceShift(uint32_t r) { return (int64_t)(r % 7001) - 3500; }
inline uint32_t PieceRoll(uint64_t seed, uint32_t border, int64_t k) { return Roll(seed, border, k, 77); }

struct Cell {
    int64_t i = 0, j = 0, x = 0, y = 0; // lattice place; centre in bent coordinates, m
    int64_t ri = 0, rj = 0;             // the plate: its root cell
    int64_t vx = 0, vy = 0, spin = 0;   // the plate's movement, 1/1024; spin: per CELL of distance from the root
    int64_t rx = 0, ry = 0;             // the root's centre
    bool land = true;                   // continental
    uint32_t age = 0;
    bool same(const Cell& o) const { return ri == o.ri && rj == o.rj; }
};

inline void Centre(uint64_t seed, int64_t i, int64_t j, int64_t& x, int64_t& y) {
    x = i * CELL + CELL / 10 + (int64_t)(Roll(seed, i, j, 1) >> 16) * (CELL * 8 / 10) / 65536;
    y = j * CELL + CELL / 10 + (int64_t)(Roll(seed, i, j, 2) >> 16) * (CELL * 8 / 10) / 65536;
}

inline Cell CellAt(uint64_t seed, int64_t i, int64_t j) {
    Cell c; c.i = i; c.j = j;
    Centre(seed, i, j, c.x, c.y);
    // A cell that joins goes to its lowest-ranked neighbour if that ranks below itself: ranks only fall, so no rings.
    for (int hop = 0; hop < 3; ++hop) {
        if (Roll(seed, i, j, 3) % 100 >= 45) break;
        const int dx[4] = { 1, -1, 0, 0 }, dy[4] = { 0, 0, 1, -1 };
        uint32_t best = Roll(seed, i, j, 4); int to = -1;
        for (int k = 0; k < 4; ++k) { const uint32_t r = Roll(seed, i + dx[k], j + dy[k], 4); if (r < best) { best = r; to = k; } }
        if (to < 0) break;
        i += dx[to]; j += dy[to];
    }
    c.ri = i; c.rj = j;
    Centre(seed, i, j, c.rx, c.ry);
    Direction(Roll(seed, i, j, 5) >> 27, c.vx, c.vy);
    const int64_t speed = 550 + (Roll(seed, i, j, 6) >> 16) * 474 / 65536;
    c.vx = c.vx * speed / ONE; c.vy = c.vy * speed / ONE;
    c.spin = (int64_t)(Roll(seed, i, j, 7) >> 16) * 600 / 65536 - 300;
    // One cell of every 2 x 2 is oceanic, so the share of sea stays about the same on every seed.
    const int64_t bi = FloorDiv(i, 2), bj = FloorDiv(j, 2);
    c.land = (int64_t)(Roll(seed, bi, bj, 8) >> 30) != (i - bi * 2) + (j - bj * 2) * 2;
    c.age = Roll(seed, i, j, 9);
    return c;
}

// What the layer knows at one place, before lava.
struct Spot {
    int64_t height = 0, uplift = 0;     // mm
    int64_t deep = 0;                   // mm: the ground of an older time, for the kinds of sediment
    int64_t rough = 0;                  // mm: the part of the relief that is small valleys and hills
    int64_t lava = INT32_MIN;           // mm of rift lava above the ground
    int64_t granite = 0, bed = 0, front = 0, calm = ONE; // field; mm; weight of a basin before a range; 1 far from borders
    int64_t fault = 4000, faultw = 0;   // signed m to the nearest fault; its strength, permille
    int64_t border = REACH; int32_t kind = kNone, plate = 0;
};

struct Vent { int64_t x = 0, y = 0, height = 0, radius = 0; int kind = 0; uint32_t roll = 0; struct P { int64_t x, y, level; }; std::vector<P> flow; };

struct Pair { // the line between cells a and b, seen from one place in bent coordinates
    int64_t s = 0, t = 0, mask = 0, past = 0;                       // m, + on a's side; along it; weight; m past the border's end
    int64_t nx = 0, ny = 0;                                         // towards a, length 1024
    int64_t collide = 0, rift = 0, slide = 0, old = 0, over = 1;    // over: the side (sign of s) that rides over the other
    uint32_t roll = 0;
};

struct World {
    uint64_t seed = 0;
    int64_t warp = 100, range = 0, plain = 0, sea = 0, edge = 0;    // settings
    int64_t i0 = 0, j0 = 0; int w = 0, h = 0;                       // the cells held
    std::vector<Cell> cells;

    World(uint64_t s, const int32_t* set) : seed(s), warp(std::clamp<int64_t>(set[0], 0, 100)), range(set[1]), plain(set[2]), sea(set[3]), edge(set[4]) {}
    void Hold(int64_t x0, int64_t y0, int64_t x1, int64_t y1) { // cells for every place in the box (m, not bent)
        const int64_t m = BEND;
        i0 = FloorDiv(x0 - m, CELL) - 2; j0 = FloorDiv(y0 - m, CELL) - 2;
        w = (int)(FloorDiv(x1 + m, CELL) + 3 - i0); h = (int)(FloorDiv(y1 + m, CELL) + 3 - j0);
        cells.clear();
        for (int j = 0; j < h; ++j) for (int i = 0; i < w; ++i) cells.push_back(CellAt(seed, i0 + i, j0 + j));
    }
    const Cell& cell(int64_t i, int64_t j) const { return cells[(size_t)std::clamp<int64_t>(j - j0, 0, h - 1) * w + std::clamp<int64_t>(i - i0, 0, w - 1)]; }

    void Bent(int64_t x, int64_t y, int64_t& qx, int64_t& qy) const {
        const int64_t ax = Wave(x, y, 36000, seed, 60) * 8500 + Wave(x, y, 11000, seed, 62) * 2500 + Wave(x, y, 3000, seed, 64) * 450;
        const int64_t ay = Wave(x, y, 36000, seed, 61) * 8500 + Wave(x, y, 11000, seed, 63) * 2500 + Wave(x, y, 3000, seed, 65) * 450;
        qx = x + ax * warp / 3276800; qy = y + ay * warp / 3276800;
    }
    // A place whose bent coordinates are about (qx, qy).
    void Unbent(int64_t qx, int64_t qy, int64_t& x, int64_t& y) const {
        x = qx; y = qy;
        for (int k = 0; k < 8; ++k) { int64_t bx, by; Bent(x, y, bx, by); x += (qx - bx) * 3 / 4; y += (qy - by) * 3 / 4; }
    }

    struct Near { const Cell* c; int64_t d2, d; };
    // The cells round a place in bent coordinates that can matter there; returns how many, low = the smallest distance.
    int Around(int64_t qx, int64_t qy, Near* out, int64_t& low) const {
        const int64_t ci = FloorDiv(qx, CELL), cj = FloorDiv(qy, CELL);
        Near all[25]; int n = 0; low = INT64_MAX;
        for (int64_t j = cj - 2; j <= cj + 2; ++j)
            for (int64_t i = ci - 2; i <= ci + 2; ++i) {
                const Cell& c = cell(i, j);
                const int64_t dx = qx - c.x, dy = qy - c.y, d2 = dx * dx + dy * dy;
                all[n++] = { &c, d2, 0 }; low = std::min(low, d2);
            }
        low = Root40(low);
        const int64_t far = low + FADE + 2 * REACH, far2 = far * far;
        int m = 0;
        for (int k = 0; k < n; ++k) if (all[k].d2 < far2) { out[m] = all[k]; out[m].d = Root40(all[k].d2); ++m; }
        return m;
    }
    // False: the pair has no say here.
    bool Look(const Near& na, const Near& nb, int64_t low, int64_t qx, int64_t qy, Pair& p) const {
        const Cell &a = *na.c, &b = *nb.c;
        p.past = std::min(na.d, nb.d) - low;
        if (p.past >= FADE) return false;
        const int64_t dx = a.x - b.x, dy = a.y - b.y, L = std::max<int64_t>(1, Root40(dx * dx + dy * dy));
        p.s = (nb.d2 - na.d2) / (2 * L);
        if (std::abs(p.s) >= REACH) return false;
        p.roll = Roll(seed, a.i * 4096 + a.j, b.i * 4096 + b.j, 20);
        p.nx = dx * ONE / L; p.ny = dy * ONE / L;
        p.t = ((qx - (a.x + b.x) / 2) * -p.ny + (qy - (a.y + b.y) / 2) * p.nx) / ONE;
        p.mask = Smooth(ONE - p.past * ONE / FADE);
        p.collide = p.rift = p.slide = p.old = 0;
        if (a.same(b)) { if (p.roll % 100 >= 55) return false; p.old = ONE; p.over = (p.roll >> 20) & 1 ? 1 : -1; return true; }
        // movement of b against a, along the line's normal: + closes
        const int64_t avx = a.vx - a.spin * (qy - a.ry) / CELL, avy = a.vy + a.spin * (qx - a.rx) / CELL;
        const int64_t bvx = b.vx - b.spin * (qy - b.ry) / CELL, bvy = b.vy + b.spin * (qx - b.rx) / CELL;
        const int64_t close = ((bvx - avx) * p.nx + (bvy - avy) * p.ny) / ONE;
        p.collide = Smooth((close - 120) * ONE / 650); p.rift = Smooth((-close - 120) * ONE / 650);
        p.slide = ONE - std::max(p.collide, p.rift);
        p.over = a.land != b.land ? (a.land ? 1 : -1) : a.age != b.age ? (a.age < b.age ? 1 : -1) : 1;
        return true;
    }

    // Faults: a few lines per place. The nearest one is written as a SIGNED distance, which resamples exactly through its
    // zero; where the nearest changes the sign may jump, so the strength is 0 there.
    struct Faults {
        int64_t d1 = 4000, d2 = 4000, s1 = 4000, w1 = 0, shift = 0;
        int64_t xx = ONE, xy = 0, yx = 0, yy = ONE; // how the bend stretches here: d(bent x)/dx, d(bent y)/dx, d(bent x)/dy, d(bent y)/dy
        // bent m from a line with this normal, 1/1024 of strength, mm of bed offset
        void add(int64_t s, int64_t nx, int64_t ny, int64_t strength, int64_t offset) {
            if (strength <= 0 || std::abs(s) >= 15000) return;
            const int64_t gx = (nx * xx + ny * xy) / ONE, gy = (nx * yx + ny * yy) / ONE;
            s = s * ONE / std::max<int64_t>(ONE / 3, Root40(gx * gx + gy * gy)); // true m, so a zone is as wide everywhere
            const int64_t a = std::abs(s), eff = a + (ONE - strength) * 4;
            if (a >= 5000) return;
            const int64_t f = ONE - a * ONE / 5000;
            shift += offset * std::clamp<int64_t>(s, -300, 300) / 300 * f / ONE * f / ONE * strength / ONE;
            if (eff < d1) { d2 = d1; d1 = eff; s1 = s; w1 = strength; }
            else if (eff < d2) d2 = eff;
        }
        int64_t strength() const {
            const int64_t apart = Clamp01((d2 - d1) * ONE / 1500), close = Clamp01((1300 - std::abs(s1)) * ONE / 600);
            return w1 * apart / ONE * apart / ONE * close / ONE * 1000 / ONE;
        }
    };

    Spot At(int64_t x, int64_t y, bool all) const {
        Spot o;
        int64_t qx, qy; Bent(x, y, qx, qy);
        Near near[25]; int64_t low; const int n = Around(qx, qy, near, low);
        // the plates' own height, blended over the borders; a coast need not follow a border
        int64_t sum = 0, land = 0; const Cell* own = near[0].c; int64_t ownD = INT64_MAX;
        for (int k = 0; k < n; ++k) {
            const int64_t g = std::max<int64_t>(0, 15000 - (near[k].d - low)) / 16;
            sum += g * g; if (near[k].c->land) land += g * g;
            if (near[k].d2 < ownD) { ownD = near[k].d2; own = near[k].c; }
        }
        land = land * ONE / std::max<int64_t>(1, sum);
        o.plate = (int32_t)((own->ri & 255) * 256 + (own->rj & 255));

        const int64_t width = ONE + Wave(qx, qy, 21000, seed, 66) * 420 / 32768;   // ranges and rifts are wider and narrower along the way
        const int64_t knots = Wave(x, y, 9000, seed, 67);                          // and higher and lower
        int64_t rangeUp = 0, rangeH = 0, riftDip = 0, riftUp = 0, core = 0, slipX = 0, slipY = 0, lava = 0, slideRidge = 0, slideCut = 0;
        Faults faults;
        if (all) {
            int64_t ax, ay, bx, by; Bent(x + 200, y, ax, ay); Bent(x, y + 200, bx, by);
            faults.xx = (ax - qx) * ONE / 200; faults.xy = (ay - qy) * ONE / 200; faults.yx = (bx - qx) * ONE / 200; faults.yy = (by - qy) * ONE / 200;
        }
        for (int ka = 0; ka < n; ++ka)
            for (int kb = 0; kb < n; ++kb) {
                if (ka == kb) continue;
                const Cell &a = *near[ka].c, &b = *near[kb].c;
                if (a.j > b.j || (a.j == b.j && a.i > b.i)) continue; // each pair once, always the same way round
                Pair p;
                if (!Look(near[ka], near[kb], low, qx, qy, p)) continue;
                const int64_t into = p.s * p.over * ONE / width; // m into the plate on top
                const int64_t away = std::abs(p.s);
                const int64_t strong = p.collide * p.mask / ONE, open = p.rift * p.mask / ONE, side = p.slide * p.mask / ONE, worn = p.old * p.mask / ONE;
                if (strong) {
                    // front foothills from -7 km, crest at +6 km, a steeper back to +17 km; a higher push is also wider
                    const int64_t half = 8000 + strong * 5;
                    const int64_t rise = into < 6000 ? Smooth((into - 6000 + half) * ONE / half) : Smooth((6000 + half * 3 / 4 - into) * ONE / (half * 3 / 4));
                    const int64_t up = rise * strong / ONE * (ONE + knots * 260 / 32768) / ONE;
                    const int64_t hills = Bump(into, -8000, 5000) * strong / ONE * (32768 + Wave(p.s, p.t / 4, 2600, seed + p.roll, 68)) / 65536; // ridges along the front
                    rangeUp = std::max(rangeUp, up * range / ONE + hills * range / (ONE * 6));
                    rangeH = std::max(rangeH, up * 110 + hills * 50);
                    // a wide border reaches past REACH, where the pair is dropped: faded out before that
                    const int64_t basin = Bump(into, -17000, 9000) * strong / ONE * Smooth((REACH - away) * ONE / 6000) / ONE;
                    o.front = std::max(o.front, basin);
                    // young: the core shows only in patches
                    core = std::max(core, Bump(into, 6500, 10000) * strong / ONE * std::clamp<int64_t>(780 + Wave(x, y, 7000, seed, 69) * 900 / 32768, 0, 1300) / ONE);
                }
                if (worn) {
                    const int64_t up = Bump(p.s * ONE / width, 0, 13000) * worn / ONE;
                    rangeUp = std::max(rangeUp, up * range / ONE * 3 / 10);
                    rangeH = std::max(rangeH, up * 80);
                    core = std::max(core, Bump(p.s * ONE / width, 0, 15000) * worn / ONE * 1250 / ONE);
                }
                if (open) // pieces that overlap a little, each off to its own side: narrow and shallow where two meet
                    for (int64_t k = FloorDiv(p.t, PIECE) - 1, last = k + 2; k <= last; ++k) {
                        const uint32_t r = PieceRoll(seed, p.roll, k);
                        const int64_t f = Smooth((PIECE / 2 + OVERLAP - std::abs(p.t - k * PIECE - PIECE / 2)) * ONE / TAPER);
                        if (!f) continue;
                        const int64_t here = open * f / ONE, sh = p.s + PieceShift(r), off = std::abs(sh);
                        // half the floor's width
                        const int64_t swell = ONE + Wave(qx, qy, 13000, seed, 78) * 450 / 32768 + Wave(qx, qy, 5000, seed, 75) * 250 / 32768;
                        const int64_t wide = std::clamp<int64_t>(4000 * width / ONE * swell / ONE * (700 + (int64_t)(r >> 13) % 600) / 1000, 1400, 9000);
                        riftDip = std::max(riftDip, Smooth((wide + 700 - off) * ONE / 1400) * here / ONE);
                        // shoulders: half as high towards the floor, with no step between
                        riftUp = std::max(riftUp, Bump(off, wide + 2200, 6500) * (512 + Smooth((off - wide + 800) * ONE / 1600) / 2) / ONE * here / ONE);
                        lava = std::max(lava, Smooth((wide - off) * ONE / 2500) * here / ONE);
                        if (all) {
                            const int64_t offset = 40000 + (int64_t)(p.roll >> 8) % 50000;
                            faults.add(sh - wide, p.nx, p.ny, here, offset); faults.add(sh + wide, p.nx, p.ny, here, -offset);
                        }
                    }
                if (side) { // each side is moved along the border, less and less away from it
                    const int64_t f = Smooth(ONE - away * ONE / 12000) * side / ONE * std::clamp<int64_t>(p.s, -500, 500) / 500;
                    slipX += -p.ny * f * 1600 / (ONE * ONE); slipY += p.nx * f * 1600 / (ONE * ONE);
                    // a valley along the line, and ridges across it that do not meet: half a step apart on the two sides
                    slideCut = std::max(slideCut, Bump(away, 0, 1100) * side / ONE);
                    const int64_t phase = p.t + (p.s > 0 ? 1800 : 0) + Wave(x, y, 5000, seed, 79) * 800 / 32768;
                    const int64_t band = Smooth((away - 200) * ONE / 1000) * Smooth((6500 - away) * ONE / 3000) / ONE * side / ONE;
                    slideRidge = std::max(slideRidge, Bump(phase - FloorDiv(phase, 3600) * 3600, 1800, 1500) * band / ONE);
                }
                const int64_t reach = away + p.past;
                if (!p.old && reach < o.border) { o.border = reach; o.kind = p.collide >= std::max(p.rift, p.slide) ? kCollide : p.rift >= p.slide ? kRift : kSlide; }
                if (p.old && reach < 9000 && reach < o.border) { o.border = reach; o.kind = kOld; }
                if (!all) continue;
                const int64_t bend = std::max({ p.collide, p.old * 3 / 4, p.slide / 3, p.rift / 4 }) * p.mask / ONE * Smooth(ONE - away * ONE / 26000) / ONE;
                if (bend) o.bed += Wave(p.s, p.t / 6, 3400, seed + p.roll, 70) * bend / ONE * 380000 / 32768;
                o.calm = std::min(o.calm, ONE - p.mask * Smooth(ONE - away * ONE / 16000) / ONE);
                const int64_t offset = 40000 + (int64_t)(p.roll >> 8) % 50000;
                faults.add(p.s, p.nx, p.ny, std::max({ p.collide, p.slide, p.old * 6 / 10 }) * p.mask / ONE, offset * p.over);
                faults.add(p.s * p.over - 12000 * width / ONE, p.nx, p.ny, strong * 3 / 4, offset);
            }

        const int64_t cont = Wave(x, y, 48000, seed, 0), mid = Wave(x + slipX, y + slipY, 12000, seed, 1), fine = Wave(x + slipX, y + slipY, 2400, seed, 2);
        riftDip = riftDip * (ONE + land) / (2 * ONE); // shallower under the sea
        const int64_t base = (land * 220000 + (ONE - land) * -230000) / ONE + sea + cont * 420000 / 32768;
        const int64_t flat = ONE - riftDip * 6 / 10;
        o.rough = (mid * 200000 + fine * 40000) / 32768 * flat / ONE;
        // a range on ground that is high already rises less, so the highest peaks stay in bounds
        const int64_t room = std::clamp<int64_t>(ONE - (base + o.rough - 150000) * ONE / 1000000, 300, ONE);
        rangeH = rangeH * room / ONE; rangeUp = rangeUp * room / ONE;
        o.height = base + o.rough + rangeH * 1000 / ONE - riftDip * 230000 / ONE - o.front * 90000 / ONE + riftUp * 60000 / ONE
                   + slideRidge * 150000 / ONE - slideCut * 110000 / ONE;
        o.uplift = std::max<int64_t>(0, plain + cont * plain / 65536 + rangeUp + riftUp * range / (ONE * 4) + slideRidge * range / (ONE * 3)) * (ONE - riftDip) / ONE
                   * (ONE - slideCut * 7 / 10) / ONE;
        if (!all) return o;

        // only on a rift's floor, its low parts first, in patches along the way
        o.lava = lava * 150000 / ONE - 100000 - std::clamp<int64_t>(o.rough / 2 + Wave(x, y, 5500, seed, 76) * 60000 / 32768, -45000, 80000);
        o.deep = base + mid * 60000 / 32768 + Wave(x, y, 27000, seed, 71) * 170000 / 32768;
        const int64_t ragged = (Wave(x, y, 7000, seed, 53) / 5 + Wave(x, y, 3500, seed, 51) / 4 + Wave(x, y, 1700, seed, 52) / 7) * edge / 100; // nothing finer: 400 m nodes would turn it into dots
        // the field rises slower between marble's and granite's thresholds: a baked rim about 1 km wide
        const int64_t g = core * 51000 / ONE - 13200 + ragged * Clamp01(core * 5) / ONE, rim = 21500;
        o.granite = g <= MARBLE_AT ? g : g < MARBLE_AT + rim ? MARBLE_AT + (g - MARBLE_AT) * (GRANITE_AT - MARBLE_AT) / rim : GRANITE_AT + g - MARBLE_AT - rim;

        // faults inside plates: straight in bent coordinates, 14 to 30 km long, fading at both ends
        const int64_t F = 34000, fi = FloorDiv(qx, F), fj = FloorDiv(qy, F);
        for (int64_t j = fj - 1; j <= fj + 1; ++j)
            for (int64_t i = fi - 1; i <= fi + 1; ++i) {
                const uint32_t r = Roll(seed, i, j, 30);
                if (r % 100 >= 45) continue;
                const int64_t cx = i * F + (int64_t)(Roll(seed, i, j, 31) >> 16) * F / 65536, cy = j * F + (int64_t)(Roll(seed, i, j, 32) >> 16) * F / 65536;
                int64_t ux, uy; Direction(r >> 27, ux, uy);
                const int64_t along = std::abs((qx - cx) * ux + (qy - cy) * uy) / ONE, across = ((qx - cx) * -uy + (qy - cy) * ux) / ONE;
                const int64_t half = 7000 + (r >> 8) % 8000;
                faults.add(across, -uy, ux, Smooth((half - along) * ONE / 4000) * 9 / 10, 25000 + (r >> 6) % 35000);
            }
        o.fault = std::clamp<int64_t>(faults.s1, -4000, 4000); o.faultw = faults.strength();
        // a shallow trough along a fault, so rivers find it (board 11622, 5)
        const int64_t trough = Bump(std::abs(faults.s1), 0, 700) * o.faultw / 1000;
        o.height -= trough * 35000 / ONE;
        o.uplift -= o.uplift * trough * 3 / (ONE * 10);
        o.bed += faults.shift + Wave(x, y, 40000, seed, 43) * 220000 / 32768 + Wave(x, y, 2500, seed, 44) * 12000 / 32768;
        return o;
    }

    void Flow(Vent& v, int lines) const {
        const int64_t thick = 30000 + v.height / 12; // mm of lava over the line
        for (int k = 0; k < lines; ++k) {
            int64_t dx, dy; Direction((v.roll >> 5) + k * 32 / lines, dx, dy);
            int64_t x = v.x + dx * v.radius / (2 * ONE), y = v.y + dy * v.radius / (2 * ONE);
            int64_t last = 1ll << 40; int still = 0; // mm, above any ground; steps without going down
            for (int step = 0; step < 32; ++step) {
                const int64_t here = At(x, y, false).height;
                if (here > last + thick || here < -30000) break; // it would have to climb: the valley is full; or the sea
                still = here < last ? 0 : still + 1;
                if (still > 3) break; // it lies in a hollow
                last = std::min(last, here);
                v.flow.push_back({ x, y, last + thick });
                const int64_t gx = At(x - 700, y, false).height - At(x + 700, y, false).height, gy = At(x, y - 700, false).height - At(x, y + 700, false).height;
                const int64_t len = std::max<int64_t>(1, Root40((gx / 16) * (gx / 16) + (gy / 16) * (gy / 16)) * 16);
                dx = dx / 2 + gx * ONE / len; dy = dy / 2 + gy * ONE / len; // downhill, with some of the way it had
                const int64_t d = std::max<int64_t>(1, Root40(dx * dx + dy * dy));
                x += dx * 500 / d; y += dy * 500 / d;
                if (std::abs(x - v.x) > VENT_REACH - 4000 || std::abs(y - v.y) > VENT_REACH - 4000) break;
            }
        }
    }

    // Every vent that can reach the box, the same ones and in the same order whatever the box.
    std::vector<Vent> Vents(int64_t x0, int64_t y0, int64_t x1, int64_t y1, bool flows) {
        std::vector<Vent> out;
        const int64_t m = VENT_REACH, far = m + 15000 + BEND; // far: a vent up to 14.5 km off its border, and the bend
        Hold(x0 - far, y0 - far, x1 + far, y1 + far);
        auto keep = [&](Vent& v, int lines) {
            if (v.x < x0 - m || v.x > x1 + m || v.y < y0 - m || v.y > y1 + m) return;
            v.height = std::min(v.height, std::max<int64_t>(180000, 850000 - At(v.x, v.y, false).height)); // low on high ground
            if (flows) Flow(v, lines);
            out.push_back(std::move(v));
        };
        for (int ja = 0; ja < h; ++ja) for (int ia = 0; ia < w; ++ia)
            for (int dj = 0; dj <= 2; ++dj) for (int di = dj ? -2 : 1; di <= 2; ++di) {
                if (ia + di < 0 || ia + di >= w || ja + dj >= h) continue;
                const Cell &a = cells[(size_t)ja * w + ia], &b = cells[(size_t)(ja + dj) * w + ia + di];
                if (a.same(b)) continue;
                const int64_t dx = a.x - b.x, dy = a.y - b.y, L = std::max<int64_t>(1, Root40(dx * dx + dy * dy));
                const int64_t nx = dx * ONE / L, ny = dy * ONE / L;
                for (int64_t k = -7; k <= 7; ++k) {
                    const uint32_t r = Roll(seed, a.i * 4096 + a.j, b.i * 4096 + b.j, 40 + (int)k + 7);
                    const int64_t t = k * 9500 + (int64_t)(r >> 16) * 5500 / 65536;
                    const int64_t qx = (a.x + b.x) / 2 - ny * t / ONE, qy = (a.y + b.y) / 2 + nx * t / ONE;
                    if (std::abs(qx - (x0 + x1) / 2) > (x1 - x0) / 2 + far || std::abs(qy - (y0 + y1) / 2) > (y1 - y0) / 2 + far) continue;
                    Near near[25]; int64_t low; Around(qx, qy, near, low);
                    const auto to = [&](const Cell& c) { const int64_t ex = qx - c.x, ey = qy - c.y; return Near{ &c, ex * ex + ey * ey, Root40(ex * ex + ey * ey) }; };
                    Pair p;
                    if (!Look(to(a), to(b), low, qx, qy, p) || p.past > 1500) continue; // not a real border here
                    Vent v; v.roll = r;
                    if (p.collide > 350 && r % 100 < 72) {
                        const int64_t in = p.over * (11500 + (int64_t)(r >> 9) % 3000);
                        v.height = (320 + p.collide * 150 / ONE + (r >> 7) % 200) * 1000; v.radius = 4200 + (r >> 10) % 2000; v.kind = kCollide;
                        Unbent(qx + nx * in / ONE, qy + ny * in / ONE, v.x, v.y);
                        keep(v, 3);
                    } else if (p.rift > 300 && r % 100 < 40) {
                        const int64_t in = (int64_t)(r >> 9) % 4000 - 2000 - PieceShift(PieceRoll(seed, p.roll, FloorDiv(t, PIECE)));
                        v.height = (180 + (r >> 7) % 160) * 1000; v.radius = 3000 + (r >> 10) % 1400; v.kind = kRift;
                        Unbent(qx + nx * in / ONE, qy + ny * in / ONE, v.x, v.y);
                        keep(v, 2);
                    }
                }
            }
        // hot spots: a row of volcanoes along the plate's movement; the older ones were carried on and are lower
        const int64_t H = 80000;
        for (int64_t j = FloorDiv(y0 - 2 * m, H) - 1; j <= FloorDiv(y1 + 2 * m, H) + 1; ++j)
            for (int64_t i = FloorDiv(x0 - 2 * m, H) - 1; i <= FloorDiv(x1 + 2 * m, H) + 1; ++i) {
                const uint32_t r = Roll(seed, i, j, 60);
                if (r % 100 >= 55) continue;
                const int64_t hx = i * H + (int64_t)(Roll(seed, i, j, 61) >> 16) * H / 65536, hy = j * H + (int64_t)(Roll(seed, i, j, 62) >> 16) * H / 65536;
                if (hx < x0 - 2 * m || hx > x1 + 2 * m || hy < y0 - 2 * m || hy > y1 + 2 * m) continue;
                int64_t bx, by; Bent(hx, hy, bx, by);
                Near near[25]; int64_t low; const int n = Around(bx, by, near, low);
                const Cell* own = near[0].c; for (int k = 0; k < n; ++k) if (near[k].d == low) { own = near[k].c; break; }
                const int64_t sp = std::max<int64_t>(1, Root40(own->vx * own->vx + own->vy * own->vy));
                for (int k = 0; k < 3; ++k) {
                    const uint32_t q = Roll(seed, i * 8 + k, j, 63);
                    Vent v; v.roll = q; v.kind = 5;
                    v.x = hx + own->vx * 6500 * k / sp + (int64_t)(q >> 20) * 2500 / 4096 - 1250; v.y = hy + own->vy * 6500 * k / sp + (int64_t)((q >> 8) & 4095) * 2500 / 4096 - 1250;
                    v.height = (520 - k * 160) * 1000; v.radius = 5200 - k * 700;
                    keep(v, 5 - k);
                }
            }
        return out;
    }
};

// The kinds of sediment by the depth of the old sea: deep shale, coastal, sandstone, limestone on the shelf, then old land.
inline int64_t Sequence(int64_t deep) { // mm -> the `seq` field
    static const int64_t at[8][2] = { { -260000, 0 }, { -90000, 14000 }, { 0, 34000 }, { 70000, 43690 }, { 150000, 58000 }, { 300000, 58000 }, { 400000, 43690 }, { 750000, 26000 } };
    if (deep <= at[0][0]) return at[0][1];
    for (int k = 1; k < 8; ++k) if (deep < at[k][0]) return at[k - 1][1] + (deep - at[k - 1][0]) * (at[k][1] - at[k - 1][1]) / (at[k][0] - at[k - 1][0]);
    return at[7][1];
}

} // namespace plates

inline void PlatesRock(const Tile& t) {
    using namespace plates;
    World world(t.seed, t.set);
    const int64_t x0 = t.i0 * t.cell, y0 = t.j0 * t.cell, x1 = x0 + (int64_t)(t.w - 1) * t.cell, y1 = y0 + (int64_t)(t.h - 1) * t.cell;
    const std::vector<Vent> vents = world.Vents(x0, y0, x1, y1, true);
    // which flow points can touch a square of 16 nodes
    constexpr int SQ = 16; constexpr int64_t WIDE = 3000; // m a flow spreads from its line
    struct Lava { int64_t x, y, level; };
    std::vector<Lava> lava; std::vector<const Vent*> cones;
    for (int by = 0; by < t.h; by += SQ)
        for (int bx = 0; bx < t.w; bx += SQ) {
            const int64_t sx0 = x0 + (int64_t)bx * t.cell, sy0 = y0 + (int64_t)by * t.cell, sx1 = sx0 + (int64_t)SQ * t.cell, sy1 = sy0 + (int64_t)SQ * t.cell;
            lava.clear(); cones.clear();
            for (const Vent& v : vents) {
                auto in = [&](int64_t x, int64_t y, int64_t r) { return x > sx0 - r && x < sx1 + r && y > sy0 - r && y < sy1 + r; };
                if (in(v.x, v.y, 20000)) cones.push_back(&v);
                if (!in(v.x, v.y, VENT_REACH)) continue;
                for (const Vent::P& p : v.flow) if (in(p.x, p.y, WIDE)) lava.push_back({ p.x, p.y, p.level });
            }
            for (int y = by; y < std::min(t.h, by + SQ); ++y)
                for (int x = bx; x < std::min(t.w, bx + SQ); ++x) {
                    const int64_t px = x0 + (int64_t)x * t.cell, py = y0 + (int64_t)y * t.cell;
                    const size_t c = (size_t)y * t.w + x;
                    const Spot s = world.At(px, py, true);
                    // lava over the ground, mm; a cone counts as lava all through
                    int64_t cover = -100000, cone = 0, vent = 20000;
                    if (!cones.empty()) {
                        const int64_t dent = Wave(px, py, 4200, t.seed, 72) * 380 / 32768 + Wave(px, py, 1500, t.seed, 73) * 160 / 32768;
                        for (const Vent* v : cones) {
                            const int64_t d = Root40((px - v->x) * (px - v->x) + (py - v->y) * (py - v->y));
                            vent = std::min(vent, d);
                            const int64_t f = ONE - d * (ONE + dent) / v->radius;
                            if (f > 0) cone = std::max(cone, v->height * f / ONE * f / ONE);
                        }
                    }
                    for (const Lava& p : lava) {
                        const int64_t ex = px - p.x, ey = py - p.y, d2 = ex * ex + ey * ey;
                        if (d2 < WIDE * WIDE) { const int64_t d = Root40(d2); cover = std::max(cover, p.level - s.height - d * 22 - d * d / 60); }
                    }
                    if (cone > 0) cover = std::max(cover, cone - 60000); // the foot is ash over the old rock
                    const int64_t rag = Wave(px, py, 6000, t.seed, 80) * 26000 / 32768 + Wave(px, py, 2800, t.seed, 81) * 24000 / 32768
                                        + Wave(px, py, 1300, t.seed, 74) * 14000 / 32768;
                    cover += rag;
                    int64_t height = s.height + cone;
                    if (cover > 0 && cone < cover) height = std::max(height, s.height + cover + 16000 * std::min<int64_t>(cover, 8000) / 8000); // a flow has an edge
                    cover = std::clamp<int64_t>(std::max(cover, s.lava + rag), -100000, 100000); // a rift's lava is its floor: it adds no height
                    const int64_t shelf = Bump(s.deep, 215000, 110000) * s.calm / ONE; // thick limestone: the middle of the old shelf, far from borders
                    const int64_t seq = Sequence(s.deep);
                    // board 11687: relief at 1 to 3 km, so parallel streams do not run as straight lines down a smooth ramp
                    if (t.set[5] && height > 0)
                        height += std::min<int64_t>(height, t.set[5] * 1000) * (TurnedNoise(px, py, 2400, t.seed + 91, 1) + TurnedNoise(px, py, 1100, t.seed + 92, 5) / 2) / 32768;
                    t.out(0)[c] = (int32_t)height;
                    t.out(1)[c] = (int32_t)(s.uplift + cone / 40); // or the rivers' steps would leave little of a cone
                    t.out(2)[c] = (int32_t)(1000 + Wave(px, py, 60000, t.seed, 4) * 700 / 32768);
                    t.out(3)[c] = (int32_t)s.bed;
                    t.out(4)[c] = (int32_t)s.granite;
                    t.out(5)[c] = (int32_t)(BASALT_AT + cover * 15000 / 100000);
                    t.out(6)[c] = (int32_t)(shelf * 26000 / ONE - 9000 + Wave(px, py, 3000, t.seed, 45) / 6);
                    t.out(7)[c] = (int32_t)(seq + (30000 - seq) * s.front / ONE * 3 / 4); // before a range: mixed with much sandstone
                    t.out(8)[c] = (int32_t)s.fault;
                    t.out(9)[c] = (int32_t)s.faultw;
                    t.out(10)[c] = (int32_t)s.border; t.out(11)[c] = s.kind; t.out(12)[c] = (int32_t)vent; t.out(13)[c] = s.plate;
                }
        }
}

// Settings: warp (percent), range (uplift of a head-on collision, mm a step), plain (uplift everywhere), sea (mm added to
// the start relief), edge (percent: ragged granite borders, as in rock400). Extra outputs, read by nothing yet: border (m to
// the nearest plate border), kind (its type, plates::Kind; not to be resampled), volcano (m to the nearest vent), plate (id).
inline Layer PlatesLayer() {
    Layer l; l.name = "plates400"; l.cell = 400; l.scope = Scope::World; l.cpu = PlatesRock;
    l.settings = { { "warp", 100 }, { "range", 21000 }, { "plain", 25000 }, { "sea", 90000 }, { "edge", 220 }, { "rough_m", 0 } };
    l.version = 3;
    l.out = { { "height", "mm" }, { "uplift", "mm/step" }, { "rain", "permille" } };
    for (int k = 0; k < kColumnFields; ++k) l.out.push_back({ kColumnName[k], k ? "field" : "mm bed" });
    l.out.push_back({ "border", "m" }); l.out.push_back({ "kind", "type" }); l.out.push_back({ "volcano", "m" }); l.out.push_back({ "plate", "id" });
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_PLATES_H
