#ifndef STACK_ROCK3D_RIVER_H
#define STACK_ROCK3D_RIVER_H

// (#2516, plan A3, docs/notes/terrain-a3-rock.md) OFFLINE PROTOTYPE, read by nothing in the game or the export. What the wear
// of rock3d_bricks.h needs to know of a site: the ground an export ends with (its last grid), and the river through it, place by
// place: water and flood level, the attack on either bank, what a block must weigh to stay. Whole numbers throughout.
// Flood = 10 x bankfull is chosen, not measured.
#include <array>
#include <cstdio>
#include <cstring>
#include <queue>
#include <string>
#include <vector>
#include "../bakedpreview_format.h"
#include "river_width.h"
#include "rock.h"

namespace stack::rock3d {

constexpr int CELL = 500; // mm

// Constant set 1, fixed before the first run.
struct Set {
    int K2 = 13;            // 2 K
    int flood = 10;         // x bankfull: chosen, not measured
    int cap = 1000;         // mm a round, before the weakness
    int bLeast = 256, bMost = 2048; // of 1024
    int friction = 15;      // Cf, permille
    int rounds = 8;
    int fallShare = 250;    // permille of the power
    int fallWhole = 7000, fallNone = 14000; // mm sideways; the same 14 m below the foot
    int support = 7;        // m
    int thickest = 8;       // cells (4 m)
    int joint = 5;          // cells
    int shields = 74;       // 0.074
    int cascade = 30000;    // mm per km
    int steep = 700;        // permille
    int slide = 24000;      // mm
    int runout = 30;        // m of river worked above and below the site
    // The wall step (page, section 8), off by default: then every bit is set 1's
    int wall = 0;           // rounds of dry weathering before the river's: 8, or 0 = no wall step
    int dry = 886;          // mm a round, before the weakness
    int bank = 6900;        // mm over 10 m: steeper is steep ground
    int fade = 5000;        // mm before the steep ground's upper end
    // The river page's rule (terrain-a3-river.md), off by default: then every bit is the wall step's or set 1's
    bool river = false;     // works only beside open places (Place::open), never on rock under the one level
    int openOver = 1000;    // mm over flood: the highest contact that opens a bank
    int openFade = 10;      // m of river from a closed place to full strength
    // The second round of the river page (its section 13), all off by default: then every bit is the first river run's
    bool bedEdge = false;   // the underside of a hard bed that stays lies at the bed's own boundary (stored samples only)
    int steepFade = 0;      // m of river from a place without steep ground to the full dry wear, inside the steep stretch; 0 = on or off
    int thin = 0;           // mm: a top that came down by less is the old ground again, full wear from twice that (stored samples only)
    bool even = false;      // the top's loss by its mean over 2 m where the two differ by what whole cells can make (stored samples only)
    // The ribs' cure (section 18 there), off by default: then every bit is as without it. Needs the wall step and the river page's rule.
    bool tops = false;      // every cell keeps the height its rock stands to; side faces are open from the neighbour's height up
    bool hang = false;      // with tops: a sample the bed-edge rule itself turned into rock goes back to air if it hangs on nothing (stored samples only)
    bool bare = false;      // for tests: what breaks is gone at once, so no scree ever lies
};

// Rock codes: 0 air, 1..6 the stack's rocks + 1 (the file's numbers), 7 and 8 the weak sandstone and limestone members.
constexpr int32_t kHard[9] = { 0, 1000, 900, 650, 550, 850, 150, WEAK_HARD, WEAK_HARD };
constexpr const char* kCodeName[9] = { "air", "granite", "basalt", "sandstone", "limestone", "marble", "shale", "weak sandstone", "weak limestone" };
constexpr uint8_t SHALE = kShale + 1, SANDSTONE = kSandstone + 1;

struct Ground {
    bakedfile::Grid g{};
    std::vector<int32_t> h, water, bed;
    std::vector<uint8_t> seq;
    std::vector<int8_t> massive;
    bool oneRock = false; // the control: all rock sandstone, 650

    bool load(const std::string& path) {
        FILE* f = fopen(path.c_str(), "rb");
        if (!f) return false;
        bakedfile::Header head;
        bool ok = fread(&head, sizeof head, 1, f) == 1 && head.magic == bakedfile::kMagic && head.version == bakedfile::kVersion && head.seqSteps == Sequences::STEPS && head.seqTall == Sequences::TALL;
        for (int s = 0; ok && s < Sequences::STEPS; ++s) {
            uint8_t row[Sequences::TALL];
            ok = fread(row, sizeof row, 1, f) == 1;
            for (int y = 0; ok && y < Sequences::TALL; ++y) ok = row[y] == Beds().type[s][y] + 1; // the same beds as this build's
        }
        for (int k = 0; ok && k < head.grids; ++k) {
            ok = fread(&g, sizeof g, 1, f) == 1;
            const size_t n = (size_t)g.w * g.h;
            h.resize(n); water.resize(n); bed.resize(n); seq.resize(n); massive.resize(n);
            ok = ok && fread(h.data(), 4, n, f) == n && fread(water.data(), 4, n, f) == n && fread(bed.data(), 4, n, f) == n && fread(seq.data(), 1, n, f) == n && fread(massive.data(), 1, n, f) == n;
        }
        fclose(f);
        return ok && g.cell == 2;
    }
    size_t node(int64_t xmm, int64_t ymm) const {
        const int64_t c = g.cell * 1000, i = FloorDiv(xmm - g.x0 * 1000ll + c / 2, c), j = FloorDiv(ymm - g.y0 * 1000ll + c / 2, c);
        return (size_t)(std::clamp<int64_t>(j, 0, g.h - 1) * g.w + std::clamp<int64_t>(i, 0, g.w - 1));
    }
    int32_t level(int64_t xmm, int64_t ymm) const { return water[node(xmm, ymm)]; }
    // BakedPreview::heightAt (Catmull-Rom) at the half metre (X, Y), exactly, rounded down to mm.
    int32_t height(int64_t X, int64_t Y) const {
        const int64_t u = X - g.x0 * 2ll, v = Y - g.y0 * 2ll, i = FloorDiv(u, 4), j = FloorDiv(v, 4);
        auto weights = [](int64_t k) { return std::array<int64_t, 4>{ -16 * k + 8 * k * k - k * k * k, 128 - 20 * k * k + 3 * k * k * k, 16 * k + 16 * k * k - 3 * k * k * k, k * k * k - 4 * k * k }; };
        const auto a = weights(u - i * 4), b = weights(v - j * 4);
        int64_t sum = 0;
        for (int q = 0; q < 4; ++q) {
            const size_t row = (size_t)std::clamp<int64_t>(j + q - 1, 0, g.h - 1) * g.w;
            for (int p = 0; p < 4; ++p) sum += b[q] * a[p] * h[row + (size_t)std::clamp<int64_t>(i + p - 1, 0, g.w - 1)];
        }
        return (int32_t)FloorDiv(sum, 128 * 128);
    }
    // The rock of a column of half metres: its bed offset between the nodes, the sequence and province of the nearest one.
    struct Col { int32_t bed; uint8_t seq; int8_t massive; };
    Col column(int64_t X, int64_t Y) const {
        const int64_t u = X - g.x0 * 2ll, v = Y - g.y0 * 2ll, i = std::clamp<int64_t>(FloorDiv(u, 4), 0, g.w - 2), j = std::clamp<int64_t>(FloorDiv(v, 4), 0, g.h - 2);
        const int64_t s = std::clamp<int64_t>(u - i * 4, 0, 4), t = std::clamp<int64_t>(v - j * 4, 0, 4);
        const size_t k = (size_t)(j * g.w + i), n = node(X * CELL, Y * CELL);
        const int64_t b = ((4 - s) * bed[k] + s * bed[k + 1]) * (4 - t) + ((4 - s) * bed[k + g.w] + s * bed[k + g.w + 1]) * t;
        return { (int32_t)FloorDiv(b, 16), seq[n], massive[n] };
    }
    uint8_t code(const Col& c, int64_t zmm) const {
        if (oneRock) return SANDSTONE;
        if (c.massive >= 0) return (uint8_t)c.massive;
        const int64_t tall = Sequences::TALL * 1000ll, z = zmm - c.bed;
        const int m = (int)((z - FloorDiv(z, tall) * tall) / 1000);
        const uint8_t r = (uint8_t)(Beds().type[c.seq][m] + 1);
        return Beds().hard[c.seq][m] == kHard[r] ? r : r == SANDSTONE ? 7 : 8;
    }
};

struct Fld { // a stored field (frame.cpp's file)
    int64_t i0 = 0, j0 = 0; int32_t w = 0, h = 0, cell = 1;
    std::vector<int32_t> v;
    bool load(const std::string& path) {
        FILE* f = fopen(path.c_str(), "rb");
        if (!f) return false;
        unsigned char b[56];
        bool ok = fread(b, sizeof b, 1, f) == 1;
        memcpy(&i0, b + 24, 8); memcpy(&j0, b + 32, 8); memcpy(&w, b + 40, 4); memcpy(&h, b + 44, 4); memcpy(&cell, b + 48, 4);
        ok = ok && w > 0 && h > 0 && w < 100000 && h < 100000;
        if (ok) { v.resize((size_t)w * h); ok = fread(v.data(), 4, v.size(), f) == v.size(); }
        fclose(f);
        return ok;
    }
    int32_t at(int64_t i, int64_t j) const { return v[(size_t)std::clamp<int64_t>(j - j0, 0, h - 1) * w + (size_t)std::clamp<int64_t>(i - i0, 0, w - 1)]; }
    int64_t lin(int64_t xmm, int64_t ymm) const {
        const int64_t c = cell * 1000ll, i = FloorDiv(xmm, c), j = FloorDiv(ymm, c), s = xmm - i * c, t = ymm - j * c;
        return FloorDiv((at(i, j) * (c - s) + at(i + 1, j) * s) / 100 * (c - t) + (at(i, j + 1) * (c - s) + at(i + 1, j + 1) * s) / 100 * t, c * c / 100);
    }
};
struct Fields { Fld area, down, height, wet;
    bool load(const std::string& dir) { return area.load(dir + "/rivers25.area.fld") && down.load(dir + "/rivers25.down.fld") && height.load(dir + "/rivers25.height.fld") && wet.load(dir + "/course10.water.fld"); }
};

struct Spot { int64_t x, y; }; // mm
inline int64_t Dist(const Spot& a, const Spot& b) { return (int64_t)Isqrt((uint64_t)((a.x - b.x) * (a.x - b.x) + (a.y - b.y) * (a.y - b.y))); }

struct Place { // every metre of the river's middle line
    Spot p{}; int32_t ux = 0, uy = 0; // along the flow, of 1024
    int64_t area = 0, fall = 0, half = 0, depth = 0; // 1000 m2, mm per km, dm, mm
    int64_t level = 0; // mm
    int32_t rate = 0;  // of 1024; > 0: against the bank right of the flow
    bool wet = true;
    std::array<int32_t, 2> open{ 1024, 1024 }; // strength on the left and the right bank, of 1024 (the river page's s)
    std::array<int32_t, 2> steep{ 1024, 1024 }; // the same for the dry wear alone: the ramp of the steep test (Ramp)
    int32_t factor(const Set& s, bool right) const { return std::clamp(1024 + (right ? rate : -rate), s.bLeast, s.bMost); }
    int64_t flood(const Set&) const { return level + depth * 2981 / 1000; } // 10^(3/5) - 1
    // mm a round before the weakness: K x (10 x flow x fall / width) x B
    int64_t attack(const Set& s, bool right) const {
        if (!wet) return 0;
        const int64_t p = area * fall / 1000 * s.flood * 5 / std::max<int64_t>(1, half) * s.K2 / 2 / 1000; // K P, mm (width = half dm / 5 m)
        return std::min<int64_t>(s.cap, p * factor(s, right) / 1024) * open[right] / 1024;
    }
};

// Steep ground on one straight way out from a place of the middle line, towards (dx, dy), mm: the first stretch in which every point lies
// between two points 10 m apart, the outer one more than `steep` higher, and that begins within `within` mm. In half metres out; -1: none.
struct Bank { int first = -1, end = -1; };
constexpr int REACH = 40, OUTER = 120; // m from the middle line: the river's reach; as far as steep ground is looked for
template <class H> int32_t HeightAt(const H& h, int64_t xmm, int64_t ymm) { // h(X, Y): the ground at half metres; between them straight
    const int64_t X = FloorDiv(xmm, CELL), Y = FloorDiv(ymm, CELL), s = xmm - X * CELL, t = ymm - Y * CELL;
    return (int32_t)FloorDiv((h(X, Y) * (CELL - s) + h(X + 1, Y) * s) * (CELL - t) + (h(X, Y + 1) * (CELL - s) + h(X + 1, Y + 1) * s) * t, (int64_t)CELL * CELL);
}
template <class H> Bank SteepBank(const H& h, const Spot& p, int64_t dx, int64_t dy, int steep, int within = REACH * 1000) {
    constexpr int TEN = 10000 / CELL, FAR = OUTER * 1000 / CELL;
    const int64_t d = std::max<int64_t>(1, (int64_t)Isqrt((uint64_t)(dx * dx + dy * dy)));
    std::array<int32_t, FAR + 1> v; int have = 0; Bank b;
    auto at = [&](int c) { for (; have <= c; ++have) v[(size_t)have] = HeightAt(h, p.x + dx * have * CELL / d, p.y + dy * have * CELL / d); return v[(size_t)c]; };
    for (int c = 0; c + TEN <= FAR && (b.first < 0 ? c * CELL <= within : c <= b.end + 1); ++c)
        if (at(c + TEN) - at(c) > steep) { if (b.first < 0) b.first = c; b.end = c + TEN; }
    return b;
}

struct SiteSpec { const char* name; Spot from, to; bool fall; Spot lip, foot; }; // m: chain nodes of rivers25

struct River {
    std::vector<Place> line; // 1 m apart
    int first = 0, last = 0; // the site, in `line`
    int lip = -1, foot = -1; int64_t footLevel = 0, drop = 0; // of the fall
    std::string error;

    bool find(const Fields& f, const Ground& gr, const SiteSpec& site, const Set& set) {
        const int w = f.area.w;
        auto next = [&](int k) { const int d = f.down.v[(size_t)k]; return d < 0 ? -1 : k + (d / 3 - 1) * w + d % 3 - 1; };
        std::vector<int> chain{ (int)(site.from.y / 25 * w + site.from.x / 25) };
        const int end = (int)(site.to.y / 25 * w + site.to.x / 25);
        while (chain.back() != end) { const int n = next(chain.back()); if (n < 0 || chain.size() > 400) { error = "the river does not run from one end to the other"; return false; } chain.push_back(n); }
        size_t a = 0, b = chain.size() - 1;
        for (int k = 0; k < 10; ++k) {
            int up = -1;
            for (int q = -1; q <= 1; ++q) for (int p = -1; p <= 1; ++p) { const int n = chain[0] + q * w + p; if ((p || q) && next(n) == chain[0] && (up < 0 || f.area.v[(size_t)n] > f.area.v[(size_t)up])) up = n; }
            if (up >= 0) { chain.insert(chain.begin(), up); ++a; ++b; }
            const int n = next(chain.back()); if (n >= 0) chain.push_back(n);
        }
        std::vector<Spot> node; for (int n : chain) node.push_back({ n % w * 25000ll, n / w * 25000ll });
        std::vector<Spot> p = channel(f.wet, node);
        if (p.empty()) { error = "no way along the channel"; return false; }
        for (int turn = 0; turn < 4; ++turn) { // onto the middle of the drawn channel
            p = spread(smooth(p, turn < 3 ? 3 : 1), 10000);
            if (turn < 3) { std::vector<Spot> q = p; for (size_t k = 0; k < p.size(); ++k) q[k] = middle(f.wet, p, k); p = q; }
        }
        std::vector<Place> tens(p.size());
        for (size_t k = 0; k < p.size(); ++k) {
            Place& t = tens[k]; t.p = p[k]; along(p, k, t.ux, t.uy);
            shape(f, chain, node, t);
            int32_t top = bakedfile::kNoLevel;
            for (int q = -6; q <= 6; ++q) top = std::max(top, gr.level(t.p.x - t.uy * q * 1000 / 1024, t.p.y + t.ux * q * 1000 / 1024));
            t.wet = top != bakedfile::kNoLevel; t.level = t.wet ? top : k ? tens[k - 1].level : 0;
        }
        rates(tens, set);
        auto near = [](const std::vector<Place>& l, const Spot& s) { int at = 0; for (int k = 1; k < (int)l.size(); ++k) if (Dist(l[k].p, s) < Dist(l[at].p, s)) at = k; return at; };
        first = near(tens, node[a]) * 10; last = near(tens, node[b]) * 10;
        for (size_t k = 0; k + 1 < tens.size(); ++k)
            for (int t = 0; t < 10; ++t) { // between two places everything goes over in a straight line
                const Place &u = tens[k], &v = tens[k + 1]; Place m = u;
                auto mix = [&](auto a0, auto b0) { return (decltype(a0))(a0 + (b0 - a0) * t / 10); };
                m.p = { mix(u.p.x, v.p.x), mix(u.p.y, v.p.y) }; m.ux = mix(u.ux, v.ux); m.uy = mix(u.uy, v.uy);
                m.area = mix(u.area, v.area); m.fall = mix(u.fall, v.fall); m.half = mix(u.half, v.half); m.depth = mix(u.depth, v.depth);
                m.level = mix(u.level, v.level); m.rate = mix(u.rate, v.rate);
                line.push_back(m);
            }
        if (site.fall) {
            lip = first; foot = near(line, { site.foot.x * 1000, site.foot.y * 1000 });
            footLevel = gr.level(site.foot.x * 1000, site.foot.y * 1000);
            if (footLevel == bakedfile::kNoLevel) { error = "no water at the fall's foot"; return false; }
            const int32_t top = gr.level(site.lip.x * 1000, site.lip.y * 1000); // both ends read at the middle of the channel
            if (top == bakedfile::kNoLevel) { error = "no water at the fall's lip"; return false; }
            drop = top - footLevel;
        }
        return true;
    }

    // The fall's own attack at place k, `square` mm2 beside the line, before the cap. Along the river, with the river page's rule: none from 14 m below the foot
    int64_t fallAt(const Set& s, int k, int64_t square) const {
        const Place& t = line[(size_t)k]; if (foot < 0 || k < lip || k > foot + s.fallNone / 1000 || !t.wet) return 0;
        auto fades = [&](int64_t d) -> int64_t { return d <= s.fallWhole ? 1024 : d >= s.fallNone ? 0 : (s.fallNone - d) * 1024 / (s.fallNone - s.fallWhole); };
        const int64_t a = t.area * s.flood * 5 * s.fallShare / 1000 * s.K2 / 2 / std::max<int64_t>(1, t.half) * fades((int64_t)Isqrt((uint64_t)square)) / 1024;
        return s.river ? a * fades((k - foot) * 1000ll) / 1024 : a;
    }
    // ... and at height v, mm a round: whole to a quarter of the drop over the foot, none from half of it
    int64_t fallOver(const Set& s, int64_t whole0, int64_t v) const {
        const int64_t up = v - footLevel, whole = drop / 4, none = drop / 2;
        return !whole0 || up <= 0 || up >= none ? 0 : std::min<int64_t>(s.cap, up <= whole ? whole0 : whole0 * (none - up) / (none - whole));
    }

private:
    static void along(const std::vector<Spot>& p, size_t k, int32_t& ux, int32_t& uy) {
        const Spot &a = p[k ? k - 1 : 0], &b = p[std::min(p.size() - 1, k + 1)];
        const int64_t d = std::max<int64_t>(1, Dist(a, b)); ux = (int32_t)((b.x - a.x) * 1024 / d); uy = (int32_t)((b.y - a.y) * 1024 / d);
    }
    // the cheapest way through course10's channel nodes: its loops lie up to 35 m off the 25 m chain
    static std::vector<Spot> channel(const Fld& wet, const std::vector<Spot>& chain) {
        auto wettest = [&](const Spot& s) {
            const int64_t ci = FloorDiv(s.x + 5000, 10000), cj = FloorDiv(s.y + 5000, 10000); int64_t least = INT64_MAX; std::pair<int64_t, int64_t> at{ ci, cj };
            for (int u = -3; u <= 3; ++u) for (int v = -3; v <= 3; ++v) {
                const int64_t c = wet.at(ci + u, cj + v) + 300 * Dist({ (ci + u) * 10000, (cj + v) * 10000 }, s) / 1000;
                if (c < least) { least = c; at = { ci + u, cj + v }; }
            }
            return at;
        };
        int64_t x0 = INT64_MAX, y0 = x0, x1 = INT64_MIN, y1 = x1;
        for (const Spot& s : chain) { x0 = std::min(x0, s.x / 10000 - 12); y0 = std::min(y0, s.y / 10000 - 12); x1 = std::max(x1, s.x / 10000 + 13); y1 = std::max(y1, s.y / 10000 + 13); }
        const int64_t W = x1 - x0 + 1, H = y1 - y0 + 1;
        std::vector<int64_t> cost((size_t)(W * H), INT64_MAX); std::vector<int64_t> back((size_t)(W * H), -1);
        const auto a = wettest(chain.front()), b = wettest(chain.back());
        const int64_t from = (a.second - y0) * W + a.first - x0, to = (b.second - y0) * W + b.first - x0;
        std::priority_queue<std::pair<int64_t, int64_t>, std::vector<std::pair<int64_t, int64_t>>, std::greater<>> heap;
        cost[(size_t)from] = 0; heap.push({ 0, from });
        while (!heap.empty()) {
            const auto [c, n] = heap.top(); heap.pop();
            if (n == to) break;
            if (c > cost[(size_t)n]) continue;
            for (int v = -1; v <= 1; ++v) for (int u = -1; u <= 1; ++u) {
                const int64_t i = n % W + u, j = n / W + v;
                if ((!u && !v) || i < 0 || j < 0 || i >= W || j >= H) continue;
                const int64_t q = wet.at(i + x0, j + y0), t = c + (u && v ? 1414 : 1000) * (q >= 0 ? 9000 + q : 1000 + (7000 + std::max<int64_t>(-7000, q)) / 7) / 1000;
                if (t < cost[(size_t)(j * W + i)]) { cost[(size_t)(j * W + i)] = t; back[(size_t)(j * W + i)] = n; heap.push({ t, j * W + i }); }
            }
        }
        std::vector<Spot> way;
        for (int64_t n = to; n >= 0; n = back[(size_t)n]) way.push_back({ (n % W + x0) * 10000, (n / W + y0) * 10000 });
        std::reverse(way.begin(), way.end());
        return way.size() > 3 && back[(size_t)to] >= 0 ? way : std::vector<Spot>{};
    }
    static std::vector<Spot> smooth(std::vector<Spot> p, int times) {
        while (times--) { std::vector<Spot> q = p; for (size_t k = 1; k + 1 < p.size(); ++k) q[k] = { (p[k - 1].x + 2 * p[k].x + p[k + 1].x) / 4, (p[k - 1].y + 2 * p[k].y + p[k + 1].y) / 4 }; p = q; }
        return p;
    }
    static std::vector<Spot> spread(const std::vector<Spot>& p, int64_t gap) {
        std::vector<Spot> out{ p[0] }; int64_t left = gap;
        for (size_t k = 0; k + 1 < p.size(); ++k) {
            const int64_t d = Dist(p[k], p[k + 1]); int64_t at = left;
            for (; at <= d && d; at += gap) out.push_back({ p[k].x + (p[k + 1].x - p[k].x) * at / d, p[k].y + (p[k + 1].y - p[k].y) * at / d });
            left = at - d;
        }
        return out;
    }
    static Spot middle(const Fld& wet, const std::vector<Spot>& p, size_t k) { // halfway between the channel's edges across the line
        int32_t ux, uy; along(p, k, ux, uy);
        auto in = [&](int q) { return q >= -15 && q <= 15 && wet.lin(p[k].x - uy * q * 1000ll / 1024, p[k].y + ux * q * 1000ll / 1024) < 0; };
        int near = 99;
        for (int q = 0; q <= 15 && near == 99; ++q) near = in(-q) ? -q : in(q) ? q : 99;
        if (near == 99) return p[k];
        int lo = near, hi = near; while (in(lo - 1)) --lo; while (in(hi + 1)) ++hi;
        return { p[k].x - uy * (lo + hi) * 500ll / 1024, p[k].y + ux * (lo + hi) * 500ll / 1024 };
    }
    static void shape(const Fields& f, const std::vector<int>& chain, const std::vector<Spot>& node, Place& t) {
        int n = 0; for (int k = 1; k < (int)node.size(); ++k) if (Dist(node[k], t.p) < Dist(node[n], t.p)) n = k;
        const int a = std::max(0, n - 4), b = std::min((int)node.size() - 1, n + 4);
        int64_t run = 0; for (int k = a; k < b; ++k) run += Dist(node[k], node[k + 1]);
        t.fall = std::clamp<int64_t>(((int64_t)f.height.v[(size_t)chain[a]] - f.height.v[(size_t)chain[b]]) * 1000000 / std::max<int64_t>(1, run), 300, 50000);
        t.area = f.area.v[(size_t)chain[n]];
        const int64_t asks = RiverShape::Asks(t.area, t.fall); t.half = RiverShape::Half(asks); t.depth = RiverShape::Depth(t.half, asks);
    }
    static void rates(std::vector<Place>& p, const Set& s) { // MovingRiver::sideways' sum over the bends upstream, without its noise
        int64_t sum = 0, norm = 0;
        for (size_t k = 1; k + 1 < p.size(); ++k) {
            const int64_t ax = p[k].p.x - p[k - 1].p.x, ay = p[k].p.y - p[k - 1].p.y, bx = p[k + 1].p.x - p[k].p.x, by = p[k + 1].p.y - p[k].p.y;
            const int64_t la = std::max<int64_t>(1, Dist(p[k - 1].p, p[k].p)), lb = std::max<int64_t>(1, Dist(p[k].p, p[k + 1].p));
            const int64_t bend = (ax * by - ay * bx) * 1024 / la * 64 / lb * p[k].half * 400 / (la + lb); // width / radius of 65536, > 0 to the left
            const int64_t x = std::min<int64_t>(8 * 65536, 2 * s.friction * la * 65536 / 1000 / p[k].depth);
            int64_t keep = 65536 - x / 16; for (int q = 0; q < 4; ++q) keep = keep * keep / 65536; // exp(-2 Cf la / depth)
            sum = bend + sum * keep / 65536; norm = 65536 + norm * keep / 65536;
            p[k].rate = (int32_t)((-bend + sum * 65536 / norm * 5 / 2) / 64);
        }
    }
};

} // namespace stack::rock3d

#endif // STACK_ROCK3D_RIVER_H
