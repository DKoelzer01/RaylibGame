#ifndef STACK_TWO_METRE_H
#define STACK_TWO_METRE_H

// (#2516 new stack, board 13335) PROTOTYPE, offline, off by default: stacksim --erode ... --two. The last steps of the 10 m
// pass (fine_erosion.h) once more, on 2 m nodes: from the pass's own ground before those steps, with the same rain, rise, cut,
// slides, creep, rock and, in the joined stage, the river's own lines of those steps. It REPLACES those steps, so nothing is
// worn twice: the 2 m ground averaged to 10 m has to be the finished 10 m ground, and that is measured. No layer reads it.
//
// What is new against the 10 m pass is one thing: BARE ground creeps less (TwoSettings::bare). Bare is what the stack's layers say:
// steeper than loose ground stands and without loose cover; dry; or freshly cut by the river. bare = 1000 is the control.
//
// UNITS as there: whole drainage units, at 2 m labelled by where the 2 m start ground's own water goes. The 10 m pass runs over
// all ground the wanted units touch, so every node that is read was worked. Integers throughout; one thread takes one unit.
#include "fine_erosion.h"

namespace stack {

struct TwoSettings {
    int box = 500; int64_t atX = 0, atY = 0; // m
    int last = 2;       // of the pass's steps
    int water = 8;      // floods, routings and cuts they are done in
    int sweeps = 120;   // of slides and creep they are done in: at 2 m creep needs 25 times as many as at 10 m to go as far
    int part = 8;       // parts of each of the river's steps: it shifts by up to half its width in one, and in one go that left a groove a step on every floor
    int falls = 40;     // sweeps in which the banks fall, per step of the river
    int bare = 100;     // permille: creep of bare ground against that of the same rock under soil. 1000: the control
    int steep = 600, soft = 50; // permille of slope over 12 m from which ground without loose cover is bare, and how far either side it comes in
    int cover = 100;    // mm of loose ground that count as cover
    int dry = 300;      // permille of rain: all bare; none by a third more
    int fresh = 300;    // mm taken off by the river or a falling bank in these steps: bare
    int span = 10;      // the beds a node sees, as FineSettings::span
    int corner = 400;   // m2, as FineSettings::corner, for a channel a node wide
    int closing = 8;    // sweeps over all ground at the end
    int soil = 0;       // 1: bare is what a soil depth says (soil.h), carried by the 10 m pass and on here; creep falls off with it
                        // smoothly, from the soil's own to `bare`. steep, soft, cover, dry and fresh are then not used
                        // 2: the same, but the soil is a still map of the finished 10 m ground (Soil::Still): nothing wears it
    int soilrain = 0;   // mm a year for that map alone. 0: the stack's rain
    int link = 0;       // 1: a traced link's floor is read falling evenly from 10 m node to 10 m node (see Linked)
    int trees = 0;      // years in which falling trees turn all covered ground over once. 0: none fall (see Fall)
    int check = 0;      // 1: other thread counts, unit order and box, compared
    std::string name = "two";
    bool set(const std::string& n, const std::string& v) {
        const int x = atoi(v.c_str());
        if (n == "name") { name = v; return true; } if (n == "x") { atX = x; return true; } if (n == "y") { atY = x; return true; }
        const std::pair<const char*, int*> known[] = { { "box", &box }, { "last", &last }, { "water", &water }, { "sweeps", &sweeps }, { "falls", &falls }, { "part", &part }, { "bare", &bare }, { "steep", &steep }, { "soft", &soft }, { "cover", &cover }, { "dry", &dry }, { "fresh", &fresh }, { "span", &span }, { "corner", &corner }, { "closing", &closing }, { "soil", &soil }, { "soilrain", &soilrain }, { "link", &link }, { "trees", &trees }, { "check", &check } };
        for (const auto& [k, to] : known) if (n == k) { *to = x; return x >= 0 && (n != "last" && n != "water" && n != "sweeps" ? true : x > 0); }
        return false;
    }
};

struct TwoMetre {
    static constexpr int kCell = 2, kN = 5; // m; 2 m nodes to a 10 m one
    enum : uint8_t { kLand = 0, kHeld = 1, kOut = 2, kNone = 9 };
    TwoSettings t; FineSettings f; FineInputs in; uint64_t seed = 0; int threads = 1; bool backwards = false;
    FineErosion ten;                    // the 10 m pass over all the ground that is read
    // soil 2: the still map over the 10 m pass's window, mm. Worked in squares that lie fixed in the world, each with a margin
    // round it, so a node gets the same value in any window. kStill: what the pass's box needs beyond the 2 m window for that.
    static constexpr int kTile = 64, kRound = 64, kStill = kTile + kRound + 4;
    std::vector<int32_t> map10; double tMap = 0;
    void still() {
        const double t0 = FineErosion::now();
        map10.assign((size_t)ten.W * ten.D, 0);
        const int64_t x0 = FloorDiv(FloorDiv(i0, kN) - 2, kTile), x1 = FloorDiv(FloorDiv(i0 + W, kN) + 3, kTile), y0 = FloorDiv(FloorDiv(j0, kN) - 2, kTile), y1 = FloorDiv(FloorDiv(j0 + D, kN) + 3, kTile);
        const int across = (int)(x1 - x0 + 1), side = kTile + 2 * kRound;
        ParallelCells((size_t)across * (y1 - y0 + 1), threads, [&](size_t n) {
            const int64_t ti = (x0 + (int64_t)(n % across)) * kTile, tj = (y0 + (int64_t)(n / across)) * kTile;
            std::vector<int32_t> z((size_t)side * side), rain(z.size());
            for (int y = 0; y < side; ++y) for (int x = 0; x < side; ++x) {
                const int64_t i = ti - kRound + x, j = tj - kRound + y; const size_t g = ten10(i, j), c = (size_t)y * side + x;
                z[c] = ten.type[g] == kOut ? ten.level[g] : ten.h[g]; rain[c] = t.soilrain ? t.soilrain : Smooth(*in.Ra, i * 10, j * 10);
            }
            const std::vector<int32_t> got = Soil::Still(side, side, 10, z, rain);
            for (int y = 0; y < kTile; ++y) for (int x = 0; x < kTile; ++x) {
                const int64_t i = ti + x - ten.i0, j = tj + y - ten.j0; if (i >= 0 && j >= 0 && i < ten.W && j < ten.D) map10[(size_t)j * ten.W + i] = got[(size_t)(y + kRound) * side + x + kRound];
            }
        });
        tMap = FineErosion::now() - t0;
    }
    std::vector<uint8_t> fixed10;       // its outlets that never move
    std::vector<int32_t> from10;        // the ground before the replayed steps, water at its level
    int64_t i0 = 0, j0 = 0; int W = 0, D = 0, bx = 0, by = 0, bw = 0, bh = 0; // the window and the box in it, 2 m nodes
    std::vector<int32_t> start, h, sed, level, label, area, bare, soil; std::vector<uint8_t> type;
    struct Unit { int32_t label; int x0, y0, x1, y1; size_t nodes; uint64_t hash; bool cutOff; };
    std::vector<Unit> units; size_t worked = 0;
    double tTen = 0, tLabels = 0, tClose = 0, wall = 0, cpu[6] = {}; // wall s; thread s: inputs, river, flood, route and sum, cut, slides

    // Catmull-Rom through the 10 m nodes (g), held between the four round the place; beside an outlet plain bilinear. x, y: 2 m nodes.
    template <class G, class P> static int32_t Between(int64_t x, int64_t y, G&& g, P&& plain) {
        const int64_t i = FloorDiv(x, kN), j = FloorDiv(y, kN), u = x - i * kN, v = y - j * kN;
        if (!u && !v) return g(i, j);
        const int64_t a = g(i, j), b = g(i + 1, j), c = g(i, j + 1), d = g(i + 1, j + 1);
        bool near = false; for (int q = -1; q <= 2 && !near; ++q) for (int p = -1; p <= 2; ++p) near |= plain(i + p, j + q);
        if (near) return (int32_t)(((a * (kN - u) + b * u) * (kN - v) + (c * (kN - u) + d * u) * v) / (kN * kN));
        auto weights = [](int64_t k, int64_t (&w)[4]) { w[0] = -k * (5 - k) * (5 - k); w[1] = 250 - 25 * k * k + 3 * k * k * k; w[2] = 25 * k + 20 * k * k - 3 * k * k * k; w[3] = k * k * k - 5 * k * k; }; // of 250
        // for t = k / 5: w0 = -t(1-t)^2/2, w1 = (2 - 5tt + 3ttt)/2, w2 = (t + 4tt - 3ttt)/2, w3 = (ttt - tt)/2
        int64_t wx[4], wy[4], sum = 0; weights(u, wx); weights(v, wy);
        for (int q = 0; q < 4; ++q) { int64_t row = 0; for (int p = 0; p < 4; ++p) row += wx[p] * g(i + p - 1, j + q - 1); sum += wy[q] * row; }
        return (int32_t)std::clamp(sum / 62500, std::min({ a, b, c, d }), std::max({ a, b, c, d }));
    }
    size_t ten10(int64_t i, int64_t j) const { return (size_t)std::clamp<int64_t>(j - ten.j0, 0, ten.D - 1) * ten.W + std::clamp<int64_t>(i - ten.i0, 0, ten.W - 1); }
    size_t nearest10(int64_t x, int64_t y) const { return ten10(FloorDiv(x + 2, kN), FloorDiv(y + 2, kN)); }
    // THE TRACED LINKS (link 1). Between knows nothing of which node drains to which, so along a link its floor did not fall evenly:
    // a sill at every node. Here the error on the link's line, at its fifths, against the straight fall from node height to node
    // height, is taken off the reading beside it: whole on the line, none 10 m across (on a diagonal at the two side nodes, 7 m), so
    // no 10 m node moves. Of two links the one whose line is nearer, then the one with more water.
    static constexpr int32_t kTraced = 10000; // m2
    template <class G, class P> int32_t Linked(int64_t x, int64_t y, G&& g, P&& plain) const {
        const int32_t read = Between(x, y, g, plain);
        if (!t.link) return read;
        const int64_t i = FloorDiv(x, kN), j = FloorDiv(y, kN);
        int64_t far = INT64_MAX, a = 0, b = 0, tenth = 0; int32_t most = 0; int dx = 0, dy = 0, u = 0;
        for (int64_t q = j - 1; q <= j + 2; ++q) for (int64_t p = i - 1; p <= i + 2; ++p) {
            if (p < ten.i0 || q < ten.j0 || p >= ten.i0 + ten.W || q >= ten.j0 + ten.D) continue;
            const size_t c = ten10(p, q); const int k = ten.flow[c];
            if (k == 255 || ten.type[c] == kOut || ten.area[c] < kTraced) continue;
            const int ex = FineErosion::kDx[k], ey = FineErosion::kDy[k]; const bool slant = ex && ey;
            const int64_t rx = x - p * kN, ry = y - q * kN, along = (rx * ex + ry * ey) * (slant ? 1 : 2), across = std::abs(rx * ey - ry * ex); // along: tenths of the link
            if (along < 0 || along > 10 || across >= kN) continue;
            const int64_t d = across * (slant ? 1414 : 2000); // mm from the line
            if (d > far || (d == far && ten.area[c] <= most)) continue;
            far = d; most = ten.area[c]; a = p; b = q; dx = ex; dy = ey; tenth = along; u = (int)(across * 1000 / kN);
        }
        if (far == INT64_MAX) return read;
        const int64_t from = g(a, b), to = g(a + dx, b + dy);
        auto error = [&](int64_t f) { return Between(a * kN + f * dx, b * kN + f * dy, g, plain) - (from * (kN - f) + to * f) / kN; }; // at the fifth f
        const int64_t e = (error(tenth / 2) + error((tenth + 1) / 2)) / 2; // a diagonal's nodes beside the line stand at odd tenths
        const int64_t w = 1000000000 - 3000 * (int64_t)u * u + 2 * (int64_t)u * u * u; // 1 - 3u2 + 2u3, of 1e9
        return (int32_t)(read - e * w / 1000000000);
    }
    int32_t finished(int64_t x, int64_t y) const { // the finished 10 m ground at a 2 m node
        return Linked(x, y, [&](int64_t i, int64_t j) { const size_t g = ten10(i, j); return ten.type[g] == kOut ? ten.level[g] : ten.h[g]; }, [&](int64_t i, int64_t j) { return ten.type[ten10(i, j)] == kOut; });
    }
    static int32_t Smooth(const Field& a, int64_t x, int64_t y) { return a.spline(x, y); } // m

    bool load(const FineInputs& from, const Config& cfg) {
        in = from; seed = cfg.seed; threads = cfg.threads;
        const double t0 = FineErosion::now();
        const int64_t c0x = FloorDiv(t.atX - t.box / 2, 10), c0y = FloorDiv(t.atY - t.box / 2, 10); const int n = t.box / 10 + 1;
        { // which units does the box touch, and what do they cover
            FineErosion look; look.s = f; if (!look.load(from, c0x, c0y, n, n, seed, threads)) return false;
            int x0 = look.bx, y0 = look.by, x1 = look.bx + n, y1 = look.by + n;
            for (const auto& u : look.units) { x0 = std::min(x0, u.x0); y0 = std::min(y0, u.y0); x1 = std::max(x1, u.x1); y1 = std::max(y1, u.y1); if (u.cutOff) printf("%s: a unit reaches over the window\n", t.name.c_str()); }
            const int more = 60; x0 -= more; y0 -= more; x1 += more; y1 += more;
            ten.s = f; ten.s.soil = t.soil == 1; ten.keepFrom = std::max(0, f.steps - t.last); ten.backwards = backwards;
            i0 = (look.i0 + x0) * kN; j0 = (look.j0 + y0) * kN; W = (x1 - x0) * kN + 1; D = (y1 - y0) * kN + 1;
            const int e = t.soil == 2 ? kStill : 0; // the pass alone over more ground, for the still map
            if (!ten.load(from, look.i0 + x0 - e, look.j0 + y0 - e, x1 - x0 + 1 + 2 * e, y1 - y0 + 1 + 2 * e, seed, threads)) return false;
        }
        bx = (int)(c0x * kN - i0); by = (int)(c0y * kN - j0); bw = bh = t.box / kCell + 1;
        fixed10.resize(ten.type.size()); for (size_t g = 0; g < fixed10.size(); ++g) fixed10[g] = ten.type[g] == kOut && !(f.river && ten.wet0[g]);
        ten.run();
        // the pass's closing sweeps, on the ground the replay starts from: creep over the units' borders, as the finished ground has had it
        ten.h.swap(ten.keepH); ten.sed.swap(ten.keepSed); ten.close(); ten.h.swap(ten.keepH); ten.sed.swap(ten.keepSed);
        from10 = ten.keepH; for (size_t g = 0; g < from10.size(); ++g) if (fixed10[g]) from10[g] = ten.level[g];
        tTen = FineErosion::now() - t0;
        if (t.soil == 2) still();
        const double t1 = FineErosion::now();
        const size_t N = (size_t)W * D;
        start.assign(N, 0); level.assign(N, 0); label.assign(N, 0); type.assign(N, kLand);
        ParallelCells(N, threads, [&](size_t c) {
            const int64_t x = i0 + (int64_t)(c % W), y = j0 + (int64_t)(c / W), i = FloorDiv(x + 2, kN), j = FloorDiv(y + 2, kN); const size_t g = ten10(i, j);
            start[c] = Linked(x, y, [&](int64_t a, int64_t b) { return from10[ten10(a, b)]; }, [&](int64_t a, int64_t b) { return fixed10[ten10(a, b)] != 0; });
            label[c] = ten.label[g];
            // the drawn channels by their own edge, not by the 10 m nodes
            const bool drawn = in.Wa->at(i, j) < 0;
            bool out = fixed10[g] && !drawn; size_t to = g;
            if (!out && in.Wa->spline(x * kCell, y * kCell) < 0) {
                int64_t best = INT64_MAX;
                for (int64_t b = j - 1; b <= j + 1; ++b) for (int64_t a = i - 1; a <= i + 1; ++a) { const size_t o = ten10(a, b); if (!fixed10[o]) continue; const int64_t d = (a * kN - x) * (a * kN - x) + (b * kN - y) * (b * kN - y); if (d < best) { best = d; to = o; } }
                out = best != INT64_MAX;
            }
            if (out) { type[c] = kOut; level[c] = ten.level[to]; label[c] = ten.label[to]; }
        });
        if (f.river && !ten.keepLines.empty()) { // the moving channel where it is at the start
            River r; r.draw(ten.keepLines[0], i0, j0, W, D, ten.river.reach());
            for (size_t c = 0; c < N; ++c) if (r.wet(c) && type[c] != kOut) { type[c] = kOut + 1; level[c] = r.z[c]; label[c] = ten.mine_; }
        }
        // labels as FineErosion::load has them
        {
            std::vector<int32_t> fill(N), fifo(N), order(N); std::vector<uint8_t> seen(N, 0); RadixQueue q; size_t m = 0, head = 0, tail = 0;
            for (size_t c = 0; c < N; ++c) if (type[c] >= kOut) { fill[c] = level[c]; seen[c] = 1; q.push(level[c], (int32_t)c); }
            while (head < tail || !q.empty()) {
                int32_t c; if (head < tail && (q.empty() || fill[fifo[head]] <= q.top())) c = fifo[head++]; else c = q.pop();
                order[m++] = c; const int x = c % W, y = c / W;
                for (int k = 0; k < 8; ++k) {
                    const int u = x + FineErosion::kDx[k], v = y + FineErosion::kDy[k]; if (u < 0 || v < 0 || u >= W || v >= D) continue;
                    const size_t o = (size_t)v * W + u; if (seen[o]) continue;
                    seen[o] = 1; if (start[o] <= fill[c] + 1) { fill[o] = fill[c] + 1; fifo[tail++] = (int32_t)o; } else { fill[o] = start[o]; q.push(start[o], (int32_t)o); }
                }
            }
            for (size_t i = 0; i < m; ++i) {
                const int32_t c = order[i]; if (type[c] >= kOut) continue;
                const int x = c % W, y = c / W; int64_t best = 0; int32_t to = c;
                for (int k = 0; k < 8; ++k) { const int u = x + FineErosion::kDx[k], v = y + FineErosion::kDy[k]; if (u < 0 || v < 0 || u >= W || v >= D) continue; const int32_t o = v * W + u; const int64_t w = ((int64_t)fill[c] - fill[o]) * (k < 4 ? 1414 : 1000); if (w > best) { best = w; to = o; } }
                label[c] = label[to];
            }
        }
        for (size_t c = 0; c < N; ++c) if (type[c] > kOut) type[c] = kLand; // the moving channel is its unit's to change
        std::map<int32_t, Unit> found; const int ring = t.closing + 2;
        for (int y = by - ring; y < by + bh + ring; ++y) for (int x = bx - ring; x < bx + bw + ring; ++x) { const size_t c = (size_t)y * W + x; if (type[c] != kOut) found[label[c]] = { label[c], W, D, -1, -1, 0, 0, false }; }
        for (int y = 0; y < D; ++y) for (int x = 0; x < W; ++x) {
            const size_t c = (size_t)y * W + x; if (type[c] == kOut) continue;
            auto it = found.find(label[c]); if (it == found.end()) continue;
            Unit& u = it->second; u.x0 = std::min(u.x0, x); u.x1 = std::max(u.x1, x); u.y0 = std::min(u.y0, y); u.y1 = std::max(u.y1, y); ++u.nodes;
            if (!x || !y || x == W - 1 || y == D - 1) u.cutOff = true;
        }
        for (const auto& [l, u] : found) { units.push_back(u); worked += u.nodes; }
        std::sort(units.begin(), units.end(), [](const Unit& a, const Unit& b) { return a.nodes != b.nodes ? a.nodes > b.nodes : a.label < b.label; });
        if (backwards) std::reverse(units.begin(), units.end());
        h = start; sed.assign(N, 0); area.assign(N, 0); bare.assign(N, 0); if (t.soil) soil.assign(N, 0);
        tLabels = FineErosion::now() - t1;
        return true;
    }

    // The river of one of its steps on 2 m nodes: dm to the line, level, half width and depth, as MovingRiver::draw has them.
    struct River {
        std::vector<int32_t> d, z, half, deep; int w = 0;
        bool wet(size_t c) const { return d[c] != INT32_MAX && d[c] < half[c]; }
        void draw(const std::vector<MovingRiver::Point>& line, int64_t i0, int64_t j0, int w_, int h, int64_t reach) {
            constexpr int64_t U = MovingRiver::U, C = kCell * 10; w = w_; const size_t N = (size_t)w * h;
            d.assign(N, INT32_MAX); z.resize(N); half.resize(N); deep.resize(N);
            for (size_t k = 0; k + 1 < line.size(); ++k) {
                const auto &a = line[k], &b = line[k + 1];
                const int64_t ax = a.x * 10 / U, ay = a.y * 10 / U, vx = b.x * 10 / U - ax, vy = b.y * 10 / U - ay, len2 = std::max<int64_t>(1, vx * vx + vy * vy), dA = MovingRiver::Depth(a), dB = MovingRiver::Depth(b);
                const int64_t x1 = std::max<int64_t>(0, FloorDiv(std::min(ax, ax + vx) - reach, C) - i0), x2 = std::min<int64_t>(w - 1, FloorDiv(std::max(ax, ax + vx) + reach, C) + 1 - i0);
                const int64_t y1 = std::max<int64_t>(0, FloorDiv(std::min(ay, ay + vy) - reach, C) - j0), y2 = std::min<int64_t>(h - 1, FloorDiv(std::max(ay, ay + vy) + reach, C) + 1 - j0);
                for (int64_t y = y1; y <= y2; ++y) for (int64_t x = x1; x <= x2; ++x) {
                    const int64_t px = (i0 + x) * C - ax, py = (j0 + y) * C - ay, u = std::clamp<int64_t>(px * vx + py * vy, 0, len2), qx = px - vx * u / len2, qy = py - vy * u / len2, d2 = qx * qx + qy * qy;
                    if (d2 > reach * reach) continue;
                    const size_t c = (size_t)(y * w + x); const int32_t e = (int32_t)Root40(d2);
                    if (e < d[c]) { d[c] = e; z[c] = (int32_t)(a.z + (int64_t)(b.z - a.z) * u / len2); half[c] = RiverWidth() ? (int32_t)((a.half + (int64_t)(b.half - a.half) * u / len2) / 64) : a.half / 64; deep[c] = (int32_t)(RiverWidth() ? dA + (dB - dA) * u / len2 : dA); }
                }
            }
        }
    };
    static int64_t Stand(int32_t hard, int32_t loose) { return FineErosion::Stand(hard, loose) * kCell / FineErosion::kCell; }
    int32_t hardAt(const Column& k, int32_t z, int64_t face) const { return RockHard(k, z, (int)std::max<int64_t>(t.span, face / 200)); }
    // Creep to a neighbour per sweep, 1/65536 of the fall: as far in a given time as the 10 m pass's, so times (10 / 2)^2. bare: 0 to 1024
    int64_t creepOf(int32_t hard, int32_t loose, int32_t bareness) const {
        const int64_t whole = (1200 - (int64_t)(loose > 500 ? 100 : hard)) * f.creep * 64 / 1000 * kN * kN;
        return whole * t.last / ((int64_t)f.steps * t.sweeps) * (1024 * 1000 - (int64_t)bareness * (1000 - t.bare)) / (1024 * 1000);
    }

    void work(Unit& u, double (&tm)[6]) {
        double t0 = FineErosion::mine(); auto lap = [&](int k) { const double b = FineErosion::mine(); tm[k] += b - t0; t0 = b; };
        const int X = u.x0 - 1, Y = u.y0 - 1, w = u.x1 - u.x0 + 3, d = u.y1 - u.y0 + 3; const size_t N = (size_t)w * d;
        const bool mover = f.river && u.label == ten.mine_;
        std::vector<uint8_t> ty(N, kNone), seen(N), before; std::vector<int32_t> z(N, 0), z2, lo(N, 0), cells, seeds, strip, idx(N, -1), ground, taken;
        std::vector<std::pair<int32_t, int64_t>> comes;
        for (int y = 0; y < d; ++y) for (int x = 0; x < w; ++x) {
            const int gx = X + x, gy = Y + y; if (gx < 0 || gy < 0 || gx >= W || gy >= D) continue;
            const size_t c = (size_t)y * w + x, g = (size_t)gy * W + gx;
            if (type[g] == kOut) { ty[c] = kOut; z[c] = level[g]; } else if (label[g] == u.label) { ty[c] = kLand; z[c] = start[g]; idx[c] = (int32_t)cells.size(); cells.push_back((int32_t)c); }
        }
        const size_t M = cells.size(); const int nb[8] = { 1, -1, w, -w, w + 1, w - 1, -w + 1, -w - 1 };
        std::vector<Column> col(M); std::vector<int32_t> up(M), own(M), wetness(M), len(M * 8, 0), wt(M * 8, 0), hard(M), stand(M), crp(M), bar(M, 0), rm(M, 0); std::vector<uint8_t> isSeed(N, 0);
        auto spot = [&](int64_t i, int64_t j, int64_t& a, int64_t& b) { const uint32_t q = Hash32(seed ^ 0x2a2a51d7ull ^ ((uint64_t)i * 0x8da6b343u) ^ ((uint64_t)j * 0xd8163841ull << 24)); a = (int64_t)(q & 0xffff) * 801 / 65536 - 400; b = (int64_t)(q >> 16) * 801 / 65536 - 400; };
        for (size_t m = 0; m < M; ++m) {
            const int32_t c = cells[m]; const int64_t i = i0 + X + c % w, j = j0 + Y + c / w, px = i * kCell, py = j * kCell; const size_t g10 = nearest10(i, j);
            int32_t* to = &col[m].bed; for (int q = 0; q < kColumnFields; ++q) to[q] = Smooth(*in.F[q], px, py);
            wetness[m] = Smooth(*in.Ra, px, py); own[m] = (int32_t)((int64_t)kCell * kCell * wetness[m]); // 1/1000 m2
            up[m] = Between(i, j, [&](int64_t a, int64_t b) { return ten.keepRise[ten10(a, b)]; }, [](int64_t, int64_t) { return true; });
            lo[c] = std::max(0, Between(i, j, [&](int64_t a, int64_t b) { return ten.keepSed[ten10(a, b)]; }, [](int64_t, int64_t) { return true; }));
            if (f.edge && !mover) { const int64_t e = in.Wa->spline(px, py); if (e >= 0 && e < 3000 && ten.type[g10] != kNone) rm[m] = Rim(e / kCell); }
            int64_t ax, ay, ox, oy; spot(i, j, ax, ay);
            const uint64_t id = ((uint64_t)i * 0x9e3779b1u) ^ ((uint64_t)j << 32) ^ 0x2222ull;
            for (int k = 0; k < 8; ++k) {
                const int o = c + nb[k]; if (ty[o] == kNone) continue;
                spot(i + FineErosion::kDx[k], j + FineErosion::kDy[k], ox, oy);
                const int64_t vx = FineErosion::kDx[k] * 1000 + ox - ax, vy = FineErosion::kDy[k] * 1000 + oy - ay;
                len[m * 8 + k] = (int32_t)std::max<int64_t>(200, Root40(vx * vx + vy * vy)); wt[m * 8 + k] = (int32_t)((256 + (int64_t)(Hash32(seed ^ (id * 8 + k)) & 511)) * 65536 / len[m * 8 + k]);
                if (ty[o] == kOut && !isSeed[o]) { isSeed[o] = 1; seeds.push_back(o); }
            }
        }
        const std::vector<int32_t> rm0(rm), always(seeds);
        std::vector<int32_t> so(t.soil ? N : 0, 0), prev(t.soil ? N : 0, 0), rs(t.soil ? N : 0, 0); // soil, the ground a step ago, this step's uplift
        if (t.soil) for (int32_t c : cells) { prev[c] = z[c]; so[c] = std::max(0, Between(i0 + X + c % w, j0 + Y + c / w, [&](int64_t a, int64_t b) { return t.soil == 2 ? map10[ten10(a, b)] : ten.keepSoil[ten10(a, b)]; }, [](int64_t, int64_t) { return true; })); }
        z2 = z;
        River river; MovingRiver law; int lineAt = 0; // `law`: only its settings and floodTop are used
        if (mover) {
            law.s = ten.river.s; law.seed = seed; ground = z; taken.assign(N, 0); before.assign(N, 0);
            for (const auto& [g, a] : ten.inflow) { const int64_t x = (ten.i0 + g % ten.W) * kN - i0 - X, y = (ten.j0 + g / ten.W) * kN - j0 - Y; if (x > 0 && y > 0 && x < w - 1 && y < d - 1 && idx[y * w + x] >= 0) comes.push_back({ (int32_t)(y * w + x), a }); }
            if (getenv("STACK_PROBE")) for (size_t k = 0; k < ten.keepLines.size(); ++k) for (const auto& e : ten.keepLines[k]) printf("LINE %zu step %d %.1f %.1f z %d\n", k, ten.keepSteps[k], (double)e.x / MovingRiver::U, (double)e.y / MovingRiver::U, (int)e.z);
            river.draw(ten.keepLines[0], i0 + X, j0 + Y, w, d, ten.river.reach()); lineAt = 1;
            for (int32_t c : cells) if (river.wet(c)) { before[c] = 1; ground[c] = bed(river, c); }
            if (t.soil) for (int32_t c : cells) prev[c] = ground[c];
        }
        auto face = [&](const std::vector<int32_t>& a, int32_t c) { auto at = [&](int o) { return (int64_t)(ty[o] == kNone ? a[c] : a[o]); }; return std::max(std::abs(at(c + 1) - at(c - 1)), std::abs(at(c + w) - at(c - w))); };
        // which ground is bare, 0 to 1024 (see TwoSettings)
        auto bareAt = [&](size_t m) {
            const int32_t c = cells[m]; const int x = c % w, y = c / w; int64_t v = 0;
            if (t.soil) return (int32_t)std::llround(1024 * Soil::Rock(so[c]));
            if (lo[c] < t.cover) {
                auto at = [&](int a, int b) { int p = x, q = y; for (int k = 0; k < 3; ++k) { const int o = (q + b) * w + p + a; if (p + a < 0 || q + b < 0 || p + a >= w || q + b >= d || ty[o] == kNone) break; p += a; q += b; } return std::pair<int64_t, int>(z[(size_t)q * w + p], std::abs(p - x) + std::abs(q - y)); };
                const auto [e, ne] = at(1, 0); const auto [o, no] = at(-1, 0); const auto [a, na] = at(0, 1); const auto [s, ns] = at(0, -1);
                const int64_t gx = (e - o) / (std::max(1, ne + no) * kCell), gy = (a - s) / (std::max(1, na + ns) * kCell), g = (int64_t)Isqrt((uint64_t)(gx * gx + gy * gy)); // permille
                v = std::clamp<int64_t>((g - t.steep + t.soft) * 1024 / std::max(1, 2 * t.soft), 0, 1024);
            }
            v = std::max(v, std::clamp<int64_t>((int64_t)(t.dry * 4 / 3 - wetness[m]) * 1024 / std::max(1, t.dry / 3), 0, 1024));
            if (mover && taken[c] >= t.fresh) v = 1024;
            return (int32_t)v;
        };
        auto refresh = [&](bool look) { for (size_t m = 0; m < M; ++m) { const int32_t c = cells[m]; if (ty[c] == kOut) continue; hard[m] = hardAt(col[m], z[c], face(z, c)); stand[m] = (int32_t)Stand(hard[m], lo[c]); if (look) bar[m] = bareAt(m); crp[m] = (int32_t)creepOf(hard[m], lo[c], bar[m]); if (mover && f.floor && lo[c] > 500 && river.d[c] != INT32_MAX && floorAt(c, X, Y, w)) crp[m] = (int32_t)((int64_t)crp[m] * ten.river.s.creep / 100); } };
        std::vector<int32_t> fill(N, 0), fifo(N), order(N), r1(N, -1), r2(N, -1), l1(N, 0), l2(N, 0), part(N, 0); std::vector<int64_t> ar(N, 0); size_t n = 0;
        lap(0);
        for (int step = 0; step <= t.water; ++step) {
            if (mover && step < t.water) {
                const int lines = (int)ten.keepLines.size() - 1, end = 1 + lines * (step + 1) / t.water;
                for (size_t m = 0; m < M; ++m) { const int32_t c = cells[m]; if (!river.wet(c)) { ground[c] += share(up[m], step); if (t.soil) rs[c] = (int32_t)share(up[m], step); } }
                for (; lineAt < end; ++lineAt) {
                    turn(river, law, lineAt, X, Y, w, d, cells, idx, ty, ground, lo, taken, before, z2, col, hard, strip, nb);
                    if (getenv("STACK_PROBE")) for (int q = 2; q <= 8; q += 3) for (int o = -20; o <= 40; o += 4) { // print only: sections over the ridge
                        const double L = std::hypot(77.0, 142.0), ux = 77 / L, uy = 142 / L; const int64_t i = std::llround((5759 + 77 * q / 10.0 + uy * o) / 2), j = std::llround((15149 + 142 * q / 10.0 - ux * o) / 2);
                        const int64_t x = i - i0 - X, y = j - j0 - Y; if (x < 0 || y < 0 || x >= w || y >= d) continue; const size_t c = (size_t)(y * w + x); if (idx[c] < 0) continue;
                        printf("SEC line %d q %d o %d d %d half %d z %d g %d lo %d before %d floor %d\n", lineAt, q, o, river.d[c], river.half[c], river.z[c], ground[c], lo[c], before[c], (int)floorAt((int32_t)c, X, Y, w));
                    }
                }
            }
            if (mover) {
                seeds = always;
                for (size_t m = 0; m < M; ++m) {
                    const int32_t c = cells[m]; const bool wet = river.wet(c), close = river.d[c] != INT32_MAX, left = !wet && close && ground[c] < river.z[c] + MovingRiver::Bar(river.half[c]) - 200 && floorAt(c, X, Y, w);
                    ty[c] = wet ? kOut : left ? kHeld : kLand; rm[m] = f.edge && !wet && close && river.d[c] < river.half[c] + 30 ? Rim((river.d[c] - river.half[c]) * 50) : 0; z[c] = z2[c] = wet ? river.z[c] : ground[c]; if (wet) seeds.push_back(c);
                }
            }
            lap(1);
            std::fill(seen.begin(), seen.end(), 0); RadixQueue q; n = 0; size_t head = 0, tail = 0;
            for (int32_t c : seeds) { fill[c] = z[c]; seen[c] = 1; q.push(z[c], c); }
            while (head < tail || !q.empty()) {
                int32_t c; if (head < tail && (q.empty() || fill[fifo[head]] <= q.top())) c = fifo[head++]; else c = q.pop();
                order[n++] = c;
                for (int k = 0; k < 8; ++k) {
                    const int64_t o = (int64_t)c + nb[k]; if (o < 0 || o >= (int64_t)N || seen[o] || ty[o] > kHeld) continue;
                    if (ty[c] == kOut && std::abs((int)(o % w) - (int)(c % w)) > 1) continue;
                    seen[o] = 1; if (z[o] <= fill[c] + 1) { fill[o] = fill[c] + 1; fifo[tail++] = (int32_t)o; } else { fill[o] = z[o]; q.push(z[o], (int32_t)o); }
                }
            }
            lap(2);
            for (size_t m = 0; m < M; ++m) {
                const int32_t c = cells[m]; ar[c] = own[m]; r1[c] = r2[c] = -1; part[c] = 1024; if (ty[c] == kOut) continue;
                const int32_t *W8 = &wt[m * 8], *L8 = &len[m * 8]; int64_t best = 0; int pick = -1;
                for (int k = 0; k < 8; ++k) { if (!L8[k]) continue; const int64_t v = ((int64_t)fill[c] - fill[c + nb[k]]) * W8[k]; if (v > best) { best = v; r1[c] = c + nb[k]; l1[c] = L8[k]; pick = k; } }
                if (pick < 0) continue;
                static const int beside[8][2] = { { 4, 6 }, { 5, 7 }, { 4, 5 }, { 6, 7 }, { 0, 2 }, { 1, 2 }, { 0, 3 }, { 1, 3 } };
                int64_t second = 0; int k2 = -1; for (int k : beside[pick]) { if (!L8[k]) continue; const int64_t v = ((int64_t)fill[c] - fill[c + nb[k]]) * W8[k]; if (v > second) { second = v; k2 = k; } }
                if (k2 >= 0) { r2[c] = c + nb[k2]; l2[c] = L8[k2]; part[c] = (int32_t)(1024 - second / ((best + second) / 1024 + 1)); }
            }
            for (const auto& [c, a] : comes) ar[c] += a * 1000;
            for (size_t i = n; i-- > 0;) { const int32_t c = order[i]; if (ty[c] == kOut || r1[c] < 0) continue; const int64_t a1 = r2[c] < 0 ? ar[c] : ar[c] / 1024 * part[c]; ar[r1[c]] += a1; if (r2[c] >= 0) ar[r2[c]] += ar[c] - a1; }
            for (int32_t c : seeds) ar[c] = 0;
            lap(3);
            if (step == t.water) break;
            refresh(false);
            for (size_t i = 0; i < n; ++i) { // the cut, downstream first
                const int32_t c = order[i]; if (ty[c] != kLand || r1[c] < 0) continue;
                const int32_t m = idx[c]; const int64_t was = z[c] + (mover ? 0 : share(up[m], step));
                if (t.soil && !mover) rs[c] = (int32_t)(was - z[c]);
                if (fill[c] > z[c] + 1) { const int32_t to = (int32_t)std::min<int64_t>(fill[c], was + (fill[c] - z[c]) * t.last / (4 * t.water)); lo[c] += std::max<int32_t>(0, (int32_t)(to - was)); z[c] = to; continue; }
                const int64_t F = power(ar, c, r1[c] - c, w) * f.cut * (1300 - hard[m]) / 1000000 * 65536 / f.steps * t.last / t.water; // times 1 / length in mm
                int64_t f1 = F / ((int64_t)kCell * l1[c]), f2 = 0, low1 = z[r1[c]], low2 = 0;
                if (low1 >= was) f1 = 0;
                if (r2[c] >= 0) { low2 = z[r2[c]]; f1 = f1 * part[c] / 1024; f2 = low2 >= was ? 0 : F / ((int64_t)kCell * l2[c]) * (1024 - part[c]) / 1024; }
                const int64_t to = (was * 65536 + f1 * low1 + f2 * low2) / (65536 + f1 + f2);
                lo[c] = (int32_t)std::max<int64_t>(0, lo[c] + to - was); z[c] = (int32_t)to;
                if (t.corner && ar[c] >= (int64_t)t.corner * 1000) {
                    const int s = r1[c] - c, dx = r1[c] % w - c % w; if (!dx || s == dx) continue;
                    const int a = c + dx, b = c + s - dx, low = z[a] != z[b] ? (z[a] < z[b] ? a : b) : std::min(a, b);
                    if (ty[a] == kNone || ty[b] == kNone || ty[low] != kLand || z[low] <= z[c]) continue;
                    lo[low] = std::max(0, lo[low] - (z[low] - z[c])); z[low] = z[c];
                }
            }
            lap(4);
            refresh(true);
            for (int k = t.sweeps * step / t.water; k < t.sweeps * (step + 1) / t.water; ++k) {
                if (t.trees) fell(k, X, Y, w, cells, idx, ty, z, lo, ar, bar, wetness, hard, nb);
                sweep(cells, idx, ty, z, z2, lo, stand, crp, rm, nb);
            }
            if (mover) for (int32_t c : cells) if (ty[c] != kOut) ground[c] = z[c];
            lap(5);
            if (t.soil == 1) for (size_t m = 0; m < M; ++m) {
                const int32_t c = cells[m], g = mover ? ground[c] : z[c];
                if (ty[c] == kOut) so[c] = 0;
                else {
                    auto at = [&](int o) { return (int64_t)(ty[o] == kNone ? z[c] : z[o]); }; const int64_t gx = at(c + 1) - at(c - 1), gy = at(c + w) - at(c - w);
                    so[c] = Soil::Step(so[c], (int64_t)g - prev[c] - rs[c], wetness[m], (int64_t)Isqrt((uint64_t)(gx * gx + gy * gy)) / (2 * kCell), ar[c] / 1000, kCell, Soil::Years(f.creep) / f.steps * t.last / t.water);
                }
                prev[c] = g; rs[c] = 0;
            }
        }
        if (mover) for (int32_t c : cells) if (river.wet(c)) z[c] = ground[c];
        if (f.outlet) outlets(cells, order, n, ty, z, lo, fill, r1, nb, w);
        uint64_t v = 1469598103934665603ull;
        for (size_t m = 0; m < M; ++m) {
            const int32_t c = cells[m]; const size_t g = (size_t)(Y + c / w) * W + X + c % w;
            h[g] = z[c]; sed[g] = lo[c]; area[g] = (int32_t)std::min<int64_t>(ar[c] / 1000, INT32_MAX); bare[g] = bar[m]; if (t.soil) { soil[g] = so[c]; v = FineErosion::mix(v, so[c]); } v = FineErosion::mix(FineErosion::mix(FineErosion::mix(v, z[c]), lo[c]), ar[c]);
            if (mover && river.wet(c)) { bare[g] = -1; level[g] = river.z[c]; } // under the moving river
        }
        u.hash = v;
    }
    // THE CUT ON A NODE THAT IS NOT 10 m WIDE. The 10 m pass takes K sqrt(A) S off a strip a node wide, A all the water that crosses it.
    // The same formula on 2 m nodes takes off a fifth of that in a channel and less than half on an even slope, and the ground then stood
    // 0.9 m over the finished one. So the same volume is taken off per metre of way, and each node has the share of it that its share of
    // the water is: over the 10 m across the flow, 5 nodes of 2 m or 7 of 1.4. In 1/1000 m, 1000 sqrt(A) times 10 m / node width x share.
    int64_t power(const std::vector<int64_t>& ar, int32_t c, int link, int w) const {
        const int dx = (link + w + 1) % w - 1, dy = (link - dx) / w; int64_t all = ar[c]; auto add = [&](int x, int y) { const int64_t o = (int64_t)c + y * w + x; if (o >= 0 && o < (int64_t)ar.size()) all += ar[o]; };
        const bool slant = dx && dy;
        if (!slant) for (int k : { -2, -1, 1, 2 }) add(dy * k, dx * k);
        else { add(dx, 0); add(0, dy); add(dx, -dy); add(-dx, dy); add(2 * dx, -dy); add(-dx, 2 * dy); }
        if (all <= 0) return 0;
        return (int64_t)Isqrt((uint64_t)all * 1000) * (slant ? 7071 : 5000) / 1000 * (ar[c] * 1024 / all) / 1024;
    }
    static int32_t Rim(int64_t e) { return e > 1500 ? 0 : (int32_t)std::max<int64_t>(200, e); } // 1/1000 node
    int64_t share(int32_t all, int step) const { return (int64_t)all * (step + 1) / t.water - (int64_t)all * step / t.water; }
    static int32_t bed(const River& r, int32_t c) { const int64_t a = r.half[c], e = r.d[c]; return (int32_t)(r.z[c] - r.deep[c] * (a * a - e * e) / std::max<int64_t>(1, a * a)); }
    bool floorAt(int32_t c, int X, int Y, int w) const { // was the river ever here, by the 10 m run
        const size_t g = nearest10(i0 + X + c % w, j0 + Y + c / w); const int64_t x = ten.i0 + (int64_t)(g % ten.W) - ten.river.i0, y = ten.j0 + (int64_t)(g / ten.W) - ten.river.j0;
        return x >= 0 && y >= 0 && x < ten.river.W && y < ten.river.D && ten.river.was[(size_t)y * ten.river.W + x];
    }
    // One of the river's own steps: its bed, the bar and silt it leaves (MovingRiver::channel), then the banks fall.
    void turn(River& r, MovingRiver& law, int k, int X, int Y, int w, int d, const std::vector<int32_t>& cells, const std::vector<int32_t>& idx, std::vector<uint8_t>& ty, std::vector<int32_t>& g, std::vector<int32_t>& lo, std::vector<int32_t>& taken, std::vector<uint8_t>& before,
              std::vector<int32_t>& g2, const std::vector<Column>& col, std::vector<int32_t>& hard, std::vector<int32_t>& strip, const int (&nb)[8]) const {
        const int64_t reach = ten.river.reach(); River old, now; std::swap(old, r); now.draw(ten.keepLines[k], i0 + X, j0 + Y, w, d, reach); r = now;
        const int parts = std::max(1, t.part);
        for (int part = 1; part <= parts; ++part) {
        if (part < parts) for (int32_t c : cells) { // between the two drawings; where the river went at one go (a cut-off), as it is now
            const bool goes = old.d[c] != INT32_MAX && now.d[c] != INT32_MAX && std::abs(old.d[c] - now.d[c]) < now.half[c];
            auto mid = [&](const std::vector<int32_t>& a, const std::vector<int32_t>& b) { return goes ? (int32_t)(a[c] + ((int64_t)b[c] - a[c]) * part / parts) : b[c]; };
            r.d[c] = mid(old.d, now.d); r.z[c] = mid(old.z, now.z); r.half[c] = mid(old.half, now.half); r.deep[c] = mid(old.deep, now.deep);
        } else r = now;
        strip.clear();
        for (int32_t c : cells) {
            if (r.d[c] == INT32_MAX) { before[c] = 0; continue; }
            const int64_t half = r.half[c], e = r.d[c]; if (e < half + 600) strip.push_back(c);
            if (e < half) { const int32_t b = bed(r, c); lo[c] = std::max(0, lo[c] + b - g[c]); taken[c] += std::max(0, g[c] - b); g[c] = b; before[c] = 1; continue; }
            law.step = ten.keepSteps[k] - 1; const int64_t past = law.floodTop(half, r.deep[c]); law.step = ten.keepSteps[k]; const int64_t top = r.z[c] + past + (law.floodTop(half, r.deep[c]) - past) * part / parts; // the bar behind the channel: up to the floods as there, but no steeper from the water's edge than loose ground stands, so it is done only when
            // the river is some metres off. Built at one go, as on 10 m nodes, its edge fell back into the water and stayed low: a groove a step
            const bool off = before[c] && e < 3 * half; if (!off || g[c] >= top) before[c] = 0;
            if (getenv("STACK_PROBE") && k >= 13 && k <= 22) for (int o = -4; o <= 20; o += 8) { // print only: the top a left node is built up to
                const double L = std::hypot(77.0, 142.0); if (i0 + X + c % w == std::llround((5759 + 38.5 + 142 / L * o) / 2) && j0 + Y + c / w == std::llround((15149 + 71 - 77 / L * o) / 2))
                    printf("TOP line %d part %d of %d o %d off %d g %d top %lld slopeTo %lld kept %d\n", k, part, parts, o, (int)off, g[c], (long long)top, (long long)(r.z[c] + (e - half) * 60), (int)before[c]);
            }
            if (g[c] >= top) continue;
            const int64_t rate = std::max<int64_t>(1024, ((int64_t)law.s.silt * 1024) >> std::min<int64_t>((e - half) / (2 * half), 12)) * std::max<int64_t>(0, reach - e) / reach;
            const int64_t add = off ? std::max<int64_t>(0, std::min(top, r.z[c] + (e - half) * 60) - g[c]) : std::min<int64_t>(top - g[c], (top - g[c]) * rate * 400 / law.s.steps / (1024 * 1024 * parts));
            g[c] += (int32_t)add; lo[c] += (int32_t)add; taken[c] = 0;
        }
        for (int32_t c : strip) { hard[idx[c]] = hardAt(col[idx[c]], g[c], 0); }
        for (int q = t.falls * (part - 1) / parts; q < t.falls * part / parts; ++q) {
            for (int32_t c : strip) {
                int64_t v = 0; if (r.wet(c)) { g2[c] = g[c]; continue; }
                for (int k2 = 0; k2 < 8; ++k2) {
                    const int o = c + nb[k2]; if (ty[o] == kNone || idx[o] < 0 || r.d[o] == INT32_MAX) continue;
                    const bool shore = f.edge && r.wet(o); const int64_t e = (int64_t)g[c] - (shore ? std::max(g[o], r.z[o]) : g[o]);
                    if (e > 0) v -= shore ? FineErosion::shed(e, Stand(hard[idx[c]], lo[c]), 0, k2, 0, Rim((r.d[c] - r.half[c]) * 50)) : FineErosion::give(e, Stand(hard[idx[c]], lo[c]), 0, k2);
                    else if (e < 0 && r.d[o] < r.half[o] + 600) v += FineErosion::give(-e, Stand(hard[idx[o]], lo[o]), 0, k2);
                }
                g2[c] = (int32_t)(g[c] + v);
            }
            for (int32_t c : strip) { const int32_t by = g2[c] - g[c]; lo[c] = std::max(0, lo[c] + by); if (by < 0) taken[c] -= by; g[c] = g2[c]; }
        }
        }
    }
    // TREE THROW. A tree that falls lifts its root plate out and drops it a node further on: two nodes lose what the two beside them get, so
    // nothing is made or lost, and the slides, creep, water and later trees work on it like on any ground. It is part of what moves soil
    // down a slope. Chance says only when and where, by world node and sweep; the ground says the rest: no trees where it is dry or bare,
    // none in a channel or on a floor just left, thinner plates on hard rock, and the steeper the slope, the more of them fall downhill.
    mutable std::atomic<int64_t> felled{ 0 }, dug{ 0 }, tried{ 0 }, stood{ 0 }, rocky{ 0 }; // counts for the report
    void fell(int sweepNo, int X, int Y, int w, const std::vector<int32_t>& cells, const std::vector<int32_t>& idx, const std::vector<uint8_t>& ty, std::vector<int32_t>& z, std::vector<int32_t>& lo, const std::vector<int64_t>& ar,
              const std::vector<int32_t>& bar, const std::vector<int32_t>& wetness, const std::vector<int32_t>& hard, const int (&nb)[8]) const {
        const double years = Soil::Years(f.creep) / f.steps * t.last / t.sweeps; // of a sweep
        const int64_t chance = std::llround(std::min(1.0, years * kCell * kCell / (8.0 * t.trees)) * 4294967296.0); // a pit is 8 m2
        auto grows = [&](int32_t c) { return ty[c] == kLand && idx[c] >= 0 && ar[c] < 2000000; }; // under 2000 m2 of water
        int64_t all = 0, sum = 0, rock = 0, fell = 0, mm = 0;
        for (size_t m = 0; m < cells.size(); ++m) {
            const int32_t c = cells[m]; if (!grows(c)) continue;
            const uint64_t at = seed * 0x9e3779b97f4a7c15ull ^ (((uint64_t)((i0 + X + c % w) & 0xffffff) << 40) | ((uint64_t)((j0 + Y + c / w) & 0xffffff) << 16) | (uint64_t)sweepNo);
            const int64_t stands = std::clamp<int64_t>((int64_t)(wetness[m] - t.dry) * 1024 / std::max(1, t.dry / 3), 0, 1024) * (1024 - bar[m]) / 1024;
            ++all; sum += stands; rock += hard[m];
            if ((int64_t)Hash32(at) * 1024 >= chance * stands) continue;
            const uint32_t r = Hash32(at ^ 0x7ee5fa11ull << 13);
            int way = r & 7; int64_t steep = 0; int down = -1;
            for (int k = 0; k < 8; ++k) { const int o = c + nb[k]; if (ty[o] == kNone) continue; const int64_t e = ((int64_t)z[c] - z[o]) * 1000 / (k < 4 ? 2000 : 2828); if (e > steep) { steep = e; down = k; } }
            if (down >= 0 && (int64_t)(r >> 3 & 1023) < steep * 2) way = down;
            const int go = nb[way], dx = (go + w + 1) % w - 1, dy = (go - dx) / w, side = way < 4 ? (dx ? w : 1) : (r >> 13 & 1) ? dx : dy * w;
            const int32_t pit[2] = { c, c + side }, heap[2] = { c + go, c + side + go };
            if (!grows(pit[1]) || !grows(heap[0]) || !grows(heap[1])) continue;
            const int32_t deep = (int32_t)((200 + (int64_t)(r >> 14 & 1023) * 200 / 1023) * (1300 - hard[m]) / 1300); // mm
            ++fell; mm += deep;
            for (int q = 0; q < 2; ++q) { z[pit[q]] -= deep; lo[pit[q]] = std::max(0, lo[pit[q]] - deep); z[heap[q]] += deep; lo[heap[q]] += deep; }
        }
        felled += fell; dug += mm; tried += all; stood += sum; rocky += rock;
    }
    void sweep(const std::vector<int32_t>& cells, const std::vector<int32_t>& idx, const std::vector<uint8_t>& ty, std::vector<int32_t>& z, std::vector<int32_t>& z2, std::vector<int32_t>& lo, const std::vector<int32_t>& stand, const std::vector<int32_t>& crp, const std::vector<int32_t>& rm, const int (&nb)[8]) const {
        for (size_t m = 0; m < cells.size(); ++m) {
            const int32_t c = cells[m]; if (ty[c] == kOut) continue;
            int64_t v = 0;
            for (int q = 0; q < 8; ++q) {
                const int o = c + nb[q]; if (ty[o] == kNone) continue;
                const int64_t e = (int64_t)z[c] - z[o];
                if (e > 0) v -= ty[o] == kOut ? FineErosion::shed(e, stand[m], crp[m], q, f.bend, rm[m]) : FineErosion::give(e, stand[m], crp[m], q, f.bend); else if (e < 0 && ty[o] != kOut) v += FineErosion::give(-e, stand[idx[o]], crp[idx[o]], q, f.bend);
            }
            z2[c] = (int32_t)(z[c] + v);
        }
        for (int32_t c : cells) if (ty[c] != kOut) { lo[c] = std::max(0, lo[c] + z2[c] - z[c]); z[c] = z2[c]; }
    }
    // A hollow left at the end runs over, as in the 10 m pass: its rim is cut along the way it leaves, over as many metres as there.
    void outlets(const std::vector<int32_t>&, const std::vector<int32_t>& order, size_t n, const std::vector<uint8_t>& ty, std::vector<int32_t>& z, std::vector<int32_t>& lo, const std::vector<int32_t>& fill, const std::vector<int32_t>& r1, const int (&nb)[8], int w) const {
        auto dig = [&](int32_t c, int32_t to) { if (ty[c] == kLand && z[c] > to) { lo[c] = std::max(0, lo[c] - (z[c] - to)); z[c] = to; } };
        for (size_t i = 0; i < n; ++i) {
            const int32_t c = order[i]; if (ty[c] != kLand || fill[c] <= z[c] + 20 || r1[c] < 0) continue;
            bool pit = true; for (int k = 0; k < 8 && pit; ++k) { const int o = c + nb[k]; pit = ty[o] == kNone || z[o] > z[c] || (z[o] == z[c] && o > c); }
            if (!pit) continue;
            int32_t o = r1[c]; int far = 1; bool way = true;
            while (way && ty[o] != kOut && z[o] >= z[c]) { way = ty[o] == kLand && r1[o] >= 0 && ++far <= f.outlet * kN; o = r1[o]; }
            if (!way) continue;
            const int32_t from = std::max(z[c], z[o]), down = from - z[o]; int32_t a = c;
            for (int k = 1; a != o; ++k) {
                const int32_t b = r1[a]; const int s = b - a, dx = b % w - a % w, to = from - (int32_t)((int64_t)down * k / far);
                if (b != o) dig(b, to);
                if (dx && s != dx) { const int e = a + dx, g = a + s - dx, q = z[e] != z[g] ? (z[e] < z[g] ? e : g) : std::min(e, g); if (ty[e] != kNone && ty[g] != kNone) dig(q, std::max(z[a], to)); }
                a = b;
            }
        }
    }
    void close() { // over the units' borders; what creep brings into a stream it carries off
        const double t0 = FineErosion::now(); const int ring = t.closing + 1, X = bx - ring, Y = by - ring, w = bw + 2 * ring, d = bh + 2 * ring; const size_t N = (size_t)w * d;
        std::vector<int32_t> z(N), st(N, 0), cr(N, 0), to; std::vector<uint8_t> ty(N);
        auto at = [&](size_t g) { return type[g] == kOut || bare[g] < 0 ? level[g] : h[g]; };
        ParallelCells(N, threads, [&](size_t c) {
            const size_t g = (size_t)(Y + (int)(c / w)) * W + X + c % w; ty[c] = type[g] == kOut || bare[g] < 0 ? kOut : kLand; z[c] = at(g); if (ty[c] == kOut) return;
            const int64_t px = (i0 + X + (int64_t)(c % w)) * kCell, py = (j0 + Y + (int64_t)(c / w)) * kCell, face = std::max(std::abs((int64_t)at(g + 1) - at(g - 1)), std::abs((int64_t)at(g + W) - at(g - W)));
            Column k; int32_t* q = &k.bed; for (int a = 0; a < kColumnFields; ++a) q[a] = Smooth(*in.F[a], px, py);
            const int32_t hard = hardAt(k, z[c], face); st[c] = (int32_t)Stand(hard, sed[g]); cr[c] = (int32_t)creepOf(hard, sed[g], bare[g]);
        });
        to = z;
        for (int k = 1; k <= t.closing; ++k) {
            ParallelCells(N, threads, [&](size_t c) {
                const int x = (int)(c % w), y = (int)(c / w); if (x < k || y < k || x >= w - k || y >= d - k || ty[c] == kOut) return;
                int64_t v = 0;
                for (int q = 0; q < 8; ++q) { const size_t o = (size_t)(y + FineErosion::kDy[q]) * w + x + FineErosion::kDx[q]; if (ty[o] == kOut) continue; const int64_t e = (int64_t)z[c] - z[o]; if (e > 0) v -= FineErosion::give(e, st[c], cr[c], q, f.bend); else if (e < 0) v += FineErosion::give(-e, st[o], cr[o], q, f.bend); }
                const size_t g = (size_t)(Y + y) * W + X + x; to[c] = (int32_t)(z[c] + (f.stream && area[g] >= f.stream ? std::min<int64_t>(v, 0) : v));
            });
            z = to;
        }
        for (size_t c = 0; c < N; ++c) if (ty[c] != kOut) { const size_t g = (size_t)(Y + (int)(c / w)) * W + X + c % w; sed[g] = std::max(0, sed[g] + z[c] - h[g]); h[g] = z[c]; }
        tClose = FineErosion::now() - t0;
    }
    void run() {
        const double t0 = FineErosion::now(); std::atomic<size_t> next{ 0 }; std::vector<std::array<double, 6>> spent((size_t)threads, std::array<double, 6>{});
        auto go = [&](int id) { double a[6] = {}; for (size_t k; (k = next.fetch_add(1)) < units.size();) work(units[k], a); for (int q = 0; q < 6; ++q) spent[id][q] = a[q]; };
        std::vector<std::thread> team; for (int k = 1; k < threads; ++k) team.emplace_back(go, k);
        go(0); for (auto& a : team) a.join();
        for (const auto& a : spent) for (int q = 0; q < 6; ++q) cpu[q] += a[q];
        close(); wall = FineErosion::now() - t0;
    }
    uint64_t hashBox(int x0, int y0, int w, int d) const { uint64_t v = 1469598103934665603ull; for (int y = y0; y < y0 + d; ++y) for (int x = x0; x < x0 + w; ++x) v = FineErosion::mix(v, h[(size_t)y * W + x]); return v; }
    bool dryAt(size_t c) const { return type[c] != kOut && bare[c] >= 0; }

    // THE TRACED LINKS' FLOORS, the measure the reading fix is judged by (note 2026-12-27-channel-head). A link: from a land 10 m node
    // of 1 ha and more to the node its water goes to. At each fifth of it the lowest of the 2 m nodes within 2 across. [0] straight, [1] diagonal.
    struct Links {
        size_t n[2] = {}; int64_t fall[2][5] = {}; int32_t depth[2] = {}; size_t points[2] = {}, bumps[2] = {};
        bool even(int k) const { // C1: the mean fall of each fifth within 25 % of the mean of the five
            int64_t all = 0; for (int64_t v : fall[k]) all += v;
            for (int64_t v : fall[k]) if (4 * std::abs(5 * v - all) > all) return false;
            return n[k] > 0 && all > 0;
        }
        bool alike() const { return depth[1] <= depth[0] + 100; } // C2
        double bumpy(int k) const { return 100.0 * bumps[k] / std::max<size_t>(1, points[k]); } // C5, %
    };
    Links links(bool reading) const { // of the 10 m ground read at 2 m, or of the replay's ground
        Links out; std::vector<int32_t> under[2][4];
        for (int64_t b = FloorDiv(j0 + by, kN) + 3; b * kN < j0 + by + bh - 15; ++b) for (int64_t a = FloorDiv(i0 + bx, kN) + 3; a * kN < i0 + bx + bw - 15; ++a) {
            const size_t g = ten10(a, b); const int k = ten.flow[g];
            if (k == 255 || ten.type[g] == kOut || ten.area[g] < kTraced) continue;
            const int dx = FineErosion::kDx[k], dy = FineErosion::kDy[k], group = dx && dy;
            bool dry = true;
            auto at = [&](int t, int across) { const int64_t x = a * kN + (int64_t)t * dx - (int64_t)across * dy - i0, y = b * kN + (int64_t)t * dy + (int64_t)across * dx - j0; const size_t c = (size_t)y * W + x; dry &= dryAt(c); return reading ? finished(x + i0, y + j0) : h[c]; };
            int32_t floor[6]; for (int t = 0; t <= 5; ++t) { floor[t] = INT32_MAX; for (int q = -2; q <= 2; ++q) floor[t] = std::min(floor[t], at(t, q)); }
            size_t points = 0, bumps = 0; // across at 8 to 12 m from the line, diagonal 6 to 11
            for (int t = 1; t <= 4; ++t) for (int side : { -1, 1 }) for (int q = 0; q < 3; ++q) {
                const int o = (group ? 2 : 4) + q; const int64_t e = 2 * (int64_t)at(t, side * o) - at(t, side * (o - 1)) - at(t, side * (o + 1));
                ++points; bumps += std::abs(e) > 200;
            }
            if (!dry) continue;
            ++out.n[group]; out.points[group] += points; out.bumps[group] += bumps;
            for (int t = 0; t < 5; ++t) out.fall[group][t] += floor[t] - floor[t + 1];
            for (int t = 1; t <= 4; ++t) under[group][t - 1].push_back((int32_t)(floor[0] - (int64_t)(floor[0] - floor[5]) * t / 5 - floor[t]));
        }
        for (int k = 0; k < 2; ++k) for (int t = 0; t < 4; ++t) if (!under[k][t].empty()) { std::sort(under[k][t].begin(), under[k][t].end()); const int32_t m = under[k][t][under[k][t].size() / 2]; out.depth[k] = t ? std::max(out.depth[k], m) : m; }
        return out;
    }
    size_t nodesMoved() const { // C4: 10 m nodes of the box that the reading does not give their own height
        size_t n = 0;
        for (int64_t y = FloorDiv(j0 + by + kN - 1, kN) * kN; y < j0 + by + bh; y += kN) for (int64_t x = FloorDiv(i0 + bx + kN - 1, kN) * kN; x < i0 + bx + bw; x += kN) { const size_t g = ten10(x / kN, y / kN); n += finished(x, y) != (ten.type[g] == kOut ? ten.level[g] : ten.h[g]); }
        return n;
    }
    uint64_t hashTen() const { uint64_t v = 1469598103934665603ull; for (int32_t a : ten.h) v = FineErosion::mix(v, a); return v; }

    void report() const {
        const char* nm = t.name.c_str(); const double km2 = worked * 4e-6; double sum = 0; for (double a : cpu) sum += a; int over = 0; for (const auto& u : units) over += u.cutOff;
        printf("%s: seed %llu, box %d m at %lld %lld, last %d of %d steps, creep of bare ground %d; %zu units, %.2f km2 at 2 m (largest %.2f), %d over the window's edge\n", nm, (unsigned long long)seed, t.box, (long long)t.atX, (long long)t.atY, t.last, f.steps, t.bare, units.size(), km2, units.empty() ? 0 : std::max_element(units.begin(), units.end(), [](auto& a, auto& b) { return a.nodes < b.nodes; })->nodes * 4e-6, over);
        printf("%s: thread s per km2: inputs %.2f, river %.2f, flood %.2f, route %.2f, cut %.2f, slides %.2f, sum %.2f; closing %.2f s and labels %.2f s wall, the 10 m pass %.2f s wall, %d threads\n", nm, cpu[0] / km2, cpu[1] / km2, cpu[2] / km2, cpu[3] / km2, cpu[4] / km2, cpu[5] / km2, sum / km2, tClose, tLabels, tTen, threads);
        // averaged to 10 m, against the finished 10 m ground and against the same mean of that ground read between its nodes
        std::vector<int32_t> off[8], node[8]; // all, slopes over 0.3, floors under 0.05, streams of 10 ha and more, ridges, slope classes
        for (int y = by + 5; y + 5 < by + bh; y += kN) for (int x = bx + 5; x + 5 < bx + bw; x += kN) {
            int64_t a = 0, b = 0; bool ok = true; for (int v = -2; v <= 2 && ok; ++v) for (int u = -2; u <= 2; ++u) { const size_t c = (size_t)(y + v) * W + x + u; if (!dryAt(c)) { ok = false; break; } a += h[c]; b += finished(i0 + x + u, j0 + y + v); }
            const int64_t i = (i0 + x) / kN, j = (j0 + y) / kN; const size_t g = ten10(i, j); if (!ok || ten.type[g] == kOut) continue;
            const int32_t e = (int32_t)((a - b) / 25), e2 = (int32_t)(a / 25 - ten.h[g]); const double gx = (ten.h[ten10(i + 1, j)] - ten.h[ten10(i - 1, j)]) / 20000.0, gy = (ten.h[ten10(i, j + 1)] - ten.h[ten10(i, j - 1)]) / 20000.0, s = __builtin_sqrt(gx * gx + gy * gy);
            auto add = [&](int k) { off[k].push_back(e); node[k].push_back(e2); };
            add(0); if (s > 0.3) add(1); if (s < 0.05) add(2); if (ten.area[g] >= 100000) add(3);
            if (ten.area[g] < 500 && 4 * (int64_t)ten.h[g] > (int64_t)ten.h[ten10(i + 1, j)] + ten.h[ten10(i - 1, j)] + ten.h[ten10(i, j + 1)] + ten.h[ten10(i, j - 1)]) add(4);
            if (s > 0.3) add(s <= 0.5 ? 5 : s <= 0.7 ? 6 : 7);
        }
        static const char* what[8] = { "all", "slopes over 0.3", "floors under 0.05", "streams of 10 ha and more", "ridges", "slopes 0.3 to 0.5", "slopes 0.5 to 0.7", "slopes over 0.7" };
        for (int k = 0; k < 8; ++k) for (int w = 0; w < (k ? 1 : 2); ++w) { auto v = w ? node[k] : off[k]; if (v.empty()) continue; std::sort(v.begin(), v.end()); auto m = v; for (int32_t& a : m) a = std::abs(a); std::sort(m.begin(), m.end()); const size_t n = v.size();
            printf("%s: 2 m averaged to 10 m less the finished %s, %s (%zu): median of the size %.2f m, p90 %.2f; signed p10 %.2f median %.2f p90 %.2f\n", nm, w ? "10 m nodes" : "10 m ground averaged alike", what[k], n, m[n / 2] / 1000.0, m[n * 9 / 10] / 1000.0, v[n / 10] / 1000.0, v[n / 2] / 1000.0, v[n * 9 / 10] / 1000.0); }
        size_t land = 0, b1 = 0; int64_t ra = 0; for (int y = by; y < by + bh; ++y) for (int x = bx; x < bx + bw; ++x) { const size_t c = (size_t)y * W + x; if (!dryAt(c)) continue; ++land; b1 += bare[c] >= 512; ra += Smooth(*in.Ra, (i0 + x) * kCell, (j0 + y) * kCell); }
        if (t.soil) { std::vector<int32_t> v; size_t thin = 0; for (int y = by; y < by + bh; ++y) for (int x = bx; x < bx + bw; ++x) { const size_t c = (size_t)y * W + x; if (!dryAt(c)) continue; v.push_back(soil[c]); thin += soil[c] < 50; } if (!v.empty()) { std::sort(v.begin(), v.end()); printf("%s: soil: under 0.05 m on %.1f%% of the land; depth p10 %.2f median %.2f p90 %.2f m\n", nm, 100.0 * thin / v.size(), v[v.size() / 10] / 1000.0, v[v.size() / 2] / 1000.0, v[v.size() * 9 / 10] / 1000.0); } }
        if (t.soil == 2) { // the still map itself, on the box's 10 m nodes
            size_t n = 0, thin = 0, ns = 0, thinS = 0; std::vector<int32_t> v;
            for (int y = by; y < by + bh; y += kN) for (int x = bx; x < bx + bw; x += kN) {
                const int64_t i = (i0 + x) / kN, j = (j0 + y) / kN; const size_t g = ten10(i, j); if (ten.type[g] == kOut) continue;
                const bool none = map10[g] < 50, steep = std::hypot((double)ten.h[ten10(i + 1, j)] - ten.h[ten10(i - 1, j)], (double)ten.h[ten10(i, j + 1)] - ten.h[ten10(i, j - 1)]) > 4000; // slope over 0.2
                ++n; thin += none; ns += steep; thinS += steep && none; v.push_back(map10[g]);
            }
            if (n) { std::sort(v.begin(), v.end()); printf("%s: still map, %zu 10 m nodes: under 0.05 m on %.1f%%, of slopes over 0.2 (%zu) %.1f%%; depth p10 %.2f median %.2f p90 %.2f m; %.2f s wall\n", nm, n, 100.0 * thin / n, ns, 100.0 * thinS / std::max<size_t>(1, ns), v[n / 10] / 1000.0, v[n / 2] / 1000.0, v[n * 9 / 10] / 1000.0, tMap); }
        }
        for (int w = 0; w < 2; ++w) {
            const Links l = links(!w);
            for (int k = 0; k < 2; ++k) {
                const double m = l.n[k] * 1000.0; int64_t all = 0; for (int64_t v : l.fall[k]) all += v;
                printf("%s: links, %s, %s (%zu): fall by fifth %.3f %.3f %.3f %.3f %.3f m, mean %.3f: even %s; under the node line %.3f m; bumps beside %.2f%%\n", nm, w ? "replay" : "reading", k ? "diagonal" : "straight", l.n[k],
                       l.fall[k][0] / std::max(1.0, m), l.fall[k][1] / std::max(1.0, m), l.fall[k][2] / std::max(1.0, m), l.fall[k][3] / std::max(1.0, m), l.fall[k][4] / std::max(1.0, m), all / 5 / std::max(1.0, m), l.even(k) ? "PASS" : "FAIL", l.depth[k] / 1000.0, l.bumpy(k));
            }
            printf("%s: links, %s: diagonal as straight %s\n", nm, w ? "replay" : "reading", l.alike() ? "PASS" : "FAIL");
        }
        printf("%s: 10 m pass ground hash %016llx; 10 m nodes the reading moves: %zu\n", nm, (unsigned long long)hashTen(), nodesMoved());
        printf("%s: bare %.1f%% of the land, mean rain %lld permille; hash %016llx\n", nm, 100.0 * b1 / std::max<size_t>(1, land), (long long)(ra / (int64_t)std::max<size_t>(1, land)), (unsigned long long)hashBox(bx, by, bw, bh));
    }
    // The whole 500 m tiles of the box as a planet would store them, each a file of its own that needs no other 2 m tile: 40 bytes of head
    // with a format version, 250 x 250 heights over the finished 10 m ground between its nodes in steps of 2 cm (int16), then a byte a
    // node: 1 water. Not packed here.
    void tiles(const std::string& dir) const {
        constexpr int kSide = 250, kStep = 20;
        for (int64_t b = FloorDiv(j0 + by + kSide - 1, kSide) * kSide; b + kSide <= j0 + by + bh; b += kSide) for (int64_t a = FloorDiv(i0 + bx + kSide - 1, kSide) * kSide; a + kSide <= i0 + bx + bw; a += kSide) {
            struct { char id[4]; uint32_t version; int64_t i, j; uint32_t side, cellMm, stepMm, over; } head = { { 'S', 'T', '2', 'M' }, 1, a, b, kSide, kCell * 1000, kStep, 0 };
            static_assert(sizeof head == 40); std::vector<int16_t> v; std::vector<uint8_t> wet;
            for (int64_t y = b; y < b + kSide; ++y) for (int64_t x = a; x < a + kSide; ++x) {
                const size_t c = (size_t)(y - j0) * W + (x - i0); const int64_t e = FloorDiv((int64_t)(type[c] == kOut ? level[c] : h[c]) - finished(x, y) + kStep / 2, kStep);
                head.over += e < -32768 || e > 32767; v.push_back((int16_t)std::clamp<int64_t>(e, -32768, 32767)); wet.push_back(dryAt(c) ? 0 : 1);
            }
            FILE* o = fopen((dir + "/" + t.name + "." + std::to_string(a / kSide) + "_" + std::to_string(b / kSide) + ".st2m").c_str(), "wb"); if (!o) return;
            fwrite(&head, sizeof head, 1, o); fwrite(v.data(), 2, v.size(), o); fwrite(wet.data(), 1, wet.size(), o); fclose(o);
        }
    }
    void save(const std::string& dir) const {
        auto field = [&](const char* what, auto&& at) {
            FILE* o = fopen((dir + "/" + t.name + "." + what + ".fld").c_str(), "wb"); if (!o) return;
            struct { char id[8]; uint64_t key, hash; int64_t i, j; int32_t w, h, cell, pad; } head = { { 'F', 'I', 'N', 'E', '1', 0, 0, 0 }, 0, 0, i0 + bx, j0 + by, bw, bh, kCell, 0 };
            std::vector<int32_t> v((size_t)bw * bh); for (int y = 0; y < bh; ++y) for (int x = 0; x < bw; ++x) v[(size_t)y * bw + x] = at((size_t)(by + y) * W + bx + x);
            fwrite(&head, sizeof head, 1, o); fwrite(v.data(), 4, v.size(), o); fclose(o);
        };
        field("height", [&](size_t c) { return type[c] == kOut ? level[c] : h[c]; }); field("bare", [&](size_t c) { return bare[c]; }); field("loose", [&](size_t c) { return sed[c]; }); field("area", [&](size_t c) { return area[c]; });
        tiles(dir);
        if (t.soil) field("soil", [&](size_t c) { return soil[c]; });
        field("water", [&](size_t c) { return dryAt(c) ? 0 : 1; }); field("level", [&](size_t c) { return level[c]; });
        field("ten", [&](size_t c) { return finished(i0 + (int64_t)(c % W), j0 + (int64_t)(c / W)); }); // the finished 10 m ground between its nodes
        field("hard", [&](size_t c) { const int64_t px = (i0 + (int64_t)(c % W)) * kCell, py = (j0 + (int64_t)(c / W)) * kCell; Column k; int32_t* q = &k.bed; for (int a = 0; a < kColumnFields; ++a) q[a] = Smooth(*in.F[a], px, py); return RockHard(k, h[c], 10); });
    }
};

inline bool RunTwo(const Result& r, const Config& cfg, const FineSettings& f, const MovingSettings& mv, const std::vector<TwoSettings>& runs) {
    FineInputs from = FineInputs::Of(r, cfg); from.move = &mv; bool good = true;
    for (const TwoSettings& s : runs) {
        TwoMetre m; m.t = s; m.f = f; if (!m.load(from, cfg)) return false;
        m.run(); m.report(); if (s.trees) { const double k = std::max<double>(1, (double)m.tried.load()); printf("%s: %lld trees fell, %.3f a node, pits %.0f mm deep; nodes trees can stand on %.3f, stands %.0f of 1024, hardness %.0f\n", s.name.c_str(), (long long)m.felled.load(), m.felled.load() / (double)std::max<size_t>(1, m.worked), m.dug.load() / std::max(1.0, (double)m.felled.load()), k / std::max<size_t>(1, m.worked) / s.sweeps, m.stood.load() / k, m.rocky.load() / k); }
        if (!cfg.dir.empty()) m.save(cfg.dir);
        if (!s.check) continue;
        for (int k = 0; k < 3; ++k) {
            TwoMetre b; b.t = s; b.f = f; Config c = cfg; c.threads = k == 0 ? 1 : 8; b.backwards = k == 1; if (k == 2) { b.t.atX += 100; b.t.atY -= 60; }
            if (!b.load(from, c)) return false;
            b.run(); if (k == 0) b.report();
            size_t same = 0, differ = 0; for (const auto& u : m.units) for (const auto& v : b.units) if (u.label == v.label && !u.cutOff && !v.cutOff) ++(u.hash == v.hash ? same : differ);
            const int dx = k == 2 ? 50 : 0, dy = k == 2 ? 30 : 0; const bool ground = m.hashBox(m.bx + dx, m.by, m.bw - dx, m.bh - dy) == b.hashBox(b.bx, b.by + dy, m.bw - dx, m.bh - dy);
            printf("%s: %s: %zu units the same, %zu differ; ground of the box %s\n", s.name.c_str(), k == 0 ? "1 thread" : k == 1 ? "8 threads, units in reverse" : "8 threads, box moved by 100 -60 m", same, differ, ground ? "the same" : "DIFFERS");
            good &= !differ && ground;
        }
    }
    return good;
}

} // namespace stack

#endif // STACK_TWO_METRE_H
