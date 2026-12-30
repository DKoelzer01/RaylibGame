#ifndef STACK_LAYERS_REGION_H
#define STACK_LAYERS_REGION_H

// (#2516 new stack, S3) Layer 4 as a region solve. A piece is a set of skeleton nodes (a basin, or a piece of one); a finer
// node belongs to the piece of its nearest skeleton node. A piece is built from the skeleton (layer 2) and layer 1 only,
// never from another piece, so pieces can be built in any order:
//   - its border ring is fixed at the skeleton's ground (plus the uplift the levels below have had),
//   - where a skeleton river leaves it, an outlet at the skeleton's water level (plus the same uplift),
//   - where one enters, a fixed node at that level with the skeleton's flow and sediment load,
//   - rivers100, 50 and 25 are then solved inside it, one on top of the other.
#include <string>
#include <vector>
#include "frame.h"
#include "layers_mesh.h"
#include "layers_rivers.h"

namespace stack {

struct Skeleton {
    int W = 0, D = 0, cell = 200;                // nodes from (0, 0), the world's corner
    std::vector<int32_t> rcv, level;             // the node each drains to (-1: none); water level mm
    std::vector<int64_t> area, load;             // m2 rain-weighted; m3
    std::vector<uint8_t> sea;                    // 1: sea (FindSea over the whole world); the pieces are given it, they cannot see it
    bool SeaAt(int64_t x, int64_t y) const {     // of the nearest node
        const int64_t i = std::clamp<int64_t>(FloorDiv(x + cell / 2, cell), 0, W - 1), j = std::clamp<int64_t>(FloorDiv(y + cell / 2, cell), 0, D - 1);
        return sea[(size_t)j * W + i] != 0;
    }
    const Field *height = nullptr, *up = nullptr, *rain = nullptr, *rock[kColumnFields] = {};
};

// The shared skeleton build: `h` (and lake/load) are the skeleton layer's own fields over a world from (0, 0);
// up and rain stay layer 1's 400 m fields, rock the 400 m column fields, as ReadSkeleton reads them.
// Flow directions are those of the layer's last flood (the same flood again on its final ground).
inline Skeleton SkeletonFromFields(const Field& h, const Field& lake, const Field& load, const Field& up, const Field& rain,
                                   const Field* const* rock, uint64_t seed, int jitter, int rough) {
    Skeleton s; s.W = h.w; s.D = h.h; s.cell = h.cell; s.height = &h;
    s.up = &up; s.rain = &rain;
    for (int k = 0; k < kColumnFields; ++k) s.rock[k] = rock[k];
    const size_t N = h.v.size();
    std::vector<int32_t> ground = h.v, sed(N, 0), rainV(N);
    for (size_t c = 0; c < N; ++c) rainV[c] = s.rain->spline((int64_t)(c % s.W) * s.cell, (int64_t)(c / s.W) * s.cell);
    RiverGrid g; g.W = s.W; g.D = s.D; g.cell = s.cell; g.seed = seed; g.rain = rainV.data(); g.h = ground.data(); g.sed = sed.data(); g.jitter = jitter; g.rough = rough; g.world = true;
    SolveRivers(g); // no steps: flood, directions and flow only
    FindSea(h.v.data(), N, (int64_t)s.cell * s.cell, s.sea, [&](size_t k) { const int x = (int)(k % s.W), y = (int)(k / s.W); return x == 0 || y == 0 || x == s.W - 1 || y == s.D - 1; },
        [&](size_t k, auto&& visit) {
            const int x = (int)(k % s.W), y = (int)(k / s.W);
            for (int v = std::max(0, y - 1); v <= std::min(s.D - 1, y + 1); ++v)
                for (int u = std::max(0, x - 1); u <= std::min(s.W - 1, x + 1); ++u) visit((size_t)v * s.W + u);
        });
    s.rcv = g.rcv; s.area = g.area; s.level.resize(N); s.load.resize(N);
    for (size_t c = 0; c < N; ++c) { s.level[c] = h.v[c] + lake.v[c]; s.load[c] = load.v[c]; }
    return s;
}

// The skeleton of a run that holds rock400 and rivers200 over a world from (0, 0).
// `layer`: the river layer that plays the skeleton (the 200 m one, or a finer one built for the whole world).
inline Skeleton ReadSkeleton(const Result& r, uint64_t seed, const std::string& layer = "rivers200", int jitter = -1, int rough = 0) { // jitter -1: the layer's
    const Field &h = r.fields.at(layer + ".height"), &lake = r.fields.at(layer + ".lake"), &load = r.fields.at(layer + ".load");
    if (jitter < 0) jitter = h.jitter;
    const Field* rock[kColumnFields];
    for (int k = 0; k < kColumnFields; ++k) rock[k] = &r.at(kColumnName[k]);
    return SkeletonFromFields(h, lake, load, r.at("uplift"), r.at("rain"), rock, seed, jitter, rough);
}

// burn: before the steps, lay the skeleton's river courses (2 km2 and more) into the ground this level starts from, straight
// from node to node at the skeleton's ground; the resampled ground alone has a saddle on every diagonal link.
// ring: percent of the uplift that the border ring gets (the levels of layer4 use 100).
// space: 0 = a grid solve at `cell`; else solved on the irregular mesh with points `space` m apart and written at `cell`.
struct Level { int cell, steps, cut, uplift, widen, capRef = 0, burn = 0, ring = 100, space = 0; };
inline std::vector<Level> Layer4Levels() {
    const Level first = UseMesh() > 1 ? Level{ 50, 4, 250, 30, 1, 0, 0, 100, 100 } : Level{ 100, 4, 250, 30, 1 };
    const Level second = UseMesh() > 2 ? Level{ 25, 3, 150, 20, 1, 0, 0, 100, 50 } : Level{ 50, 3, 150, 20, 1 };
    return { first, second, { 25, 2, 100, 10, 2 } };
}

// Where pieces are written: the finest level, over the whole world or a window of it that starts at node (i0, j0).
struct Canvas {
    int W = 0, D = 0, cell = 25; int64_t i0 = 0, j0 = 0;
    std::vector<int32_t> h, area, lake, sed, rcv; // area in 1000 m2; rcv is a canvas node, -1: none
    void Size(int64_t world, int c) { cell = c; W = D = (int)(world / c) + 1; const size_t N = (size_t)W * D; h.assign(N, 0); area = lake = sed = h; rcv.assign(N, -1); }
};

struct PieceStats { int inflows = 0, outlets = 0; size_t nodes = 0, cut = 0; }; // cut: nodes with no way to an outlet

inline int PieceAt(const Skeleton& s, const std::vector<int32_t>& piece, int64_t x, int64_t y) {
    const int64_t i = std::clamp<int64_t>(FloorDiv(x + s.cell / 2, s.cell), 0, s.W - 1), j = std::clamp<int64_t>(FloorDiv(y + s.cell / 2, s.cell), 0, s.D - 1);
    return piece[(size_t)j * s.W + i];
}

// Builds piece `id` of the labelling `piece` (one label per skeleton node) and writes its own nodes into the canvas.
inline PieceStats BuildPiece(const Skeleton& s, const std::vector<int32_t>& piece, int id, uint64_t seed, Canvas& out, int lift = 100,
                             const std::vector<Level>& levels = Layer4Levels()) { // the levels finer than the skeleton's
    // lift: percent of the border's uplift that the crossing levels get too. 100 by default, so the border and its crossings
    // rise together; with 0 (the skeleton's level as it is) the raised border round a crossing left lakes up to 31 m deep.
    PieceStats st;
    int i0 = s.W, j0 = s.D, i1 = -1, j1 = -1;
    for (int j = 0; j < s.D; ++j)
        for (int i = 0; i < s.W; ++i)
            if (piece[(size_t)j * s.W + i] == id) { i0 = std::min(i0, i); j0 = std::min(j0, j); i1 = std::max(i1, i); j1 = std::max(j1, j); }
    if (i1 < 0) return st;
    const int64_t worldX = (int64_t)(s.W - 1) * s.cell, worldY = (int64_t)(s.D - 1) * s.cell;
    Field parent = *s.height; // the ground the next level starts from: this piece's own, the skeleton's everywhere else
    int64_t upSum = 0;        // percent of the uplift field that the levels so far have added
    for (const Level& L : levels) {
        const int c = L.cell;
        upSum += (int64_t)L.uplift * L.steps;
        // the piece's rectangle and one ring round it, in nodes of this level
        const int64_t a = std::max<int64_t>(0, (int64_t)i0 * s.cell - s.cell / 2 - c) / c, b = std::max<int64_t>(0, (int64_t)j0 * s.cell - s.cell / 2 - c) / c;
        const int64_t e = std::min<int64_t>(worldX, (int64_t)i1 * s.cell + s.cell / 2 + c) / c, f = std::min<int64_t>(worldY, (int64_t)j1 * s.cell + s.cell / 2 + c) / c;
        const int W = (int)(e - a + 1), D = (int)(f - b + 1);
        const size_t N = (size_t)W * D;
        std::vector<int32_t> h(N), up(N), rain(N), sed(N, 0);
        std::vector<int32_t> rock[kColumnFields];
        for (auto& v : rock) v.resize(N);
        std::vector<uint8_t> type(N, kOutside), coast(N, 0);
        auto mine = [&](int64_t x, int64_t y) { return x >= 0 && y >= 0 && x <= worldX && y <= worldY && PieceAt(s, piece, x, y) == id; };
        for (int y = 0; y < D; ++y)
            for (int x = 0; x < W; ++x) {
                const size_t n = (size_t)y * W + x;
                const int64_t px = (a + x) * c, py = (b + y) * c;
                up[n] = s.up->spline(px, py); rain[n] = s.rain->spline(px, py); for (int k = 0; k < kColumnFields; ++k) rock[k][n] = s.rock[k]->spline(px, py);
                const bool edge = px == 0 || py == 0 || px == worldX || py == worldY;
                h[n] = s.height->spline(px, py);
                if (!mine(px, py)) continue;
                coast[n] = edge || s.SeaAt(px, py);
                bool ring = false;
                for (int dj = -1; dj <= 1; ++dj)
                    for (int di = -1; di <= 1; ++di) {
                        const int64_t qx = px + di * c, qy = py + dj * c;
                        if (qx >= 0 && qy >= 0 && qx <= worldX && qy <= worldY && !mine(qx, qy)) ring = true;
                    }
                type[n] = edge ? kOutlet : ring ? kFixed : kFree;
                if (ring && !edge && h[n] > 0) h[n] += (int32_t)((int64_t)up[n] * upSum * L.ring / 10000);
                if (type[n] == kFree || edge) h[n] = parent.spline(px, py); // the world's edge: as in a whole-world solve
            }
        RiverGrid g; g.W = W; g.D = D; g.cell = c; g.i0 = a; g.j0 = b; g.seed = seed;
        g.steps = L.steps; g.cut = L.cut; g.uplift = L.uplift; g.widen = L.widen; g.capRef = L.capRef; g.jitter = s.height->jitter;
        // the crossings: skeleton links with one end in the piece and one outside
        int inflows = 0, outlets = 0;
        for (size_t k = 0; k < s.rcv.size(); ++k) {
            const int32_t r = s.rcv[k];
            if (r < 0 || (piece[k] == id) == (piece[r] == id)) continue;
            const bool leaving = piece[k] == id;
            const int64_t cx = (int64_t)(k % s.W) * s.cell, cy = (int64_t)(k / s.W) * s.cell;
            const int sx = (int)(r % s.W) - (int)(k % s.W), sy = (int)(r / s.W) - (int)(k / s.W), steps = s.cell / c;
            int at = -1; // leaving: the last node still inside; entering: the first one inside
            for (int q = 0; q <= steps; ++q) {
                const bool in = mine(cx + (int64_t)sx * q * c, cy + (int64_t)sy * q * c);
                if (leaving && !in) break;
                if (in) { at = q; if (!leaving) break; }
            }
            if (at < 0) continue;
            const size_t n = (size_t)((cy + (int64_t)sy * at * c) / c - b) * W + (size_t)((cx + (int64_t)sx * at * c) / c - a);
            h[n] = s.level[k] + (int32_t)((int64_t)(s.level[r] - s.level[k]) * at / steps) + (int32_t)((int64_t)up[n] * upSum * lift / 10000);
            if (leaving) { type[n] = kOutlet; ++outlets; }
            else { if (type[n] != kOutlet) type[n] = kFixed; g.in.push_back({ (int32_t)n, s.area[k], s.load[k] }); ++inflows; }
        }
        // a river mouth of the skeleton (it drains no further) is a way out: with a 100 m skeleton the finer ground can lie
        // above the sea everywhere in the mouth's cell, and the whole piece would have none
        for (size_t k = 0; k < s.rcv.size(); ++k) {
            if (s.rcv[k] >= 0 || piece[k] != id) continue;
            const int64_t x = (int64_t)(k % s.W) * s.cell / c - a, y = (int64_t)(k / s.W) * s.cell / c - b;
            if (x < 0 || y < 0 || x >= W || y >= D) continue;
            const size_t n = (size_t)y * W + x;
            if (type[n] != kOutside && type[n] != kOutlet) { type[n] = kOutlet; h[n] = s.level[k]; }
        }
        if (L.burn)
            for (size_t k = 0; k < s.rcv.size(); ++k) {
                const int32_t r = s.rcv[k];
                if (r < 0 || s.area[k] < 2000000) continue;
                const int64_t cx = (int64_t)(k % s.W) * s.cell, cy = (int64_t)(k / s.W) * s.cell;
                const int sx = (int)(r % s.W) - (int)(k % s.W), sy = (int)(r / s.W) - (int)(k / s.W), steps = s.cell / c;
                for (int q = 0; q <= steps; ++q) {
                    const int64_t px = cx + (int64_t)sx * q * c, py = cy + (int64_t)sy * q * c;
                    if (!mine(px, py)) continue;
                    const size_t n = (size_t)(py / c - b) * W + (size_t)(px / c - a);
                    if (type[n] == kFree) h[n] = std::min(h[n], s.height->v[k] + (int32_t)((int64_t)(s.height->v[r] - s.height->v[k]) * q / steps));
                }
            }
        g.up = up.data(); g.rain = rain.data(); for (int k = 0; k < kColumnFields; ++k) g.rock.f[k] = rock[k].data(); g.h = h.data(); g.sed = sed.data(); g.type = type.data(); g.coast = coast.data();
        if (L.space) { // the same piece on the mesh: the ground onto the grid, then the grid's flood alone for water and flow
            MeshSolve ms;
            const int64_t pad = 3 * (int64_t)L.space;
            ms.m = MakeMesh(a * c - pad, b * c - pad, e * c + pad, f * c + pad, L.space, seed, 1);
            ms.steps = L.steps; ms.cut = L.cut; ms.uplift = L.uplift; ms.widen = L.widen;
            ms.Size();
            const size_t P = ms.m.p.size();
            ms.lab.assign(P, 0); ms.coast.assign(P, 0);
            auto at = [&](size_t q, int64_t& px, int64_t& py) { px = std::clamp<int64_t>(ms.m.p[q].x, 0, worldX); py = std::clamp<int64_t>(ms.m.p[q].y, 0, worldY); };
            for (size_t q = 0; q < P; ++q) { int64_t px, py; at(q, px, py); ms.lab[q] = mine(px, py); }
            for (size_t q = 0; q < P; ++q) {
                int64_t px, py; at(q, px, py);
                ms.up[q] = s.up->spline(px, py); ms.rain[q] = s.rain->spline(px, py); for (int k = 0; k < kColumnFields; ++k) ms.rock[k][q] = s.rock[k]->spline(px, py);
                const bool edge = px == 0 || py == 0 || px == worldX || py == worldY;
                ms.coast[q] = edge || s.SeaAt(px, py);
                bool ring = false;
                for (int n = ms.m.first[q]; n < ms.m.first[q + 1]; ++n) ring |= !ms.lab[ms.m.link[n]];
                ms.type[q] = !ms.lab[q] ? kOutside : edge ? kOutlet : ring ? kFixed : kFree;
                ms.h[q] = ms.type[q] == kFixed ? s.height->spline(px, py) : parent.spline(px, py);
                if (ms.type[q] == kFixed && ms.h[q] > 0) ms.h[q] += (int32_t)((int64_t)ms.up[q] * upSum * L.ring / 10000);
            }
            // the crossings: the piece's point nearest to each grid crossing takes its level and, entering, its flow
            auto nearest = [&](size_t n) {
                const int64_t x = (a + (int64_t)(n % W)) * c, y = (b + (int64_t)(n / W)) * c;
                const int64_t ci = FloorDiv(x, L.space) - ms.m.i0, cj = FloorDiv(y, L.space) - ms.m.j0;
                int64_t best = INT64_MAX; int32_t to = -1;
                for (int64_t j = std::max<int64_t>(0, cj - 2); j <= std::min<int64_t>(ms.m.D - 1, cj + 2); ++j)
                    for (int64_t i = std::max<int64_t>(0, ci - 2); i <= std::min<int64_t>(ms.m.W - 1, ci + 2); ++i) {
                        const size_t q = (size_t)j * ms.m.W + i;
                        const int64_t vx = ms.m.p[q].x - x, vy = ms.m.p[q].y - y;
                        if (ms.lab[q] && vx * vx + vy * vy < best) { best = vx * vx + vy * vy; to = (int32_t)q; }
                    }
                return to;
            };
            for (const Inflow& in : g.in) {
                const int32_t q = nearest(in.node);
                if (q < 0) continue;
                if (ms.type[q] != kOutlet) { ms.type[q] = kFixed; ms.h[q] = h[in.node]; }
                ms.in.push_back({ q, in.area, in.load });
            }
            for (size_t n = 0; n < N; ++n)
                if (type[n] == kOutlet) { const int32_t q = nearest(n); if (q >= 0) { ms.type[q] = kOutlet; ms.h[q] = h[n]; } }
            SolveMesh(ms);
            std::vector<int32_t> own(N, 1);
            MeshOntoGrid(ms, 10, a * c, b * c, c, W, D, own.data(), type.data(), h.data(), sed.data());
            g.steps = 0;
        }
        SolveRivers(g);
        st.inflows = inflows; st.outlets = outlets;
        st.cut += N - (size_t)std::count(type.begin(), type.end(), (uint8_t)kOutside) - g.reached;
        if (c != out.cell) { // hand the ground up: a parent field at this level's cell size, the skeleton outside the piece
            Field next; next.cell = c; next.i0 = a; next.j0 = b; next.w = W; next.h = D; next.v.resize(N);
            for (size_t n = 0; n < N; ++n)
                next.v[n] = type[n] != kOutside ? h[n] : s.height->spline((a + (int64_t)(n % W)) * c, (b + (int64_t)(n / W)) * c);
            parent = std::move(next);
            continue;
        }
        for (size_t n = 0; n < N; ++n) {
            if (type[n] == kOutside) continue;
            const size_t o = (size_t)(b - out.j0 + (int64_t)(n / W)) * out.W + (size_t)(a - out.i0 + (int64_t)(n % W)); // inside the window
            out.h[o] = h[n];
            out.area[o] = (int32_t)std::min<int64_t>(g.area[n] / 1000, INT32_MAX);
            out.lake[o] = std::max(0, g.fill[n] - h[n]);
            out.sed[o] = sed[n];
            const int32_t r = g.rcv[n];
            out.rcv[o] = r < 0 ? -1 : (int32_t)((size_t)(b - out.j0 + r / W) * out.W + (size_t)(a - out.i0 + r % W));
            ++st.nodes;
        }
    }
    return st;
}

} // namespace stack

#endif // STACK_LAYERS_REGION_H
