#ifndef STACK_SPHERE_RIVERS_H
#define STACK_SPHERE_RIVERS_H

// (#2516 planet gate 1) The skeleton on the sphere: sea, basins, rivers. SolveRivers (layers_rivers.h) on ONE graph of all
// six faces, so an edge or corner is an ordinary place for a river. What differs from the flat kernel:
//   - lengths are the true ones between the nodes' places, and a node has its own area; what a node holds of sediment is a
//     volume (mm x m2), and what a river carries goes by its slope, not by its fall over a link of any length;
//   - the planet has no edge: the sea is every body of ground at or under 0 m of kSeaBody or more; without one, the lowest node;
//   - ties and hashes go by names (sphere.h).
// Every loop may run in any order of the faces: `g` decides it, and no result depends on it.
#include "layers_rivers.h"
#include "sphere_ground.h"

namespace stack {

struct SphereRivers {
    std::vector<Place3> at;                      // where the nodes are, mm
    std::vector<int32_t> h, sed, up, rain, fill, rcv; // rcv: slot it drains to, -1: sea
    std::vector<int32_t> rock[kColumnFields];
    std::vector<int64_t> area, flux;             // m2 rain-weighted; mm x m2 in the last step
    std::vector<int64_t> level;                  // the last flood's water level, 1/unit mm (unit 1000 with `fine`, else 1); `fill` is it in whole mm
    std::vector<uint8_t> sea;
    std::vector<int32_t> basin;                  // the name of the basin's last land node; -1: sea
    size_t reached = 0;
    Columns columns() const { Columns c; for (int k = 0; k < kColumnFields; ++k) c.f[k] = rock[k].data(); return c; }
};
struct SphereSettings { uint64_t seed = 42; int threads = 1, steps = 12, cut = 500, uplift = 100, widen = 1, jitter = 400; // rivers200's (stacks.h)
                        int facet = 1, turn = 0;
                        int rise = 1, link = 0, fine = 1; }; // rise: mm the flood climbs over a cell of true length; 0: 1 mm a link, whatever its length. link 1: `rise` over every link, whatever its length. fine 1: reckoned in 1/1000 mm
                        // turn 1: the ground turned against the cube, by a rotation of the seed (TurnOf); how a node picks where it drains: Downhill; 0: the steepest link, weighted by a hash (SolveRivers')

// RadixQueue (layer.h) for 64-bit levels: nothing may be put in below what was last taken out.
struct WideQueue {
    std::vector<std::pair<uint64_t, int32_t>> b[65];
    uint64_t last = 0; size_t size = 0;
    static int At(uint64_t x) { return x ? 64 - __builtin_clzll(x) : 0; }
    bool empty() const { return !size; }
    void push(int64_t v, int32_t item) { const uint64_t k = (uint64_t)v ^ (1ull << 63); b[At(k ^ last)].push_back({ k, item }); ++size; }
    int32_t pop() {
        if (b[0].empty()) {
            int i = 1; while (b[i].empty()) ++i;
            last = b[i][0].first; for (const auto& e : b[i]) last = std::min(last, e.first);
            for (const auto& e : b[i]) b[At(e.first ^ last)].push_back(e);
            b[i].clear();
        }
        const int32_t item = b[0].back().second; b[0].pop_back(); --size; return item;
    }
};

// A node stands up to `jitter` permille of a cell from its grid point, by a hash of its name (as NodeSpot).
inline Place3 SpotOf(const CubeSphere& s, int32_t name, int jitter, uint64_t seed) {
    const Cube c = s.cubeOf(name); Place3 p = s.place(c);
    if (!jitter) return p;
    const int f = name / (s.side() * s.side()), i = name % s.side(), j = name / s.side() % s.side();
    const uint32_t h = Hash32(seed ^ 0x51d7348dull ^ ((uint64_t)name * 0x9e3779b185ebca87ull));
    const int64_t a = (int64_t)(h & 0xffff) * (2 * jitter + 1) / 65536 - jitter, b = (int64_t)(h >> 16) * (2 * jitter + 1) / 65536 - jitter;
    const int i0 = std::max(0, i - 1), i1 = std::min(s.n, i + 1), j0 = std::max(0, j - 1), j1 = std::min(s.n, j + 1);
    const Place3 u0 = s.place(s.cube(f, i0, j)), u1 = s.place(s.cube(f, i1, j)), v0 = s.place(s.cube(f, i, j0)), v1 = s.place(s.cube(f, i, j1));
    for (int k = 0; k < 3; ++k) p[k] += RoundDiv((u1[k] - u0[k]) * a, 1000 * (i1 - i0)) + RoundDiv((v1[k] - v0[k]) * b, 1000 * (j1 - j0));
    return p;
}

// A rotation drawn evenly from all of them: a whole-number quaternion in a ball. With it the ground has no direction of its own
// against the cube, over many seeds: what still shows at the edges is the graph's.
inline std::array<int64_t, 4> TurnOf(uint64_t seed) {
    for (uint32_t k = 0;; k += 4) {
        std::array<int64_t, 4> q; int64_t n = 0;
        for (uint32_t e = 0; e < 4; ++e) { q[e] = (int64_t)(((uint64_t)Hash32(seed ^ 0x7075726eull ^ ((uint64_t)(k + e + 1) * 0x9e3779b185ebca87ull)) * 201) >> 32) - 100; n += q[e] * q[e]; }
        if (n >= 2500 && n <= 10000) return q;
    }
}
inline Place3 Turned(const Place3& p, const std::array<int64_t, 4>& q) {
    const int64_t a = q[0], b = q[1], c = q[2], d = q[3], norm = a * a + b * b + c * c + d * d;
    return { RoundDiv((a * a + b * b - c * c - d * d) * p[0] + 2 * (b * c - a * d) * p[1] + 2 * (b * d + a * c) * p[2], norm),
             RoundDiv(2 * (b * c + a * d) * p[0] + (a * a - b * b + c * c - d * d) * p[1] + 2 * (c * d - a * b) * p[2], norm),
             RoundDiv(2 * (b * d - a * c) * p[0] + 2 * (c * d + a * b) * p[1] + (a * a - b * b - c * c + d * d) * p[2], norm) };
}

// Where the water of node c runs (a slot, -1: nowhere lower). The ground between two neighbours is a plane through the three
// places; the steepest way down over all these planes is a d1 + b d2, d1 and d2 the links to the two, a and b 0 or more. The
// node drains to the first with the chance a / (a + b), by a hash of its name, else to the second: so the MEAN step points
// exactly that way whatever angles the links stand at. The steepest LINK snaps to the nearest one; that cancels only where links
// stand evenly, and at an edge of the cube, where the cells of both sides lean the same way, it drew rivers along the edge.
// The levels may be in any unit; the slopes are compared in whole numbers, so levels a millimetre apart over 100 m need a finer one.
template <class Level>
inline int32_t Downhill(const SphereGraph& g, const std::vector<Place3>& at, const std::vector<Level>& fill, size_t c, uint64_t seed) {
    using Big = __int128;
    size_t o[8]; const int m = g.round(c, o);
    int64_t d[8][3], fall[8], len2[8]; // cm; mm; cm2
    for (int k = 0; k < m; ++k) {
        len2[k] = 0; fall[k] = (int64_t)fill[c] - fill[o[k]];
        for (int e = 0; e < 3; ++e) { d[k][e] = (at[o[k]][e] - at[c][e]) / 10; len2[k] += d[k][e] * d[k][e]; }
    }
    const int64_t least = (int64_t)g.s.cell * 20 * g.s.cell * 20; // cm2: no link counts as shorter than a fifth of a cell
    int64_t best = 0, a = 0, b = 0; int one = -1, two = -1; // best: the slope squared, 2^20 x mm2 / cm2
    for (int k = 0; k < m; ++k) {
        if (fall[k] > 0) { const int64_t v = (int64_t)((((Big)fall[k] * fall[k]) << 20) / std::max(least, len2[k])); if (v > best || one < 0) { best = v; one = k; two = -1; } }
        const int q = k + 1 < m ? k + 1 : 0;
        if (fall[k] <= 0 && fall[q] <= 0) continue;
        const int64_t dot = d[k][0] * d[q][0] + d[k][1] * d[q][1] + d[k][2] * d[q][2];
        const Big x = (Big)fall[k] * len2[q] - (Big)fall[q] * dot, y = (Big)fall[q] * len2[k] - (Big)fall[k] * dot;
        if (x <= 0 || y <= 0) continue; // the steepest way leaves this triangle
        const Big det = (Big)len2[k] * len2[q] - (Big)dot * dot;
        if (det < (Big)least * least / 4) continue; // a sliver between moved nodes says nothing
        const int64_t v = (int64_t)(((x * fall[k] + y * fall[q]) << 20) / det);
        if (v > best) { best = v; one = k; two = q; int shift = 0; while (((x + y) >> shift) >> 31) ++shift; a = (int64_t)(x >> shift); b = (int64_t)(y >> shift); }
    }
    if (one < 0) return -1;
    if (two < 0) return (int32_t)o[one];
    const uint64_t roll = Hash32(seed ^ 0xA461Eull ^ ((uint64_t)g.name(c) * 0x9e3779b185ebca87ull));
    const bool first = (int64_t)((roll * (uint64_t)(a + b)) >> 32) < a;
    const int k = first ? one : two;
    return (int32_t)o[fall[k] > 0 ? k : first ? two : one];
}

inline void FindSphereSea(const SphereGraph& g, const SphereTable& t, const std::vector<int32_t>& h, std::vector<uint8_t>& sea) {
    sea.assign(g.slots, 0);
    std::vector<int32_t> body; size_t low = SIZE_MAX; bool any = false;
    for (size_t k = 0; k < g.slots; ++k) {
        if (!g.here(k)) continue;
        if (low == SIZE_MAX || h[k] < h[low] || (h[k] == h[low] && g.name(k) < g.name(low))) low = k;
        if (h[k] > 0 || sea[k]) continue;
        body.assign(1, (int32_t)k); sea[k] = 1;
        int64_t size = 0;
        for (size_t a = 0; a < body.size(); ++a) {
            size += t.area[g.inFace((size_t)body[a])];
            g.next((size_t)body[a], [&](size_t o) { if (h[o] <= 0 && !sea[o]) { sea[o] = 1; body.push_back((int32_t)o); } });
        }
        if (size < kSeaBody) for (const int32_t b : body) sea[b] = 2; else any = true;
    }
    for (uint8_t& v : sea) v = v == 1;
    if (!any) sea[low] = 1;
}

inline SphereRivers SolveSphere(const SphereGraph& g, const SphereTable& t, const SphereSettings& set) {
    const size_t N = g.slots; const CubeSphere& s = g.s;
    SphereRivers r;
    r.at.resize(N); r.sed.assign(N, 0); r.fill.assign(N, 0); r.rcv.assign(N, -1); r.area.assign(N, 0); r.flux.assign(N, 0); r.basin.assign(N, -1);
    for (auto* v : { &r.h, &r.up, &r.rain }) v->assign(N, 0);
    for (auto& v : r.rock) v.assign(N, 0);
    const std::array<int64_t, 4> turn = TurnOf(set.seed);
    ParallelCells(N, set.threads, [&](size_t c) {
        if (!g.here(c)) return;
        r.at[c] = SpotOf(s, g.name(c), set.jitter, set.seed);
        const Start o = StartAt(set.turn ? Turned(r.at[c], turn) : r.at[c], s.radius, set.seed);
        r.h[c] = o.height; r.up[c] = o.uplift; r.rain[c] = o.rain;
        for (int k = 0; k < kColumnFields; ++k) r.rock[k][c] = o.rock[k];
    });
    const Columns rock = r.columns();
    std::vector<int32_t> &h = r.h, &fill = r.fill, &rcv = r.rcv; std::vector<int64_t> &area = r.area, &flux = r.flux; std::vector<uint8_t>& sea = r.sea;
    std::vector<int32_t> order(N), fifo(N), feeds(N), a; std::vector<int64_t> power(N); std::vector<uint8_t> seen(N);
    r.level.assign(N, 0); std::vector<int64_t>& level = r.level; // level: the flood's own, 1/unit mm; `fill` is it in whole mm, rounded down: under 1 mm of water is dry ground. Rounded up, a silted flat stayed a film of water that no river cut and no uplift raised
    const int64_t nominal = (int64_t)s.cell * s.cell, shortest = (int64_t)s.cell * 200; // m2; mm: no link counts as shorter
    auto length = [&](size_t c, size_t o) { return std::max(shortest, Length(r.at[c], r.at[o])); }; // mm
    auto size = [&](size_t c) { return (int64_t)t.area[g.inFace(c)]; };
    const int64_t unit = set.rise && set.fine ? 1000 : 1;
    for (int step = 0; step <= set.steps; ++step) { // one more flood at the end: water and lakes of the final ground
        FindSphereSea(g, t, h, sea);
        RadixQueue q;
        for (size_t c = 0; c < N; ++c) {
            seen[c] = !g.here(c) || sea[c]; fill[c] = h[c];
            if (g.here(c) && sea[c] && !set.rise) q.push(h[c], (int32_t)c);
        }
        size_t n = 0, head = 0, tail = 0;
        if (set.rise) { // shortest way by true length: a node is settled when it is taken out, and may be put in more than once
            WideQueue wide;
            for (size_t c = 0; c < N; ++c) {
                seen[c] = !g.here(c); level[c] = INT64_MAX;
                if (g.here(c) && sea[c]) { level[c] = h[c] * unit; wide.push(level[c], (int32_t)c); }
            }
            while (!wide.empty()) {
                const int32_t c = wide.pop();
                if (seen[c]) continue;
                seen[c] = 1; order[n++] = c; fill[c] = (int32_t)(level[c] >= 0 ? level[c] / unit : -((unit - 1 - level[c]) / unit));
                g.next((size_t)c, [&](size_t o) {
                    if (seen[o]) return;
                    const int64_t climb = set.link ? set.rise * unit : std::max<int64_t>(1, length((size_t)c, o) * set.rise * unit / (s.cell * 1000));
                    const int64_t v = std::max(h[o] * unit, level[c] + climb);
                    if (v < level[o]) { level[o] = v; wide.push(v, (int32_t)o); }
                });
            }
        }
        while (head < tail || !q.empty()) {
            const int32_t c = head < tail && (q.empty() || fill[fifo[head]] <= q.top()) ? fifo[head++] : q.pop();
            order[n++] = c;
            g.next((size_t)c, [&](size_t o) {
                if (seen[o]) return;
                seen[o] = 1;
                if (h[o] <= fill[c] + 1) { fill[o] = fill[c] + 1; fifo[tail++] = (int32_t)o; }
                else { fill[o] = h[o]; q.push(h[o], (int32_t)o); }
            });
        }
        r.reached = n;
        if (!set.rise) std::copy(fill.begin(), fill.end(), level.begin());
        ParallelCells(N, set.threads, [&](size_t c) {
            rcv[c] = -1; area[c] = 0;
            if (step < set.steps) flux[c] = 0;
            if (!g.here(c)) return;
            area[c] = size(c) * r.rain[c] / 1000;
            if (sea[c]) return;
            if (set.facet) { rcv[c] = Downhill(g, r.at, level, c, set.seed); return; }
            int64_t best = 0; const uint64_t id = (uint64_t)g.name(c) * 0x9e3779b185ebca87ull;
            g.next(c, [&](size_t o) { // by name, so the first of equal ones is the lowest name
                if (level[o] >= level[c]) return;
                const uint32_t roll = Hash32(set.seed ^ id ^ ((uint64_t)g.name(o) * 0xc2b2ae3d27d4eb4full));
                const int64_t v = (level[c] - level[o]) * 100000 * s.cell / length(c, o) * (256 + (int64_t)(roll & 511));
                if (v > best) { best = v; rcv[c] = (int32_t)o; }
            });
        });
        for (size_t i = n; i-- > 0;) { const int32_t c = order[i]; if (rcv[c] >= 0) area[rcv[c]] += area[c]; }
        if (step == set.steps) break;
        // uplift and incision, downstream first
        for (size_t i = 0; i < n; ++i) {
            const int32_t c = order[i], d = rcv[c];
            power[c] = 0;
            if (d < 0) continue;
            const int64_t was = h[c] + (int64_t)r.up[c] * set.uplift / 100;
            if (fill[c] > h[c]) { h[c] = (int32_t)std::min<int64_t>(fill[c], was + (fill[c] - h[c]) / 4); continue; } // under a lake
            const int64_t f = (int64_t)set.cut * (int64_t)Isqrt((uint64_t)area[c]) * (1300 - RockHard(rock.at(c), h[c], s.cell)) * 65536 / (1000 * length(c, d));
            power[c] = std::max<int64_t>(1, f);
            const int64_t low = h[d], cut = was > low ? (was * 65536 + f * low) / (65536 + f) : was;
            h[c] = (int32_t)cut;
            flux[c] += (was - cut) * size(c);
        }
        // sediment, upstream first
        std::fill(feeds.begin(), feeds.end(), INT32_MAX);
        for (size_t i = n; i-- > 0;) {
            const int32_t c = order[i], d = rcv[c];
            if (d < 0) continue;
            const int64_t here = size(c), fall = std::max<int64_t>(0, (int64_t)h[c] - h[d]), slope = fall * s.cell * 1000 / length(c, d); // mm over a cell
            const int64_t carry = slope * (int64_t)Isqrt((uint64_t)(area[c] / nominal) + 1) * nominal;
            if (flux[c] > carry) {
                const int64_t room = (power[c] ? feeds[c] : fill[c]) - (int64_t)h[c], most = std::max<int64_t>(0, std::min<int64_t>({ (flux[c] - carry) / 8 / here, 2000, room }));
                const int64_t drop = power[c] ? std::clamp<int64_t>(flux[c] / std::max(area[c], here) * 65536 / power[c] - fall, 0, most) : most; // Silt
                h[c] += (int32_t)drop; r.sed[c] += (int32_t)drop; flux[c] -= drop * here;
            }
            flux[d] += flux[c]; feeds[d] = std::min(feeds[d], power[c] ? h[c] : std::max(h[c], fill[c]));
        }
        for (int pass = 0; pass < set.widen; ++pass) { // sideways wear
            a = h;
            ParallelCells(N, set.threads, [&](size_t c) {
                if (!g.here(c) || sea[c]) return;
                g.next(c, [&](size_t o) {
                    if (area[o] < 4000000) return;
                    const int64_t stand = a[o] + length(c, o) * RockHard(rock.at(c), a[c], s.cell) / 2000;
                    if (stand < h[c]) h[c] = (int32_t)stand;
                });
            });
        }
    }
    for (size_t i = 0; i < r.reached; ++i) { const int32_t c = order[i], d = rcv[c]; if (d >= 0) r.basin[c] = sea[d] ? g.name(c) : r.basin[d]; }
    return r;
}

// A hash per field over the nodes in the order of their names: the same however the faces are stored.
inline std::vector<std::pair<std::string, uint64_t>> SphereHashes(const SphereGraph& g, const SphereRivers& r) {
    const char* names[] = { "place", "start", "height", "area", "lake", "sediment", "load", "down", "sea", "basin" };
    std::vector<std::pair<std::string, uint64_t>> out;
    for (const char* n : names) out.push_back({ n, 1469598103934665603ull });
    auto mix = [&](int k, int64_t v) { uint64_t& x = out[k].second; x = (x ^ (uint64_t)v) * 1099511628211ull; x ^= x >> 29; };
    for (int32_t id = 0; id < (int32_t)g.slots; ++id) {
        const size_t c = (size_t)g.slot(id);
        if (!g.here(c)) continue;
        for (int k = 0; k < 3; ++k) mix(0, r.at[c][k]);
        mix(1, r.up[c]); mix(1, r.rain[c]); for (const auto& f : r.rock) mix(1, f[c]);
        mix(2, r.h[c]); mix(3, r.area[c]); mix(4, r.fill[c] - r.h[c]); mix(5, r.sed[c]); mix(6, r.flux[c]);
        mix(7, r.rcv[c] < 0 ? -1 : g.name((size_t)r.rcv[c])); mix(8, r.sea[c]); mix(9, r.basin[c]);
    }
    return out;
}

// The runs of T1; empty: every field came out the same.
inline std::string SphereOrderDiff(const CubeSphere& s, SphereSettings set, std::string* report = nullptr) {
    const SphereTable t(s); std::vector<std::pair<std::string, uint64_t>> first;
    for (const std::array<int, 6>& order : { std::array<int, 6>{ 0, 1, 2, 3, 4, 5 }, std::array<int, 6>{ 5, 4, 3, 2, 1, 0 }, std::array<int, 6>{ 3, 0, 4, 1, 5, 2 } }) {
        const SphereGraph g(s, order);
        for (const int threads : { 1, 4, 8 }) {
            set.threads = threads;
            const auto now = SphereHashes(g, SolveSphere(g, t, set));
            if (first.empty()) first = now;
            for (size_t k = 0; k < now.size(); ++k) if (now[k].second != first[k].second) return now[k].first + " differs with " + std::to_string(threads) + " threads, faces from " + std::to_string(order[0]);
        }
    }
    if (report) for (const auto& [n, h] : first) { char line[64]; snprintf(line, sizeof line, " %s %016llx", n.c_str(), (unsigned long long)h); *report += line; }
    return {};
}

} // namespace stack

#endif // STACK_SPHERE_RIVERS_H
