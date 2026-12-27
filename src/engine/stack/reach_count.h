#pragma once
// PROBE (#2516): natural reaches of 20-250 km2 in the rivers25 record, and the unit each would need. Read only; not for merge.
#include "fine_erosion.h"
#include "layers_region.h"
#include "tool.h"
namespace stack {
inline int ReachCount(uint64_t seed, int64_t km, int64_t px, int64_t py) {
    Config c; c.world = { 0, 0, km * 1000, km * 1000 }; c.area = { 0, 0, 20000, 20000 }; c.threads = 6; c.seed = seed;
    std::vector<Layer> list = ToolList("thin"); const char* last = px ? "slopes10" : "rivers25"; while (list.back().name != last) list.pop_back();
    const Result r = Run(list, c); if (!r.ok) { printf("%s\n", r.error.c_str()); return 1; }
    const Field &A = r.fields.at("rivers25.area"), &dn = r.fields.at("rivers25.down"), &L = r.fields.at("rivers25.lake"), &H = r.fields.at("rivers25.height");
    const int W = A.w, D = A.h; const size_t N = A.v.size();
    printf("RC seed %llu world %lld km: rivers25 holds nodes %lld..%lld %lld..%lld (m %lld..%lld), area asked %lld..%lld\n", (unsigned long long)seed, (long long)km, (long long)A.i0, (long long)A.i0 + W - 1, (long long)A.j0, (long long)A.j0 + D - 1, (long long)A.i0 * 25, (long long)(A.i0 + W - 1) * 25, (long long)c.area.x0, (long long)c.area.x1);
    if (px) { // the same record when a 2 km tile at the river is asked for
        Config t = c; t.area = { px - 1000, py - 1000, px + 1000, py + 1000 }; std::vector<Layer> small = list;
        const Result q = Run(small, t); if (!q.ok) return 1;
        bool same = true; for (const char* n : { "area", "down", "lake", "height" }) same &= q.fields.at(std::string("rivers25.") + n).v == r.fields.at(std::string("rivers25.") + n).v;
        const Field& S = q.fields.at("slopes10.height");
        printf("RC (e) seed %llu: rivers25 of a 2 km tile: %s over the whole world; its slopes10 only %lld..%lld %lld..%lld m\n", (unsigned long long)seed, same ? "the SAME bytes" : "DIFFERS", (long long)S.i0 * 10, (long long)(S.i0 + S.w - 1) * 10, (long long)S.j0 * 10, (long long)(S.j0 + S.h - 1) * 10);
    }
    auto edge = [&](int32_t k) { const int x = k % W, y = k / W; return !x || !y || x == W - 1 || y == D - 1; };
    auto next = [&](int32_t k) -> int32_t { const int32_t d = dn.v[k]; if (d < 0) return -1; const int x = k % W + d % 3 - 1, y = k / W + d / 3 - 1; return x < 0 || y < 0 || x >= W || y >= D ? -1 : y * W + x; };
    std::vector<uint8_t> sea; FindSea(H.v.data(), N, 625, sea, [&](size_t k) { return edge((int32_t)k); }, [&](size_t k, auto&& visit) { const int x = (int)(k % W), y = (int)(k / W); for (int v = std::max(0, y - 1); v <= std::min(D - 1, y + 1); ++v) for (int u = std::max(0, x - 1); u <= std::min(W - 1, x + 1); ++u) visit((size_t)v * W + u); });
    std::vector<int32_t> big(N, -1); // the largest river in, tie: lowest direction index
    for (int y = 0; y < D; ++y) for (int x = 0; x < W; ++x) for (int q = 0; q < 9; ++q) {
        const int u = x + q % 3 - 1, v = y + q / 3 - 1; if (q == 4 || u < 0 || v < 0 || u >= W || v >= D) continue;
        const int32_t o = v * W + u, k = y * W + x; if (next(o) == k && (big[k] < 0 || A.v[o] > A.v[big[k]])) big[k] = o;
    }
    std::vector<int32_t> pool(N, 0); // nodes of the water of 0.5 m and more here
    { std::vector<uint8_t> seen(N, 0); std::vector<int32_t> q; for (size_t s = 0; s < N; ++s) { if (seen[s] || L.v[s] < 500 || sea[s]) continue; q.assign(1, (int32_t)s); seen[s] = 1;
        for (size_t h = 0; h < q.size(); ++h) for (int d = 0; d < 9; ++d) { const int x = q[h] % W + d % 3 - 1, y = q[h] / W + d / 3 - 1; if (x < 0 || y < 0 || x >= W || y >= D) continue; const int32_t o = y * W + x; if (!seen[o] && L.v[o] >= 500 && !sea[o]) { seen[o] = 1; q.push_back(o); } }
        for (int32_t o : q) pool[o] = (int32_t)q.size(); } }
    const std::vector<int32_t> piece = FineErosion::Pieces(A, dn);
    struct Unit { double km2; int64_t w, h; double mb; };
    auto unit = [&](const std::vector<int32_t>& chain) {
        std::vector<uint8_t> part(N, 0), on(N, 0); for (int32_t k : chain) { on[k] = 1; part[piece[k]] = 1; }
        for (size_t k = 0; k < N; ++k) if (A.v[k] >= 1000) { const int32_t o = next((int32_t)k); if (o >= 0 && on[o] && !part[piece[k]]) part[piece[k]] = 2; }
        int64_t n = 0; int x0 = W, x1 = 0, y0 = D, y1 = 0; for (size_t k = 0; k < N; ++k) if (part[piece[k]] && !sea[k]) { ++n; const int x = (int)(k % W), y = (int)(k / W); x0 = std::min(x0, x); x1 = std::max(x1, x); y0 = std::min(y0, y); y1 = std::max(y1, y); }
        Unit u; u.km2 = n * 625e-6; u.w = (x1 - x0 + 1) * 25; u.h = (y1 - y0 + 1) * 25;
        u.mb = u.km2 * 6 + (double)u.w * u.h / 100 * 128 / 1e6; return u; }; // 6 MB per km2 worked, 128 B per 10 m node of the window (both measured, 2 m step note)
    if (px) { MovingRiver m; m.s.atX = px; m.s.atY = py; if (m.find(r, c.area)) { std::vector<int32_t> ch; for (auto [i, j] : m.chain) ch.push_back((int32_t)((j - A.j0) * W + i - A.i0)); const Unit u = unit(ch); printf("RC today's 5 km box, seed %llu: %zu nodes, unit %.2f km2, spans %lld x %lld m\n", (unsigned long long)seed, ch.size(), u.km2, (long long)u.w, (long long)u.h); } }
    auto band = [&](int32_t k) { return A.v[k] >= 20000 && A.v[k] <= 250000 && !sea[k]; };
    for (int rule = 0; rule < 3; ++rule) { // which standing water ends a reach
        auto lake = [&](int32_t k) { return rule == 0 ? false : rule == 1 ? pool[k] >= 80 : pool[k] > 0; };
        auto fallen = [&](int32_t k, int32_t o) { return (int64_t)H.v[k] - H.v[o] > (int64_t)200 * (k % W != o % W && k / W != o / W ? 35355 : 25000) / 1000; };
        auto joined = [&](int32_t k, int32_t o) { return band(k) && band(o) && !lake(k) && !lake(o) && big[o] == k && !fallen(k, o); };
        std::vector<double> lens; std::map<std::string, int> ends; double total = 0; size_t longest = 0; std::string text; Unit most{}; int edges = 0;
        for (size_t s = 0; s < N; ++s) {
            const int32_t k = (int32_t)s; if (!band(k) || lake(k) || (big[k] >= 0 && joined(big[k], k))) continue;
            std::vector<int32_t> ch{ k }; double len = 0; for (int32_t o; (o = next(ch.back())) >= 0 && joined(ch.back(), o);) { len += dn.v[ch.back()] % 2 ? 25 : 35.355; ch.push_back(o); }
            const int32_t up = big[k], e = ch.back(), o = next(e);
            const char* a = up < 0 ? "none" : lake(up) ? "lake" : A.v[up] < 20000 ? "20" : fallen(up, k) ? "fall" : "other";
            const char* b = o < 0 ? (edge(e) ? "EDGE" : sea[e] ? "sea" : "sink") : edge(o) ? "EDGE" : sea[o] ? "sea" : lake(o) ? "lake" : A.v[o] > 250000 && big[o] == e ? "250" : big[o] != e ? "bigger" : fallen(e, o) ? "fall" : "other";
            ++ends[std::string(a) + ">" + b]; lens.push_back(len / 1000); total += len / 1000; if (b[0] == 'E') ++edges;
            if (rule == 1 && len > 8000) for (int32_t side : { 2000, 5000, 10000 }) { // the stretches between joins with side rivers of this size
                double way = 0, longestWay = 0; int cuts = 0;
                for (size_t q = 1; q < ch.size(); ++q) {
                    way += dn.v[ch[q - 1]] % 2 ? 25 : 35.355; longestWay = std::max(longestWay, way); bool join = false;
                    for (int d = 0; d < 9; ++d) { const int x = ch[q] % W + d % 3 - 1, y = ch[q] / W + d / 3 - 1; if (d == 4 || x < 0 || y < 0 || x >= W || y >= D) continue; const int32_t v = y * W + x; join |= v != ch[q - 1] && next(v) == ch[q] && A.v[v] >= side; }
                    if (join) { ++cuts; way = 0; }
                }
                printf("RC side seed %llu world %lld, reach of %.2f km from %lld %lld: side rivers of %d km2 and more: %d joins, longest way without one %.2f km\n", (unsigned long long)seed, (long long)km, len / 1000, (long long)(k % W) * 25, (long long)(k / W) * 25, side / 1000, cuts, longestWay / 1000);
            }
            const Unit u = unit(ch); if (u.km2 > most.km2) { most = u; longest = ch.size(); }
            if (rule == 1 || len > 8000) { char t[240]; snprintf(t, sizeof t, "RC   rule %d %s>%s %.2f km, %lld %lld to %lld %lld, %.0f to %.0f km2, %.0f to %.0f m; unit %.1f km2, spans %lld x %lld m, %.0f MB\n", rule, a, b, len / 1000, (long long)(A.i0 + k % W) * 25, (long long)(A.j0 + k / W) * 25, (long long)(A.i0 + e % W) * 25, (long long)(A.j0 + e / W) * 25, A.v[k] / 1e3, A.v[e] / 1e3, H.v[k] / 1e3, H.v[e] / 1e3, u.km2, (long long)u.w, (long long)u.h, u.mb); text += t; }
        }
        std::sort(lens.begin(), lens.end()); if (lens.empty()) { printf("RC rule %d: no reach\n", rule); continue; }
        printf("RC seed %llu world %lld, lakes %s: %zu reaches, %.1f km; length median %.2f, p90 %.2f, longest %.2f km; %zu under 1.5 km; %d end at the world's edge; biggest unit %.1f km2, %lld x %lld m, %.0f MB, %zu nodes; ends", (unsigned long long)seed, (long long)km, rule == 0 ? "ignored" : rule == 1 ? "of 5 ha and more" : "all", lens.size(), total, lens[lens.size() / 2], lens[lens.size() * 9 / 10], lens.back(), (size_t)(std::lower_bound(lens.begin(), lens.end(), 1.5) - lens.begin()), edges, most.km2, (long long)most.w, (long long)most.h, most.mb, longest);
        for (const auto& [n, v] : ends) printf(" %s %d", n.c_str(), v); printf("\n%s", text.c_str());
    }
    if (px) { // why the automatic choice finds none: MovingRiver::find's own conditions, tallied by the first that fails
        const Field& S = r.fields.at("slopes10.height"); auto height = [&](int64_t i, int64_t j) { return S.at(FloorDiv(i * 25 + 5, 10), FloorDiv(j * 25 + 5, 10)); };
        int64_t start = 0, water = 0, end = 0, out = 0, low = 0, good = 0; int64_t bl = 0;
        for (int64_t j = 100; j <= 700; ++j) for (int64_t i = 100; i <= 700; ++i) {
            if (A.at(i, j) < 20000 || A.at(i, j) > 250000 || dn.at(i, j) < 0 || (i + 3 * j) % 11) continue;
            ++start; int64_t x = i, y = j; int why = 0, k = 0;
            for (; k < 80 && !why; ++k) { if (L.at(x, y) >= 1000) { why = 1; break; } const int32_t d = dn.at(x, y); if (d < 0) { why = 2; break; } x += d % 3 - 1; y += d / 3 - 1; if (x <= 40 || y <= 40 || x >= 760 || y >= 760) why = 3; }
            if (!why && height(x, y) <= 2000) why = 4;
            (why == 1 ? water : why == 2 ? end : why == 3 ? out : why == 4 ? low : good)++; bl += why == 1 ? k : 0;
        }
        printf("RC auto, seed %llu: %lld starts: %lld meet standing water of 1 m within 80 links (after %lld links, mean), %lld end first, %lld leave the area, %lld end at 2 m or lower, %lld pass; then", (unsigned long long)seed, (long long)start, (long long)water, (long long)(bl / std::max<int64_t>(1, water)), (long long)end, (long long)out, (long long)low, (long long)good);
        MovingRiver m; const bool ok = m.find(r, c.area); printf(" find: %s (%zu nodes in the box's chain, needs 60)\n", ok ? "a reach" : "none", m.chain.size());
    }
    return 0;
}
} // namespace stack
