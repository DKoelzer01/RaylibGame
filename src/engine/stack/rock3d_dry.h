#ifndef STACK_ROCK3D_DRY_H
#define STACK_ROCK3D_DRY_H

// (#6802, docs/notes/terrain-6802-overhangs.md) OFFLINE COUNT: where the land away from water is steep, and where a hard bed lies
// bare on a soft one there. Reads a world's stored fields (stacksim --out), changes nothing.
// Ground = weather5.height, 5 m: no finer height exists, the export only reads it at 2 m. Rock = the prototype's: a bed is hard from 500 on,
// weak sandstone and limestone (350) are soft, massive provinces have no beds; broken zones are left out.
// A contact is bare between two neighbour nodes if its height lies between theirs. Its length = crossed grid edges x 5 m x pi / 4. Slope: over
// 10 m, the steeper of the two nodes. Contacts of one bed (2 m up or down) at neighbour nodes are one place.
// Away from water: over 50 m from the edge of a drawn river (1 km2 or more), a lake deeper than 0.5 m, the sea. Smaller streams are not seen.
#include <array>
#include <cmath>
#include <numeric>
#include "frame.h"
#include "rock3d_river.h"

namespace stack::rock3d {

inline bool DryCount(const std::string& dir, const char* name) {
    Fld H, water, lake, rain; std::array<Field, 5> col; // bed, granite, basalt, karst, seq
    if (!H.load(dir + "/weather5.height.fld") || !water.load(dir + "/course10.water.fld") || !lake.load(dir + "/rivers25.lake.fld") || !rain.load(dir + "/plates400.rain.fld") || H.cell != 5) return false;
    for (int k = 0; k < 5; ++k) { Fld f; if (!f.load(dir + "/plates400." + kColumnName[k] + ".fld")) return false; Field& o = col[(size_t)k]; o.cell = f.cell; o.i0 = f.i0; o.j0 = f.j0; o.w = f.w; o.h = f.h; o.v = std::move(f.v); }
    const int W = H.w, D = H.h; const size_t N = (size_t)W * D; const auto& h = H.v;
    auto px = [&](int x) { return (H.i0 + x) * 5; }; auto py = [&](int y) { return (H.j0 + y) * 5; };
    auto column = [&](int x, int y) { Column c; const int64_t X = px(x), Y = py(y); c.bed = col[0].spline(X, Y); c.granite = col[1].spline(X, Y); c.basalt = col[2].spline(X, Y); c.karst = col[3].spline(X, Y); c.seq = col[4].spline(X, Y); return c; };

    // metres to water: chamfer 5 / 7 over the 5 m nodes
    std::vector<int32_t> far(N, 1000000);
    for (int y = 0; y < D; ++y) for (int x = 0; x < W; ++x) {
        const int64_t X = px(x), Y = py(y);
        if (h[(size_t)y * W + x] <= 0 || water.at(FloorDiv(X + 5, 10), FloorDiv(Y + 5, 10)) <= 0 || lake.at(FloorDiv(X + 12, 25), FloorDiv(Y + 12, 25)) > 500) far[(size_t)y * W + x] = 0;
    }
    auto relax = [&](size_t c, int x, int y, int dx, int dy, int d) { const int u = x + dx, v = y + dy; if (u >= 0 && v >= 0 && u < W && v < D) far[c] = std::min(far[c], far[(size_t)v * W + u] + d); };
    for (int y = 0; y < D; ++y) for (int x = 0; x < W; ++x) { const size_t c = (size_t)y * W + x; relax(c, x, y, -1, 0, 5); relax(c, x, y, 0, -1, 5); relax(c, x, y, -1, -1, 7); relax(c, x, y, 1, -1, 7); }
    for (int y = D - 1; y >= 0; --y) for (int x = W - 1; x >= 0; --x) { const size_t c = (size_t)y * W + x; relax(c, x, y, 1, 0, 5); relax(c, x, y, 0, 1, 5); relax(c, x, y, 1, 1, 7); relax(c, x, y, -1, 1, 7); }

    std::vector<int32_t> slope(N, 0); // permille over 10 m
    for (int y = 1; y < D - 1; ++y) for (int x = 1; x < W - 1; ++x) { const size_t c = (size_t)y * W + x; const double a = h[c + 1] - h[c - 1], b = h[c + W] - h[c - W]; slope[c] = (int32_t)(std::sqrt(a * a + b * b) / 10); }

    // 1. the slopes of the land; square kilometres
    static constexpr int kAt[] = { 690, 1000, 1200, 1490, 1732, 2050 };
    double land = 0, dryLand = 0, steep[6][2] = {}; int32_t most[2] = {}; size_t mostAt[2] = {};
    const int KW = (W - 1) / 200, KD = (D - 1) / 200; std::vector<uint8_t> hilly((size_t)KW * KD, 0); int kinds[4] = {}; // 1 km squares
    for (size_t c = 0; c < N; ++c) if (h[c] > 0) { const int dry = far[c] > 50; land += 25; dryLand += dry ? 25 : 0; for (int k = 0; k < 6; ++k) steep[k][dry] += slope[c] >= kAt[k] ? 25 : 0; if (slope[c] > most[dry]) { most[dry] = slope[c]; mostAt[dry] = c; } }
    for (int b = 0; b < KD; ++b) for (int a = 0; a < KW; ++a) {
        int32_t lo = INT32_MAX, hi = INT32_MIN; int on = 0, beds = 0, asked = 0;
        for (int y = 0; y < 200; ++y) for (int x = 0; x < 200; ++x) { const int32_t z = h[(size_t)(b * 200 + y) * W + a * 200 + x]; lo = std::min(lo, z); hi = std::max(hi, z); on += z > 0; if (x % 20 == 10 && y % 20 == 10) { ++asked; beds += Massive(column(a * 200 + x, b * 200 + y), z) < 0; } }
        if (on < 36000) continue;
        ++kinds[0]; const bool layered = beds * 2 >= asked; kinds[1] += layered; if (hi - lo >= 100000) { ++kinds[2]; if (layered) { ++kinds[3]; hilly[(size_t)b * KW + a] = 1; } }
    }
    printf("R3 %s dry: land %.1f km2, away from water (over 50 m) %.1f km2; whole 1 km squares of land %d, layered rock %d, 100 m of relief or more %d, both (\"hilly\") %d\n", name, land / 1e6, dryLand / 1e6, kinds[0], kinds[1], kinds[2], kinds[3]);
    for (int k = 0; k < 6; ++k) printf("R3 %s dry: slope over 10 m of %d permille (%.0f degrees) or more: away from water %.3f km2 (%.3f %%), near it %.3f km2\n", name, kAt[k], std::atan(kAt[k] / 1000.0) * 57.2958, steep[k][1] / 1e6, 100 * steep[k][1] / std::max(1.0, dryLand), steep[k][0] / 1e6);
    for (int d = 1; d >= 0; --d) printf("R3 %s dry: steepest 10 m %s water: %d permille (%.0f degrees) at %lld %lld\n", name, d ? "away from" : "near", most[d], std::atan(most[d] / 1000.0) * 57.2958, (long long)px((int)(mostAt[d] % W)), (long long)py((int)(mostAt[d] / W)));

    // 2. faces over 60 degrees and 2 m high on the drawn surface (Catmull-Rom through the 5 m nodes, read every metre)
    std::vector<uint8_t> face(N, 0); int64_t points[2] = {};
    {
        auto cr = [](double a, double b, double c, double d, double t) { return b + 0.5 * t * (c - a + t * (2 * a - 5 * b + 4 * c - d + t * (3 * (b - c) + d - a))); };
        auto at = [&](double X, double Y) { // in nodes
            const int i = (int)std::floor(X), j = (int)std::floor(Y); double r[4];
            for (int q = 0; q < 4; ++q) { const int v = std::clamp(j + q - 1, 0, D - 1); auto H1 = [&](int u) { return (double)h[(size_t)v * W + std::clamp(u, 0, W - 1)]; }; r[q] = cr(H1(i - 1), H1(i), H1(i + 1), H1(i + 2), X - i); }
            return cr(r[0], r[1], r[2], r[3], Y - j);
        };
        for (int y = 1; y < D - 2; ++y) for (int x = 1; x < W - 2; ++x) {
            const size_t c = (size_t)y * W + x; const auto m = std::minmax({ h[c], h[c + 1], h[c + W], h[c + W + 1] }); if (m.first <= 0 || m.second - m.first < 5000) continue;
            for (int v = 0; v < 5; ++v) for (int u = 0; u < 5; ++u) {
                const double X = x + u / 5.0, Y = y + v / 5.0, a = at(X + 0.05, Y) - at(X - 0.05, Y), b = at(X, Y + 0.05) - at(X, Y - 0.05), s = std::sqrt(a * a + b * b); // mm over 0.5 m
                if (s < 866) continue;
                const double e = 0.5774 / 5; // 1.155 m in all, the point in the middle
                if (at(X + a / s * e, Y + b / s * e) - at(X - a / s * e, Y - b / s * e) < 2000) continue;
                const size_t n = (size_t)(y + (v > 2)) * W + x + (u > 2); face[n] = 1; ++points[far[n] > 50];
            }
        }
    }

    // 3. bare contacts, hard on soft
    struct Contact { int32_t node, rel; int16_t edges, thick, soft, over, clear; int32_t z, slope, dip, gather; }; // gather: m of ground behind the face, straight uphill, that lies in the hard bed itself: rain there can sink to the contact
    std::vector<Contact> all; std::vector<int32_t> first(N, -1), next; const auto& beds = Beds(); const int TALL = Sequences::TALL;
    for (int y = 3; y < D - 3; ++y) for (int x = 3; x < W - 3; ++x) {
        const size_t c = (size_t)y * W + x; if (h[c] <= 0 || std::max({ slope[c], slope[c + 1], slope[c - 1], slope[c + W], slope[c - W] }) < 300) continue;
        const size_t nb[4] = { c - 1, c + 1, c - W, c + W }; int32_t low = h[c]; for (size_t o : nb) low = std::min(low, h[o]);
        if (low >= h[c]) continue;
        const Column k = column(x, y); if (Massive(k, h[c]) >= 0) continue;
        const int s = Sequences::Step(k.seq); auto hard = [&](int64_t m) { return beds.hard[s][(size_t)(m - FloorDiv(m, TALL) * TALL)] >= 500; };
        for (int64_t m = FloorDiv((int64_t)low - k.bed, 1000); m <= FloorDiv((int64_t)h[c] - k.bed, 1000); ++m) { // the cell m .. m + 1 m over the bed's zero
            if (!hard(m) || hard(m - 1)) continue;
            const int64_t z = k.bed + m * 1000; int edges = 0, steepest = slope[c]; for (size_t o : nb) if (h[o] < z && h[c] >= z) { ++edges; steepest = std::max(steepest, slope[o]); }
            if (!edges) continue;
            Contact q{}; q.node = (int32_t)c; q.rel = (int32_t)m; q.edges = (int16_t)edges; q.z = (int32_t)z; q.slope = steepest;
            while (q.thick < 40 && hard(m + q.thick)) ++q.thick;
            while (q.soft < 40 && !hard(m - 1 - q.soft)) ++q.soft;
            int32_t top = h[c], foot = h[c]; for (int v = -2; v <= 2; ++v) for (int u = -2; u <= 2; ++u) { const int32_t o = h[c + (ptrdiff_t)v * W + u]; if (std::abs(u) <= 1 && std::abs(v) <= 1) top = std::max(top, o); foot = std::min(foot, o); }
            q.over = (int16_t)std::min<int64_t>(q.thick, (top - z) / 1000); // the hard bed's rock over the place one node (5 to 7 m) further in
            q.clear = (int16_t)std::min<int64_t>(q.soft, (z - foot) / 1000); // soft rock bare under it within 10 to 14 m
            const double gx = h[c + 1] - h[c - 1], gy = h[c + W] - h[c - W], g = std::sqrt(gx * gx + gy * gy); // how the bed dips out of the hill, permille
            if (g > 0) { const int64_t X = px(x), Y = py(y); const double bx = (col[0].spline(X + 50, Y) - col[0].spline(X - 50, Y)) / 100.0, by = (col[0].spline(X, Y + 50) - col[0].spline(X, Y - 50)) / 100.0; q.dip = (int32_t)((bx * gx + by * gy) / g);
                for (q.gather = 0; q.gather < 300; q.gather += 5) { const int u = (int)std::lround(x + gx / g * (q.gather / 5 + 1)), v = (int)std::lround(y + gy / g * (q.gather / 5 + 1)); if (u < 0 || v < 0 || u >= W || v >= D) break; const int64_t base = col[0].spline(px(u), py(v)) + m * 1000, top2 = h[(size_t)v * W + u]; if (top2 <= base || top2 >= base + q.thick * 1000) break; } }
            next.push_back(first[c]); first[c] = (int32_t)all.size(); all.push_back(q);
        }
    }
    printf("R3 %s dry: faces over 60 degrees of 2 m, read every metre: %lld points away from water, %lld near it; bare hard-on-soft contacts on slopes of 300 permille or more: %zu node records\n", name, (long long)points[1], (long long)points[0], all.size());

    struct Test { const char* what; int slope, over, clear; bool face; int softMost = 40, gather = 0, dip = -100000; };
    static constexpr Test kTests[] = {
        { "bare contact, slope 300+", 300, 0, 0, false }, { "slope 690+ (35 deg)", 690, 0, 0, false }, { "slope 690+, hard 4 m, soft 3 m", 690, 4, 3, false }, { "slope 690+, hard 9 m, soft 3 m", 690, 9, 3, false },
        { "slope 1000+ (45 deg)", 1000, 0, 0, false }, { "slope 1000+, hard 4 m, soft 3 m", 1000, 4, 3, false }, { "slope 1200+ (50 deg), hard 4 m, soft 3 m", 1200, 4, 3, false },
        { "slope 1490+ (56 deg)", 1490, 0, 0, false }, { "slope 1732+ (60 deg)", 1732, 0, 0, false }, { "face over 60 deg of 2 m at most 5 m away", 300, 0, 0, true }, { "the same, hard 4 m, soft 3 m", 300, 4, 3, true },
        { "slope 1000+, hard 4 m, soft 3 to 8 m on a hard floor", 1000, 4, 3, false, 8 }, { "the same, bed dips out 10 permille or more", 1000, 4, 3, false, 8, 0, 10 }, { "the same as the first, 30 m of the hard bed's own ground behind", 1000, 4, 3, false, 8, 30 }, { "the same, 60 m behind", 1000, 4, 3, false, 8, 60 }, { "30 m behind and dips out 10 or more", 1000, 4, 3, false, 8, 30, 10 }, { "slope 1000+, hard 9 m, soft 3 to 8 m", 1000, 9, 3, false, 8 },
        { "slope 690+, hard 4 m, soft 3 to 8 m, 30 m behind, dips out 10 or more", 690, 4, 3, false, 8, 30, 10 } };
    struct Group { double len = 0, best = 0; int node = 0, n = 0; int64_t over = 0, clear = 0, thick = 0, soft = 0, dip = 0, slope = 0, gather = 0; int far = INT32_MAX; };
    for (const Test& t : kTests) for (int dry = 1; dry >= 0; --dry) {
        auto ok = [&](const Contact& q) {
            if ((far[(size_t)q.node] > 50) != (dry == 1) || q.slope < t.slope || q.over < t.over || q.clear < t.clear || q.soft > t.softMost || q.gather < t.gather || q.dip < t.dip) return false;
            if (!t.face) return true;
            for (int v = -1; v <= 1; ++v) for (int u = -1; u <= 1; ++u) if (face[(size_t)(q.node + v * W + u)]) return true;
            return false;
        };
        std::vector<int32_t> up(all.size()); std::iota(up.begin(), up.end(), 0); std::vector<uint8_t> in(all.size()); for (size_t k = 0; k < all.size(); ++k) in[k] = ok(all[k]);
        auto root = [&](int32_t a) { while (up[(size_t)a] != a) a = up[(size_t)a] = up[(size_t)up[(size_t)a]]; return a; };
        for (size_t k = 0; k < all.size(); ++k) if (in[k]) for (int v = -1; v <= 1; ++v) for (int u = -1; u <= 1; ++u) for (int32_t o = first[(size_t)(all[k].node + v * W + u)]; o >= 0; o = next[(size_t)o])
            if (in[(size_t)o] && std::abs(all[(size_t)o].z - all[k].z) <= 4000 && std::abs(all[(size_t)o].rel - all[k].rel) <= 2) up[(size_t)root(o)] = root((int32_t)k);
        std::map<int32_t, Group> groups; double whole = 0;
        for (size_t k = 0; k < all.size(); ++k) if (in[k]) { const Contact& q = all[k]; Group& g = groups[root((int32_t)k)]; const double l = q.edges * 5 * 0.7854; whole += l; g.len += l; ++g.n; if (q.slope > g.best) { g.best = q.slope; g.node = q.node; } g.over += q.over; g.clear += q.clear; g.thick += q.thick; g.soft += q.soft; g.dip += q.dip; g.gather += q.gather; g.slope += q.slope; g.far = std::min(g.far, (int)far[(size_t)q.node]); }
        int places = 0, longer = 0, inHills = 0, outward = 0; std::vector<uint8_t> has((size_t)KW * KD, 0); std::vector<double> lens; std::vector<Group> list; double kept = 0;
        for (const auto& [r, g] : groups) { if (g.len < 15) continue; ++places; kept += g.len; longer += g.len >= 30; lens.push_back(g.len); outward += g.dip / g.n >= 10; list.push_back(g); const int a = g.node % W / 200, b = g.node / W / 200; if (a < KW && b < KD && hilly[(size_t)b * KW + a]) { ++inHills; has[(size_t)b * KW + a] = 1; } }
        std::sort(lens.begin(), lens.end()); const int with = std::accumulate(has.begin(), has.end(), 0); const double km2 = (dry ? dryLand : land - dryLand) / 1e6;
        printf("R3 %s dry: %s, %s: %.2f km of contact; places of 15 m or more %d (%.2f km, %.2f per km2), of 30 m or more %d, middle length %.0f m, bed dips out of the hill by 10 permille or more at %d; in hilly squares %d places = %.2f per square, %d of %d squares have one\n", name, t.what, dry ? "AWAY FROM WATER" : "near water", whole / 1000, places, kept / 1000, places / std::max(0.01, km2), longer, lens.empty() ? 0 : lens[lens.size() / 2], outward, inHills, inHills / std::max(1.0, (double)kinds[3]), with, kinds[3]);
        if (!dry || t.over != 4 || t.slope != 1000 || t.softMost != 8 || (t.dip < 0 && t.gather != 30)) continue;
        std::sort(list.begin(), list.end(), [](const Group& a, const Group& b) { return a.slope / a.n != b.slope / b.n ? a.slope / a.n > b.slope / b.n : a.node < b.node; });
        int shown = 0; std::vector<int> used;
        for (const Group& g : list) {
            if (g.len < 30 || g.far < 100) continue;
            bool near = false; for (int o : used) near = near || std::hypot(o % W - g.node % W, o / W - g.node / W) < 200; if (near) continue;
            used.push_back(g.node); const int x = g.node % W, y = g.node / W;
            printf("R3 %s dry:   at %lld %lld, ground %.0f m: %.0f m long, slope %lld permille in the middle, %.0f at most, hard bed %lld m (%lld over it 5 m in), soft %lld m (%lld bare), dips out %lld permille, %lld m behind, water %d m away, rain %d\n", name, (long long)px(x), (long long)py(y), h[(size_t)g.node] / 1000.0, g.len, (long long)(g.slope / g.n), g.best,
                   (long long)(g.thick / g.n), (long long)(g.over / g.n), (long long)(g.soft / g.n), (long long)(g.clear / g.n), (long long)(g.dip / g.n), (long long)(g.gather / g.n), g.far, rain.at(FloorDiv(px(x) + 200, 400), FloorDiv(py(y) + 200, 400)));
            if (++shown == 15) break;
        }
    }
    return true;
}

// Which layer makes the steep ground: the height every layer left, read over the same 20 m round each 5 m node away from water (the 25 m grids
// say less than that by nature), and what the 5 m ground's steepest nodes are: their rock, what the 10 m pass lets such beds stand, how high
// the steep stretch is, and where on its hill it lies.
inline bool DryLayers(const std::string& dir, const char* name) {
    static constexpr const char* kLayers[] = { "ice200", "rivers100", "rivers50", "rivers25", "slopes10", "course10", "fine10", "weather5" };
    Fld H, water, lake; std::array<Field, 5> col;
    if (!H.load(dir + "/weather5.height.fld") || !water.load(dir + "/course10.water.fld") || !lake.load(dir + "/rivers25.lake.fld")) return false;
    for (int k = 0; k < 5; ++k) { Fld f; if (!f.load(dir + "/plates400." + kColumnName[k] + ".fld")) return false; Field& o = col[(size_t)k]; o.cell = f.cell; o.i0 = f.i0; o.j0 = f.j0; o.w = f.w; o.h = f.h; o.v = std::move(f.v); }
    const int W = H.w, D = H.h; const auto& h = H.v;
    auto place = [&](int x, int y) { return std::pair<int64_t, int64_t>{ (H.i0 + x) * 5, (H.j0 + y) * 5 }; };
    auto dry = [&](int x, int y) { const auto [X, Y] = place(x, y); return h[(size_t)y * W + x] > 0 && water.at(FloorDiv(X + 5, 10), FloorDiv(Y + 5, 10)) >= 50000 && lake.at(FloorDiv(X + 12, 25), FloorDiv(Y + 12, 25)) <= 500; };
    for (const char* l : kLayers) {
        Fld f; if (!f.load(dir + "/" + l + ".height.fld")) { printf("R3 %s layer %s: no field\n", name, l); continue; }
        int64_t n = 0, over[4] = {}; std::vector<int> bins(600, 0);
        for (int y = 4; y < D - 4; y += 2) for (int x = 4; x < W - 4; x += 2) {
            if (!dry(x, y)) continue;
            const auto [X, Y] = place(x, y); const double a = (double)(f.lin((X + 10) * 1000, Y * 1000) - f.lin((X - 10) * 1000, Y * 1000)), b = (double)(f.lin(X * 1000, (Y + 10) * 1000) - f.lin(X * 1000, (Y - 10) * 1000)); const double s = std::sqrt(a * a + b * b) / 20;
            ++n; over[0] += s >= 690; over[1] += s >= 1000; over[2] += s >= 1490; over[3] += s >= 1732; ++bins[(size_t)std::min(599, (int)(s / 10))];
        }
        int64_t sum = 0; int mid = 0; while (mid < 599 && (sum += bins[(size_t)mid]) * 2 < n) ++mid;
        printf("R3 %s layer %s (%d m), away from water, slope over 20 m: middle %d permille; 690 or more %.2f %%, 1000 %.2f %%, 1490 %.2f %%, 1732 %.2f %%\n", name, l, f.cell, mid * 10, 100.0 * over[0] / n, 100.0 * over[1] / n, 100.0 * over[2] / n, 100.0 * over[3] / n);
    }
    auto slope = [&](int x, int y) { const size_t c = (size_t)y * W + x; const double a = h[c + 1] - h[c - 1], b = h[c + W] - h[c - W]; return std::sqrt(a * a + b * b) / 10; };
    int64_t n = 0, kind[3] = {}, stands = 0, tall[6] = {}, where[5] = {}, sharp = 0; double hardness = 0;
    for (int y = 45; y < D - 45; y += 3) for (int x = 45; x < W - 45; x += 3) {
        if (slope(x, y) < 1732 || !dry(x, y)) continue;
        ++n; const size_t c = (size_t)y * W + x; const auto [X, Y] = place(x, y); Column k; k.bed = col[0].spline(X, Y); k.granite = col[1].spline(X, Y); k.basalt = col[2].spline(X, Y); k.karst = col[3].spline(X, Y); k.seq = col[4].spline(X, Y);
        const int face = std::max(std::abs(h[c + 2] - h[c - 2]), std::abs(h[c + 2 * W] - h[c - 2 * W])), rock = RockHard(k, h[c], std::max(20, face / 200)); // as fine10 reads it
        const int m = Massive(k, h[c]); ++kind[m < 0 ? 0 : m == kLimestone ? 1 : 2]; hardness += rock; stands += slope(x, y) > 450 + rock * 1.6;
        double up = 0, down = 0; // along the steepest way, as long as it stays over 60 degrees
        for (int way = -1; way <= 1; way += 2) { double u = x, v = y; for (int q = 0; q < 200; ++q) { const int i = (int)std::lround(u), j = (int)std::lround(v); if (i < 2 || j < 2 || i >= W - 2 || j >= D - 2 || slope(i, j) < 1732) break; (way > 0 ? up : down) = std::abs(h[(size_t)j * W + i] - h[c]) / 1000.0; const size_t o = (size_t)j * W + i; const double a = h[o + 1] - h[o - 1], b = h[o + W] - h[o - W], g = std::sqrt(a * a + b * b); u += way * a / g; v += way * b / g; } }
        const double t = up + down; ++tall[t < 5 ? 0 : t < 10 ? 1 : t < 20 ? 2 : t < 40 ? 3 : t < 80 ? 4 : 5];
        int32_t lo = INT32_MAX, hi = INT32_MIN; for (int v = -40; v <= 40; v += 2) for (int u = -40; u <= 40; u += 2) { const int32_t o = h[c + (ptrdiff_t)v * W + u]; lo = std::min(lo, o); hi = std::max(hi, o); }
        ++where[std::min(4, (int)(5.0 * (h[c] - lo) / std::max(1, hi - lo)))]; sharp += slope(x, y) >= 2747;
    }
    const double q = 100.0 / std::max<int64_t>(1, n);
    printf("R3 %s nodes of 60 degrees or more away from water (every third node each way, %lld): layered %.0f %%, karst limestone %.0f %%, other massive %.0f %%; mean hardness %.0f; steeper than the 10 m pass lets these beds stand %.0f %%; 70 degrees or more %.1f %%\n", name, (long long)n, kind[0] * q, kind[1] * q, kind[2] * q, hardness / std::max<int64_t>(1, n), stands * q, sharp * q);
    printf("R3 %s height of the stretch over 60 degrees through them: under 5 m %.0f %%, 5 to 10 m %.0f %%, 10 to 20 m %.0f %%, 20 to 40 m %.0f %%, 40 to 80 m %.0f %%, more %.0f %%\n", name, tall[0] * q, tall[1] * q, tall[2] * q, tall[3] * q, tall[4] * q, tall[5] * q);
    printf("R3 %s where on the ground within 200 m, from the lowest fifth to the highest: %.0f %.0f %.0f %.0f %.0f %%\n", name, where[0] * q, where[1] * q, where[2] * q, where[3] * q, where[4] * q);
    return true;
}

} // namespace stack::rock3d

#endif // STACK_ROCK3D_DRY_H
