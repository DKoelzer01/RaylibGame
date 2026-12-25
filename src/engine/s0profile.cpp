#include "s0profile.h"
#include "swe.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <queue>

namespace s0sites {
namespace {

constexpr int kStep = 10;         // a section's length, in 1/5 m of way (a step to a side neighbour 5, to a corner one 7)
constexpr double kLen = 2.0;      // the same, m
constexpr double kG = 9.81;
constexpr double kFallM = 1.0;    // GUESS: a drop between two sections that ends fast flow (the plunge takes its energy)
// The grid's own resistance: a narrow channel at a slant turns a corner in every column. Velocity heads lost a metre, at 45
// degrees and up to kNarrowM wide, falling as the width squared; measured on settled windows of three rivers (2 to 10 m wide:
// 0.10 to 0.16, over 10 m 0.03, along the grid 0.00 to 0.01).
constexpr double kTurnLoss = 0.13, kNarrowM = 5.0;
// GUESS: the ground beside the river that its water fills: this many columns out, and no deeper (past a bank it runs off down
// a slope: a thin sheet, not a pool)
constexpr int kSideReach = 32;
constexpr int64_t kSideDeepUm = 1000000;
constexpr double kHighM = 12.0;   // no level is looked for further over a section's bed

struct Section {
    std::vector<int> at;          // its columns
    std::vector<double> bed;      // and their beds, the river's fall along the section taken out
    std::vector<double> rough;    // and their Manning n, up to this depth of water (swe::RiverBed)
    std::vector<double> full, over; // over: the n of what stands over that
    double way = 0, low = 0, fall = 0; // the columns' mean distance, lowest bed, the bed's fall a metre
    double rate = 0;              // m^3/s
    double slant = 0;             // of its flow to the grid: 0 along it, 1 at 45 degrees
    double given = -1;            // the level, where most of its columns have one
    int below = -1;               // the section it flows into
    int above = -1;               // of those that flow into it, the one with the most water
    double level = 0, crit = 0, fast = -1; // fast: the level in supercritical flow, -1: none
    bool control = false;         // passes at critical depth
};

double Pow53(double h) {
    const double c = 1e-4 * swe::CbrtE4((int64_t)(h * 1e6));
    return h * c * c;
}
double Carry(const Section& s, size_t k, double h) { // column k's conveyance, h deep: swe::RiverBed's law
    const double f = s.full[k], n0 = s.over[k];
    return h <= f ? Pow53(h) / s.rough[k] : Pow53(f) / s.rough[k] + (Pow53(h) - Pow53(f)) / n0;
}
struct Flow1 { double area = 0, carry = 0, top = 0, push = 0; }; // at a level: m^2, conveyance, m, first moment of area

Flow1 Look(const Section& s, double level) {
    Flow1 f;
    for (size_t k = 0; k < s.bed.size(); ++k) {
        const double h = level - s.bed[k];
        if (h <= 0) continue;
        f.area += h;
        f.carry += Carry(s, k, h);
        f.top += 1;
        f.push += 0.5 * h * h;
    }
    f.area /= kLen;
    f.carry /= kLen;
    f.top /= kLen;
    f.push /= kLen;
    return f;
}
double Head(const Section& s, double level) { // the energy level
    const Flow1 f = Look(s, level);
    if (f.area < 1e-6) return 1e12;
    return level + s.rate * s.rate / (2 * kG * f.area * f.area);
}
double Slope(const Section& s, double level) { // friction, m per m
    const Flow1 f = Look(s, level);
    if (f.carry < 1e-6 || f.area < 1e-6) return 1e6;
    const double narrow = std::min(1.0, kNarrowM / f.top), u = s.rate / f.area;
    return s.rate / f.carry * (s.rate / f.carry) + kTurnLoss * s.slant * narrow * narrow * u * u / (2 * kG);
}
double Momentum(const Section& s, double level) {
    const Flow1 f = Look(s, level);
    return f.area < 1e-6 ? 1e12 : s.rate * s.rate / (kG * f.area) + f.push;
}
// the level in [lo, hi] where up() turns true
template <class F> double Find(double lo, double hi, F&& up) {
    for (int k = 0; k < 40; ++k) {
        const double m = 0.5 * (lo + hi);
        (up(m) ? hi : lo) = m;
    }
    return hi;
}
double Critical(const Section& s) {
    return Find(s.low, s.low + kHighM, [&](double z) {
        const Flow1 f = Look(s, z);
        return kG * f.area * f.area * f.area >= s.rate * s.rate * f.top && f.area > 0;
    });
}

constexpr int kSlopeReach = 8, kHalfMax = 64; // columns: the surface's fall is taken over; the most half a cross-section has

} // namespace

Rough RiverRoughness(const RoughIn& in) {
    const int W = in.W, R = kSlopeReach;
    Rough out;
    out.nE4.assign((size_t)W * W, (uint16_t)kRoughE4);
    out.overE4 = out.nE4;
    auto wet = [&](size_t q) { return in.widthMm[q] > 0 && in.levelUm[q] >= 0 && in.levelUm[q] > in.bedUm[q]; }; // -1: dry, over a negative bed too
    for (int j = 0; j < W; ++j)
        for (int i = 0; i < W; ++i) {
            const size_t q = (size_t)j * W + i;
            if (in.widthMm[q] <= 0 || in.levelUm[q] < 0) continue;
            // the way the surface falls: least squares over the river round it, whole numbers up to the solving
            int64_t xx = 0, xy = 0, yy = 0, xl = 0, yl = 0;
            const int i0 = std::max(0, i - R), i1 = std::min(W - 1, i + R), j0 = std::max(0, j - R), j1 = std::min(W - 1, j + R);
            for (int y = j0; y <= j1; ++y)
                for (int x = i0; x <= i1; ++x) {
                    const size_t n = (size_t)y * W + x;
                    if (in.widthMm[n] <= 0 || in.levelUm[n] < 0) continue;
                    const int64_t dx = x - i, dy = y - j, l = in.levelUm[n] - in.levelUm[q];
                    xx += dx * dx; xy += dx * dy; yy += dy * dy; xl += dx * l; yl += dy * l;
                }
            const double a = (double)xx + 1, b = (double)xy, c = (double)yy + 1; // + 1: a channel one column wide has a fall across it too, 0
            const double gx = (c * (double)xl - b * (double)yl) / (a * c - b * b), gy = (a * (double)yl - b * (double)xl) / (a * c - b * b);
            const double g = std::sqrt(gx * gx + gy * gy);
            if (g < 1) continue; // under 1 um a metre
            const double ux = gx / g, uy = gy / g; // up the river
            // The fall above it and below it, the lesser: a pool beside a drop is not rough
            double up = 0, upW = 0, down = 0, downW = 0;
            for (int y = j0; y <= j1; ++y)
                for (int x = i0; x <= i1; ++x) {
                    const size_t n = (size_t)y * W + x;
                    if (in.widthMm[n] <= 0 || in.levelUm[n] < 0) continue;
                    const double s = (x - i) * ux + (y - j) * uy, l = 1e-6 * (double)(in.levelUm[n] - in.levelUm[q]);
                    (s > 0 ? up : down) += s * l;
                    (s > 0 ? upW : downW) += s * s;
                }
            const double fall = std::min(upW > 0 ? up / upW : 1e9, downW > 0 ? down / downW : 1e9);
            if (fall <= 0) continue;
            // the cross-section, square to that
            double carry = 0;
            int64_t rate = in.rateMm3s[q];
            int columns = 0;
            bool cut = false;
            for (const int side : { 1, -1 })
                for (int t = side > 0 ? 0 : 1; t <= kHalfMax; ++t) {
                    const int x = (int)std::floor(i + 0.5 - side * t * uy), y = (int)std::floor(j + 0.5 + side * t * ux);
                    if (x < 0 || y < 0 || x >= W || y >= W) { cut = true; break; }
                    const size_t n = (size_t)y * W + x;
                    if (in.widthMm[n] <= 0) break;
                    ++columns;
                    rate = std::max(rate, in.rateMm3s[n]);
                    if (!wet(n)) continue;
                    // no deeper than its channel (a head's is up to a metre, however little it is carved): a pool's
                    // hole is not the river's
                    const int64_t um = std::min<int64_t>(in.levelUm[n] - in.bedUm[n], std::max(in.carvedUm[n], 1000000));
                    const double c3 = 1e-4 * swe::CbrtE4(um);
                    carry += 1e-6 * (double)um * c3 * c3;
                }
            if (cut) carry *= std::max(1.0, 1e-3 * in.widthMm[q] / columns);
            if (rate <= 0) continue;
            // The solver's friction is each axis' own (g n^2 |u| u, not |v| u), so at a slant the same n lets more through: up to
            // 2^(1/4) times at 45 degrees
            carry *= std::sqrt(std::abs(ux)) * std::abs(ux) + std::sqrt(std::abs(uy)) * std::abs(uy);
            out.nE4[q] = (uint16_t)std::clamp(1e4 * carry * std::sqrt(fall) / (1e-9 * (double)rate), (double)kRoughE4, (double)kMaxRoughE4);
            out.overE4[q] = (uint16_t)std::clamp(1e4 * kRollN * std::sqrt(1e-6 * g), (double)kRoughE4, (double)out.nE4[q]);
        }
    return out;
}

Profile SteadyProfile(const ProfileIn& in) {
    const int W = in.W, N = W * W;
    Profile out;
    out.levelUm.assign((size_t)N, -1);
    out.velX.assign((size_t)N, 0);
    out.velY.assign((size_t)N, 0);
    auto each = [W](int q, auto&& f) { // the 8 neighbours
        const int i = q % W, j = q / W;
        for (int dj = -1; dj <= 1; ++dj)
            for (int di = -1; di <= 1; ++di)
                if ((di || dj) && i + di >= 0 && j + dj >= 0 && i + di < W && j + dj < W) f(q + dj * W + di, di && dj ? 7 : 5);
    };
    // the way to where the river leaves
    std::vector<int> way((size_t)N, INT32_MAX);
    using Item = std::pair<int, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> open;
    for (const int q : in.outlets)
        if (in.rateMm3s[(size_t)q] > 0 && way[(size_t)q] != 0) { way[(size_t)q] = 0; open.push({ 0, q }); }
    while (!open.empty()) {
        const auto [d, q] = open.top();
        open.pop();
        if (d > way[(size_t)q]) continue;
        each(q, [&, d = d](int n, int step) {
            if (in.rateMm3s[(size_t)n] <= 0 || way[(size_t)n] <= d + step) return;
            way[(size_t)n] = d + step;
            open.push({ d + step, n });
        });
    }
    // the sections: connected columns of one step of way
    std::vector<int> secOf((size_t)N, -1), order;
    for (int q = 0; q < N; ++q)
        if (way[(size_t)q] != INT32_MAX) order.push_back(q);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return way[(size_t)a] / kStep < way[(size_t)b] / kStep; });
    std::vector<Section> sec;
    std::vector<int> stack;
    for (const int q0 : order) {
        if (secOf[(size_t)q0] >= 0) continue;
        const int id = (int)sec.size(), step = way[(size_t)q0] / kStep;
        Section s;
        stack.assign(1, q0);
        secOf[(size_t)q0] = id;
        std::vector<std::pair<int, int>> below; // section, contacts
        int64_t rate = 0;
        while (!stack.empty()) {
            const int q = stack.back();
            stack.pop_back();
            s.at.push_back(q);
            rate = std::max(rate, in.rateMm3s[(size_t)q]);
            each(q, [&](int n, int) {
                if (way[(size_t)n] == INT32_MAX) return;
                const int d = way[(size_t)n] / kStep;
                if (d == step && secOf[(size_t)n] < 0) { secOf[(size_t)n] = id; stack.push_back(n); }
                if (d >= step) return;
                const int o = secOf[(size_t)n];
                const auto it = std::find_if(below.begin(), below.end(), [&](const auto& b) { return b.first == o; });
                if (it == below.end()) below.push_back({ o, 1 });
                else ++it->second;
            });
        }
        std::sort(s.at.begin(), s.at.end());
        s.rate = 1e-9 * (double)rate;
        s.low = 1e12;
        double given = 0;
        int known = 0, wet = 0;
        for (const int q : s.at) {
            s.way += 0.2 * way[(size_t)q] / (double)s.at.size();
            s.low = std::min(s.low, 1e-6 * (double)in.bedUm[(size_t)q]);
            const int64_t l = in.levelUm[(size_t)q];
            known += l >= 0;
            if (l > in.bedUm[(size_t)q] + 10000) { given += 1e-6 * (double)l; ++wet; }
        }
        if (2 * known >= (int)s.at.size() && wet > 0) s.given = given / wet;
        for (const auto& [o, n] : below) // the most contact; of equals the first
            if (s.below < 0 || n > std::find_if(below.begin(), below.end(), [&](const auto& b) { return b.first == s.below; })->second) s.below = o;
        if (s.below >= 0) {
            Section& b = sec[(size_t)s.below];
            if (b.above < 0 || sec[(size_t)b.above].rate < s.rate
                || (sec[(size_t)b.above].rate == s.rate && sec[(size_t)b.above].at.size() < s.at.size())) b.above = id;
        }
        sec.push_back(std::move(s));
    }
    auto ahead = [&](const Section& s, auto&& middle, double& dx, double& dy) { // from the middle of the section two up to that two down
        const Section *a = &s, *b = &s;
        for (int k = 0; k < 2; ++k) {
            if (a->above >= 0) a = &sec[(size_t)a->above];
            if (b->below >= 0) b = &sec[(size_t)b->below];
        }
        double ax, ay, bx, by;
        middle(*a, ax, ay);
        middle(*b, bx, by);
        dx = bx - ax;
        dy = by - ay;
        return dx * dx + dy * dy;
    };
    for (Section& s : sec) { // the bed's fall over the section and its neighbours, out of the columns' beds
        const Section& a = s.above >= 0 ? sec[(size_t)s.above] : s, &b = s.below >= 0 ? sec[(size_t)s.below] : s;
        const double up = &a == &s ? 1e9 : (a.low - s.low) / std::max(0.5, a.way - s.way), down = &b == &s ? 1e9 : (s.low - b.low) / std::max(0.5, s.way - b.way);
        if (up < 1e8 || down < 1e8) s.fall = std::clamp(std::min(up, down), 0.0, 0.3); // the lesser: a step beside it is not its own
        for (const int q : s.at) {
            s.rough.push_back(1e-4 * (in.rough ? in.rough->nE4[(size_t)q] : kRoughE4));
            s.over.push_back(1e-4 * (double)(in.rough ? in.rough->over((size_t)q, kRoughE4) : kRoughE4));
            s.full.push_back(in.rough ? std::max(0.0, 1e-6 * (double)(in.rough->levelUm[(size_t)q] - in.bedUm[(size_t)q])) : 0.0);
            s.bed.push_back(1e-6 * (double)in.bedUm[(size_t)q] - s.fall * (0.2 * way[(size_t)q] - s.way));
        }
    }
    for (Section& s : sec) {
        s.low = *std::min_element(s.bed.begin(), s.bed.end());
        s.crit = Critical(s);
        double dx, dy;
        const double len2 = ahead(s, [W](const Section& o, double& x, double& y) {
            x = y = 0;
            for (const int q : o.at) { x += q % W; y += q / W; }
            x /= (double)o.at.size();
            y /= (double)o.at.size();
        }, dx, dy);
        if (len2 > 0.25) s.slant = 2 * std::abs(dx * dy) / len2;
    }
    auto cut = [&](const Section& s) { // the window's edge takes part of it: no measure of the channel
        return s.below >= 0 && s.above < 0 && 10 * s.at.size() < 6 * sec[(size_t)s.below].at.size();
    };
    // up the river: slow flow, or critical (a section's `below` comes before it)
    for (Section& s : sec) {
        if (s.given >= 0) { s.level = s.given; continue; }
        s.level = s.crit;
        if (s.below < 0) { s.control = true; continue; }
        const Section& b = sec[(size_t)s.below];
        const double dx = std::max(0.5, s.way - b.way);
        if (cut(s)) { s.level = std::max(b.level, s.low + (b.level - b.low)); continue; }
        const double foot = std::max(b.level, b.crit); // to a given level under the critical one it falls over: that one holds nothing up
        const double need = Head(b, foot) + 0.5 * dx * Slope(b, foot);
        auto enough = [&](double z) { return Head(s, z) - 0.5 * dx * Slope(s, z) >= need; };
        s.control = enough(s.crit);
        if (!s.control) s.level = Find(s.crit, s.crit + kHighM, enough);
    }
    // down it: fast flow from the critical places on
    for (size_t k = sec.size(); k-- > 0;) {
        const Section& s = sec[k];
        if (s.below < 0 || !(s.control || s.fast >= 0 || (s.given >= 0 && s.given < s.crit))) continue;
        Section& b = sec[(size_t)s.below];
        if (b.above != (int)k || b.given >= 0 || s.low - b.low > kFallM) continue;
        const double z = s.fast >= 0 ? s.fast : s.level, dx = std::max(0.5, s.way - b.way);
        const double have = Head(s, z) - 0.5 * dx * Slope(s, z);
        const double narrow = kNarrowM * kLen / (double)b.at.size(); // turning in every column, the water never gets up to speed
        if (b.slant * narrow * narrow > 0.5) continue;
        auto spent = [&](double y) { return Head(b, y) + 0.5 * dx * Slope(b, y) <= have; };
        if (!spent(b.crit)) continue;
        const double y = Find(b.low, b.crit, spent);
        if (y < b.crit && Momentum(b, y) > Momentum(b, b.level)) b.fast = y;
    }
    out.sections = (int)sec.size();
    auto levelAt = [&](const Section& s, int q) {
        const double z = s.fast >= 0 ? s.fast : s.level;
        return z + (s.fast >= 0 || s.control ? s.fall * (0.2 * way[(size_t)q] - s.way) : 0.0);
    };
    auto middle = [&](const Section& s, double& x, double& y) { // of its water
        double n = 0;
        x = y = 0;
        for (size_t k = 0; k < s.at.size(); ++k) {
            const double h = std::max(1e-3, (s.fast >= 0 ? s.fast : s.level) - s.bed[k]);
            x += h * (s.at[k] % W);
            y += h * (s.at[k] / W);
            n += h;
        }
        x /= n;
        y /= n;
    };
    for (const Section& s : sec) {
        out.critical += s.control && s.fast < 0;
        out.fast += s.fast >= 0;
        for (const int q : s.at) out.levelUm[(size_t)q] = (int64_t)std::floor(levelAt(s, q) * 1e6);
        double dx, dy;
        const double len = std::sqrt(ahead(s, middle, dx, dy));
        const Flow1 f = Look(s, s.fast >= 0 ? s.fast : s.level);
        if (len < 0.5 || f.carry < 1e-6) continue;
        for (size_t k = 0; k < s.at.size(); ++k) {
            const double h = (s.fast >= 0 ? s.fast : s.level) - s.bed[k];
            if (h <= 0) continue;
            const double v = std::min(s.rate / f.carry * Carry(s, k, h) / h, 15.0); // Manning's share of the discharge
            out.velX[(size_t)s.at[k]] = (int64_t)(v * dx / len * 1e9);
            out.velY[(size_t)s.at[k]] = (int64_t)(v * dy / len * 1e9);
        }
    }
    // the low ground beside the river, as far as its water reaches over it
    std::vector<int> front, next;
    for (int q = 0; q < N; ++q)
        if (out.levelUm[(size_t)q] > in.bedUm[(size_t)q]) front.push_back(q);
    for (int k = 0; k < kSideReach && !front.empty() && !in.side.empty(); ++k, front.swap(next)) {
        next.clear();
        for (const int q : front)
            each(q, [&](int n, int step) {
                const int64_t level = out.levelUm[(size_t)q], bed = in.bedUm[(size_t)n];
                if (step != 5 || !in.side[(size_t)n] || out.levelUm[(size_t)n] >= 0 || bed >= level || level - bed > kSideDeepUm) return;
                out.levelUm[(size_t)n] = level;
                next.push_back(n);
            });
    }
    return out;
}

} // namespace s0sites

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <cstdio>
#include <tuple>

namespace {

using s0sites::Profile;
using s0sites::ProfileIn;

// A channel 6 columns wide along rows 20..25 of a 64 x 64 window, flowing west, with this bed; 6 m^3/s; its outlet's level given.
template <class F> Profile Channel(F&& bedM, double outletM, double rate = 6.0) {
    ProfileIn in;
    in.W = 64;
    in.bedUm.assign(64 * 64, 50000000);
    in.rateMm3s.assign(64 * 64, 0);
    in.levelUm.assign(64 * 64, -1);
    for (int j = 20; j < 26; ++j)
        for (int i = 0; i < 64; ++i) {
            in.bedUm[(size_t)j * 64 + i] = (int64_t)(bedM(i) * 1e6);
            in.rateMm3s[(size_t)j * 64 + i] = (int64_t)(rate * 1e9);
        }
    for (int j = 20; j < 26; ++j) {
        in.levelUm[(size_t)j * 64] = (int64_t)(outletM * 1e6);
        in.outlets.push_back(j * 64);
    }
    return s0sites::SteadyProfile(in);
}
double DepthM(const Profile& p, double bed, int i) { return (double)p.levelUm[22 * 64 + (size_t)i] * 1e-6 - bed; }

// Normal depth: 1 m^2/s on 2 mm/m, d = (q n / sqrt(S))^(3/5) = 0.787 m, whatever the outlet holds (here less).
TEST(S0Profile, AnEvenChannelRunsAtItsNormalDepth) {
    auto bed = [](int i) { return 3.0 + 0.002 * i; };
    const Profile p = Channel(bed, 3.787);
    EXPECT_NEAR(DepthM(p, bed(30), 30), 0.787, 0.02);
    EXPECT_NEAR(DepthM(p, bed(55), 55), 0.787, 0.02);
    EXPECT_NEAR((double)p.velX[22 * 64 + 30] * 1e-9, -1.0 / 0.787, 0.05); // west
    EXPECT_NEAR((double)p.velY[22 * 64 + 30] * 1e-9, 0.0, 0.01);
    EXPECT_EQ(p.levelUm[10 * 64 + 30], -1);
}

// (#6008) A river 6 m wide and 0.8 m deep down 5%, along the grid and at a slant: the n that carries 2 m^3/s there. None for a
// flat one, and none once the level is the one n = 0.03 holds by itself.
TEST(S0Profile, TheRoughnessHoldsTheGeneratedLevel) {
    for (const double deg : { 0.0, 30.0 })
        for (const auto& [fall, rate, depth] : { std::tuple{ 0.05, 2.0, 0.8 }, std::tuple{ 0.0, 2.0, 0.8 }, std::tuple{ 0.05, 6 * std::pow(0.2, 5.0 / 3) * std::sqrt(0.05) / 0.03, 0.2 } }) {
            const double dx = std::cos(deg * 0.0174532925), dy = std::sin(deg * 0.0174532925);
            s0sites::RoughIn in;
            in.W = 64;
            for (int j = 0; j < 64; ++j)
                for (int i = 0; i < 64; ++i) {
                    const bool river = std::abs((j - 31.5) * dx - (i - 32) * dy) < 3.0;
                    const int64_t level = (int64_t)(1e6 * (20 + fall * (i * dx + j * dy)));
                    in.levelUm.push_back(river ? level : -1);
                    in.bedUm.push_back(level + (river ? -(int64_t)(depth * 1e6) : 3000000));
                    in.rateMm3s.push_back(river ? (int64_t)(rate * 1e9) : 0);
                    in.widthMm.push_back(river ? 6000 : 0);
                    in.carvedUm.push_back(river ? 1000000 : 0);
                }
            const auto [n, over] = s0sites::RiverRoughness(in);
            const double want = std::max(0.03, 6 * std::pow(depth, 5.0 / 3) * std::sqrt(fall) / rate * (std::pow(dx, 1.5) + std::pow(dy, 1.5)));
            std::printf("s0profile roughness at %.0f degrees, fall %.2f, %.2f m^3/s: n %.3f, by hand %.3f\n", deg, fall, rate, n[32 * 64 + 32] * 1e-4, want);
            EXPECT_NEAR(n[32 * 64 + 32] * 1e-4, want, 0.17 * want); // the section's width is whole columns
            EXPECT_EQ(n[5 * 64 + 40], s0sites::kRoughE4) << "off the river";
            EXPECT_NEAR(over[32 * 64 + 32] * 1e-4, std::min(n[32 * 64 + 32] * 1e-4, std::max(0.03, 0.2 * std::sqrt(fall))), 0.002) << "over its level: Froude 1.5";
            EXPECT_EQ(over[5 * 64 + 40], s0sites::kRoughE4);
        }
}

// An outlet's level under the critical depth, 0.467 m, holds nothing up: the river draws down to it over the critical depth, and
// further up runs at its normal depth, 1 m^2/s on 5 mm/m: 0.598 m.
TEST(S0Profile, ALevelUnderTheCriticalDepthHoldsNothingUp) {
    auto bed = [](int i) { return 3.0 + 0.005 * i; };
    const Profile p = Channel(bed, 3.2);
    EXPECT_NEAR(DepthM(p, bed(55), 55), 0.598, 0.02);
    for (int i = 4; i < 60; ++i) EXPECT_LT(DepthM(p, bed(i), i), 0.62) << i;
}

// Low ground beside the channel stands at the river's level; a hole deeper than a metre, and ground over the level, do not.
TEST(S0Profile, LowGroundBesideTheRiverFills) {
    ProfileIn in;
    in.W = 32;
    in.bedUm.assign(32 * 32, 5000000);
    in.rateMm3s.assign(32 * 32, 0);
    in.levelUm.assign(32 * 32, -1);
    in.side.assign(32 * 32, 1);
    for (int i = 0; i < 32; ++i)
        for (int j = 10; j < 14; ++j) { in.bedUm[(size_t)j * 32 + i] = 3000000; in.rateMm3s[(size_t)j * 32 + i] = 2000000000; }
    for (int j = 10; j < 14; ++j) { in.levelUm[(size_t)j * 32] = 3800000; in.outlets.push_back(j * 32); }
    for (int j = 14; j < 20; ++j) in.bedUm[(size_t)j * 32 + 16] = 3300000;
    in.bedUm[9 * 32 + 16] = 1000000;
    const Profile p = s0sites::SteadyProfile(in);
    EXPECT_EQ(p.levelUm[19 * 32 + 16], p.levelUm[13 * 32 + 16]);
    EXPECT_GT(p.levelUm[19 * 32 + 16], 3700000);
    EXPECT_EQ(p.levelUm[20 * 32 + 16], -1);
    EXPECT_EQ(p.levelUm[9 * 32 + 16], -1);
}

// A step of 0.8 m: critical depth (q^2 / g)^(1/3) = 0.467 m at its edge, slow flow above it, and a pool below at the outlet's level.
TEST(S0Profile, AStepHoldsTheCriticalDepth) {
    auto bed = [](int i) { return i < 32 ? 3.0 : 3.8; };
    const Profile p = Channel(bed, 4.0);
    EXPECT_GT(p.critical, 0);
    EXPECT_NEAR(DepthM(p, 3.8, 33), 0.467, 0.06);
    EXPECT_GT(DepthM(p, 3.8, 60), DepthM(p, 3.8, 40));
    EXPECT_GT(DepthM(p, 3.8, 40), 0.5);
    EXPECT_NEAR(DepthM(p, 3.0, 10), 1.0, 0.05);
}

// Backwater behind a sill 1 m high on 2 mm/m. Over its edge the critical depth (q^2 / g)^(1/3) = 0.467 m; before it the slow depth
// with the same energy; from there up the river the depth falls to the normal one, 0.787 m, as the equation of gradually varied
// flow says, dy/dx = (S - n^2 q^2 / y^(10/3)) / (1 - q^2 / (g y^3)), integrated here in steps of 1 cm.
TEST(S0Profile, BackwaterBehindASill) {
    constexpr double S = 0.002, q = 1.0, g = 9.81, n = 0.03;
    constexpr int kSill = 8;                                     // columns 6 and 7 are the sill
    auto ground = [](int i) { return 3.0 + S * i; };
    auto bed = [&](int i) { return ground(i) + (i >= 6 && i < kSill ? 1.0 : 0.0); };
    const Profile p = Channel(bed, 3.6);
    const double crit = std::cbrt(q * q / g), head = 1.0 + 1.5 * crit;   // over the ground before the sill
    double y = head;
    for (int k = 0; k < 50; ++k) y = head - q * q / (2 * g * y * y);
    double x = kSill, worst = 0;
    for (int i = kSill + 2; i < 62; ++i) {
        for (; x < i; x += 0.01) y -= 0.01 * (S - n * n * q * q / std::pow(y, 10.0 / 3)) / (1 - q * q / (g * y * y * y));
        worst = std::max(worst, std::abs(DepthM(p, bed(i), i) - y));
        if (i % 13 == 0) std::printf("s0profile sill: %d m up, %.3f m deep, %.3f computed\n", i - kSill, DepthM(p, bed(i), i), y);
    }
    EXPECT_LT(worst, 0.04);
}

// 8% down to a flat pool: fast flow at (q n / sqrt(S))^(3/5) = 0.260 m, and a jump to the pool's level.
TEST(S0Profile, ASteepReachRunsFastIntoAJump) {
    auto bed = [](int i) { return 3.0 + 0.08 * std::max(0, i - 20); };
    const Profile p = Channel(bed, 4.2);
    EXPECT_GT(p.fast, 0);
    EXPECT_NEAR(DepthM(p, bed(45), 45), 0.260, 0.04);
    EXPECT_NEAR(DepthM(p, 3.0, 10), 1.2, 0.05);
}

} // namespace
#endif
