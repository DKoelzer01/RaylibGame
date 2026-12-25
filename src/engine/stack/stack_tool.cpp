#ifdef RAYLIBGAME_UNIT_TESTS
// (#2516 new stack, S1) The frame's tests and the offline tool. The long run is skipped unless RAYLIBGAME_STACK=1:
//   RAYLIBGAME_STACK=1 RAYLIBGAME_STACK_OUT=<folder> game_tests --gtest_filter=Stack.Tool
// _KM area side (20), _WORLD_KM world side (the area's), _THREADS (6), _SEED (42), _ONLY <layer> (that layer alone on the
// stored outputs under it), _FRESH=1, _LIST demo|thin, _ORDER=0 skips the order test.
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <thread>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <raylib.h>
#include "frame.h"
#include "layers_region.h"
#include "stacks.h"

namespace {

using namespace stack;

Config Small(int tile, int threads, Order order) {
    Config c; c.world = { 0, 0, 8000, 8000 }; c.area = { 2000, 2000, 6000, 6000 }; c.tile = tile; c.threads = threads; c.order = order;
    return c;
}

// The order test (from A2): tile order, tile size and thread count change no byte of any field over the area.
::testing::AssertionResult SameInAnyOrder(const std::vector<Layer>& list, Config c, std::string* report) {
    const struct { int tile, threads; Order order; } runs[] = { { 256, 1, Order::Forward }, { 256, 5, Order::Reverse }, { 384, 12, Order::Shuffled }, { 64, 3, Order::Shuffled } };
    std::map<std::string, uint64_t> first;
    c.dir.clear(); c.only.clear();
    for (const auto& run : runs) {
        c.tile = run.tile; c.threads = run.threads; c.order = run.order;
        const Result r = stack::Run(list, c);
        if (!r.ok) return ::testing::AssertionFailure() << r.error;
        for (const auto& [name, f] : r.fields) {
            const uint64_t h = HashIn(f, c.area);
            auto [it, isNew] = first.emplace(name, h);
            if (!isNew && it->second != h) return ::testing::AssertionFailure() << "field " << name << " differs with tile " << run.tile << ", " << run.threads << " threads";
            if (isNew && report) { char line[96]; snprintf(line, sizeof line, "  %s %016llx\n", name.c_str(), (unsigned long long)h); *report += line; }
        }
    }
    return ::testing::AssertionSuccess();
}

TEST(Stack, TileOrderSizeAndThreadsChangeNothing) {
    EXPECT_TRUE(SameInAnyOrder(DemoStack(), Small(256, 1, Order::Forward), nullptr));
}

TEST(Stack, ARegionBuiltAloneHasTheSameGround) {
    Config whole = Small(64, 2, Order::Forward);
    Config part = whole; part.area = { 3000, 2500, 4200, 3900 };
    const Result a = stack::Run(DemoStack(), whole), b = stack::Run(DemoStack(), part);
    ASSERT_TRUE(a.ok && b.ok) << a.error << b.error;
    for (const auto& [name, f] : b.fields) EXPECT_EQ(HashIn(f, part.area), HashIn(a.fields.at(name), part.area)) << name;
    EXPECT_LT(b.times.back().nodes, a.times.back().nodes);
}

TEST(Stack, StoredOutputsRerunOnlyWhatChanged) {
    Config c = Small(128, 2, Order::Forward);
    c.dir = ::testing::TempDir() + "stack-store";
    std::filesystem::remove_all(c.dir);
    std::vector<Layer> list = DemoStack();
    const Result a = stack::Run(list, c), b = stack::Run(list, c);
    ASSERT_TRUE(a.ok && b.ok) << a.error << b.error;
    EXPECT_TRUE(b.times[0].cached && b.times[1].cached);
    list[1].settings[0].value += 500; // the upper layer changes: the lower one is not rerun
    const Result d = stack::Run(list, c);
    ASSERT_TRUE(d.ok) << d.error;
    EXPECT_TRUE(d.times[0].cached);
    EXPECT_FALSE(d.times[1].cached);
    EXPECT_NE(d.at("height").hash, a.at("height").hash);
    list[0].settings[0].value += 1; // the lower layer changes, but the upper one runs alone on its stored input
    c.only = list[1].name;
    const Result e = stack::Run(list, c);
    ASSERT_TRUE(e.ok) << e.error;
    EXPECT_TRUE(e.times[0].cached);
    EXPECT_FALSE(e.times[1].cached);
    EXPECT_EQ(e.at("height").hash, d.at("height").hash);
    std::filesystem::remove_all(c.dir);
    EXPECT_FALSE(stack::Run(list, c).ok); // nothing frozen to run it on
}

TEST(Stack, ThinStackSameBitsAndHasRivers) {
    Config c = Small(128, 1, Order::Forward);
    c.world = { 0, 0, 6400, 6400 }; c.area = { 1600, 1600, 4800, 4800 };
    EXPECT_TRUE(SameInAnyOrder(ThinStack(), c, nullptr));
    const Result r = stack::Run(SkeletonStack(), c);
    ASSERT_TRUE(r.ok) << r.error;
    const Field &h = r.at("height"), &area = r.at("area");
    int rivers = 0;
    for (int64_t j = h.j0 + 1; j < h.j0 + h.h - 1; ++j)
        for (int64_t i = h.i0 + 1; i < h.i0 + h.w - 1; ++i) {
            rivers += area.at(i, j) > 1000;
        }
    EXPECT_GT(rivers, 0);
}

TEST(Stack, SwitchedOffAndMissingInputs) {
    std::vector<Layer> list = DemoStack();
    list[1].on = false;
    const Result r = stack::Run(list, Small(128, 1, Order::Forward));
    ASSERT_TRUE(r.ok) << r.error;
    EXPECT_EQ(r.times.size(), 1u);
    list[1].on = true; list[0].on = false;
    EXPECT_FALSE(stack::Run(list, Small(128, 1, Order::Forward)).ok);
}

TEST(Stack, IntegerResample) {
    Field f; f.cell = 400; f.w = 2; f.h = 2; f.v = { -1000, 1000, 3000, 5000 };
    EXPECT_EQ(f.sample(0, 0), -1000);
    EXPECT_EQ(f.sample(200, 200), 2000);
    EXPECT_EQ(f.sample(100, 0), -500);
    EXPECT_EQ(f.sample(-800, 9000), 3000); // clamped at the edge
}

TEST(Stack, RowResampleEqualsPointSample) {
    Field f; f.cell = 400; f.i0 = -2; f.j0 = 3; f.w = 9; f.h = 7;
    for (int k = 0; k < f.w * f.h; ++k) f.v.push_back((int32_t)(Hash32(k) >> (k % 3)) - 500000000);
    for (int cell : { 10, 25, 200, 400, 700 })
        for (int64_t j = -3; j < 40; j += 3) {
            int32_t row[120];
            ResampleRow(f, cell, -30, j * 400 / cell, 120, row);
            for (int k = 0; k < 120; ++k) ASSERT_EQ(row[k], f.sample((-30 + k) * cell, j * 400 / cell * cell)) << cell << " " << j << " " << k;
        }
}

TEST(Stack, RootAndFloodQueue) {
    for (uint64_t v : { 0ull, 1ull, 2ull, 3ull, 4ull, 99ull, 100ull, (1ull << 40) - 1, 1ull << 62, ~0ull }) {
        const uint64_t r = Isqrt(v);
        EXPECT_TRUE(r == 0 ? v == 0 : r <= v / r) << v;
        EXPECT_GT(r + 1, v / (r + 1)) << v;
    }
    RadixQueue q;
    for (int k = 0; k < 500; ++k) q.push((int32_t)(Hash32(k) % 2000) - 1000, k);
    int32_t last = -1000;
    for (int k = 500; !q.empty(); ++k) {
        const int32_t v = q.top();
        EXPECT_GE(v, last);
        last = v; q.pop();
        if (k < 900) q.push(v + (int32_t)(Hash32(k) % 50), k); // never below the last one taken
    }
}

// ------------------------------------------------------------------------------------------ layer 4 as a region solve
struct Pt { double x, y; };
double ToSegment(Pt p, Pt a, Pt b) {
    const double vx = b.x - a.x, vy = b.y - a.y, l = vx * vx + vy * vy;
    const double t = l > 0 ? std::clamp(((p.x - a.x) * vx + (p.y - a.y) * vy) / l, 0.0, 1.0) : 0.0;
    return std::hypot(p.x - a.x - t * vx, p.y - a.y - t * vy);
}
// "mean, median, 95th, largest" of a set of values
std::string Spread(std::vector<double> v) {
    if (v.empty()) return "none";
    std::sort(v.begin(), v.end());
    double sum = 0; for (double x : v) sum += x;
    char line[128];
    snprintf(line, sizeof line, "mean %.2f, median %.2f, p95 %.2f, max %.2f (n %zu)", sum / v.size(), v[v.size() / 2], v[v.size() * 95 / 100], v.back(), v.size());
    return line;
}
double Share(const std::vector<double>& v, double limit) {
    size_t n = 0; for (double x : v) n += x > limit;
    return v.empty() ? 0.0 : 100.0 * n / v.size();
}

// How far the rivers of a finest-level result are from the skeleton's courses. A river node has 4 km2 or more; the course
// is every skeleton link with 2 km2 or more (the lower bar, so a river head is not counted as a departure). A departure is
// an 8-connected run of river nodes more than one skeleton cell (200 m) from any course.
void Departures(const char* what, const Canvas& c, const Skeleton& s, const std::vector<uint8_t>& take) {
    std::vector<std::pair<Pt, Pt>> course;
    for (size_t k = 0; k < s.rcv.size(); ++k)
        if (s.rcv[k] >= 0 && s.area[k] >= 2000000)
            course.push_back({ { (double)(k % s.W) * s.cell, (double)(k / s.W) * s.cell }, { (double)(s.rcv[k] % s.W) * s.cell, (double)(s.rcv[k] / s.W) * s.cell } });
    std::vector<double> d((size_t)c.W * c.D, -1), all;
    for (size_t n = 0; n < d.size(); ++n) {
        if (!take[n] || c.area[n] < 4000) continue;
        const Pt p{ (double)(n % c.W) * c.cell, (double)(n / c.W) * c.cell };
        double best = 1e18; for (const auto& g : course) best = std::min(best, ToSegment(p, g.first, g.second));
        d[n] = best; all.push_back(best);
    }
    std::vector<double> runs;
    std::vector<uint8_t> done(d.size(), 0);
    for (size_t n = 0; n < d.size(); ++n) {
        if (done[n] || d[n] <= 200) continue;
        std::vector<size_t> stack{ n }; done[n] = 1; double far = 0;
        while (!stack.empty()) {
            const size_t a = stack.back(); stack.pop_back(); far = std::max(far, d[a]);
            for (int dy = -1; dy <= 1; ++dy)
                for (int dx = -1; dx <= 1; ++dx) {
                    const int64_t x = (int64_t)(a % c.W) + dx, y = (int64_t)(a / c.W) + dy;
                    if (x < 0 || y < 0 || x >= c.W || y >= c.D) continue;
                    const size_t o = (size_t)y * c.W + x;
                    if (!done[o] && d[o] > 200) { done[o] = 1; stack.push_back(o); }
                }
        }
        runs.push_back(far);
    }
    printf("region: %s: river length %.1f km, distance to the skeleton course m: %s; over 100 m %.1f%%, over 200 m %.1f%%, over 400 m %.1f%%\n",
           what, all.size() * c.cell * 1e-3, Spread(all).c_str(), Share(all, 100), Share(all, 200), Share(all, 400));
    printf("region: %s: departures (runs over 200 m): %zu, their farthest point m: %s\n", what, runs.size(), Spread(runs).c_str());
}

void Compare(const char* what, const Canvas& a, const Canvas& b, const std::vector<uint8_t>& take, const std::vector<uint8_t>& nearCut) {
    std::vector<double> near, far, lakes[2];
    std::vector<size_t> ra, rb;
    size_t equal = 0, total = 0, la = 0, lb = 0;
    for (size_t n = 0; n < take.size(); ++n) {
        if (!take[n]) continue;
        const double dh = std::abs((double)a.h[n] - b.h[n]) / 1000.0;
        (nearCut[n] ? near : far).push_back(dh);
        ++total; equal += a.h[n] == b.h[n];
        if (a.area[n] >= 2000) ra.push_back(n);
        if (b.area[n] >= 2000) rb.push_back(n);
        la += a.lake[n] > 1000; lb += b.lake[n] > 1000;
    }
    auto distances = [&](const std::vector<size_t>& from, const std::vector<size_t>& to) {
        std::vector<double> out;
        for (size_t n : from) {
            double best = 1e18;
            for (size_t m : to) { const double x = (double)(n % a.W) - (double)(m % a.W), y = (double)(n / a.W) - (double)(m / a.W); best = std::min(best, x * x + y * y); }
            out.push_back(std::sqrt(best) * a.cell);
        }
        return out;
    };
    const std::vector<double> ab = distances(ra, rb), ba = distances(rb, ra);
    std::vector<double> flow; // on nodes that are river in both
    for (size_t n : ra) if (b.area[n] >= 2000) flow.push_back(100.0 * std::abs((double)a.area[n] - b.area[n]) / b.area[n]);
    printf("region: %s: equal heights %.1f%% of %zu nodes; |height| m within 200 m of the cut: %s\n", what, 100.0 * equal / std::max<size_t>(1, total), total, Spread(near).c_str());
    printf("region: %s: |height| m elsewhere: %s\n", what, Spread(far).c_str());
    printf("region: %s: river node to the other's nearest river m: %s; over 50 m %.1f%%, over 200 m %.1f%%\n", what, Spread(ab).c_str(), Share(ab, 50), Share(ab, 200));
    printf("region: %s: the other way m: %s; over 50 m %.1f%%, over 200 m %.1f%%\n", what, Spread(ba).c_str(), Share(ba, 50), Share(ba, 200));
    printf("region: %s: flow difference %% on shared river nodes: %s; lake nodes over 1 m: %zu against %zu\n", what, Spread(flow).c_str(), la, lb);
}

TEST(Stack, RegionSolve) {
    auto env = [](const char* n, int d) { const char* v = getenv(n); return v && v[0] ? atoi(v) : d; };
    const int64_t world = env("RAYLIBGAME_STACK_REGION_KM", 24) * 1000;
    Config cfg; cfg.world = cfg.area = { 0, 0, world, world }; cfg.threads = 6; cfg.seed = (uint64_t)env("RAYLIBGAME_STACK_SEED", 42);
    std::vector<Layer> list = ThinStack(); list.pop_back(); // without the slopes: layer 4 solved over the whole world
    const Result r = stack::Run(list, cfg);
    ASSERT_TRUE(r.ok) << r.error;
    const Skeleton s = ReadSkeleton(r, cfg.seed);
    const size_t K = s.rcv.size();
    for (size_t k = 0; k < K; ++k) ASSERT_EQ(r.fields.at("rivers200.area").v[k], (int32_t)std::min<int64_t>(s.area[k] / 1000, INT32_MAX)) << k;

    // The largest basin, cut on its trunk where half its flow is above: piece 1 upstream, piece 2 downstream.
    std::vector<int32_t> root(K);
    for (size_t k = 0; k < K; ++k) { int32_t a = (int32_t)k; while (s.rcv[a] >= 0) a = s.rcv[a]; root[k] = a; }
    int32_t mouth = root[0]; for (size_t k = 0; k < K; ++k) if (s.area[root[k]] > s.area[mouth]) mouth = root[k];
    int32_t cut = mouth;
    while (s.area[cut] > s.area[mouth] / 2) {
        int32_t next = -1; for (size_t k = 0; k < K; ++k) if (s.rcv[k] == cut && (next < 0 || s.area[k] > s.area[next])) next = (int32_t)k;
        if (next < 0) break;
        cut = next;
    }
    std::vector<int32_t> two(K, 0), one(K, 0);
    size_t n1 = 0, n2 = 0;
    for (size_t k = 0; k < K; ++k) {
        if (root[k] != mouth) continue;
        int32_t a = (int32_t)k; while (a >= 0 && a != cut) a = s.rcv[a];
        two[k] = a == cut ? 1 : 2; one[k] = 1; (a == cut ? n1 : n2) += 1;
    }
    ASSERT_GT(n1, 0u); ASSERT_GT(n2, 0u);
    printf("region: world %lld km, basin %.1f km2, cut into %.1f km2 above and %.1f km2 below; flow at the crossing %.2f km2\n",
           (long long)(world / 1000), (n1 + n2) * 0.04, n1 * 0.04, n2 * 0.04, s.area[cut] * 1e-6);

    auto hash = [](const Canvas& c) { uint64_t h = 0xcbf29ce484222325ull; for (const auto* v : { &c.h, &c.area, &c.lake, &c.sed, &c.rcv }) for (int32_t x : *v) h = (h ^ (uint32_t)x) * 0x100000001b3ull; return h; };
    Canvas ab, ba, both, whole, apart;
    for (Canvas* c : { &ab, &ba, &both, &whole, &apart }) c->Size(world, 25);
    const PieceStats a1 = BuildPiece(s, two, 1, cfg.seed, ab), a2 = BuildPiece(s, two, 2, cfg.seed, ab);
    EXPECT_EQ(a1.cut, 0u); EXPECT_EQ(a2.cut, 0u); // every node drains out through an outlet
    const PieceStats b1 = BuildPiece(s, two, 2, cfg.seed, ba); BuildPiece(s, two, 1, cfg.seed, ba);
    std::thread other([&] { BuildPiece(s, two, 2, cfg.seed, apart); }); // the two at once: they write different nodes
    BuildPiece(s, two, 1, cfg.seed, apart); other.join();
    EXPECT_EQ(hash(ab), hash(ba));
    EXPECT_EQ(hash(ab), hash(apart));
    EXPECT_EQ(a1.outlets, 1); EXPECT_EQ(b1.inflows, 1);
    printf("region: hashes: upper first %016llx, lower first %016llx, at once %016llx; upper %zu nodes (%d in, %d out), lower %zu nodes (%d in, %d out)\n",
           (unsigned long long)hash(ab), (unsigned long long)hash(ba), (unsigned long long)hash(apart), a1.nodes, a1.inflows, a1.outlets, b1.nodes, b1.inflows, b1.outlets);
    EXPECT_EQ(BuildPiece(s, one, 1, cfg.seed, both).cut, 0u); // the same basin in one solve

    const Field &wh = r.fields.at("rivers25.height"), &wa = r.fields.at("rivers25.area"), &wl = r.fields.at("rivers25.lake");
    whole.h = wh.v; whole.area = wa.v; whole.lake = wl.v;
    { // the free solve's flow directions
        std::vector<int32_t> ground = wh.v, sed(wh.v.size(), 0), rain(wh.v.size());
        for (size_t n = 0; n < rain.size(); ++n) rain[n] = s.rain->sample((int64_t)(n % whole.W) * 25, (int64_t)(n / whole.W) * 25);
        RiverGrid g; g.W = whole.W; g.D = whole.D; g.cell = 25; g.seed = cfg.seed; g.threads = 6; g.rain = rain.data(); g.h = ground.data(); g.sed = sed.data();
        SolveRivers(g);
        whole.rcv = g.rcv;
    }
    const size_t N = ab.h.size();
    std::vector<uint8_t> take(N, 0), nearCut(N, 0), everywhere(N, 1);
    for (size_t n = 0; n < N; ++n) {
        const int64_t x = (int64_t)(n % ab.W) * 25, y = (int64_t)(n / ab.W) * 25;
        const int p = PieceAt(s, two, x, y);
        take[n] = p != 0;
        if (!p) continue;
        for (int dy = -200; dy <= 200; dy += 100)
            for (int dx = -200; dx <= 200; dx += 100) { const int q = PieceAt(s, two, x + dx, y + dy); if (q && q != p) nearCut[n] = 1; }
    }
    Compare("two pieces against the basin in one solve", ab, both, take, nearCut);
    Compare("two pieces against the free whole-world solve", ab, whole, take, nearCut);
    Compare("basin in one solve against the free whole-world solve", both, whole, take, nearCut);

    // the step between neighbouring nodes that lie in different pieces: what one sees at the seam
    for (const auto& [name, c] : { std::pair<const char*, const Canvas*>{ "two pieces", &ab }, { "one basin solve", &both }, { "free solve", &whole } }) {
        std::vector<double> step;
        for (size_t n = 0; n < N; ++n)
            for (const size_t o : { n + 1, n + (size_t)c->W }) {
                if (o >= N || (o == n + 1 && o % c->W == 0) || !take[n] || !take[o]) continue;
                if (PieceAt(s, two, (int64_t)(n % c->W) * 25, (int64_t)(n / c->W) * 25) != PieceAt(s, two, (int64_t)(o % c->W) * 25, (int64_t)(o / c->W) * 25))
                    step.push_back(std::abs((double)c->h[n] - c->h[o]) / 1000.0);
            }
        printf("region: %s: height step m between the two sides of the seam (25 m apart): %s\n", name, Spread(step).c_str());
    }
    { // every skeleton river node is a possible crossing: the free river's ground there against the level a crossing would fix
        std::vector<double> below, above;
        for (size_t k = 0; k < K; ++k) {
            if (s.rcv[k] < 0 || s.area[k] < 10000000) continue;
            const int64_t cx = (int64_t)(k % s.W) * 8, cy = (int64_t)(k / s.W) * 8;
            int32_t low = INT32_MAX;
            for (int64_t y = std::max<int64_t>(0, cy - 4); y <= std::min<int64_t>(whole.D - 1, cy + 4); ++y)
                for (int64_t x = std::max<int64_t>(0, cx - 4); x <= std::min<int64_t>(whole.W - 1, cx + 4); ++x)
                    if (whole.area[(size_t)y * whole.W + x] >= 4000) low = std::min(low, whole.h[(size_t)y * whole.W + x]);
            if (low == INT32_MAX) continue;
            const double d = (s.level[k] - (double)low) / 1000.0;
            (d >= 0 ? below : above).push_back(std::abs(d));
        }
        printf("region: free river lower than the skeleton's level (a fixed crossing would dam it) m: %s\n", Spread(below).c_str());
        printf("region: free river higher than the skeleton's level (a fixed crossing would be a step down) m: %s\n", Spread(above).c_str());
    }
    for (int lift : { 0, 25, 50, 100 }) { // how much of the uplift the crossing levels should get (100 is the default)
        Canvas c; c.Size(world, 25);
        BuildPiece(s, two, 1, cfg.seed, c, lift); BuildPiece(s, two, 2, cfg.seed, c, lift);
        std::vector<double> near;
        size_t lakes = 0;
        for (size_t n = 0; n < N; ++n) {
            if (nearCut[n]) near.push_back(std::abs((double)c.h[n] - both.h[n]) / 1000.0);
            lakes += take[n] && c.lake[n] > 1000;
        }
        int32_t deep = 0;
        for (size_t n = 0; n < N; ++n)
            if (std::hypot((double)(n % c.W) * 25 - (cut % s.W) * 200.0, (double)(n / c.W) * 25 - (cut / s.W) * 200.0) <= 400) deep = std::max(deep, c.lake[n]);
        printf("region: crossing level + %d%% of the uplift: |height| m against one solve near the cut: %s; lake nodes %zu, deepest at the crossing %.1f m\n", lift, Spread(near).c_str(), lakes, deep * 1e-3);
    }
    // flow where the pieces meet and at the basin's mouth: the largest within 300 m of the skeleton's point
    auto flowAt = [&](const Canvas& c, int32_t k, double* away) {
        const int64_t cx = (int64_t)(k % s.W) * 8, cy = (int64_t)(k / s.W) * 8; // canvas nodes
        int32_t best = 0; *away = 0;
        for (int64_t y = std::max<int64_t>(0, cy - 12); y <= std::min<int64_t>(c.D - 1, cy + 12); ++y)
            for (int64_t x = std::max<int64_t>(0, cx - 12); x <= std::min<int64_t>(c.W - 1, cx + 12); ++x)
                if (c.area[(size_t)y * c.W + x] > best) { best = c.area[(size_t)y * c.W + x]; *away = std::hypot((double)(x - cx), (double)(y - cy)) * 25; }
        return best * 1e-3; // km2
    };
    for (int32_t k : { cut, s.rcv[cut], mouth }) {
        double d1, d2, d3;
        const double f1 = flowAt(ab, k, &d1), f2 = flowAt(both, k, &d2), f3 = flowAt(whole, k, &d3);
        printf("region: flow km2 within 300 m of skeleton node (%d, %d), skeleton %.2f: pieces %.2f, one basin solve %.2f, free solve %.2f\n",
               (int)(k % s.W), (int)(k / s.W), s.area[k] * 1e-6, f1, f2, f3);
    }
    // the deepest water the fixed crossing leaves behind: lakes within 400 m of it
    int32_t deep[3] = { 0, 0, 0 };
    for (size_t n = 0; n < N; ++n) {
        if (std::hypot((double)(n % ab.W) * 25 - (cut % s.W) * 200.0, (double)(n / ab.W) * 25 - (cut / s.W) * 200.0) > 400) continue;
        deep[0] = std::max(deep[0], ab.lake[n]); deep[1] = std::max(deep[1], both.lake[n]); deep[2] = std::max(deep[2], whole.lake[n]);
    }
    printf("region: deepest lake within 400 m of the crossing m: pieces %.1f, one basin solve %.1f, free %.1f\n", deep[0] * 1e-3, deep[1] * 1e-3, deep[2] * 1e-3);

    Departures("free whole-world solve", whole, s, everywhere);
    Departures("free solve, this basin", whole, s, take);
    Departures("two pieces", ab, s, take);
    // A free river that wants over a divide: following its flow it ends more than 1 km from the mouth that the skeleton gives
    // the ground it is on (a mouth moved along the world's edge by less is not counted).
    std::vector<int32_t> ids(K); std::iota(ids.begin(), ids.end(), 0);
    std::vector<int32_t> end(N, -1);
    size_t river = 0, over = 0;
    for (size_t n = 0; n < N; ++n) {
        if (whole.area[n] < 4000) continue;
        std::vector<size_t> path; size_t a = n;
        while (end[a] < 0 && whole.rcv[a] >= 0) { path.push_back(a); a = whole.rcv[a]; }
        const int32_t e = end[a] >= 0 ? end[a] : (int32_t)a;
        end[a] = e; for (size_t q : path) end[q] = e;
        const int32_t m = root[PieceAt(s, ids, (int64_t)(n % ab.W) * 25, (int64_t)(n / ab.W) * 25)];
        ++river; over += std::hypot((double)(e % ab.W) * 25 - (m % s.W) * 200.0, (double)(e / ab.W) * 25 - (m / s.W) * 200.0) > 1000;
    }
    printf("region: free solve river nodes that leave their skeleton basin: %zu of %zu (%.1f%%), %.1f km\n", over, river, 100.0 * over / std::max<size_t>(1, river), over * 0.025);
    // where each solve's river really passes from the upper piece into the lower one, against the fixed crossing
    const std::pair<const char*, const Canvas*> solves[] = { { "one basin solve", &both }, { "free solve", &whole } };
    const double fx = (cut % s.W + s.rcv[cut] % s.W) * 100.0, fy = (cut / s.W + s.rcv[cut] / s.W) * 100.0;
    for (const auto& [name, c] : solves) {
        std::vector<double> off;
        for (size_t n = 0; n < N; ++n) {
            const int32_t o = c->rcv[n];
            if (o < 0 || c->area[n] * 1000.0 < s.area[cut] * 0.5) continue;
            const double x = (double)(n % c->W) * 25, y = (double)(n / c->W) * 25;
            if (PieceAt(s, two, (int64_t)x, (int64_t)y) == 1 && PieceAt(s, two, (int64_t)(o % c->W) * 25, (int64_t)(o / c->W) * 25) == 2) off.push_back(std::hypot(x - fx, y - fy));
        }
        printf("region: %s: main river (half the crossing's flow or more) passes from upper to lower at, m from the fixed crossing: %s\n", name, Spread(off).c_str());
    }

    const std::string dir = std::getenv("RAYLIBGAME_STACK_OUT") ? std::getenv("RAYLIBGAME_STACK_OUT") : "";
    if (!dir.empty()) {
        std::filesystem::create_directories(dir);
        SetTraceLogLevel(LOG_WARNING);
        const std::pair<const char*, const Canvas*> pictures[] = { { "pieces", &ab }, { "onesolve", &both }, { "free", &whole } };
        for (const auto& [name, c] : pictures) {
            Field h, a, l;
            for (Field* f : { &h, &a, &l }) { f->cell = 25; f->w = c->W; f->h = c->D; }
            h.v = c->h; a.v = c->area; l.v = c->lake; h.unit = "mm";
            for (size_t n = 0; n < N; ++n) if (!take[n]) { h.v[n] = whole.h[n]; a.v[n] = 0; l.v[n] = 0; }
            Map(h, a, l, 2000, cfg.area, dir + "/region-" + name + ".png");
        }
    }
}

TEST(Stack, Tool) {
    auto env = [](const char* n, const char* d) { const char* v = getenv(n); return std::string(v && v[0] ? v : d); };
    if (env("RAYLIBGAME_STACK", "0") != "1") GTEST_SKIP() << "set RAYLIBGAME_STACK=1";
    SetTraceLogLevel(LOG_WARNING);
    const int64_t side = atoll(env("RAYLIBGAME_STACK_KM", "20").c_str()) * 1000;
    const int64_t world = std::max<int64_t>(side, atoll(env("RAYLIBGAME_STACK_WORLD_KM", "0").c_str()) * 1000);
    Config c;
    c.world = { 0, 0, world, world };
    c.area = { (world - side) / 2, (world - side) / 2, (world - side) / 2 + side, (world - side) / 2 + side };
    c.seed = (uint64_t)atoll(env("RAYLIBGAME_STACK_SEED", "42").c_str());
    c.threads = atoi(env("RAYLIBGAME_STACK_THREADS", "6").c_str());
    c.dir = env("RAYLIBGAME_STACK_OUT", "stack-out");
    c.only = env("RAYLIBGAME_STACK_ONLY", "");
    c.fresh = env("RAYLIBGAME_STACK_FRESH", "0") == "1";
    const std::string which = env("RAYLIBGAME_STACK_LIST", "demo");
    const std::vector<Layer> list = which == "thin" ? ThinStack() : which == "skeleton" ? SkeletonStack() : DemoStack();
    const Result r = stack::Run(list, c);
    ASSERT_TRUE(r.ok) << r.error;
    printf("stack: area %lld km, world %lld km, %d threads, seed %llu\n%s", (long long)(side / 1000), (long long)(world / 1000), c.threads, (unsigned long long)c.seed, Table(r).c_str());
    for (const auto& [name, f] : r.fields) {
        const std::string path = c.dir + "/" + name + ".png";
        printf("stack: %s, hash over the area %016llx, picture %s\n", name.c_str(), (unsigned long long)HashIn(f, c.area), path.c_str());
        Picture(f, c.area, path);
    }
    if (r.newest.count("area")) {
        const Field& top = r.at(which == "thin" ? "slopes10.height" : "height");
        const std::string path = c.dir + "/map.png";
        Map(top, r.at("area"), r.at("lake"), 2000, c.area, path);
        printf("stack: map (relief, rivers from 2 km2, lakes from 1 m) %s\n", path.c_str());
    }
    if (env("RAYLIBGAME_STACK_ORDER", "1") == "1") {
        std::string report;
        const auto same = SameInAnyOrder(list, c, &report);
        EXPECT_TRUE(same);
        printf("stack: order test %s (tiles forward 256 / reverse 256 / shuffled 384 and 64; 1, 5, 12, 3 threads)\n%s", same ? "PASSED" : "FAILED", report.c_str());
    }
}

} // namespace
#endif
