#ifdef RAYLIBGAME_UNIT_TESTS
// (#2516 new stack, S1) The frame's tests and the offline tool. The long run is skipped unless RAYLIBGAME_STACK=1:
//   RAYLIBGAME_STACK=1 RAYLIBGAME_STACK_OUT=<folder> game_tests --gtest_filter=Stack.Tool
// _KM area side (20), _WORLD_KM world side (the area's), _THREADS (6), _SEED (42), _ONLY <layer> (that layer alone on the
// stored outputs under it), _FRESH=1, _LIST demo|thin, _ORDER=0 skips the order test.
#include <gtest/gtest.h>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <raylib.h>
#include "frame.h"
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
