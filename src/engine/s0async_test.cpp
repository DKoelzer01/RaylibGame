// (#4176) The S0 step runner (s0async.h) with a fake simulation.
#ifdef RAYLIBGAME_UNIT_TESTS
#include "s0async.h"

#include <gtest/gtest.h>

#include <array>
#include <random>

namespace {

struct Probe {
    std::atomic<bool> hold{ false };    // the next tick blocks until cleared
    std::atomic<bool> entered{ false }; // a held tick is inside
    std::atomic<int> destroyed{ 0 };
    std::atomic<bool> serial{ false };    // tick() submits no helper jobs
    std::atomic<int> foregroundSeen{ 0 }; // parts that ran while foregroundIdle() was false
};

// Integer cells mixed by a pooled two-buffer pass; a command changes one cell.
struct FakeSim {
    static constexpr int kCells = 512, kParts = 8;
    struct Command { int cell; uint32_t add; };
    struct Snapshot {
        uint64_t tick = 0, hash = 0;
        std::array<uint64_t, kCells> stamp{}; // every entry = tick: a mix shows a half-written buffer
    };

    explicit FakeSim(std::shared_ptr<Probe> p = std::make_shared<Probe>()) : probe(std::move(p)), a(kCells), b(kCells) {}
    ~FakeSim() { probe->destroyed++; }

    void apply(const Command& c) { a[(size_t)c.cell] = a[(size_t)c.cell] * 31u + c.add; } // order matters
    void tick(JobSystem& js) {
        if (probe->hold.load()) {
            probe->entered = true;
            while (probe->hold.load()) std::this_thread::yield();
        }
        const auto part = [this, &js](int p) {
            if (!js.foregroundIdle()) probe->foregroundSeen++;
            for (int i = p * kCells / kParts; i < (p + 1) * kCells / kParts; ++i)
                b[(size_t)i] = a[(size_t)i] * 5u + a[(size_t)((i + 1) % kCells)] + (uint32_t)i;
        };
        if (probe->serial.load())
            for (int p = 0; p < kParts; ++p) part(p);
        else ParallelParts(js, kParts, part, 0.0f, JobTag::Fluid);
        a.swap(b);
        ++ticks;
    }
    uint64_t hash() const {
        uint64_t h = 1469598103934665603ull;
        for (uint32_t v : a) h = (h ^ v) * 1099511628211ull;
        return h;
    }
    void snapshot(Snapshot& s) {
        for (int i = 0; i < kCells; ++i) {
            s.stamp[(size_t)i] = ticks;
            if (i == kCells / 2) std::this_thread::yield();
        }
        s.tick = ticks;
        s.hash = hash();
    }

    std::shared_ptr<Probe> probe;
    std::vector<uint32_t> a, b;
    uint64_t ticks = 0;
};

using Runner = s0async::StepRunner<FakeSim>;

bool Whole(const FakeSim::Snapshot* s) {
    if (!s) return true;
    for (uint64_t v : s->stamp)
        if (v != s->tick) return false;
    return true;
}

struct LogEntry { uint64_t tick; FakeSim::Command cmd; };
std::vector<LogEntry> MakeLog(int ticks) {
    std::mt19937 rng(7);
    std::vector<LogEntry> log;
    for (int t = 0; t < ticks; ++t)
        for (int k = (int)(rng() % 3); k > 0; --k) log.push_back({ (uint64_t)t, { (int)(rng() % 16), (uint32_t)rng() } });
    return log;
}

uint64_t Serial(const std::vector<LogEntry>& log, int ticks) {
    JobSystem js(1);
    FakeSim sim;
    size_t n = 0;
    for (int t = 0; t < ticks; ++t) {
        while (n < log.size() && log[n].tick == (uint64_t)t) sim.apply(log[n++].cmd);
        sim.tick(js);
    }
    return sim.hash();
}

// Steps of 0..3 ticks, each command handed over with the step that may carry it or an earlier one.
uint64_t Stepped(const std::vector<LogEntry>& log, int ticks, unsigned workers, unsigned seed) {
    JobSystem js(workers);
    Runner r(js, std::make_unique<FakeSim>());
    std::mt19937 rng(seed);
    size_t n = 0;
    while (r.nextTick() < (uint64_t)ticks) {
        const int step = (int)std::min<uint64_t>(rng() % 4, (uint64_t)ticks - r.nextTick());
        const uint64_t until = r.nextTick() + (uint64_t)step + rng() % 3; // some arrive before their step
        std::vector<Runner::Stamped> cmds;
        for (; n < log.size() && log[n].tick < until; ++n) cmds.push_back({ log[n].tick, log[n].cmd });
        EXPECT_TRUE(r.submit(step, std::move(cmds)));
        if (rng() % 2) r.wait();
        else while (!r.poll()) std::this_thread::yield();
    }
    return r.latest()->hash;
}

uint64_t IdleTicks(Runner& r) {
    uint64_t ticks = ~0ull;
    EXPECT_TRUE(r.withIdleSim([&](FakeSim& s) { ticks = s.ticks; }));
    return ticks;
}

} // namespace

TEST(S0StepRunner, SameHashForAnyPoolSizeAndStepSplit) {
    const std::vector<LogEntry> log = MakeLog(200);
    const uint64_t want = Serial(log, 200);
    for (unsigned workers : { 1u, 2u, 8u })
        for (unsigned seed : { 1u, 2u }) EXPECT_EQ(Stepped(log, 200, workers, seed), want) << workers << " workers, seed " << seed;
}

TEST(S0StepRunner, CommandsApplyBeforeTheirTickAndLateOnesBeforeTheNext) {
    JobSystem js(2);
    Runner r(js, std::make_unique<FakeSim>());
    ASSERT_TRUE(r.submit(2, { { 3, { 0, 100 } } })); // for a later step
    r.wait();
    ASSERT_TRUE(r.submit(3, { { 0, { 1, 200 } }, { 3, { 0, 300 } } })); // tick 0 has run: applies before tick 2
    r.wait();
    EXPECT_EQ(r.latestTick(), 5u);
    EXPECT_EQ(r.latest()->hash, Serial({ { 2, { 1, 200 } }, { 3, { 0, 100 } }, { 3, { 0, 300 } } }, 5));
}

TEST(S0StepRunner, BusyUntilCollectedAndTheReaderKeepsItsBuffers) {
    JobSystem js(1);
    auto probe = std::make_shared<Probe>();
    Runner r(js, std::make_unique<FakeSim>(probe));
    EXPECT_EQ(r.latest(), nullptr);
    ASSERT_TRUE(r.submit(1));
    r.wait();
    ASSERT_NE(r.latest(), nullptr);
    EXPECT_EQ(r.previous(), nullptr);
    ASSERT_TRUE(r.submit(1));
    r.wait();
    const FakeSim::Snapshot* latest = r.latest();
    const FakeSim::Snapshot* previous = r.previous();
    probe->hold = true;
    ASSERT_TRUE(r.submit(1));
    while (!probe->entered.load()) std::this_thread::yield();
    std::vector<Runner::Stamped> refused{ { 9, { 0, 1 } } };
    EXPECT_FALSE(r.submit(1, std::move(refused)));
    EXPECT_EQ(refused.size(), 1u);
    EXPECT_EQ(r.behind(), 1u);
    EXPECT_FALSE(r.submit(1));
    EXPECT_EQ(r.behind(), 2u);
    EXPECT_FALSE(r.poll());
    EXPECT_FALSE(r.withIdleSim([](FakeSim&) { ADD_FAILURE() << "lent while a step is in flight"; }));
    EXPECT_EQ(r.latest(), latest);
    EXPECT_EQ(r.previous(), previous);
    EXPECT_EQ(latest->tick, 2u);
    EXPECT_EQ(previous->tick, 1u);
    probe->hold = false;
    r.wait();
    EXPECT_EQ(r.latest()->tick, 3u);
    EXPECT_EQ(r.previous(), latest);
    EXPECT_EQ(IdleTicks(r), 3u);
    EXPECT_EQ(r.behind(), 2u);
}

TEST(S0StepRunner, ReaderNeverSeesAPartialBuffer) {
    JobSystem js(3);
    Runner r(js, std::make_unique<FakeSim>());
    uint64_t seen = 0;
    while (seen < 300) {
        r.submit(1);
        EXPECT_TRUE(Whole(r.latest())); // read while the step writes
        EXPECT_TRUE(Whole(r.previous()));
        if (r.poll()) {
            EXPECT_GE(r.latest()->tick, seen);
            seen = r.latest()->tick;
        } else std::this_thread::yield();
    }
}

// Every worker busy: wait() runs the step itself; the stale job then finds nothing to do.
TEST(S0StepRunner, WaitEndsWithNoFreeWorker) {
    std::atomic<bool> release{ false };
    JobSystem js(1);
    js.submit(0.0f, [&] { while (!release.load()) std::this_thread::yield(); }, true);
    Runner r(js, std::make_unique<FakeSim>());
    ASSERT_TRUE(r.submit(2));
    r.wait();
    EXPECT_EQ(r.latestTick(), 2u);
    release = true;
    while (!js.idle()) std::this_thread::yield();
    EXPECT_EQ(IdleTicks(r), 2u);
}

// wait() takes the step over each time: the job it leaves behind serves the next submit(), so the queue does not grow.
TEST(S0StepRunner, TheQueueDoesNotGrowWithBusyWorkers) {
    std::atomic<bool> release{ false }, started{ false };
    JobSystem js(1);
    js.submit(0.0f, [&] { started = true; while (!release.load()) std::this_thread::yield(); }, true);
    while (!started.load()) std::this_thread::yield();
    auto probe = std::make_shared<Probe>();
    probe->serial = true; // so that queued() counts the runner's jobs only
    Runner r(js, std::make_unique<FakeSim>(probe));
    for (int i = 0; i < 200; ++i) { // EXPECT, not ASSERT: leaving early would leave the worker held
        EXPECT_TRUE(r.submit(1));
        r.poll();
        EXPECT_LE(js.queued(), 1u);
        r.wait();
        EXPECT_LE(js.queued(), 1u);
    }
    EXPECT_TRUE(r.submit(1)); // the job left in the queue runs this one
    release = true;
    while (!r.poll()) std::this_thread::yield();
    EXPECT_EQ(r.latestTick(), 201u);
}

// The step wait() runs on the calling thread is background work there too: its queued helpers hold no loading screen.
TEST(S0StepRunner, TheStepWaitRunsInlineIsBackground) {
    std::atomic<bool> release{ false }, started{ false };
    JobSystem js(1);
    js.submit(0.0f, [&] { started = true; while (!release.load()) std::this_thread::yield(); }, true);
    while (!started.load()) std::this_thread::yield();
    auto probe = std::make_shared<Probe>();
    Runner r(js, std::make_unique<FakeSim>(probe));
    ASSERT_TRUE(r.submit(2));
    r.wait();
    EXPECT_EQ(r.latestTick(), 2u);
    EXPECT_EQ(probe->foregroundSeen.load(), 0);
    EXPECT_FALSE(JobSystem::inBackgroundJob()); // the mark ended with the step
    release = true;
}

TEST(S0StepRunnerDeathTest, SubmitWhileTheSimIsLentAndUseFromAnotherThreadAssert) {
    GTEST_FLAG_SET(death_test_style, "threadsafe");
    JobSystem js(1);
    Runner r(js, std::make_unique<FakeSim>());
    EXPECT_DEBUG_DEATH(r.withIdleSim([&](FakeSim&) { r.submit(1); }), "withIdleSim");
    EXPECT_DEBUG_DEATH(std::thread([&] { (void)r.busy(); }).join(), "one thread");
}

TEST(S0StepRunner, AStepDroppedByClearQueuedRunsOnce) {
    std::atomic<bool> release{ false }, started{ false };
    JobSystem js(1);
    js.submit(0.0f, [&] { started = true; while (!release.load()) std::this_thread::yield(); }, true);
    while (!started.load()) std::this_thread::yield();
    Runner r(js, std::make_unique<FakeSim>());
    ASSERT_TRUE(r.submit(2));
    js.clearQueued();
    EXPECT_FALSE(r.poll()); // submits it again
    EXPECT_EQ(js.queued(), 1u);
    release = true;
    while (!r.poll()) std::this_thread::yield();
    EXPECT_EQ(r.latestTick(), 2u);
}

TEST(S0StepRunner, TeardownWhileRunningKeepsTheSimUntilTheStepLetsGo) {
    auto probe = std::make_shared<Probe>();
    {
        JobSystem js(2);
        auto r = std::make_unique<Runner>(js, std::make_unique<FakeSim>(probe));
        probe->hold = true;
        ASSERT_TRUE(r->submit(1000));
        while (!probe->entered.load()) std::this_thread::yield();
        r.reset(); // does not wait
        EXPECT_EQ(probe->destroyed.load(), 0);
        probe->hold = false;
        while (!js.idle()) std::this_thread::yield();
    } // the job's last reference goes with the worker's function, at the latest when the pool joins
    EXPECT_EQ(probe->destroyed.load(), 1);
}

TEST(S0StepRunner, Stress) {
    std::mt19937 rng(11);
    auto probe = std::make_shared<Probe>();
    int made = 0;
    {
        JobSystem js(3);
        for (int round = 0; round < 100; ++round) {
            Runner r(js, std::make_unique<FakeSim>(probe));
            ++made;
            for (int i = (int)(rng() % 20); i > 0; --i) {
                const uint32_t what = rng() % 8;
                if (what < 4) r.submit((int)(rng() % 3), { { r.nextTick(), { (int)(rng() % 16), (uint32_t)rng() } } });
                else if (what == 4) js.clearQueued();
                else if (what == 5) r.wait();
                else r.poll();
                ASSERT_TRUE(Whole(r.latest()));
                ASSERT_TRUE(Whole(r.previous()));
            }
        } // torn down idle, queued, running or finished
    }
    EXPECT_EQ(probe->destroyed.load(), made);
}
#endif
