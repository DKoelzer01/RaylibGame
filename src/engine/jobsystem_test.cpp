// JobSystem shutdown (#4978): the workers are joined before the statics they read are destroyed. Unit tests only.
#ifdef RAYLIBGAME_UNIT_TESTS
#include "jobsystem.h"
#include "world.h"

#include <gtest/gtest.h>

#include <atomic>
#include <chrono>
#include <thread>

namespace {
// Reopens the pool after a test shut it down, so the tests that follow can use WorldJobs().
struct ReopenAtEnd { ~ReopenAtEnd() { WorldJobs_ReopenForTests(); } };

// Fills every worker with a job that stays running until the shutdown has dropped the 50 queued jobs (queued() reads 0 only
// after ~JobSystem cleared the queue), so no timing is involved. `inJob` runs inside each running job once it is released.
struct Gate {
    unsigned n = 0;
    std::atomic<unsigned> started{ 0 }, finished{ 0 }, queuedRan{ 0 };
    std::atomic<bool> allQueued{ false }, released{ false }; // released: latched, because a released job's own submits refill queued()
    bool timedOut = false;
    template <class F> void run(F inJob) {
        n = WorldJobs().threadCount();
        for (unsigned i = 0; i < n; ++i) WorldJobs().submit(0.0f, [this, inJob] {
            ++started;
            const auto t0 = std::chrono::steady_clock::now();
            while (!released.load()) { // WorldJobs() is the pool under shutdown
                if (allQueued.load() && WorldJobs().queued() == 0) { released = true; break; }
                if (std::chrono::steady_clock::now() - t0 > std::chrono::seconds(30)) { timedOut = true; break; }
                std::this_thread::yield();
            }
            inJob();
            ++finished;
        });
        const auto t0 = std::chrono::steady_clock::now();
        while (started.load() < n && std::chrono::steady_clock::now() - t0 < std::chrono::seconds(10)) std::this_thread::yield();
        ASSERT_EQ(started.load(), n); // every worker is inside a job
        for (int i = 0; i < 50; ++i) WorldJobs().submit(1.0f, [this] { ++queuedRan; });
        allQueued = true;
        WorldJobs_Shutdown();
    }
};
}

// The shutdown drops what has not started and lets what runs finish; once it returns no job body runs again.
TEST(JobSystemShutdown, RunningJobsFinishQueuedJobsAreDropped) {
    ReopenAtEnd reopen;
    Gate g;
    g.run([] {});
    EXPECT_FALSE(g.timedOut);
    EXPECT_EQ(g.finished.load(), g.n);     // the running jobs finished before the call returned
    EXPECT_EQ(g.queuedRan.load(), 0u);     // the queued ones never started
    EXPECT_TRUE(WorldJobs_Closed());
}

// A job running during the join that calls WorldJobs() must not build a second pool (its workers would outlive main).
TEST(JobSystemShutdown, RunningJobCallingWorldJobsDoesNotCreateAPool) {
    ReopenAtEnd reopen;
    JobSystem* original = &WorldJobs();
    std::atomic<unsigned> sameAddr{ 0 }, trivialRan{ 0 }, partsRun{ 0 };
    Gate g;
    g.run([&] {
        if (&WorldJobs() == original) ++sameAddr;
        WorldJobs().submit(0.0f, [&] { ++trivialRan; });                                   // dropped: the pool is stopping
        ParallelParts(WorldJobs(), 4, [&](int) { ++partsRun; }, 0.0f, JobTag::Other);     // the caller runs every part
    });
    EXPECT_FALSE(g.timedOut);
    EXPECT_EQ(g.finished.load(), g.n);
    EXPECT_EQ(sameAddr.load(), g.n);       // the running jobs got the pool being destroyed, not a new one
    EXPECT_EQ(trivialRan.load(), 0u);
    EXPECT_EQ(partsRun.load(), 4u * g.n);
    EXPECT_TRUE(WorldJobs_Closed());       // no pool exists after the shutdown
}
// #5655: the S0 cap limits helpers only; every part still runs exactly once.
TEST(JobSystem, S0CapCoversAllParts) {
    JobSystem js(2); // threads + caller = 3
    for (int cap : { 0, 1, 2, 3 }) {
        gS0WorkerCap.store(cap);
        std::atomic<int> counts[10]{};
        ParallelPartsS0(js, 10, [&](int p) { ++counts[p]; }, 0.0f, JobTag::Fluid);
        for (int p = 0; p < 10; ++p) EXPECT_EQ(counts[p].load(), 1) << "cap " << cap << ", part " << p;
    }
    gS0WorkerCap.store(0);
}
#endif // RAYLIBGAME_UNIT_TESTS
