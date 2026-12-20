// JobSystem shutdown (#4978): the workers are joined before the statics they read are destroyed. Unit tests only.
#ifdef RAYLIBGAME_UNIT_TESTS
#include "jobsystem.h"
#include "world.h"

#include <gtest/gtest.h>

#include <atomic>
#include <chrono>
#include <thread>

// The shutdown drops what has not started and lets what runs finish; once it returns no job body runs again.
TEST(JobSystemShutdown, RunningJobsFinishQueuedJobsAreDropped) {
    const unsigned n = WorldJobs().threadCount();
    ASSERT_GE(n, 1u);
    std::atomic<unsigned> started{ 0 }, finished{ 0 }, queuedRan{ 0 };
    for (unsigned i = 0; i < n; ++i) WorldJobs().submit(0.0f, [&] { ++started; std::this_thread::sleep_for(std::chrono::milliseconds(150)); ++finished; });
    const auto t0 = std::chrono::steady_clock::now();
    while (started.load() < n && std::chrono::steady_clock::now() - t0 < std::chrono::seconds(10)) std::this_thread::yield();
    ASSERT_EQ(started.load(), n); // every worker is inside a job
    for (int i = 0; i < 50; ++i) WorldJobs().submit(1.0f, [&] { ++queuedRan; });
    WorldJobs_Shutdown();
    EXPECT_EQ(finished.load(), n);     // the running jobs finished before the call returned
    EXPECT_EQ(queuedRan.load(), 0u);   // the queued ones never started
    std::this_thread::sleep_for(std::chrono::milliseconds(50));
    EXPECT_EQ(queuedRan.load(), 0u);   // and nothing runs after it
}
#endif // RAYLIBGAME_UNIT_TESTS
