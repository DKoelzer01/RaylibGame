#include "jobsystem.h"
#include "utils/logger.h"
#include "utils/cputhreads.h"
#include <cstdio>

#include <algorithm>
#include <cstdlib>
#ifdef _WIN32
// Not <windows.h> (its names clash with raylib's): the two calls the workers need (#387).
extern "C" __declspec(dllimport) void* __stdcall GetCurrentThread();
extern "C" __declspec(dllimport) int __stdcall SetThreadPriority(void* thread, int priority);
#else
#include <sys/resource.h>
#include <unistd.h>
#endif

JobSystem::JobSystem(unsigned threadCount) {
    // #387: the workers run below normal priority, so a busy machine (compiles, browsers) takes their time, not the main
    // thread's (under a 12-way compile: 17 -> 11 ms frames while streaming, worst 39 -> 11 ms after; spawn preload not slower).
    // A/B: RAYLIBGAME_JOB_PRIORITY=normal, RAYLIBGAME_JOB_THREADS=N workers.
    if (const char* e = getenv("RAYLIBGAME_JOB_THREADS"); e && threadCount == 0) threadCount = (unsigned)std::max(1, atoi(e));
    if (const char* e = getenv("RAYLIBGAME_JOB_PRIORITY")) lowPriority = e[0] != 'n'; // default low (#387); =normal for A/B
    if (threadCount == 0) {
        const unsigned hw = (unsigned)CpuThreads();
        threadCount = std::max(1u, hw > 1 ? hw - 1 : 1u); // leave a core for the main/render thread
    }
    workers.reserve(threadCount);
    for (unsigned i = 0; i < threadCount; ++i) workers.emplace_back([this, i] { char name[16]; snprintf(name, sizeof(name), "job%u", i); Log_SetThreadName(name); workerLoop(); }); // named in log lines (#514)
}

JobSystem::~JobSystem() {
    {
        std::lock_guard<std::mutex> lock(mutex);
        stopping = true;
        jobs = {};
    }
    cv.notify_all();
    for (std::thread& t : workers) t.join();
}

const char* JobTagName(JobTag t) {
    static const char* names[(int)JobTag::Count] = { "other", "chunk-prep", "chunk-mesh", "ring-collect", "water", "trees", "fluid", "farsphere", "navmap", "terrain-fold", "section-mesh" };
    return (int)t < (int)JobTag::Count ? names[(int)t] : "?";
}

static thread_local JobTag tNextTag = JobTag::Other;
void JobSystem::tagNext(JobTag t) { tNextTag = t; }
static thread_local bool tBackgroundJob = false; // set per job by workerLoop
bool JobSystem::inBackgroundJob() { return tBackgroundJob; }
JobSystem::BackgroundScope::BackgroundScope() : was(tBackgroundJob) { tBackgroundJob = true; }
JobSystem::BackgroundScope::~BackgroundScope() { tBackgroundJob = was; }

static thread_local double tLockWaitMs = 0.0; // #1389
double JobSystem::takeLockWaitMs() { const double v = tLockWaitMs; tLockWaitMs = 0.0; return v; }

void JobSystem::submit(float priority, std::function<void()> fn, bool background, JobTag tag) {
    if (tag == JobTag::Other) tag = tNextTag;
    tNextTag = JobTag::Other;
    const bool fg = !background && priority < backgroundFrom.load();
    {
        const auto lockT0 = std::chrono::steady_clock::now();
        std::unique_lock<std::mutex> lock(mutex);
        tLockWaitMs += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - lockT0).count();
        if (fg) ++foreground; // under the lock with the push, so clearQueued's count stays in step
        jobs.push(Job{ priority, nextSeq++, std::move(fn), fg, tag });
        queuedBy[(int)tag]++; submittedBy[(int)tag]++;
    }
    cv.notify_one();
}

void JobSystem::clearQueued() {
    std::lock_guard<std::mutex> lock(mutex);
    while (!jobs.empty()) { if (jobs.top().foreground) --foreground; queuedBy[(int)jobs.top().tag]--; jobs.pop(); }
}

size_t JobSystem::queued() const {
    std::lock_guard<std::mutex> lock(mutex);
    return jobs.size();
}

void JobSystem::workerLoop() {
#ifdef _WIN32
    if (lowPriority) SetThreadPriority(GetCurrentThread(), -1); // THREAD_PRIORITY_BELOW_NORMAL
#elif defined(__linux__)
    if (lowPriority) (void)setpriority(PRIO_PROCESS, (id_t)gettid(), 5); // Linux: a thread's nice value is its own
#endif
    for (;;) {
        std::function<void()> fn;
        bool fg = false;
        JobTag tag = JobTag::Other;
        {
            std::unique_lock<std::mutex> lock(mutex);
            cv.wait(lock, [this] { return stopping || !jobs.empty(); });
            if (stopping) return;
            fn = std::move(const_cast<Job&>(jobs.top()).fn);
            fg = jobs.top().foreground;
            tag = jobs.top().tag;
            queuedBy[(int)tag]--;
            jobs.pop();
            active++; // under the lock, so idle() never sees queued==0 && running==0 mid-handoff
        }
        tBackgroundJob = !fg;
        fn();
        ++finished; // before active drops: done + queued + running never dips mid-handoff
        active--;
        doneBy[(int)tag]++;
        if (fg) --foreground; // after the job, so a job that submits follow-ups keeps the count above zero
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <chrono>
#include <string>

// (#1671) A pool job that fans out into parts must finish with a single worker (that worker is the job itself): the old
// submit-and-spin pattern waited forever for helpers no thread could run.
TEST(JobSystem, LockWaitTakeResets) {
    JobSystem js(1);
    js.submit(0.0f, [] {});
    EXPECT_GE(JobSystem::takeLockWaitMs(), 0.0);
    EXPECT_EQ(JobSystem::takeLockWaitMs(), 0.0);
}

TEST(JobSystem, ParallelPartsFromInsideAJobWithOneWorker) {
    JobSystem js(1);
    std::atomic<int> sum{ 0 };
    std::atomic<bool> finished{ false };
    js.submit(0.0f, [&] {
        ParallelParts(js, 8, [&](int p) { sum.fetch_add(p + 1); }, 0.0f, JobTag::Other);
        finished = true;
    });
    const auto t0 = std::chrono::steady_clock::now();
    while (!finished.load() && std::chrono::steady_clock::now() - t0 < std::chrono::seconds(5)) std::this_thread::yield();
    EXPECT_TRUE(finished.load());
    EXPECT_EQ(sum.load(), 36); // every part ran exactly once
}

// Helpers dropped before they start (unloadWorld's clearQueued): the caller runs their parts.
TEST(JobSystem, ParallelPartsOfABackgroundJobStayBackground) {
    std::atomic<int> foregroundSeen{ 0 }, parts{ 0 };
    std::atomic<bool> done{ false };
    { // one worker: the helpers stay queued while the job runs
        JobSystem js(1);
        js.submit(1.0f, [&] {
            ParallelParts(js, 4, [&](int) { ++parts; if (!js.foregroundIdle()) ++foregroundSeen; }, 0.0f, JobTag::Other);
            done.store(true);
        }, true);
        while (!done.load()) std::this_thread::yield();
    }
    EXPECT_EQ(parts.load(), 4);
    EXPECT_EQ(foregroundSeen.load(), 0);
    { // two workers, one part each: what the helper's part fans out is background too
        JobSystem js(2);
        std::atomic<int> arrived{ 0 };
        done.store(false);
        js.submit(1.0f, [&] {
            ParallelParts(js, 2, [&](int) {
                ++arrived;
                while (arrived.load() < 2) std::this_thread::yield();
                ParallelParts(js, 4, [&](int) { if (!js.foregroundIdle()) ++foregroundSeen; }, 0.0f, JobTag::Other);
            }, 0.0f, JobTag::Other);
            done.store(true);
        }, true);
        while (!done.load()) std::this_thread::yield();
    }
    EXPECT_EQ(foregroundSeen.load(), 0);
    // from a thread that runs no background job the helpers are foreground, as before
    JobSystem js(1);
    std::atomic<bool> release{ false };
    js.submit(1.0f, [&] { while (!release.load()) std::this_thread::yield(); }, true);
    ParallelParts(js, 2, [&](int) { EXPECT_FALSE(js.foregroundIdle()); }, 0.0f, JobTag::Other);
    release.store(true);
}

TEST(JobSystem, ParallelPartsWhenHelpersAreDropped) {
    JobSystem js(1);
    std::atomic<bool> release{ false };
    js.submit(0.0f, [&] { while (!release.load()) std::this_thread::yield(); }); // keeps the only worker busy
    std::atomic<int> runs{ 0 };
    ParallelParts(js, 4, [&](int) { runs.fetch_add(1); }, 0.0f, JobTag::Other); // its helpers queue behind the busy job
    js.clearQueued();
    release = true;
    EXPECT_EQ(runs.load(), 4);
}

// (#747) Bounded backoff: an already-done predicate returns without yielding; a flag another thread sets after ~2 ms
// is waited out with at most 64 yields and then pause-spin rounds, never a sleep, and the wait returns promptly.
// (#747) A counting wait policy: the counted calls are all the waits SpinWaitBackoff makes, and none of them is a sleep.
namespace {
int gCountedYields = 0, gCountedPauses = 0;
bool gCountedReady = false;
struct DoneReady { bool operator()() const { return true; } };
struct DoneCounted { bool operator()() const { return gCountedReady; } };
struct CountingWait {
    static void Yield() { ++gCountedYields; }
    static void Pause() { ++gCountedPauses; gCountedReady = true; }
};
} // namespace
TEST(JobSystem, SpinWaitBackoffBoundsYieldsAndWaits) {
    EXPECT_EQ(SpinWaitBackoff([] { return true; }), 0);
    std::atomic<bool> flag{ false };
    std::thread setter([&flag] {
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
        flag = true;
    });
    const auto t0 = std::chrono::steady_clock::now();
    const int yields = SpinWaitBackoff([&flag] { return flag.load(); });
    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    setter.join();
    EXPECT_LE(yields, 64); // bounded spin: at most kBackoffYields yields before the pause phase
    EXPECT_GE(ms, 1.0);    // the setter really waited ~2 ms
    EXPECT_LT(ms, 500.0);  // and the wait returned promptly, bounded by the pause rounds
}

// (#747) The policy counts every wait: done immediately -> zero waits; a predicate true in the pause phase costs
// exactly kBackoffYields yields then one pause - no sleep, no OS wait.
TEST(JobSystem, SpinWaitBackoffCountsWaitsThroughPolicy) {
    const int zero = SpinWaitBackoff<DoneReady, CountingWait>(DoneReady{});
    EXPECT_EQ(zero, 0);
    EXPECT_EQ(gCountedYields, 0);
    EXPECT_EQ(gCountedPauses, 0);
    gCountedReady = false;
    const int yields = SpinWaitBackoff<DoneCounted, CountingWait>(DoneCounted{});
    EXPECT_EQ(yields, 64);
    EXPECT_EQ(gCountedYields, 64);
    EXPECT_GE(gCountedPauses, 1);
}

// (#747) A late part: the wait polls done(), so a slow helper never deadlocks the barrier and the return follows
// promptly.
TEST(JobSystem, ParallelPartsBarrierLateNotifier) {
    JobSystem js(2);
    std::atomic<int> runs{ 0 };
    const auto t0 = std::chrono::steady_clock::now();
    ParallelParts(js, 4, [&](int p) {
        if (p == 3) std::this_thread::sleep_for(std::chrono::milliseconds(3));
        runs.fetch_add(1);
    }, 0.0f, JobTag::Other);
    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    EXPECT_EQ(runs.load(), 4);
    EXPECT_GE(ms, 2.0);
    EXPECT_LT(ms, 250.0);
}

// (#4052) The machine-wide cap: 2 hardware threads leave the main/render thread the only one.
// (#4285) Hermetic: remove the runner's RAYLIBGAME_JOB_THREADS (selfhosted_env.sh:44), which outranks the cap.
TEST(JobSystem, CpuThreadsCapsWorkerCount) {
    const std::string jobWas = getenv("RAYLIBGAME_JOB_THREADS") ? getenv("RAYLIBGAME_JOB_THREADS") : "";
    const std::string cpuWas = getenv("RAYLIBGAME_CPU_THREADS") ? getenv("RAYLIBGAME_CPU_THREADS") : "";
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_JOB_THREADS", ""); // an empty value removes it
    _putenv_s("RAYLIBGAME_CPU_THREADS", "2");
#else
    unsetenv("RAYLIBGAME_JOB_THREADS");
    setenv("RAYLIBGAME_CPU_THREADS", "2", 1);
#endif
    JobSystem js(0);
    EXPECT_EQ(js.threadCount(), 1u); // cap 2 -> one worker, one thread left for main
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_JOB_THREADS", jobWas.c_str());
    _putenv_s("RAYLIBGAME_CPU_THREADS", cpuWas.c_str());
#else
    if (!jobWas.empty()) setenv("RAYLIBGAME_JOB_THREADS", jobWas.c_str(), 1); else unsetenv("RAYLIBGAME_JOB_THREADS");
    if (!cpuWas.empty()) setenv("RAYLIBGAME_CPU_THREADS", cpuWas.c_str(), 1); else unsetenv("RAYLIBGAME_CPU_THREADS");
#endif
}

TEST(CpuThreads, ReadsACgroupCpuQuota) { // (#2824)
    EXPECT_EQ(CpuQuotaCpus("600000 100000\n"), 6);
    EXPECT_EQ(CpuQuotaCpus("150000 100000"), 2) << "a part of a CPU rounds up";
    EXPECT_EQ(CpuQuotaCpus("50000 100000"), 1);
    EXPECT_EQ(CpuQuotaCpus("max 100000"), 0) << "no limit";
    EXPECT_EQ(CpuQuotaCpus(""), 0) << "no cgroup file";
}

// (#4089 follow-up) The play loading budget scale is pure: pin the values main.cpp multiplies into
// the 20 s / 90 s budgets.
TEST(LoadBudgetScale, ScalesWithTheCpuCap) {
    EXPECT_DOUBLE_EQ(LoadBudgetScale(1), 8.0);
    EXPECT_DOUBLE_EQ(LoadBudgetScale(2), 4.0);
    EXPECT_DOUBLE_EQ(LoadBudgetScale(4), 2.0);
    EXPECT_DOUBLE_EQ(LoadBudgetScale(8), 1.0);
    EXPECT_DOUBLE_EQ(LoadBudgetScale(16), 1.0);
    EXPECT_GE(LoadBudgetScale(0), 1.0);
    EXPECT_GE(LoadBudgetScale(-4), 1.0);
}

// (#4089) The budget is counted from the screen's start, so a screen that has prepared the spawn ring keeps
// the ring's budget after the ring completes: a ring that took longer than 20 s must not time out on its last frame.
TEST(LoadBudgetScale, KeepsTheRingBudgetAfterTheRingCompletes) {
    EXPECT_DOUBLE_EQ(PlayLoadBudgetS(true, true, 4), 180.0);
    EXPECT_DOUBLE_EQ(PlayLoadBudgetS(false, true, 4), 180.0);
    EXPECT_DOUBLE_EQ(PlayLoadBudgetS(false, true, 16), 90.0);
    EXPECT_DOUBLE_EQ(PlayLoadBudgetS(false, false, 4), 40.0); // a spawn or teleport with no ring
    EXPECT_DOUBLE_EQ(PlayLoadBudgetS(false, false, 16), 20.0);
}

// (#3123) RAYLIBGAME_CPU_AFFINITY expands in input order, preserving duplicates and unsorted input.
TEST(CpuAffinity, ParsesRangesAndCommas) {
    std::vector<int> out;
    EXPECT_TRUE(ParseCpuList("0-3", &out));
    EXPECT_EQ(out, (std::vector<int>{0, 1, 2, 3}));
    EXPECT_TRUE(ParseCpuList("0,2,4,6", &out));
    EXPECT_EQ(out, (std::vector<int>{0, 2, 4, 6}));
    EXPECT_TRUE(ParseCpuList("2-2", &out));
    EXPECT_EQ(out, (std::vector<int>{2}));
    EXPECT_TRUE(ParseCpuList("1,3-4,7", &out));
    EXPECT_EQ(out, (std::vector<int>{1, 3, 4, 7}));
}

// (#3123) Bad affinity text leaves the caller's previous list untouched.
TEST(CpuAffinity, RejectsBadInput) {
    for (const char* bad : {"", "0,,1", ",0", "0,", "3-1", "a", "1-", "-2", "1-2-3", "0 1", "2147483648", "1024", "0-2000000000", "0,5000", "2147483647"}) {
        std::vector<int> out{9};
        EXPECT_FALSE(ParseCpuList(bad, &out)) << bad;
        EXPECT_EQ(out, (std::vector<int>{9})) << bad;
    }
}

// (#4089) cap-4 regression guard: the pool RAYLIBGAME_CPU_THREADS=4 makes is 3 workers and the
// preload ring keeps more builds in flight than that, each fanning out from inside a pool job
// and waiting at a barrier (the ParallelParts shape, #1671). A job that waits on a job needing
// a free worker never finishes; this passes only if every barrier passes inside the bound,
// because the caller pulls its parts itself.
TEST(JobSystem, PreloadFanOutWithThreeWorkers) {
    JobSystem js(3); // the worker count CpuThreads() 4 makes (the pool leaves one thread for main)
    js.setBackgroundFrom(1e7f); // kBackgroundPriority in world.h: ring builds are background (#296)
    constexpr int kRings = 6; // more ring builds in flight than workers
    constexpr int kParts = 8;
    std::atomic<int> partsDone{ 0 }, ringsDone{ 0 };
    for (int r = 0; r < kRings; ++r)
        js.submit(1e7f, [&] {
            ParallelParts(js, kParts, [&](int) { partsDone.fetch_add(1); }, 1e7f, JobTag::RingCollect);
            ringsDone.fetch_add(1);
        }, true, JobTag::RingCollect);
    const auto t0 = std::chrono::steady_clock::now(); // bound: trivial parts take ms; the #4089 stall ran 200-480 s
    while (ringsDone.load() < kRings && std::chrono::steady_clock::now() - t0 < std::chrono::seconds(10)) std::this_thread::yield();
    EXPECT_EQ(ringsDone.load(), kRings);
    EXPECT_EQ(partsDone.load(), kRings * kParts); // every part ran exactly once
}
#endif
