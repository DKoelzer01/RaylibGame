#include "llm/llm_pool.h"

#include <algorithm>

#ifdef _WIN32
// Not <windows.h> (its names clash with raylib's): the two calls the workers need.
extern "C" __declspec(dllimport) void* __stdcall GetCurrentThread();
extern "C" __declspec(dllimport) int __stdcall SetThreadPriority(void* thread, int priority);
#else
#include <sys/resource.h>
#endif

LlmPool::LlmPool() = default;

LlmPool::~LlmPool() {
    Stop();
}

bool LlmPool::Start(int requestedThreads) {
    std::lock_guard<std::mutex> lock(mutex);
    if (threads != 0) return false;

    threads = std::clamp(requestedThreads, 1, 16);
    workers.reserve(static_cast<size_t>(threads - 1));
    for (int i = 1; i < threads; ++i) workers.emplace_back([this] { workerLoop(); });
    return true;
}

void LlmPool::Stop() {
    {
        std::lock_guard<std::mutex> lock(mutex);
        if (threads == 0) return;
        stopping = true;
        ++generation;
    }
    cv.notify_all();
    for (std::thread& worker : workers) {
        if (worker.joinable()) worker.join();
    }
    workers.clear();
    {
        std::lock_guard<std::mutex> lock(mutex);
        threads = 0;
        stopping = false;
    }
}

int LlmPool::Threads() const {
    std::lock_guard<std::mutex> lock(mutex);
    return threads;
}

void LlmPool::SetPriority(LlmPoolPrio p) {
    {
        std::lock_guard<std::mutex> lock(mutex);
        priority = p;
        ++generation;
    }
    cv.notify_all();
}

void LlmPool::applyPriority() {
#ifdef _WIN32
    const int value = priority == kLlmPrioLowest ? -2 : -1;
    SetThreadPriority(GetCurrentThread(), value);
#else
    const int nice = priority == kLlmPrioLowest ? 10 : 0;
    (void)setpriority(PRIO_PROCESS, 0, nice);
#endif
}

void LlmPool::runChunk(uint64_t begin) {
    Job& currentJob = *job;
    const uint64_t end = std::min(begin + currentJob.chunk, currentJob.rows);
    currentJob.fn(currentJob.ctx, begin, end);
    const uint64_t finished = currentJob.finishedRows.fetch_add(end - begin, std::memory_order_release) + (end - begin);
    if (finished == currentJob.rows) {
        std::lock_guard<std::mutex> lock(mutex);
        doneCv.notify_all();
    }
}

void LlmPool::pullAndRun(uint64_t rows) {
    for (;;) {
        const uint64_t begin = job->next.fetch_add(job->chunk, std::memory_order_relaxed);
        if (begin >= rows) break;
        runChunk(begin);
    }
}

void LlmPool::workerLoop() {
    uint64_t seen = 0;
    {
        std::lock_guard<std::mutex> lock(mutex);
        seen = generation;
    }
    for (;;) {
        {
            std::unique_lock<std::mutex> lock(mutex);
            cv.wait(lock, [this, &seen] { return stopping || generation != seen; });
            if (stopping) return;
            seen = generation;
        }

        applyPriority();
        activeWorkers.fetch_add(1, std::memory_order_acq_rel);
        if (jobActive.load(std::memory_order_acquire)) pullAndRun(job->rows);
        {
            std::lock_guard<std::mutex> lock(mutex);
            activeWorkers.fetch_sub(1, std::memory_order_acq_rel);
        }
        doneCv.notify_all();
    }
}

void LlmPool::waitRows() {
    for (int spin = 0; job->finishedRows.load(std::memory_order_acquire) != job->rows; ++spin) {
        if (spin >= 2000) {
            std::unique_lock<std::mutex> lock(mutex);
            doneCv.wait(lock, [this] { return job->finishedRows.load(std::memory_order_acquire) == job->rows; });
            break;
        }
        std::this_thread::yield();
    }
}

void LlmPool::retireJob() {
    {
        std::lock_guard<std::mutex> lock(mutex);
        jobActive.store(false, std::memory_order_release);
    }
    std::unique_lock<std::mutex> lock(mutex);
    while (activeWorkers.load(std::memory_order_acquire) != 0) {
        doneCv.wait(lock, [this] { return activeWorkers.load(std::memory_order_acquire) == 0; });
    }
    job = nullptr;
    doneCv.notify_all();
}

void LlmPool::ParallelRows(uint64_t rows, uint64_t chunk, void (*fn)(void*, uint64_t, uint64_t), void* ctx) {
    if (rows == 0) return;
    if (chunk == 0) chunk = 1;

    Job currentJob;
    currentJob.fn = fn;
    currentJob.ctx = ctx;
    currentJob.rows = rows;
    currentJob.chunk = chunk;

    {
        std::lock_guard<std::mutex> lock(mutex);
        if (threads == 0) {
            for (uint64_t begin = 0; begin < rows; begin += chunk) {
                const uint64_t end = std::min(begin + chunk, rows);
                fn(ctx, begin, end);
            }
            return;
        }

        job = &currentJob;
        jobActive.store(true, std::memory_order_release);
        ++generation;
    }
    cv.notify_all();

    pullAndRun(rows);
    waitRows();
    retireJob();
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <vector>

namespace {
void CountRows(void* ctx, uint64_t begin, uint64_t end) {
    std::vector<std::atomic<int>>& counts = *static_cast<std::vector<std::atomic<int>>*>(ctx);
    for (uint64_t row = begin; row < end; ++row) counts[static_cast<size_t>(row)].fetch_add(1);
}

void SumRows(void* ctx, uint64_t begin, uint64_t end) {
    std::atomic<uint64_t>* sum = static_cast<std::atomic<uint64_t>*>(ctx);
    uint64_t part = 0;
    for (uint64_t row = begin; row < end; ++row) part += row;
    sum->fetch_add(part);
}
}

TEST(LlmPool, CoversEachRowOnce) {
    for (int threads : {1, 2, 4}) {
        LlmPool pool;
        ASSERT_TRUE(pool.Start(threads));
        std::vector<std::atomic<int>> counts(1000);
        for (std::atomic<int>& count : counts) count.store(0);
        pool.ParallelRows(1000, 7, CountRows, &counts);
        for (const std::atomic<int>& count : counts) EXPECT_EQ(count.load(), 1);
        pool.Stop();
    }
}

TEST(LlmPool, StartStopPriority) {
    LlmPool pool;
    EXPECT_TRUE(pool.Start(2));
    EXPECT_FALSE(pool.Start(2));

    std::vector<std::atomic<int>> counts(1000);
    for (std::atomic<int>& count : counts) count.store(0);
    pool.SetPriority(kLlmPrioBelowNormal);
    pool.ParallelRows(1000, 7, CountRows, &counts);
    for (const std::atomic<int>& count : counts) EXPECT_EQ(count.load(), 1);

    for (std::atomic<int>& count : counts) count.store(0);
    pool.SetPriority(kLlmPrioLowest);
    pool.ParallelRows(1000, 7, CountRows, &counts);
    for (const std::atomic<int>& count : counts) EXPECT_EQ(count.load(), 1);

    EXPECT_EQ(pool.Threads(), 2);
    pool.Stop();
    pool.Stop();
    EXPECT_EQ(pool.Threads(), 0);

    for (std::atomic<int>& count : counts) count.store(0);
    pool.ParallelRows(1000, 7, CountRows, &counts);
    for (const std::atomic<int>& count : counts) EXPECT_EQ(count.load(), 1);
}

TEST(LlmPool, ManyBarriers) {
    LlmPool pool;
    ASSERT_TRUE(pool.Start(3));
    std::atomic<uint64_t> sum{ 0 };
    uint64_t expected = 0;
    for (int call = 0; call < 2000; ++call) {
        pool.ParallelRows(64, 4, SumRows, &sum);
        expected += 63 * 64 / 2;
    }
    EXPECT_EQ(sum.load(), expected);
    pool.Stop();
}
#endif
