#include "llm/llm_pool.h"

#include "llm/llm_kernels.h"
#include "llm/llm_quant.h"
#include "utils/cputhreads.h"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <mutex>
#include <vector>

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
    // Linux: without privilege setpriority cannot lower the nice value again, so Lowest -> BelowNormal is one-way for a worker thread.
    (void)setpriority(PRIO_PROCESS, 0, nice);
#endif
}

void LlmPool::runChunk(Job& j, uint64_t begin) {
    const uint64_t end = std::min(begin + j.chunk, j.rows);
    j.fn(j.ctx, begin, end);
    const uint64_t finished = j.finishedRows.fetch_add(end - begin, std::memory_order_release) + (end - begin);
    if (finished == j.rows) {
        std::lock_guard<std::mutex> lock(mutex);
        doneCv.notify_all();
    }
}

void LlmPool::pullAndRun(Job& j) {
    for (;;) {
        const uint64_t begin = j.next.fetch_add(j.chunk, std::memory_order_relaxed);
        if (begin >= j.rows) break;
        runChunk(j, begin);
    }
}

void LlmPool::workerLoop() {
    uint64_t seen = 0;
    {
        std::lock_guard<std::mutex> lock(mutex);
        seen = generation;
    }
    for (;;) {
        // The job pointer is only read here, under the mutex, so retireJob can clear it without a data race.
        Job* j = nullptr;
        {
            std::unique_lock<std::mutex> lock(mutex);
            cv.wait(lock, [this, &seen] { return stopping || generation != seen; });
            if (stopping) return;
            seen = generation;
            if (jobActive.load(std::memory_order_acquire) && job) { j = job; ++activeWorkers; }
        }

        applyPriority();
        if (j != nullptr) {
            pullAndRun(*j);
            {
                std::lock_guard<std::mutex> lock(mutex);
                --activeWorkers;
            }
            doneCv.notify_all();
        }
    }
}

void LlmPool::waitRows() {
    for (int spin = 0; job->finishedRows.load(std::memory_order_acquire) != job->rows; ++spin) {
        if (spin >= 2000) {
            std::unique_lock<std::mutex> lock(mutex);
            const auto start = std::chrono::steady_clock::now();
            doneCv.wait(lock, [this] { return job->finishedRows.load(std::memory_order_acquire) == job->rows; });
            const auto elapsedNs = std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - start).count();
            waitNs.fetch_add(static_cast<uint64_t>(elapsedNs), std::memory_order_relaxed);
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
        const auto start = std::chrono::steady_clock::now();
        doneCv.wait(lock, [this] { return activeWorkers.load(std::memory_order_acquire) == 0; });
        const auto elapsedNs = std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - start).count();
        waitNs.fetch_add(static_cast<uint64_t>(elapsedNs), std::memory_order_relaxed);
    }
    job = nullptr;
    doneCv.notify_all();
}

uint64_t LlmPool::WaitNs() const {
    return waitNs.load(std::memory_order_relaxed);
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

    // Lock-free pull: the job stays alive and jobActive stays true until retireJob, so no mutex is needed here.
    pullAndRun(currentJob);
    waitRows();
    retireJob();
}

namespace {
struct MatVecPoolCtx {
    const LlmMat* w;
    const void* act;
    float* y;
};

void MatVecPoolRowFn(void* ctx, uint64_t begin, uint64_t end) {
    MatVecPoolCtx& c = *static_cast<MatVecPoolCtx*>(ctx);
    for (uint64_t r = begin; r < end; ++r) {
        c.y[r] = Llm_DotRowQFast(c.w->quant, c.w->data + r * c.w->rowBytes, c.w->rowLen, c.act);
    }
}
}  // namespace

void Llm_MatVecPool(LlmPool* pool, const LlmMat& w, const float* x, float* y) {
    if (pool == nullptr || pool->Threads() == 0 || w.rows < 32 || (w.quant != 8 && w.quant != 12 && w.quant != 14)) {
        Llm_MatVec(w, kLlmPathTwin, x, y);
        return;
    }

    if (w.quant == 8) {
        std::vector<LlmQ8Block> blocks(static_cast<size_t>(w.rowLen / 32));
        Llm_QuantizeQ8_0(x, w.rowLen, blocks.data());
        MatVecPoolCtx ctx{ &w, blocks.data(), y };
        pool->ParallelRows(w.rows, 16, MatVecPoolRowFn, &ctx);
    } else {
        std::vector<LlmQ8KBlock> blocks(static_cast<size_t>(w.rowLen / 256));
        Llm_QuantizeQ8_K(x, w.rowLen, blocks.data());
        MatVecPoolCtx ctx{ &w, blocks.data(), y };
        pool->ParallelRows(w.rows, 16, MatVecPoolRowFn, &ctx);
    }
}

namespace {
std::once_flag g_sharedPoolOnce;
LlmPool* g_sharedPool = nullptr;
int g_sharedPoolThreadOverride = 0;

// Total threads INCLUDING the caller, 0 = no pool. Test override beats the
// RAYLIBGAME_LLM_POOL_THREADS env string, which beats the default: CpuThreads()-2
// (leaves cores for render/main), clamped 1..6, and < 2 means no pool, so exactly
// 4 hardware threads get a 2-thread pool. An explicit count (override or env) of
// 2..6 starts a pool; 1 (or below) means no pool.
int SharedPoolThreads(int cpuThreads, int testOverride, const char* envValue) {
    if (testOverride != 0) {
        int threads = std::clamp(testOverride, 1, 6);
        return threads <= 1 ? 0 : threads;
    }
    if (envValue != nullptr && *envValue != '\0') {
        char* end = nullptr;
        long value = std::strtol(envValue, &end, 10);
        if (end != envValue && *end == '\0') {
            if (value <= 1) return 0;
            if (value >= 6) return 6;
            return static_cast<int>(value);
        }
    }
    int threads = std::clamp(cpuThreads - 2, 1, 6);
    return threads <= 1 ? 0 : threads;
}
}

void Llm_SharedPoolSetThreadsForTests(int totalThreads) { g_sharedPoolThreadOverride = totalThreads; }

LlmPool* Llm_SharedPool() {
    std::call_once(g_sharedPoolOnce, [] {
        int threads = SharedPoolThreads(CpuThreads(), g_sharedPoolThreadOverride,
                                        std::getenv("RAYLIBGAME_LLM_POOL_THREADS"));
        if (threads == 0) return;
        LlmPool* pool = new LlmPool();  // leaked: no Stop() at exit, see header comment
        if (!pool->Start(threads)) { delete pool; return; }
        pool->SetPriority(kLlmPrioLowest);
        g_sharedPool = pool;
    });
    return g_sharedPool;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <cstring>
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

TEST(LlmPool, WaitNsMonotonic) {
    LlmPool pool;
    ASSERT_TRUE(pool.Start(2));
    const uint64_t before = pool.WaitNs();
    std::atomic<uint64_t> sum{ 0 };
    pool.ParallelRows(1000, 7, SumRows, &sum);
    const uint64_t after = pool.WaitNs();
    EXPECT_GE(after, before);
    EXPECT_EQ(sum.load(), 1000ULL * 999ULL / 2);
    pool.Stop();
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

TEST(LlmPool, StressTinyJobs) {
    LlmPool pool;
    ASSERT_TRUE(pool.Start(4));
    std::atomic<uint64_t> sum{ 0 };
    for (int call = 0; call < 20000; ++call) pool.ParallelRows(3, 1, SumRows, &sum);
    EXPECT_EQ(sum.load(), static_cast<uint64_t>(20000) * 3);
    pool.Stop();
}

TEST(LlmPool, MatVecEqualsSerial) {
    uint64_t state = 0;
    auto nextByte = [&state]() -> uint8_t {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<uint8_t>(state >> 56);
    };

    struct Case {
        uint32_t quant;
        uint64_t rows;
        uint64_t rowLen;
        uint64_t rowBytes;
    };
    const Case cases[] = {
        { 8, 70, 128, 136 },
        { 14, 40, 512, 420 },
        { 12, 40, 512, 288 }
    };

    std::vector<float> x(512);
    for (size_t i = 0; i < x.size(); ++i) {
        x[i] = ((static_cast<int>(i) * 37) % 101) / 50.0f - 1.0f;
    }

    LlmPool pool;
    ASSERT_TRUE(pool.Start(3));

    for (const Case& c : cases) {
        std::vector<uint8_t> data(static_cast<size_t>(c.rows * c.rowBytes));
        for (uint8_t& b : data) b = nextByte();

        // Overwrite f16 scale fields with 0x2400 little-endian
        if (c.quant == 8) {
            for (uint64_t r = 0; r < c.rows; ++r) {
                uint8_t* row = data.data() + r * c.rowBytes;
                row[0] = 0x00; row[1] = 0x24;
            }
        } else if (c.quant == 14) {
            for (uint64_t r = 0; r < c.rows; ++r) {
                uint8_t* row = data.data() + r * c.rowBytes;
                row[208] = 0x00; row[209] = 0x24;
            }
        } else if (c.quant == 12) {
            for (uint64_t r = 0; r < c.rows; ++r) {
                uint8_t* row = data.data() + r * c.rowBytes;
                row[0] = 0x00; row[1] = 0x24;
                row[2] = 0x00; row[3] = 0x24;
            }
        }

        LlmMat w;
        w.data = data.data();
        w.quant = c.quant;
        w.rowLen = c.rowLen;
        w.rows = c.rows;
        w.rowBytes = c.rowBytes;

        std::vector<float> y1(c.rows, 0.0f);
        std::vector<float> y2(c.rows, 0.0f);

        Llm_MatVecPool(&pool, w, x.data(), y1.data());
        Llm_MatVec(w, kLlmPathTwin, x.data(), y2.data());
        ASSERT_EQ(std::memcmp(y1.data(), y2.data(), sizeof(float) * c.rows), 0);

        std::vector<float> y3(c.rows, 0.0f);
        Llm_MatVecPool(nullptr, w, x.data(), y3.data());
        ASSERT_EQ(std::memcmp(y3.data(), y2.data(), sizeof(float) * c.rows), 0);
    }

    pool.Stop();
}

TEST(LlmPool, SharedPoolIsSingletonAndUsable) {
    Llm_SharedPoolSetThreadsForTests(2); Llm_SharedPool();
    Llm_SharedPoolSetThreadsForTests(4);
    LlmPool* p1 = Llm_SharedPool();
    LlmPool* p2 = Llm_SharedPool();
    EXPECT_EQ(p1, p2);
    if (p1 == nullptr) return;  // serial contract on small machines.
    // The singleton may already exist, created by an earlier test with the machine default, and 2 is a valid pool; the count under an override is tested in SharedPoolThreadsDecision.
    EXPECT_GE(p1->Threads(), 2);
    EXPECT_LE(p1->Threads(), 6);
    std::atomic<uint64_t> sum{ 0 };
    p1->ParallelRows(1000, 7, SumRows, &sum);
    EXPECT_EQ(sum.load(), 1000ULL * 999ULL / 2);
    // Never Stop() the shared pool.
}

TEST(LlmPool, SharedPoolMatVecEqualsSerial) {
    Llm_SharedPoolSetThreadsForTests(4); // a gtest shard may not run SharedPoolIsSingletonAndUsable first
    LlmPool* pool = Llm_SharedPool();
    if (pool == nullptr) GTEST_SKIP() << "no shared pool on this machine";

    uint64_t state = 0;
    auto nextByte = [&state]() -> uint8_t {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<uint8_t>(state >> 56);
    };

    const uint64_t rows = 70;
    const uint64_t rowLen = 128;
    const uint64_t rowBytes = 136;

    std::vector<uint8_t> data(static_cast<size_t>(rows * rowBytes));
    for (uint8_t& b : data) b = nextByte();
    // Overwrite f16 scale fields with 0x2400 little-endian
    for (uint64_t r = 0; r < rows; ++r) {
        uint8_t* row = data.data() + r * rowBytes;
        row[0] = 0x00; row[1] = 0x24;
    }

    LlmMat w;
    w.data = data.data();
    w.quant = 8;
    w.rowLen = rowLen;
    w.rows = rows;
    w.rowBytes = rowBytes;

    std::vector<float> x(128);
    for (size_t i = 0; i < x.size(); ++i) {
        x[i] = ((static_cast<int>(i) * 37) % 101) / 50.0f - 1.0f;
    }

    std::vector<float> y1(rows, 0.0f);
    std::vector<float> y2(rows, 0.0f);
    Llm_MatVecPool(pool, w, x.data(), y1.data());
    Llm_MatVec(w, kLlmPathTwin, x.data(), y2.data());
    ASSERT_EQ(std::memcmp(y1.data(), y2.data(), sizeof(float) * 70), 0);
}

TEST(LlmPool, SharedPoolThreadsDecision) {
    // Defaults: CpuThreads()-2, clamped 1..6, < 2 is no pool (0); 4 -> 2.
    EXPECT_EQ(SharedPoolThreads(1, 0, nullptr), 0);
    EXPECT_EQ(SharedPoolThreads(2, 0, nullptr), 0);
    EXPECT_EQ(SharedPoolThreads(3, 0, nullptr), 0);
    EXPECT_EQ(SharedPoolThreads(4, 0, nullptr), 2);
    EXPECT_EQ(SharedPoolThreads(5, 0, nullptr), 3);
    EXPECT_EQ(SharedPoolThreads(6, 0, nullptr), 4);
    EXPECT_EQ(SharedPoolThreads(8, 0, nullptr), 6);
    EXPECT_EQ(SharedPoolThreads(16, 0, nullptr), 6);
    // Env: explicit counts start a pool (2 included), 1 is no pool, >6 clamps.
    EXPECT_EQ(SharedPoolThreads(4, 0, "2"), 2);
    EXPECT_EQ(SharedPoolThreads(4, 0, "3"), 3);
    EXPECT_EQ(SharedPoolThreads(16, 0, "1"), 0);
    EXPECT_EQ(SharedPoolThreads(16, 0, "99"), 6);
    // Empty or garbage env falls back to the default.
    EXPECT_EQ(SharedPoolThreads(8, 0, ""), 6);
    EXPECT_EQ(SharedPoolThreads(8, 0, "many"), 6);
    EXPECT_EQ(SharedPoolThreads(4, 0, "2x"), 2);
    // Test override keeps priority over the env.
    EXPECT_EQ(SharedPoolThreads(4, 4, "2"), 4);
    EXPECT_EQ(SharedPoolThreads(16, 3, "6"), 3);
}
#endif
