#pragma once
// A dedicated inference worker pool. Plain C++17, no raylib, no game types, and not the job system.
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <mutex>
#include <thread>
#include <vector>
#include "llm/llm_model.h"

enum LlmPoolPrio : int { kLlmPrioBelowNormal = 0, kLlmPrioLowest = 1 };

class LlmPool {
public:
    LlmPool();
    ~LlmPool(); // calls Stop()

    // threads is the total INCLUDING the calling thread, clamped to 1..16; spawns threads-1 workers.
    // False if the pool has already started.
    bool Start(int threads);
    // Joins the workers. Idempotent.
    void Stop();
    // The total thread count including the caller; 0 when stopped.
    int Threads() const;
    // Each worker applies this to its OWN thread on its next wake-up. The caller's priority never changes.
    void SetPriority(LlmPoolPrio p);

    // Runs fn(ctx, begin, end) over [0,rows) in chunks of `chunk` rows (>= 1), taken from one atomic counter by the
    // workers AND the caller. Returns when every row is done. On a stopped pool the caller runs it all.
    void ParallelRows(uint64_t rows, uint64_t chunk, void (*fn)(void*, uint64_t, uint64_t), void* ctx);
    // Cumulative nanoseconds the caller spent blocked in doneCv.wait (timing only; spin/yield and worker time excluded).
    uint64_t WaitNs() const;

private:
    struct Job {
        void (*fn)(void*, uint64_t, uint64_t) = nullptr;
        void* ctx = nullptr;
        uint64_t rows = 0;
        uint64_t chunk = 1;
        std::atomic<uint64_t> next{ 0 };
        std::atomic<uint64_t> finishedRows{ 0 };
    };

    void workerLoop();
    void applyPriority();
    void runChunk(Job& j, uint64_t begin);
    void pullAndRun(Job& j);
    void waitRows();
    void retireJob();

    int threads = 0;
    std::vector<std::thread> workers;
    mutable std::mutex mutex;
    std::condition_variable cv;
    std::condition_variable doneCv;
    uint64_t generation = 0;
    bool stopping = false;
    LlmPoolPrio priority = kLlmPrioBelowNormal;
    std::atomic<int> activeWorkers{ 0 };
    std::atomic<bool> jobActive{ false };
    std::atomic<uint64_t> waitNs{ 0 };
    Job* job = nullptr;
};

void Llm_MatVecPool(LlmPool* pool, const LlmMat& w, const float* x, float* y);

// (#3598) Process-wide engine pool, created once (std::call_once). nullptr when the machine is too
// small for workers; callers keep the serial path. Leaked on purpose: never Stop()ed, no destructor
// at static teardown; its workers die at process exit.
LlmPool* Llm_SharedPool();
// Test-only total-thread-count override; call before the first Llm_SharedPool() call.
void Llm_SharedPoolSetThreadsForTests(int totalThreads);
