// llmprobe.cpp - the memory-interference probe (#3115 step 0b): a streaming dot load, off by default.
#ifdef _WIN32
#define NOGDI
#define WIN32_LEAN_AND_MEAN // not NOUSER: that breaks ole2.h (LPMSG) under w64devkit
#include <windows.h>
#undef NOGDI
#endif
#include "llmprobe.h"
#include "envflag.h"
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <thread>
#if defined(__SSE__) || defined(_M_X64) || defined(__x86_64__)
#include <immintrin.h> // _mm_prefetch
#define LLMPROBE_NTA 1
#endif

int LlmProbe_Dot(const int8_t* w, const int8_t* x, size_t n, bool nta) {
    int32_t sum = 0;
#ifdef LLMPROBE_NTA
    if (nta) {
        // Blocks of 64: the prefetch test leaves the inner loop branch-free, so it stays vectorisable.
        for (size_t i = 0; i < n; i += 64) {
            _mm_prefetch((const char*)(w + i + 512), _MM_HINT_NTA);
            const size_t end = (n - i < 64) ? n : i + 64;
            for (size_t k = i; k < end; ++k) sum += (int32_t)w[k] * (int32_t)x[k];
        }
        return (int)sum;
    }
#endif
    for (size_t i = 0; i < n; ++i) sum += (int32_t)w[i] * (int32_t)x[i];
    return (int)sum;
}

namespace {
std::atomic<bool> gStop{false};
std::atomic<long long> gPasses{0}, gBytes{0}, gAcc{0}; // gAcc keeps the dot results alive (no optimising away)
long long gHalf = 0;
long long gDutyMs = 0; // ms to sleep after each pass; 0 = no sleep
int gNta = 0;
int8_t* gBuf = nullptr;
std::thread gThreads[2];
bool gStarted = false;
std::chrono::steady_clock::time_point gT0;

// One thread owns [lo, hi) of the buffer; one pass = one sweep of that half (one "token").
void ProbeThread(long long lo, long long hi) {
#ifdef _WIN32
    SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL); // the probe must not starve the game
#endif
    int8_t x[4096]; // query vector, reused cyclically: x[i & 4095]
    for (int j = 0; j < 4096; ++j) x[j] = (int8_t)((j * 31) & 127);
    long long acc = 0;
    while (!gStop.load()) {
        for (long long off = lo; off < hi && !gStop.load();) {
            const size_t room = (size_t)(4096 - (off & 4095));
            const size_t len = (size_t)((hi - off < (long long)room) ? (hi - off) : room);
            acc += LlmProbe_Dot(gBuf + off, x + (off & 4095), len, gNta != 0);
            off += len;
        }
        gPasses.fetch_add(1);
        gBytes.fetch_add(hi - lo);
        gAcc.fetch_add(acc);
        acc = 0;
        if (gDutyMs > 0) std::this_thread::sleep_for(std::chrono::milliseconds(gDutyMs));
    }
}
} // namespace

void LlmProbe_Range(long long bytes, int t, long long& lo, long long& hi) {
    lo = t == 0 ? 0 : bytes / 2;
    hi = t == 0 ? bytes / 2 : bytes;
}

void LlmProbe_Start() {
    if (gStarted) return;
    if (!EnvFlag("RAYLIBGAME_LLM_PROBE")) return; // default off: no allocation, no threads, game unchanged
    gNta = EnvFlag("RAYLIBGAME_LLM_PROBE_NTA") ? 1 : 0;
    const char* e = std::getenv("RAYLIBGAME_LLM_PROBE_DUTY_MS");
    gDutyMs = e ? std::atoi(e) : 0;
    e = std::getenv("RAYLIBGAME_LLM_PROBE_MB");
    const long long mb = e ? std::atoi(e) : 1600;
    const long long bytes = mb * 1000000; // MB = 10^6 bytes here; default 1600 = the 1.6 GB buffer
    if (bytes <= 0) return;
    gBuf = new int8_t[(size_t)bytes];
    for (size_t i = 0; i < (size_t)bytes; ++i) gBuf[i] = (int8_t)((i * 31) & 127); // filled once, before the threads start
    gHalf = bytes / 2;
    gPasses.store(0);
    gBytes.store(0);
    gAcc.store(0);
    gStop.store(false);
    gT0 = std::chrono::steady_clock::now();
    gStarted = true;
    for (int t = 0; t < 2; ++t) {
        long long lo = 0, hi = 0;
        LlmProbe_Range(bytes, t, lo, hi);
        gThreads[t] = std::thread(ProbeThread, lo, hi);
    }
}

void LlmProbe_Stop() {
    if (!gStarted) return;
    gStop.store(true);
    for (int t = 0; t < 2; ++t) if (gThreads[t].joinable()) gThreads[t].join();
    const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - gT0).count();
    const double gbs = sec > 0.0 ? (double)gBytes.load() / sec / 1e9 : 0.0;
    std::printf("llmprobe: threads 2, passes %lld, GB/s %.2f, nta %d, duty_ms %lld\n",
                gPasses.load(), gbs, gNta, gDutyMs);
    delete[] gBuf;
    gBuf = nullptr;
    gStarted = false;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <vector>

TEST(LlmProbe, DotNtaEqualsPlain) {
    const size_t n = 10000;
    std::vector<int8_t> w(n), x(n);
    for (size_t i = 0; i < n; ++i) {
        w[i] = (int8_t)((i * 31) & 127);
        x[i] = (int8_t)((i * 31) & 127);
    }
    int64_t plain = 0;
    for (size_t i = 0; i < n; ++i) plain += (int32_t)w[i] * (int32_t)x[i];
    EXPECT_EQ(LlmProbe_Dot(w.data(), x.data(), n, false), (int)plain);
    EXPECT_EQ(LlmProbe_Dot(w.data(), x.data(), n, true), (int)plain);
    const size_t n2 = 10000 - 7; // partial last block of 64
    int64_t plain2 = 0;
    for (size_t i = 0; i < n2; ++i) plain2 += (int32_t)w[i] * (int32_t)x[i];
    EXPECT_EQ(LlmProbe_Dot(w.data(), x.data(), n2, true), (int)plain2);
}

TEST(LlmProbe, RangeSplit) {
    long long lo = -1, hi = -1;
    LlmProbe_Range(1000, 0, lo, hi);
    EXPECT_EQ(lo, 0);
    EXPECT_EQ(hi, 500);
    LlmProbe_Range(1000, 1, lo, hi);
    EXPECT_EQ(lo, 500);
    EXPECT_EQ(hi, 1000);
    LlmProbe_Range(1001, 0, lo, hi);
    EXPECT_EQ(lo, 0);
    EXPECT_EQ(hi, 500);
    LlmProbe_Range(1001, 1, lo, hi);
    EXPECT_EQ(lo, 500);
    EXPECT_EQ(hi, 1001);
}

TEST(LlmProbe, DotEmptyIsZero) {
    const int8_t w[1] = {0};
    const int8_t x[1] = {0};
    EXPECT_EQ(LlmProbe_Dot(w, x, 0, false), 0);
    EXPECT_EQ(LlmProbe_Dot(w, x, 0, true), 0);
}
#endif // RAYLIBGAME_UNIT_TESTS
