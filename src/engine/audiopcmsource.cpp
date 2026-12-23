#include "audiopcmsource.h"

#include <algorithm>
#include <cstring>

int AudioPcmRing::Push(const float* samples, int n) {
    if (n <= 0) return 0;
    const uint32_t h = head_.load(std::memory_order_relaxed);
    const uint32_t t = tail_.load(std::memory_order_acquire);
    const uint32_t space = kCapacity - (h - t);
    const int written = (int)std::min<uint32_t>(space, (uint32_t)n);
    for (int i = 0; i < written; ++i) buf_[(h + (uint32_t)i) & kMask] = samples[i];
    head_.store(h + (uint32_t)written, std::memory_order_release);
    return written;
}

int AudioPcmRing::Pop(float* out, int n, bool countShort) {
    if (n <= 0) return 0;
    const uint32_t t = tail_.load(std::memory_order_relaxed);
    const uint32_t h = head_.load(std::memory_order_acquire);
    const uint32_t got = std::min(h - t, (uint32_t)n);
    for (uint32_t i = 0; i < got; ++i) out[i] = buf_[(t + i) & kMask];
    if (got < (uint32_t)n) {
        std::memset(out + got, 0, ((uint32_t)n - got) * sizeof(float));
        if (countShort) { // every block the zero-fill touches, each once however the Pops are sized
            const uint64_t first = std::max((popped_ + got) / kUnderrunBlock, nextBlock_);
            const uint64_t end = (popped_ + (uint32_t)n - 1) / kUnderrunBlock + 1;
            if (end > first) {
                underruns_.fetch_add(end - first, std::memory_order_relaxed);
                nextBlock_ = end;
            }
        }
    }
    popped_ += (uint32_t)n;
    tail_.store(t + got, std::memory_order_release);
    return n;
}

int AudioPcmRing::Available() const {
    return (int)(head_.load(std::memory_order_acquire) - tail_.load(std::memory_order_acquire));
}

void AudioPcmRing::Reset() {
    head_.store(0, std::memory_order_relaxed);
    tail_.store(0, std::memory_order_relaxed);
    underruns_.store(0, std::memory_order_relaxed);
    popped_ = 0;
    nextBlock_ = 0;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3206): the PCM ring ----
#include "unit_helpers.h"
#include <cmath>
#include <thread>
#include <vector>

namespace {

TEST(AudioPcm, PushPopRoundTripKeepsSamples) {
    AudioPcmRing r;
    std::vector<float> in(1000), out(1000, -1.0f);
    for (int i = 0; i < 1000; ++i) in[i] = std::sin(0.05f * i);
    EXPECT_EQ(1000, r.Push(in.data(), 1000));
    EXPECT_EQ(1000, r.Pop(out.data(), 1000));
    for (int i = 0; i < 1000; ++i) EXPECT_FLOAT_EQ(in[i], out[i]);
    EXPECT_EQ(0u, r.Underruns());
    EXPECT_EQ(0, r.Available());
}

TEST(AudioPcm, PopZeroFillsAndCountsOneUnderrun) {
    AudioPcmRing r;
    const float in[4] = { 0.25f, 0.5f, 0.75f, 1.0f };
    std::vector<float> out(10, -1.0f);
    EXPECT_EQ(4, r.Push(in, 4));
    EXPECT_EQ(10, r.Pop(out.data(), 10));
    for (int i = 0; i < 4; ++i) EXPECT_FLOAT_EQ(in[i], out[i]);
    for (int i = 4; i < 10; ++i) EXPECT_FLOAT_EQ(0.0f, out[i]);
    EXPECT_EQ(1u, r.Underruns());
}

TEST(AudioPcm, UnderrunsCountBlocksWhateverThePopSize) {
    constexpr int block = AudioPcmRing::kUnderrunBlock;
    AudioPcmRing single, blocks, big;
    std::vector<float> out(3 * block);
    for (int i = 0; i < 3 * block; ++i) single.Pop(out.data(), 1);
    for (int i = 0; i < 3; ++i) blocks.Pop(out.data(), block);
    big.Pop(out.data(), 3 * block);
    EXPECT_EQ(3u, single.Underruns());
    EXPECT_EQ(3u, blocks.Underruns());
    EXPECT_EQ(3u, big.Underruns());
    big.Pop(out.data(), block, false);   // expected zero-fill: not counted
    EXPECT_EQ(3u, big.Underruns());
}

TEST(AudioPcm, UnderrunBlockStartsAtTheFirstMissingSampleAndResetRestarts) {
    constexpr int block = AudioPcmRing::kUnderrunBlock;
    AudioPcmRing r;
    std::vector<float> in(block, 0.5f), out(block + 44);
    EXPECT_EQ(block, r.Push(in.data(), block));
    r.Pop(out.data(), block + 44);   // the first block is whole: only the second is short
    EXPECT_EQ(1u, r.Underruns());
    r.Reset();
    r.Pop(out.data(), 1);            // block positions restart at zero
    EXPECT_EQ(1u, r.Underruns());
    r.Pop(out.data(), block - 1);    // still the same block
    EXPECT_EQ(1u, r.Underruns());
}

TEST(AudioPcm, PushDropsWhatDoesNotFit) {
    AudioPcmRing r;
    std::vector<float> big(AudioPcmRing::kCapacity + 5, 0.25f);
    EXPECT_EQ((int)AudioPcmRing::kCapacity, r.Push(big.data(), (int)big.size()));
    EXPECT_EQ((int)AudioPcmRing::kCapacity, r.Available());
}

TEST(AudioPcm, WrapsAroundBufferEnd) {
    AudioPcmRing r;
    const int chunk = (int)AudioPcmRing::kCapacity - 3;   // not a divisor: indices straddle the buffer end
    std::vector<float> in(chunk), out(chunk);
    int next = 0;
    for (int round = 0; round < 5; ++round) {
        for (int i = 0; i < chunk; ++i) in[i] = (float)(next + i);
        EXPECT_EQ(chunk, r.Push(in.data(), chunk));
        EXPECT_EQ(chunk, r.Pop(out.data(), chunk));
        for (int i = 0; i < chunk; ++i) ASSERT_FLOAT_EQ((float)(next + i), out[i]);
        next += chunk;
    }
    EXPECT_EQ(0u, r.Underruns());
}

TEST(AudioPcm, FullRingAcceptsMoreAfterPop) {
    AudioPcmRing r;
    std::vector<float> in(AudioPcmRing::kCapacity, 0.5f), out(100);
    EXPECT_EQ((int)AudioPcmRing::kCapacity, r.Push(in.data(), (int)in.size()));
    EXPECT_EQ(0, r.Push(in.data(), 10));
    r.Pop(out.data(), 100);
    EXPECT_EQ(100, r.Push(in.data(), 500));
}

TEST(AudioPcm, ThreadedProducerConsumerKeepsOrder) {
    AudioPcmRing r;
    const int total = 200000;
    std::thread prod([&] {
        int sent = 0;
        float v[64];
        while (sent < total) {
            const int n = std::min(64, total - sent);
            for (int i = 0; i < n; ++i) v[i] = (float)(sent + i + 1);
            const int w = r.Push(v, n);   // a partial push keeps its prefix; resume after it
            sent += w;
            if (w < n) std::this_thread::yield();
        }
    });
    int got = 0, bad = 0;
    float buf[50];
    while (got < total) {
        const int avail = std::min(r.Available(), 50);
        if (avail == 0) { std::this_thread::yield(); continue; }
        r.Pop(buf, avail);   // only pop what is queued so every sample is real
        for (int i = 0; i < avail; ++i) if (buf[i] != (float)(got + i + 1)) ++bad;
        got += avail;
    }
    prod.join();
    EXPECT_EQ(0, bad);
    EXPECT_EQ(0u, r.Underruns());
}

TEST(AudioPcm, ResetClearsRingAndCounter) {
    AudioPcmRing r;
    const float in[8] = {};
    float out[16] = {};
    EXPECT_EQ(8, r.Push(in, 8));
    EXPECT_EQ(16, r.Pop(out, 16));
    EXPECT_EQ(1u, r.Underruns());
    r.Reset();
    EXPECT_EQ(0, r.Available());
    EXPECT_EQ(0u, r.Underruns());
    EXPECT_EQ(8, r.Push(in, 8));
}

} // namespace
#endif
