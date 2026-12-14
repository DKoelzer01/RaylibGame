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

int AudioPcmRing::Pop(float* out, int n) {
    if (n <= 0) return 0;
    const uint32_t t = tail_.load(std::memory_order_relaxed);
    const uint32_t h = head_.load(std::memory_order_acquire);
    const uint32_t got = std::min(h - t, (uint32_t)n);
    for (uint32_t i = 0; i < got; ++i) out[i] = buf_[(t + i) & kMask];
    if (got < (uint32_t)n) {
        std::memset(out + got, 0, ((uint32_t)n - got) * sizeof(float));
        underruns_.fetch_add(1, std::memory_order_relaxed);
    }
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
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3206): the PCM ring ----
#include "unit_helpers.h"
#include <cmath>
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

TEST(AudioPcm, PushDropsWhatDoesNotFit) {
    AudioPcmRing r;
    std::vector<float> big(AudioPcmRing::kCapacity + 5, 0.25f);
    EXPECT_EQ((int)AudioPcmRing::kCapacity, r.Push(big.data(), (int)big.size()));
    EXPECT_EQ((int)AudioPcmRing::kCapacity, r.Available());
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
