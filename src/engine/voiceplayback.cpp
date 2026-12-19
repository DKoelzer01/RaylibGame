// (#3134 part 2a) Voice playback: see voiceplayback.h. Pure logic only: no Opus, no raylib, no device.
#include "voiceplayback.h"

#include <cstring>

void VoiceJitterBuffer::Push(unsigned int seq, const float* frame) {
    // Drop a frame we already played (once anything has) or one we still hold: seqs never repeat in the buffer.
    if (m_played && seq <= m_lastPlayed) return;
    for (int i = 0; i < m_count; ++i)
        if (entries_[i].seq == seq) return;
    // Full: make room by dropping the lowest-seq entry first, so the oldest voice is the one lost.
    if (m_count == kMaxDepth) {
        std::memmove(entries_, entries_ + 1, (size_t)(kMaxDepth - 1) * sizeof(Entry));
        --m_count;
    }
    // Insert keeping entries_ sorted by ascending seq, so Pop always takes the lowest-seq entry.
    int i = m_count;
    while (i > 0 && entries_[i - 1].seq > seq) {
        entries_[i] = entries_[i - 1];
        --i;
    }
    entries_[i].seq = seq;
    std::memcpy(entries_[i].samples, frame, (size_t)kFrameSamples * sizeof(float));
    ++m_count;
}

bool VoiceJitterBuffer::Pop(float* out) {
    if (m_count == 0) {
        // Underrun: one silent frame keeps the stream running instead of starving the output.
        std::memset(out, 0, (size_t)kFrameSamples * sizeof(float));
        return false;
    }
    const unsigned int seq = entries_[0].seq; // the seq just popped, before the shift below
    std::memcpy(out, entries_[0].samples, (size_t)kFrameSamples * sizeof(float));
    std::memmove(entries_, entries_ + 1, (size_t)(m_count - 1) * sizeof(Entry));
    --m_count;
    m_played = true;
    m_lastPlayed = seq;
    return true;
}

int VoiceJitterBuffer::Depth() const {
    return m_count;
}

void VoiceJitterBuffer::Reset() {
    m_count = 0;
    m_played = false;
}

float VoiceDistanceGain(float meters) {
    // Ruling 2026-12-17: full gain to 5 m, silent from 50 m, smoothstep in between (0.5 at the midpoint 27.5 m).
    if (meters <= 5.0f) return 1.0f;
    if (meters >= 50.0f) return 0.0f;
    const float t = (meters - 5.0f) / 45.0f;
    return 1.0f - t * t * (3.0f - 2.0f * t);
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3134 part 2a): the jitter buffer sorts, drops and underruns; the gain curve is monotone ----
#include <gtest/gtest.h>

namespace {

// A 20 ms frame of kFrameSamples floats, all the same value.
void MakeFrame(float v, float* out) {
    for (int i = 0; i < VoiceJitterBuffer::kFrameSamples; ++i) out[i] = v;
}

TEST(VoicePlayback, ReordersFrames) {
    VoiceJitterBuffer jb;
    float f[VoiceJitterBuffer::kFrameSamples];
    MakeFrame(2.0f, f);
    jb.Push(2, f);
    MakeFrame(1.0f, f);
    jb.Push(1, f);
    MakeFrame(3.0f, f);
    jb.Push(3, f);
    EXPECT_EQ(3, jb.Depth());

    float out[VoiceJitterBuffer::kFrameSamples];
    EXPECT_TRUE(jb.Pop(out));
    EXPECT_FLOAT_EQ(1.0f, out[0]);
    EXPECT_TRUE(jb.Pop(out));
    EXPECT_FLOAT_EQ(2.0f, out[0]);
    EXPECT_TRUE(jb.Pop(out));
    EXPECT_FLOAT_EQ(3.0f, out[0]);
    EXPECT_EQ(0, jb.Depth());
    EXPECT_FALSE(jb.Pop(out));
}

TEST(VoicePlayback, UnderrunGivesSilence) {
    VoiceJitterBuffer jb;
    float out[VoiceJitterBuffer::kFrameSamples];
    EXPECT_FALSE(jb.Pop(out));
    for (int i = 0; i < VoiceJitterBuffer::kFrameSamples; ++i) EXPECT_FLOAT_EQ(0.0f, out[i]);

    float f[VoiceJitterBuffer::kFrameSamples];
    MakeFrame(7.0f, f);
    jb.Push(1, f);
    EXPECT_TRUE(jb.Pop(out));
    EXPECT_FALSE(jb.Pop(out));
    for (int i = 0; i < VoiceJitterBuffer::kFrameSamples; ++i) EXPECT_FLOAT_EQ(0.0f, out[i]);
}

TEST(VoicePlayback, DropsDuplicatesAndOverflow) {
    VoiceJitterBuffer jb;
    float f[VoiceJitterBuffer::kFrameSamples];
    MakeFrame(1.0f, f);
    jb.Push(1, f);
    jb.Push(1, f); // duplicate seq
    EXPECT_EQ(1, jb.Depth());
    float out[VoiceJitterBuffer::kFrameSamples];
    EXPECT_TRUE(jb.Pop(out));
    EXPECT_FLOAT_EQ(1.0f, out[0]);
    jb.Push(0, f); // late: already played
    EXPECT_EQ(0, jb.Depth());

    // Overflow: seq 0..10 into a fresh buffer keeps the 10 highest (cap kMaxDepth), the lowest-seq dropped.
    VoiceJitterBuffer full;
    for (unsigned int seq = 0; seq <= 10; ++seq) {
        MakeFrame((float)seq, f);
        full.Push(seq, f);
    }
    EXPECT_EQ(10, full.Depth());
    EXPECT_TRUE(full.Pop(out));
    EXPECT_FLOAT_EQ(1.0f, out[0]);
    for (int i = 0; i < 8; ++i) EXPECT_TRUE(full.Pop(out));
    EXPECT_TRUE(full.Pop(out));
    EXPECT_FLOAT_EQ(10.0f, out[0]);
}

TEST(VoicePlayback, DistanceGainCurve) {
    EXPECT_FLOAT_EQ(1.0f, VoiceDistanceGain(0.0f));
    EXPECT_FLOAT_EQ(1.0f, VoiceDistanceGain(5.0f));
    EXPECT_FLOAT_EQ(0.5f, VoiceDistanceGain(27.5f));
    EXPECT_FLOAT_EQ(0.0f, VoiceDistanceGain(50.0f));
    EXPECT_FLOAT_EQ(0.0f, VoiceDistanceGain(1e6f));
    float prev = VoiceDistanceGain(0.0f);
    for (float d = 0.0f; d <= 60.0f; d += 0.5f) {
        const float g = VoiceDistanceGain(d);
        EXPECT_LE(g, prev) << "gain must not rise at " << d << " m";
        prev = g;
    }
}

} // namespace
#endif // RAYLIBGAME_UNIT_TESTS
