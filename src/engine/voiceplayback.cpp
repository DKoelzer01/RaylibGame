// (#3134 part 2a) Voice playback: see voiceplayback.h. Pure logic only: no Opus, no raylib, no device.
#include "voiceplayback.h"

#include <cstring>
#include <cmath>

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

// ---- (#3134 part 2b) Playback source ----
void VoicePlaybackSource::SetDecoder(VoiceDecodeFn fn) { decode_ = fn; }
void VoicePlaybackSource::SetSink(VoiceSinkFn fn) { sink_ = fn; }

void VoicePlaybackSource::PushPacket(int playerId, unsigned int seq, const unsigned char* bytes, int len) {
    if (playerId < 0 || playerId >= kVoiceMaxPlayers || !decode_ || !bytes) return;
    Player& p = players_[playerId];
    float pcm[VoiceJitterBuffer::kFrameSamples];
    if (decode_(bytes, len, pcm) != VoiceJitterBuffer::kFrameSamples) return; // undecodable: dropped
    // Stream restart (#3134): a seq more than kVoiceRestartGap behind the newest accepted one means the remote's
    // numbering reset; start that player's jitter buffer over instead of dropping every frame as "late".
    if (p.hasSeq && seq < p.newestSeq && p.newestSeq - seq > kVoiceRestartGap) {
        p.jb.Reset();
        p.newestSeq = seq;
    } else if (!p.hasSeq || seq > p.newestSeq) {
        p.newestSeq = seq;
    }
    p.hasSeq = true;
    p.jb.Push(seq, pcm);
    p.active = true;
}

void VoicePlaybackSource::Update(float dt, const DVec3& listener, VoicePosFn getPos) {
    if (!sink_ || !getPos || dt <= 0.0f) return;
    const int kMaxFramesPerUpdate = 10; // 200 ms of delivery per Update call; excess time is dropped (#3134)
    for (int id = 0; id < kVoiceMaxPlayers; ++id) {
        Player& p = players_[id];
        if (!p.active) continue;
        p.acc += dt;
        if (p.acc > (float)kMaxFramesPerUpdate * kVoiceFrameSeconds) p.acc = (float)kMaxFramesPerUpdate * kVoiceFrameSeconds;
        while (p.acc >= kVoiceFrameSeconds) {
            p.acc -= kVoiceFrameSeconds;
            float frame[VoiceJitterBuffer::kFrameSamples];
            if (!p.jb.Pop(frame)) std::memset(frame, 0, sizeof(frame)); // underrun: silence keeps the stream
            DVec3 pos{};
            if (!getPos(id, pos)) continue; // player gone this tick
            const DVec3 d = pos - listener;
            const float dist = std::sqrt((float)(d.x * d.x + d.y * d.y + d.z * d.z));
            if (VoiceDistanceGain(dist) <= 0.0f) continue; // beyond 50 m: not delivered
            sink_(id, frame, VoiceJitterBuffer::kFrameSamples, pos);
        }
    }
}

void VoicePlaybackSource::ResetPlayer(int playerId) {
    if (playerId < 0 || playerId >= kVoiceMaxPlayers) return;
    players_[playerId] = Player{};
}

// Plain API (#3134): one shared source for the game-side wiring.
static VoicePlaybackSource g_voiceSource;
void VoicePlayback_SetDecoder(VoiceDecodeFn fn) { g_voiceSource.SetDecoder(fn); }
void VoicePlayback_SetSink(VoiceSinkFn fn) { g_voiceSource.SetSink(fn); }
void VoicePlayback_PushPacket(int playerId, unsigned int seq, const unsigned char* bytes, int len) {
    g_voiceSource.PushPacket(playerId, seq, bytes, len);
}
void VoicePlayback_Update(float dt, const DVec3& listener, VoicePosFn getPos) {
    g_voiceSource.Update(dt, listener, getPos);
}
void VoicePlayback_ResetPlayer(int playerId) { g_voiceSource.ResetPlayer(playerId); }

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

int FakeDecode(const unsigned char*, int, float* pcm) {
    for (int i = 0; i < VoiceJitterBuffer::kFrameSamples; ++i) pcm[i] = 1.0f;
    return VoiceJitterBuffer::kFrameSamples;
}
struct SinkRec { int playerId = -1; float first = -1.0f; int count = 0; };
SinkRec g_sink;
void FakeSink(int playerId, const float* pcm, int, const DVec3&) {
    g_sink.playerId = playerId; g_sink.first = pcm[0]; ++g_sink.count;
}
DVec3 g_remote{ 0.0, 0.0, 0.0 };
bool FakePos(int, DVec3& out) { out = g_remote; return true; }

TEST(VoicePlaybackSource, DecodesAndDeliversInOrder) {
    g_sink = SinkRec{};
    VoicePlaybackSource src;
    src.SetDecoder(FakeDecode);
    src.SetSink(FakeSink);
    const unsigned char bytes[64] = { 0 };
    src.PushPacket(0, 2, bytes, 10); // seq 2 first: seq 1 must be delivered first
    src.PushPacket(0, 1, bytes, 10);
    src.Update(kVoiceFrameSeconds, DVec3{}, FakePos);
    EXPECT_EQ(1, g_sink.count);
    EXPECT_EQ(0, g_sink.playerId);
    EXPECT_FLOAT_EQ(1.0f, g_sink.first);
    src.Update(kVoiceFrameSeconds, DVec3{}, FakePos);
    EXPECT_EQ(2, g_sink.count);
    src.Update(kVoiceFrameSeconds, DVec3{}, FakePos); // underrun: one silent frame
    EXPECT_EQ(3, g_sink.count);
    EXPECT_FLOAT_EQ(0.0f, g_sink.first);
}

TEST(VoicePlaybackSource, DropsRemoteBeyondFiftyMeters) {
    g_sink = SinkRec{};
    VoicePlaybackSource src;
    src.SetDecoder(FakeDecode);
    src.SetSink(FakeSink);
    g_remote = DVec3{ 60.0, 0.0, 0.0 }; // 60 m: VoiceDistanceGain is 0
    const unsigned char bytes[64] = { 0 };
    src.PushPacket(1, 1, bytes, 10);
    src.Update(kVoiceFrameSeconds, DVec3{}, FakePos);
    EXPECT_EQ(0, g_sink.count); // frame consumed by the tick, not delivered
    g_remote = DVec3{ 10.0, 0.0, 0.0 }; // inside 50 m now
    src.Update(kVoiceFrameSeconds, DVec3{}, FakePos);
    EXPECT_EQ(1, g_sink.count); // next tick is an underrun: silence is delivered
    EXPECT_FLOAT_EQ(0.0f, g_sink.first);
    EXPECT_EQ(1, g_sink.playerId);
    g_remote = DVec3{ 0.0, 0.0, 0.0 };
}

TEST(VoicePlaybackSource, PacesTwentyMillisecondFrames) {
    g_sink = SinkRec{};
    VoicePlaybackSource src;
    src.SetDecoder(FakeDecode);
    src.SetSink(FakeSink);
    const unsigned char bytes[64] = { 0 };
    src.PushPacket(0, 1, bytes, 10);
    src.PushPacket(0, 2, bytes, 10);
    src.PushPacket(0, 3, bytes, 10);
    src.Update(0.01f, DVec3{}, FakePos); // under 20 ms: nothing yet
    EXPECT_EQ(0, g_sink.count);
    src.Update(0.03f, DVec3{}, FakePos); // acc = 0.04 s: two ticks
    EXPECT_EQ(2, g_sink.count);
    src.Update(0.02f, DVec3{}, FakePos);
    EXPECT_EQ(3, g_sink.count);
}

TEST(VoicePlaybackSource, CapsFramesPerUpdate) {
    g_sink = SinkRec{};
    VoicePlaybackSource src;
    src.SetDecoder(FakeDecode);
    src.SetSink(FakeSink);
    const unsigned char bytes[64] = { 0 };
    for (unsigned int seq = 1; seq <= 12; ++seq) src.PushPacket(0, seq, bytes, 10);
    src.Update(60.0f, DVec3{}, FakePos);
    EXPECT_EQ(10, g_sink.count);
    src.Update(60.0f, DVec3{}, FakePos);
    EXPECT_EQ(20, g_sink.count);
}

TEST(VoicePlaybackSource, RestartedStreamIsAccepted) {
    g_sink = SinkRec{};
    VoicePlaybackSource src;
    src.SetDecoder(FakeDecode);
    src.SetSink(FakeSink);
    const unsigned char bytes[64] = { 0 };
    src.PushPacket(0, 1000, bytes, 10);
    src.Update(kVoiceFrameSeconds, DVec3{}, FakePos); // pops 1000: later seqs <= 1000 look "already played"
    EXPECT_EQ(1, g_sink.count);
    EXPECT_FLOAT_EQ(1.0f, g_sink.first);
    src.PushPacket(0, 950, bytes, 10); // 50 behind: inside the window, still dropped as late
    src.Update(kVoiceFrameSeconds, DVec3{}, FakePos);
    EXPECT_FLOAT_EQ(0.0f, g_sink.first); // underrun
    src.PushPacket(0, 5, bytes, 10); // 995 behind: the remote restarted its numbering
    src.Update(kVoiceFrameSeconds, DVec3{}, FakePos);
    EXPECT_EQ(3, g_sink.count);
    EXPECT_FLOAT_EQ(1.0f, g_sink.first); // delivered, not dropped
}

TEST(VoicePlaybackSourceHeader, DeclaresPlaybackSource) {
    EXPECT_EQ(8, kVoiceMaxPlayers);
    EXPECT_FLOAT_EQ(0.02f, kVoiceFrameSeconds);
    VoicePlaybackSource src;
    EXPECT_NE(nullptr, (const void*)&src);
}

// The shared source outlives each test: empty it so results do not depend on test order.
void ResetShared() {
    for (int id = 0; id < kVoiceMaxPlayers; ++id) VoicePlayback_ResetPlayer(id);
    VoicePlayback_SetDecoder(nullptr);
    VoicePlayback_SetSink(nullptr);
}

TEST(VoicePlaybackSource, FreeApiUsesSharedSource) {
    ResetShared();
    g_sink = SinkRec{};
    VoicePlayback_SetDecoder(FakeDecode);
    VoicePlayback_SetSink(FakeSink);
    const unsigned char bytes[64] = { 0 };
    VoicePlayback_PushPacket(2, 1, bytes, 10);
    VoicePlayback_Update(kVoiceFrameSeconds, DVec3{}, FakePos);
    EXPECT_EQ(1, g_sink.count);
    EXPECT_EQ(2, g_sink.playerId);
    ResetShared();
}

} // namespace
#endif // RAYLIBGAME_UNIT_TESTS

