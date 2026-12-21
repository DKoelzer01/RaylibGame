#ifndef VOICEPLAYBACK_H
#define VOICEPLAYBACK_H

// (#3134 part 2a) Pure voice-playback logic: no Opus, no raylib, no audio device. A small jitter buffer that sorts
// frames by sequence number and pops them in order, plus the voice distance-gain curve (ruling 2026-12-17).
#include "dvec3.h"

// 20 ms mono frames (48 kHz), sorted by sequence number. The buffer holds at most kMaxDepth entries: a frame that
// arrives late (already played) or twice is dropped, and when full the entry with the lowest sequence number is
// dropped first. A Pop on an empty buffer gives one frame of silence (an underrun) instead of failing the stream.
class VoiceJitterBuffer {
public:
    static constexpr int kFrameSamples = 960; // 48 kHz mono, 20 ms
    static constexpr int kTargetDepth = 3;    // target for callers (~60 ms)
    static constexpr int kMaxDepth = 10;      // cap

    // frame = kFrameSamples floats. Dropped when it already played (seq <= the last popped seq, once anything was
    // popped), when seq is already buffered, or, when full, after removing the lowest-seq entry.
    void Push(unsigned int seq, const float* frame);
    // true: the lowest-seq entry copied to out (kFrameSamples floats) and removed; false: underrun, out = 960
    // floats of silence.
    bool Pop(float* out);
    int Depth() const;
    void Reset();

private:
    struct Entry {
        unsigned int seq;
        float samples[kFrameSamples];
    };
    Entry entries_[kMaxDepth];
    int m_count = 0;             // entries in entries_[0..m_count), ascending seq
    unsigned int m_lastPlayed = 0; // last popped seq; valid once m_played
    bool m_played = false;       // whether Pop ever returned true
};

// Distance gain of a voice, meters away (ruling 2026-12-17): 1.0 up to 5 m, 0.0 from 50 m, smoothstep in between
// (0.5 at the midpoint 27.5 m).
float VoiceDistanceGain(float meters);

// (#3134 part 2b) Playback source: Opus packets -> jitter buffer -> positional sink callback. Pure logic: no
// Opus, no device; the game wires the sink to an Audio_PcmSource on the Voice bus.
using VoiceDecodeFn = int (*)(const unsigned char* data, int n, float* pcm); // 960 samples in, or -1
using VoiceSinkFn = void (*)(int playerId, const float* pcm, int n, const DVec3& pos); // n = 960; underrun: zeros
using VoicePosFn = bool (*)(int playerId, DVec3& outPos); // false: player gone, no delivery this tick

constexpr int kVoiceMaxPlayers = 8;         // valid ids 0..7; others ignored
constexpr float kVoiceFrameSeconds = 0.02f; // one 20 ms frame per this much simulated time
constexpr unsigned int kVoiceRestartGap = 100; // a seq further behind the newest than this is a stream restart

class VoicePlaybackSource { // new class
public:
    void SetDecoder(VoiceDecodeFn fn);
    void SetSink(VoiceSinkFn fn);
    // Decode bytes/len, push into that player's jitter buffer. Ignored when playerId out of range, no decoder,
    // or the decoder returns != VoiceJitterBuffer::kFrameSamples.
    void PushPacket(int playerId, unsigned int seq, const unsigned char* bytes, int len);
    // Per active player: acc += dt; while acc >= kVoiceFrameSeconds: acc -= kVoiceFrameSeconds, pop one frame
    // (underrun -> 960 zeros), deliver via sink only when getPos(playerId, pos) and
    // VoiceDistanceGain(distance(listener, pos)) > 0.0f (50 m range, ruling 2026-12-17).
    void Update(float dt, const DVec3& listener, VoicePosFn getPos);
    void ResetPlayer(int playerId); // buffer, acc, active back to empty; out-of-range id ignored
private:
    struct Player {
        VoiceJitterBuffer jb;
        DVec3 pos{};
        float acc = 0.0f;
        bool active = false;
        unsigned int newestSeq = 0; // highest seq accepted; valid once hasSeq
        bool hasSeq = false;
    };
    Player players_[kVoiceMaxPlayers];
    VoiceDecodeFn decode_ = nullptr;
    VoiceSinkFn sink_ = nullptr;
};

// Plain API (#3134): free functions over one file-static VoicePlaybackSource.
void VoicePlayback_SetDecoder(VoiceDecodeFn fn);
void VoicePlayback_SetSink(VoiceSinkFn fn);
void VoicePlayback_PushPacket(int playerId, unsigned int seq, const unsigned char* bytes, int len);
void VoicePlayback_Update(float dt, const DVec3& listener, VoicePosFn getPos);
void VoicePlayback_ResetPlayer(int playerId);

#ifdef RAYLIBGAME_UNIT_TESTS
// Compile-level check (#3134 part 2b); behaviour is tested in voiceplayback.cpp.
#include <gtest/gtest.h>
TEST(VoicePlaybackSourceHeader, DeclaresPlaybackSource) {
    EXPECT_EQ(8, kVoiceMaxPlayers);
    EXPECT_FLOAT_EQ(0.02f, kVoiceFrameSeconds);
    VoicePlaybackSource src;
    EXPECT_NE(nullptr, (const void*)&src);
}
#endif // RAYLIBGAME_UNIT_TESTS

#endif
