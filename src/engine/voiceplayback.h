#ifndef VOICEPLAYBACK_H
#define VOICEPLAYBACK_H

// (#3134 part 2a) Pure voice-playback logic: no Opus, no raylib, no audio device. A small jitter buffer that sorts
// frames by sequence number and pops them in order, plus the voice distance-gain curve (ruling 2026-12-17).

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

#endif
