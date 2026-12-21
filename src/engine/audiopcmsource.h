#ifndef AUDIOPCMSOURCE_H
#define AUDIOPCMSOURCE_H

#include <atomic>
#include <cstdint>

// Lock-free SPSC ring of mono float PCM (#3206): producer pushes, audio thread pops; no allocation, blocking or
// mutex. A Pop that finds too few samples zero-fills the rest and counts one underrun.
class AudioPcmRing {
public:
    static constexpr int kRate = 44100;            // samples per second; matches audio.cpp's kRate
    static constexpr uint32_t kCapacity = 16384;   // power of two; ~0.37 s at kRate

    // Producer side: writes up to n samples, drops the rest when full, returns how many written. Never blocks.
    int Push(const float* samples, int n);
    // Consumer side (audio thread only): writes n into out (queued first, zero-fill the rest, one underrun
    // counted), always returns n. Never blocks.
    int Pop(float* out, int n);
    int Available() const;                          // producer side: samples queued right now
    uint64_t Underruns() const { return underruns_.load(std::memory_order_relaxed); }
    // Back to empty, counter to zero; only when no thread uses the ring.
    void Reset();

private:
    static constexpr uint32_t kMask = kCapacity - 1;
    float buf_[kCapacity] = {};
    std::atomic<uint32_t> head_{ 0 };   // write index; the producer thread only
    std::atomic<uint32_t> tail_{ 0 };   // read index; the consumer (audio) thread only
    std::atomic<uint64_t> underruns_{ 0 };
};

#endif
