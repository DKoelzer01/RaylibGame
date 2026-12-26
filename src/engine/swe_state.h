#ifndef SWE_STATE_H
#define SWE_STATE_H

// (#6368) The bytes of a captured solver state (swe_state.cpp): varints, small values short, runs of zeros skipped.
// Integers only, the same bytes on every machine.

#include <cstddef>
#include <cstdint>
#include <functional>
#include <utility>
#include <vector>

namespace swe {

struct StateOut;

// A part of a capture still to be encoded: `put` writes it, from copies it owns, at byte `at` of the capture's output.
struct StateLater {
    size_t at;
    std::function<void(StateOut&)> put;
};

struct StateOut {
    std::vector<uint8_t>& out;
    // set: the large arrays are only copied now, and encoded by Packed (on any thread)
    std::vector<StateLater>* later = nullptr;
    template <class F> void defer(F put) {
        if (later) later->push_back({ out.size(), std::move(put) });
        else put(*this);
    }
    void u(uint64_t v) {
        while (v >= 128) { out.push_back((uint8_t)(v | 128)); v >>= 7; }
        out.push_back((uint8_t)v);
    }
    void s(int64_t v) { u((uint64_t)v << 1 ^ (uint64_t)(v >> 63)); }
};

// The bytes a capture without `later` writes: out with the deferred parts encoded where they belong.
inline std::vector<uint8_t> Packed(const std::vector<uint8_t>& out, const std::vector<StateLater>& later) {
    std::vector<uint8_t> all;
    StateOut w{ all };
    size_t from = 0;
    for (const StateLater& l : later) {
        all.insert(all.end(), out.begin() + (std::ptrdiff_t)from, out.begin() + (std::ptrdiff_t)l.at);
        from = l.at;
        l.put(w);
    }
    all.insert(all.end(), out.begin() + (std::ptrdiff_t)from, out.end());
    return all;
}

// Reads what StateOut wrote. Past the end, or after fail(), every read gives 0 and ok stays false.
struct StateIn {
    const uint8_t* p;
    const uint8_t* end;
    bool ok = true;
    void fail() { ok = false; p = end; }
    size_t left() const { return (size_t)(end - p); }
    uint64_t u() {
        uint64_t v = 0;
        for (int shift = 0; shift < 64; shift += 7) {
            if (p == end) break;
            const uint8_t b = *p++;
            v |= (uint64_t)(b & 127) << shift;
            if (b < 128) return v;
        }
        fail();
        return 0;
    }
    int64_t s() { const uint64_t v = u(); return (int64_t)(v >> 1 ^ (0 - (v & 1))); }
    int i() { const int64_t v = s(); if (v < INT32_MIN || v > INT32_MAX) { fail(); return 0; } return (int)v; }
    // a list's length; each entry is at least one byte
    size_t count() { const uint64_t n = u(); if (n > left()) { fail(); return 0; } return (size_t)n; }
};

} // namespace swe

#endif
