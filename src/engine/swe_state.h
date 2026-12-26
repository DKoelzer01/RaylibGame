#ifndef SWE_STATE_H
#define SWE_STATE_H

// (#6368) The bytes of a captured solver state (swe_state.cpp): varints, small values short, runs of zeros skipped.
// Integers only, the same bytes on every machine.

#include <cstddef>
#include <cstdint>
#include <vector>

namespace swe {

struct StateOut {
    std::vector<uint8_t>& out;
    void u(uint64_t v) {
        while (v >= 128) { out.push_back((uint8_t)(v | 128)); v >>= 7; }
        out.push_back((uint8_t)v);
    }
    void s(int64_t v) { u((uint64_t)v << 1 ^ (uint64_t)(v >> 63)); }
};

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
