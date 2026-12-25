#include "compress_safe.h"
#include <raylib.h>
#include "external/sdefl.h" // declarations only: raylib compiles the compressor (rcore.c)
#include <climits>

int gProbeDeflateLevel = 8; // temporary probe (#2516), not for staging

unsigned char* CompressSafe(const unsigned char* data, int size, int* compSize) {
    *compSize = 0;
    if (!data || size <= 0 || CompressBound(size) > INT_MAX) return nullptr;
    sdefl* state = (sdefl*)MemAlloc(sizeof(sdefl)); // about 1 MB: not for the stack
    unsigned char* out = (unsigned char*)MemAlloc((unsigned int)CompressBound(size));
    if (state && out) *compSize = sdeflate(state, out, data, size, gProbeDeflateLevel);
    else { MemFree(out); out = nullptr; }
    MemFree(state);
    return out;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "inflate_safe.h"
#include <cstring>
#include <random>

// #5276: noise is the worst case. Each size round-trips within the bound; the large ones are past raylib's own bound.
TEST(CompressSafe, RoundTripsIncompressibleBytes) {
    for (int size : { 1, 65536, 262145, (1 << 20) + 1, 3 << 20, 8 << 20 }) {
        std::vector<unsigned char> raw((size_t)size);
        std::mt19937 rng(5276u);
        for (unsigned char& b : raw) b = (unsigned char)rng();
        int cs = 0;
        unsigned char* c = CompressSafe(raw.data(), size, &cs);
        ASSERT_NE(c, nullptr) << size;
        EXPECT_LE((long long)cs, CompressBound(size)) << size;
        if (size >= (3 << 20)) { EXPECT_GT(cs, sdefl_bound(size)) << size << ": the input no longer overflows CompressData"; }
        std::vector<unsigned char> back;
        EXPECT_EQ(InflateChecked(c, cs, size, back), size) << size;
        EXPECT_TRUE(back == raw) << size;
        MemFree(c);
    }
}

TEST(CompressSafe, WritesWhatCompressDataWrites) {
    std::vector<unsigned char> raw(100000);
    for (size_t i = 0; i < raw.size(); ++i) raw[i] = (unsigned char)((i * 7) ^ (i >> 5));
    int a = 0, b = 0;
    unsigned char* ca = CompressSafe(raw.data(), (int)raw.size(), &a);
    unsigned char* cb = CompressData(raw.data(), (int)raw.size(), &b);
    ASSERT_TRUE(ca && cb);
    ASSERT_EQ(a, b);
    EXPECT_EQ(std::memcmp(ca, cb, (size_t)a), 0);
    MemFree(ca);
    MemFree(cb);
}

TEST(CompressSafe, RefusesNoData) {
    int cs = 7;
    EXPECT_EQ(CompressSafe(nullptr, 0, &cs), nullptr);
    EXPECT_EQ(cs, 0);
}
#endif
