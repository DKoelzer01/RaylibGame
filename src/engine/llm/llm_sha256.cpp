#include "llm/llm_sha256.h"

#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

namespace {

// FIPS 180-4 initial hash values (first 32 bits of the fractional parts of the square roots of the first 8 primes).
const uint32_t kInit[8] = {
    0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au,
    0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u,
};

// FIPS 180-4 round constants K[0..63] (first 32 bits of the fractional parts of the cube roots of the first 64 primes).
const uint32_t kK[64] = {
    0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u, 0x3956c25bu, 0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u,
    0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u, 0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u,
    0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu, 0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
    0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u, 0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u,
    0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u, 0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
    0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u, 0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
    0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u, 0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
    0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u, 0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u,
};

// Rotate right by n bits.
inline uint32_t Rotr(uint32_t x, int n) { return (x >> n) | (x << (32 - n)); }
// Big-endian read of 4 bytes (the schedule and length are always big-endian in SHA-256).
inline uint32_t Be32(const uint8_t* p) {
    return (static_cast<uint32_t>(p[0]) << 24) | (static_cast<uint32_t>(p[1]) << 16) |
           (static_cast<uint32_t>(p[2]) << 8) | static_cast<uint32_t>(p[3]);
}

// One 512-bit (64-byte) block: 64 rounds of the FIPS 180-4 compression function, in place on h.
void CompressBlock(uint32_t* h, const uint8_t* block) {
    uint32_t w[64];
    // Message schedule: first 16 words are the big-endian block, the rest recurse over four earlier words.
    for (int i = 0; i < 16; ++i) w[i] = Be32(block + 4 * i);
    for (int i = 16; i < 64; ++i) {
        const uint32_t s0 = Rotr(w[i - 15], 7) ^ Rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
        const uint32_t s1 = Rotr(w[i - 2], 17) ^ Rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
        w[i] = w[i - 16] + s0 + w[i - 7] + s1;
    }
    uint32_t a = h[0], b = h[1], c = h[2], d = h[3], e = h[4], f = h[5], g = h[6], hh = h[7];
    for (int i = 0; i < 64; ++i) {
        const uint32_t S1 = Rotr(e, 6) ^ Rotr(e, 11) ^ Rotr(e, 25);
        const uint32_t ch = (e & f) ^ (~e & g);
        const uint32_t t1 = hh + S1 + ch + kK[i] + w[i];
        const uint32_t S0 = Rotr(a, 2) ^ Rotr(a, 13) ^ Rotr(a, 22);
        const uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
        const uint32_t t2 = S0 + maj;
        hh = g;
        g = f;
        f = e;
        e = d + t1;
        d = c;
        c = b;
        b = a;
        a = t1 + t2;
    }
    h[0] += a;
    h[1] += b;
    h[2] += c;
    h[3] += d;
    h[4] += e;
    h[5] += f;
    h[6] += g;
    h[7] += hh;
}

}  // namespace

// SHA-256 as 64 lowercase hex characters: pad to a multiple of 64 bytes (0x80, zeros, 64-bit big-endian
// bit length), compress each 512-bit block, print the eight 32-bit state words.
std::string Llm_Sha256Hex(const void* data, size_t n) {
    const uint8_t* bytes = static_cast<const uint8_t*>(data);
    // Padded message: n bytes + 1 (the 0x80 byte) + zero bytes up to 56 mod 64 + 8 length bytes, a multiple of 64 bytes.
    const size_t zeros = (55 - n % 64) % 64;
    const size_t total = n + 1 + zeros + 8;
    std::vector<uint8_t> msg(total, 0);
    if (n > 0) std::memcpy(msg.data(), bytes, n);
    msg[n] = 0x80u;
    // The bit length as a 64-bit big-endian count in the last 8 bytes.
    const uint64_t bits = static_cast<uint64_t>(n) * 8u;
    for (int i = 0; i < 8; ++i) msg[total - 8 + i] = static_cast<uint8_t>(bits >> (56 - 8 * i));

    uint32_t h[8];
    for (int i = 0; i < 8; ++i) h[i] = kInit[i];
    for (size_t off = 0; off < total; off += 64) CompressBlock(h, msg.data() + off);

    // Eight big-endian words -> 64 lowercase hex characters.
    static const char* kHex = "0123456789abcdef";
    std::string out;
    out.reserve(64);
    for (int i = 0; i < 8; ++i) {
        for (int j = 3; j >= 0; --j) {
            const uint8_t byte = static_cast<uint8_t>((h[i] >> (8 * j)) & 0xFFu);
            out.push_back(kHex[byte >> 4]);
            out.push_back(kHex[byte & 0x0Fu]);
        }
    }
    return out;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(LlmSha256, KnownVectors) {
    EXPECT_EQ(Llm_Sha256Hex(nullptr, 0), "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
    const char* abc = "abc";
    EXPECT_EQ(Llm_Sha256Hex(abc, 3), "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    const char* b56 = "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq";
    EXPECT_EQ(Llm_Sha256Hex(b56, 56), "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1");
}

TEST(LlmSha256, MultiBlock) {
    const std::string s = std::string(1000, 'a');
    EXPECT_EQ(Llm_Sha256Hex(s.data(), s.size()), "41edece42d63e8d9bf515a9ba6932e1c20cbc9f5a5d134645adb5db1b9737ea3");
}
#endif  // RAYLIBGAME_UNIT_TESTS
