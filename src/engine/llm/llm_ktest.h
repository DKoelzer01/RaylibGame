#pragma once
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <cstring>
#include <vector>
#include "llm/llm_quant.h"

typedef float (*LlmDotKernelFn)(const uint8_t*, uint64_t, const void*);

inline void LlmKt_CheckKernel(LlmDotKernelFn fn, uint32_t quant) {
    const uint64_t blockSize = quant == 8 ? 32 : 256;
    const uint64_t blockBytes = quant == 8 ? 34 : (quant == 12 ? 144 : 210);
    const uint64_t nblocksArr[] = {1, 2, 3, 5, 8, 17, 64};

    for (int nbIdx = 0; nbIdx < 7; ++nbIdx) {
        const uint64_t nblocks = nblocksArr[nbIdx];
        const uint64_t n = nblocks * blockSize;

        for (int seed = 0; seed <= 15; ++seed) {
            uint64_t lcg = static_cast<uint64_t>(seed) * 6364136223846793005ull + 1442695040888963407ull;

            // Build random weight row
            std::vector<uint8_t> row(static_cast<size_t>(blockBytes * nblocks));
            for (size_t i = 0; i < row.size(); ++i) {
                lcg = lcg * 6364136223846793005ull + 1442695040888963407ull;
                row[i] = static_cast<uint8_t>(lcg >> 56);
            }

            // Overwrite f16 scale fields to keep them finite
            for (uint64_t b = 0; b < nblocks; ++b) {
                uint8_t* w = row.data() + static_cast<size_t>(b * blockBytes);
                if (quant == 8) {
                    // Q8_0: bytes 0-1
                    lcg = lcg * 6364136223846793005ull + 1442695040888963407ull;
                    uint16_t v = static_cast<uint16_t>(0x2000 + (static_cast<uint8_t>(lcg >> 56) % 0x400));
                    w[0] = static_cast<uint8_t>(v & 0xFF);
                    w[1] = static_cast<uint8_t>(v >> 8);
                } else if (quant == 14) {
                    // Q6_K: bytes 208-209
                    lcg = lcg * 6364136223846793005ull + 1442695040888963407ull;
                    uint16_t v = static_cast<uint16_t>(0x2000 + (static_cast<uint8_t>(lcg >> 56) % 0x400));
                    w[208] = static_cast<uint8_t>(v & 0xFF);
                    w[209] = static_cast<uint8_t>(v >> 8);
                } else {
                    // Q4_K: bytes 0-1 (d) and 2-3 (dmin)
                    lcg = lcg * 6364136223846793005ull + 1442695040888963407ull;
                    uint16_t v1 = static_cast<uint16_t>(0x2000 + (static_cast<uint8_t>(lcg >> 56) % 0x400));
                    w[0] = static_cast<uint8_t>(v1 & 0xFF);
                    w[1] = static_cast<uint8_t>(v1 >> 8);
                    lcg = lcg * 6364136223846793005ull + 1442695040888963407ull;
                    uint16_t v2 = static_cast<uint16_t>(0x2000 + (static_cast<uint8_t>(lcg >> 56) % 0x400));
                    w[2] = static_cast<uint8_t>(v2 & 0xFF);
                    w[3] = static_cast<uint8_t>(v2 >> 8);
                }
            }

            // Build activation floats in [-1, 1)
            std::vector<float> act(static_cast<size_t>(n));
            for (uint64_t i = 0; i < n; ++i) {
                lcg = lcg * 6364136223846793005ull + 1442695040888963407ull;
                act[static_cast<size_t>(i)] = static_cast<float>(static_cast<int64_t>(lcg) / 9223372036854775808.0);
            }

            // Apply seed-based modifications
            if (seed % 4 == 1) {
                // Multiply by 1000
                for (uint64_t i = 0; i < n; ++i) act[static_cast<size_t>(i)] *= 1000.0f;
            } else if (seed % 4 == 2) {
                // All zero except one random index set to 1
                for (uint64_t i = 0; i < n; ++i) act[static_cast<size_t>(i)] = 0.0f;
                lcg = lcg * 6364136223846793005ull + 1442695040888963407ull;
                uint64_t idx = static_cast<uint64_t>(lcg) % n;
                act[static_cast<size_t>(idx)] = 1.0f;
            } else if (seed % 4 == 3) {
                // All +1 (max-magnitude edge)
                for (uint64_t i = 0; i < n; ++i) act[static_cast<size_t>(i)] = 1.0f;
            }

            // Quantise and compare
            if (quant == 8) {
                std::vector<LlmQ8Block> blocks(static_cast<size_t>(nblocks));
                Llm_QuantizeQ8_0(act.data(), n, blocks.data());
                float r1 = fn(row.data(), n, blocks.data());
                float r2 = Llm_DotRowQ(quant, row.data(), n, blocks.data());
                uint32_t u1, u2;
                std::memcpy(&u1, &r1, sizeof(u1));
                std::memcpy(&u2, &r2, sizeof(u2));
                SCOPED_TRACE("nblocks=" + std::to_string(nblocks) + " seed=" + std::to_string(seed));
                EXPECT_EQ(u1, u2);
            } else {
                std::vector<LlmQ8KBlock> blocks(static_cast<size_t>(nblocks));
                Llm_QuantizeQ8_K(act.data(), n, blocks.data());
                float r1 = fn(row.data(), n, blocks.data());
                float r2 = Llm_DotRowQ(quant, row.data(), n, blocks.data());
                uint32_t u1, u2;
                std::memcpy(&u1, &r1, sizeof(u1));
                std::memcpy(&u2, &r2, sizeof(u2));
                SCOPED_TRACE("nblocks=" + std::to_string(nblocks) + " seed=" + std::to_string(seed));
                EXPECT_EQ(u1, u2);
            }
        }
    }
}

#endif // RAYLIBGAME_UNIT_TESTS
