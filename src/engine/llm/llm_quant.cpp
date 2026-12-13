#include "llm/llm_quant.h"

#include "llm/llm_kernels.h"

#include <cmath>
#include <cstddef>
#include <cstring>

// Little-endian reads, byte by byte (never a struct cast): a row is file bytes, so the layout is the format.
namespace {

// Two bytes little-endian -> u16.
uint16_t Rd16(const uint8_t* p) { return static_cast<uint16_t>(p[0] | (static_cast<uint16_t>(p[1]) << 8)); }
// Four bytes little-endian -> u32.
uint32_t Rd32(const uint8_t* p) {
    return static_cast<uint32_t>(p[0]) | (static_cast<uint32_t>(p[1]) << 8) |
           (static_cast<uint32_t>(p[2]) << 16) | (static_cast<uint32_t>(p[3]) << 24);
}
// One IEEE f32 from four little-endian bytes: the bits go into a uint32, then memcpy into the float.
float RdF32(const uint8_t* p) {
    const uint32_t bits = Rd32(p);
    float f = 0.0f;
    std::memcpy(&f, &bits, sizeof(f));
    return f;
}
// One IEEE f16 from two little-endian bytes.
float RdF16(const uint8_t* p) { return Llm_F16ToF32(Rd16(p)); }

// Elements per quant block; 0 for an unknown type.
uint64_t QuantBlockElems(uint32_t quant) {
    switch (quant) {
        case 0: case 1: return 1;    // f32, f16
        case 8: return 32;           // Q8_0
        case 12: case 14: return 256;   // Q4_K, Q6_K
        default: return 0;
    }
}

// Q4_K super-block scale/min pair for sub-block `j` (0..7) of the 12 stored 6-bit fields.
void GetScaleMin(const uint8_t* sc, int j, uint8_t* s, uint8_t* m) {
    if (j < 4) {
        *s = static_cast<uint8_t>(sc[j] & 63);
        *m = static_cast<uint8_t>(sc[j + 4] & 63);
    } else {
        *s = static_cast<uint8_t>((sc[j + 4] & 0xF) | ((static_cast<uint8_t>(sc[j - 4] >> 6)) << 4));
        *m = static_cast<uint8_t>((sc[j + 4] >> 4) | ((static_cast<uint8_t>(sc[j] >> 6)) << 4));
    }
}

// Q8_0: 34 bytes per 32 elements (f16 d at 0-1, then 32 int8 q). out = d * (float)q.
void DequantQ8_0(const uint8_t* row, uint64_t n, float* out) {
    for (uint64_t b = 0; b < n / 32; ++b) {
        const uint8_t* block = row + b * 34;
        const float d = RdF16(block);
        const uint8_t* q = block + 2;
        for (int l = 0; l < 32; ++l) out[b * 32 + l] = d * static_cast<float>(static_cast<int8_t>(q[l]));
    }
}

// Q4_K: 144 bytes per 256 elements (d f16 at 0-1, dmin f16 at 2-3, sc[12] at 4-15, qs[128] at 16-143).
void DequantQ4_K(const uint8_t* row, uint64_t n, float* out) {
    for (uint64_t b = 0; b < n / 256; ++b) {
        const uint8_t* block = row + b * 144;
        const float d = RdF16(block);
        const float dmin = RdF16(block + 2);
        const uint8_t* sc = block + 4;
        const uint8_t* qs = block + 16;
        float* blockOut = out + b * 256;
        int is = 0;
        for (int j = 0; j < 256; j += 64) {
            uint8_t s1 = 0, m1 = 0, s2 = 0, m2 = 0;
            GetScaleMin(sc, is, &s1, &m1);
            GetScaleMin(sc, is + 1, &s2, &m2);
            const float d1 = d * static_cast<float>(s1);
            const float mm1 = dmin * static_cast<float>(m1);
            const float d2 = d * static_cast<float>(s2);
            const float mm2 = dmin * static_cast<float>(m2);
            for (int l = 0; l < 32; ++l) blockOut[j + l] = d1 * static_cast<float>(qs[l] & 0xF) - mm1;
            for (int l = 0; l < 32; ++l) blockOut[j + 32 + l] = d2 * static_cast<float>(qs[l] >> 4) - mm2;
            qs += 32;
            is += 2;
        }
    }
}

// Q6_K: 210 bytes per 256 elements (ql[128] at 0-127, qh[64] at 128-191, sc[16] int8 at 192-207, d f16 at 208-209).
void DequantQ6_K(const uint8_t* row, uint64_t n, float* out) {
    for (uint64_t b = 0; b < n / 256; ++b) {
        const uint8_t* block = row + b * 210;
        const float d = RdF16(block + 208);
        const uint8_t* ql = block;
        const uint8_t* qh = block + 128;
        const int8_t* sc = reinterpret_cast<const int8_t*>(block + 192);
        float* blockOut = out + b * 256;
        for (int half = 0; half < 2; ++half) {
            const uint8_t* qlh = ql + 64 * half;
            const uint8_t* qhh = qh + 32 * half;
            const int8_t* sch = sc + 8 * half;
            float* outh = blockOut + 128 * half;
            for (int l = 0; l < 32; ++l) {
                const int is = l / 16;
                const int q1 = static_cast<int>((qlh[l] & 0xF) | (((qhh[l] >> 0) & 3) << 4)) - 32;
                const int q2 = static_cast<int>((qlh[l + 32] & 0xF) | (((qhh[l] >> 2) & 3) << 4)) - 32;
                const int q3 = static_cast<int>((qlh[l] >> 4) | (((qhh[l] >> 4) & 3) << 4)) - 32;
                const int q4 = static_cast<int>((qlh[l + 32] >> 4) | (((qhh[l] >> 6) & 3) << 4)) - 32;
                outh[l] = d * static_cast<float>(sch[is]) * static_cast<float>(q1);
                outh[l + 32] = d * static_cast<float>(sch[is + 2]) * static_cast<float>(q2);
                outh[l + 64] = d * static_cast<float>(sch[is + 4]) * static_cast<float>(q3);
                outh[l + 96] = d * static_cast<float>(sch[is + 6]) * static_cast<float>(q4);
            }
        }
    }
}

// Q8_0: 32 int8 weights per block against the 32 activations. The integer part is exact; the f16 scale joins it
// once per block: sumf += (f16(wd) * act.d) * (float)isum.
void DotQ8_0Block(const uint8_t* block, const int8_t* aq, float actD, float* sumf) {
    const float wd = RdF16(block);
    const uint8_t* q = block + 2;
    int32_t isum = 0;
    for (int l = 0; l < 32; ++l) isum += static_cast<int32_t>(static_cast<int8_t>(q[l])) * static_cast<int32_t>(aq[l]);
    *sumf += (wd * actD) * static_cast<float>(isum);
}

// Q6_K: 256 6-bit weights per block, unpacked exactly as DequantQ6_K (value minus 32), against the 256 activations.
// The 16-element group scales are int8: sumf += (f16(wd) * act.d) * (float)isum.
void DotQ6_KBlock(const uint8_t* block, const int8_t* aq, float actD, float* sumf) {
    const float wd = RdF16(block + 208);
    const uint8_t* ql = block;
    const uint8_t* qh = block + 128;
    const int8_t* sc = reinterpret_cast<const int8_t*>(block + 192);
    int32_t isum = 0;
    for (int half = 0; half < 2; ++half) {
        const uint8_t* qlh = ql + 64 * half;
        const uint8_t* qhh = qh + 32 * half;
        const int8_t* sch = sc + 8 * half;
        const int8_t* aqh = aq + 128 * half;
        for (int l = 0; l < 32; ++l) {
            const int is = l / 16;
            const int q1 = static_cast<int>((qlh[l] & 0xF) | (((qhh[l] >> 0) & 3) << 4)) - 32;
            const int q2 = static_cast<int>((qlh[l + 32] & 0xF) | (((qhh[l] >> 2) & 3) << 4)) - 32;
            const int q3 = static_cast<int>((qlh[l] >> 4) | (((qhh[l] >> 4) & 3) << 4)) - 32;
            const int q4 = static_cast<int>((qlh[l + 32] >> 4) | (((qhh[l] >> 6) & 3) << 4)) - 32;
            isum += static_cast<int32_t>(sch[is]) * (static_cast<int32_t>(q1) * static_cast<int32_t>(aqh[l]));
            isum += static_cast<int32_t>(sch[is + 2]) * (static_cast<int32_t>(q2) * static_cast<int32_t>(aqh[l + 32]));
            isum += static_cast<int32_t>(sch[is + 4]) * (static_cast<int32_t>(q3) * static_cast<int32_t>(aqh[l + 64]));
            isum += static_cast<int32_t>(sch[is + 6]) * (static_cast<int32_t>(q4) * static_cast<int32_t>(aqh[l + 96]));
        }
    }
    *sumf += (wd * actD) * static_cast<float>(isum);
}

// Q4_K: 256 nibble weights per block against the 256 activations. The scales and mins give the integer part, the
// block sums (bsums) the min part: sumf = sumf + (d * (float)sumi - dmin * (float)summs), with d = act.d * f16(wd)
// and dmin = act.d * f16(wdmin).
void DotQ4_KBlock(const uint8_t* block, const int8_t* aq, const int16_t* bsums, float actD, float* sumf) {
    const float wd = RdF16(block);
    const float wdmin = RdF16(block + 2);
    const uint8_t* sc = block + 4;
    const uint8_t* qs = block + 16;
    int32_t sumi = 0, summs = 0;
    int is = 0;
    for (int sb = 0; sb < 8; ++sb) {
        uint8_t s = 0, m = 0;
        GetScaleMin(sc, is, &s, &m);
        const uint8_t* qsb = qs + 32 * (sb / 2);
        const int8_t* aqsb = aq + 32 * sb;
        int32_t dot = 0;
        for (int l = 0; l < 32; ++l) {
            const int nib = (sb % 2 == 0) ? static_cast<int>(qsb[l] & 0xF) : static_cast<int>(qsb[l] >> 4);
            dot += static_cast<int32_t>(nib) * static_cast<int32_t>(aqsb[l]);
        }
        sumi += static_cast<int32_t>(s) * dot;
        summs += static_cast<int32_t>(m) * (static_cast<int32_t>(bsums[2 * sb]) + static_cast<int32_t>(bsums[2 * sb + 1]));
        ++is;
    }
    const float d = actD * wd;
    const float dmin = actD * wdmin;
    *sumf = *sumf + (d * static_cast<float>(sumi) - dmin * static_cast<float>(summs));
}

}   // namespace

// Exact IEEE binary16 -> float: sign, 5-bit exponent, 10-bit mantissa. Zero and subnormals (exponent 0) are
// m * 2^-24; normals bias by 15; exponent 31 is inf (m == 0) or nan (m != 0).
float Llm_F16ToF32(uint16_t h) {
    const uint32_t sign = static_cast<uint32_t>(h & 0x8000u) << 16;
    const uint32_t exp = (h >> 10) & 0x1Fu;
    const uint32_t man = h & 0x3FFu;
    uint32_t bits = sign;
    if (exp == 0) {
        if (man == 0) {
            bits |= sign;   // zero: the sign bit alone
        } else {
            // Subnormal: value = man * 2^-24. Normalise the leading 1 into the exponent field.
            uint32_t m = man;
            uint32_t e = 127 - 24 + 10;   // 2^-24 relative to 1.0, before the 10-bit shift of the mantissa
            while ((m & 0x400u) == 0) { m <<= 1; --e; }
            m &= 0x3FFu;
            bits |= (e << 23) | (m << 13);
        }
    } else if (exp == 31) {
        bits |= 0x7F800000u | (man << 13);   // inf (man 0) or nan (man != 0)
    } else {
        bits |= ((exp + 127 - 15) << 23) | (man << 13);
    }
    float f = 0.0f;
    std::memcpy(&f, &bits, sizeof(f));
    return f;
}

bool Llm_DequantRow(uint32_t quant, const uint8_t* row, uint64_t n, float* out) {
    const uint64_t block = QuantBlockElems(quant);
    if (block == 0 || n % block != 0) return false;
    switch (quant) {
        case 0:
            for (uint64_t i = 0; i < n; ++i) out[i] = RdF32(row + i * 4);
            break;
        case 1:
            for (uint64_t i = 0; i < n; ++i) out[i] = RdF16(row + i * 2);
            break;
        case 8: DequantQ8_0(row, n, out); break;
        case 12: DequantQ4_K(row, n, out); break;
        case 14: DequantQ6_K(row, n, out); break;
    }
    return true;
}

// Q8_0 quantise, ggml's reference: d = amax/127, q = round(x/d). A zero block quantises to all zero.
void Llm_QuantizeQ8_0(const float* x, uint64_t n, LlmQ8Block* out) {
    for (uint64_t b = 0; b < n / 32; ++b) {
        const float* xb = x + b * 32;
        float amax = 0.0f;
        for (int l = 0; l < 32; ++l) {
            const float a = std::fabs(xb[l]);
            if (a > amax) amax = a;
        }
        const float d = amax / 127.0f;
        const float id = d != 0.0f ? 1.0f / d : 0.0f;
        out[b].d = d;
        for (int l = 0; l < 32; ++l) out[b].q[l] = static_cast<int8_t>(std::roundf(xb[l] * id));
    }
}

// Q8_K quantise, ggml's reference: iscale = -127/mx with mx the signed value of largest magnitude (first on ties),
// q = min(127, lrint(iscale*x)), bsums the 16-element sums, d = 1/iscale. A zero block quantises to all zero.
void Llm_QuantizeQ8_K(const float* x, uint64_t n, LlmQ8KBlock* out) {
    for (uint64_t b = 0; b < n / 256; ++b) {
        const float* xb = x + b * 256;
        float amax = 0.0f, mx = 0.0f;
        for (int l = 0; l < 256; ++l) {
            const float a = std::fabs(xb[l]);
            if (a > amax) { amax = a; mx = xb[l]; }
        }
        if (amax == 0.0f) {
            out[b].d = 0.0f;
            for (int l = 0; l < 256; ++l) out[b].q[l] = 0;
            for (int g = 0; g < 16; ++g) out[b].bsums[g] = 0;
            continue;
        }
        const float iscale = -127.0f / mx;
        for (int l = 0; l < 256; ++l) {
            const int q = static_cast<int>(std::lrintf(iscale * xb[l]));
            out[b].q[l] = static_cast<int8_t>(q < 127 ? q : 127);
        }
        for (int g = 0; g < 16; ++g) {
            int sum = 0;
            for (int l = 0; l < 16; ++l) sum += static_cast<int>(out[b].q[16 * g + l]);
            out[b].bsums[g] = static_cast<int16_t>(sum);
        }
        out[b].d = 1.0f / iscale;
    }
}

// The scalar exact twin: the quant weight row against the quant activations, block by block in a float accumulator.
float Llm_DotRowQ(uint32_t quant, const uint8_t* wrow, uint64_t n, const void* act) {
    float sumf = 0.0f;
    switch (quant) {
        case 8: {
            const LlmQ8Block* a = static_cast<const LlmQ8Block*>(act);
            for (uint64_t b = 0; b < n / 32; ++b) DotQ8_0Block(wrow + b * 34, a[b].q, a[b].d, &sumf);
            break;
        }
        case 14: {
            const LlmQ8KBlock* a = static_cast<const LlmQ8KBlock*>(act);
            for (uint64_t b = 0; b < n / 256; ++b) DotQ6_KBlock(wrow + b * 210, a[b].q, a[b].d, &sumf);
            break;
        }
        case 12: {
            const LlmQ8KBlock* a = static_cast<const LlmQ8KBlock*>(act);
            for (uint64_t b = 0; b < n / 256; ++b) DotQ4_KBlock(wrow + b * 144, a[b].q, a[b].bsums, a[b].d, &sumf);
            break;
        }
        default: return 0.0f;
    }
    return sumf;
}

// The same exact dot for a batch of ntok tokens: per output one float accumulator from 0.0f, the blocks ascending and
// three roundings per block (DotQ8_0Block), so y[t*yStride] is bit-identical to Llm_DotRowQ(8, wrow, n, token t).
void Llm_DotRowsQ8_0_Scalar(const uint8_t* wrow, uint64_t n, uint64_t ntok, const void* acts, float* y,
                            uint64_t yStride) {
    const LlmQ8Block* a = static_cast<const LlmQ8Block*>(acts);
    const uint64_t nblocks = n / 32;
    for (uint64_t t = 0; t < ntok; ++t) y[t * yStride] = 0.0f;
    for (uint64_t b = 0; b < nblocks; ++b) {
        const uint8_t* blk = wrow + 34 * b;
        for (uint64_t t = 0; t < ntok; ++t) {
            const LlmQ8Block& at = a[t * nblocks + b];
            DotQ8_0Block(blk, at.q, at.d, &y[t * yStride]);
        }
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

#include <vector>

TEST(LlmQuant, F16Known) {
    EXPECT_FLOAT_EQ(Llm_F16ToF32(0x3C00), 1.0f);
    EXPECT_FLOAT_EQ(Llm_F16ToF32(0xC000), -2.0f);
    EXPECT_FLOAT_EQ(Llm_F16ToF32(0x0001), 5.9604645e-8f);   // smallest subnormal: 2^-24
    EXPECT_TRUE(std::isinf(Llm_F16ToF32(0x7C00)));
    EXPECT_GT(Llm_F16ToF32(0x7C00), 0.0f);   // +inf, not -inf
}

TEST(LlmQuant, Q8_0Block) {
    uint8_t row[34] = {0};
    row[0] = 0x00; row[1] = 0x3C;   // d = 1.0f
    for (int i = 0; i < 32; ++i) row[2 + i] = static_cast<uint8_t>(static_cast<int8_t>(i - 16));
    float out[32] = {0};
    ASSERT_TRUE(Llm_DequantRow(8, row, 32, out));
    for (int i = 0; i < 32; ++i) EXPECT_FLOAT_EQ(out[i], static_cast<float>(i - 16));
}

TEST(LlmQuant, Q6_KBlockAllMinus32) {
    uint8_t row[210] = {0};
    row[208] = 0x00; row[209] = 0x3C;   // d = 1.0f
    for (int i = 0; i < 16; ++i) row[192 + i] = 1;   // every scale = 1
    float out[256] = {0};
    ASSERT_TRUE(Llm_DequantRow(14, row, 256, out));
    for (int i = 0; i < 256; ++i) EXPECT_FLOAT_EQ(out[i], -32.0f);
}

TEST(LlmQuant, Q4_KBlock) {
    uint8_t row[144] = {0};
    row[0] = 0x00; row[1] = 0x3C;   // d = 1.0f
    row[2] = 0x00; row[3] = 0x00;   // dmin = 0
    for (int i = 0; i < 4; ++i) row[4 + i] = 2;   // sc[0..3] = 2
    for (int i = 4; i < 12; ++i) row[4 + i] = 0;   // sc[4..11] = 0
    for (int i = 0; i < 128; ++i) row[16 + i] = 0x53;
    float out[256] = {0};
    ASSERT_TRUE(Llm_DequantRow(12, row, 256, out));
    for (int i = 0; i < 32; ++i) EXPECT_FLOAT_EQ(out[i], 6.0f);
    for (int i = 32; i < 64; ++i) EXPECT_FLOAT_EQ(out[i], 10.0f);
    for (int i = 64; i < 96; ++i) EXPECT_FLOAT_EQ(out[i], 6.0f);
    for (int i = 96; i < 128; ++i) EXPECT_FLOAT_EQ(out[i], 10.0f);
    for (int i = 128; i < 256; ++i) EXPECT_FLOAT_EQ(out[i], 0.0f);
}

TEST(LlmQuant, BadRowRejected) {
    uint8_t row[256] = {0};
    float out[256] = {0};
    EXPECT_FALSE(Llm_DequantRow(8, row, 31, out));   // not a multiple of 32
    EXPECT_FALSE(Llm_DequantRow(12, row, 255, out));   // not a multiple of 256
    EXPECT_FALSE(Llm_DequantRow(14, row, 255, out));   // not a multiple of 256
    EXPECT_FALSE(Llm_DequantRow(99, row, 256, out));   // unknown quant
}

namespace {

// Fixed integer LCG (Knuth's constants): the test's only random source, so the vectors are the same on every host.
uint64_t TestLcg(uint64_t* state) { *state = *state * 6364136223846793005ull + 1442695040888963407ull; return *state; }
// One random byte: the top 8 bits of the state.
uint8_t TestLcgByte(uint64_t* state) { return static_cast<uint8_t>(TestLcg(state) >> 56); }
// Write a u16 little-endian, byte by byte (the row layout is the format).
void Wr16(uint8_t* p, uint16_t v) { p[0] = static_cast<uint8_t>(v & 0xFF); p[1] = static_cast<uint8_t>(v >> 8); }

// A weight row of `nblocks` blocks of quant `quant`: random bytes, but every block's f16 scale fields forced into
// 0x2000 + (byte % 0x400) (Q8_0: bytes 0-1; Q6_K: 208-209; Q4_K: d at 0-1 and dmin at 2-3), so the scales stay
// finite and the dot is well conditioned.
std::vector<uint8_t> MakeWeightRow(uint32_t quant, uint64_t nblocks, uint64_t* lcg) {
    const uint64_t blockBytes = quant == 8 ? 34 : (quant == 12 ? 144 : 210);
    std::vector<uint8_t> row(static_cast<size_t>(blockBytes * nblocks));
    for (size_t i = 0; i < row.size(); ++i) row[i] = TestLcgByte(lcg);
    for (uint64_t b = 0; b < nblocks; ++b) {
        uint8_t* w = row.data() + static_cast<size_t>(b * blockBytes);
        if (quant == 8) {
            Wr16(w, static_cast<uint16_t>(0x2000 + (TestLcgByte(lcg) % 0x400)));
        } else if (quant == 14) {
            Wr16(w + 208, static_cast<uint16_t>(0x2000 + (TestLcgByte(lcg) % 0x400)));
        } else {
            Wr16(w, static_cast<uint16_t>(0x2000 + (TestLcgByte(lcg) % 0x400)));
            Wr16(w + 2, static_cast<uint16_t>(0x2000 + (TestLcgByte(lcg) % 0x400)));
        }
    }
    return row;
}

// The activation vector: `n` values from the LCG in [-1, 1).
std::vector<float> MakeAct(uint64_t n, uint64_t* lcg) {
    std::vector<float> x(static_cast<size_t>(n));
    for (uint64_t i = 0; i < n; ++i) {
        const uint64_t r = TestLcg(lcg);
        x[static_cast<size_t>(i)] = static_cast<float>(static_cast<int64_t>(r) / 9223372036854775808.0);
    }
    return x;
}

// The dequantised weights of one block (Llm_DequantRow on the whole row, then the block's slice).
std::vector<float> DequantBlock(const std::vector<uint8_t>& row, uint32_t quant, uint64_t b) {
    const uint64_t nb = quant == 8 ? 32 : 256;
    const uint64_t blockBytes = quant == 8 ? 34 : (quant == 12 ? 144 : 210);
    std::vector<float> all(static_cast<size_t>(row.size() / static_cast<size_t>(blockBytes) * nb));
    EXPECT_TRUE(Llm_DequantRow(quant, row.data(), static_cast<uint64_t>(all.size()), all.data()));
    return std::vector<float>(all.begin() + static_cast<ptrdiff_t>(b * nb), all.begin() + static_cast<ptrdiff_t>((b + 1) * nb));
}

}   // namespace

TEST(LlmQuant, Q8_0DotTwin) {
    uint64_t lcg = 12345;
    const uint64_t n = 256;
    const std::vector<uint8_t> row = MakeWeightRow(8, n / 32, &lcg);
    const std::vector<float> x = MakeAct(n, &lcg);
    LlmQ8Block blk[8];
    Llm_QuantizeQ8_0(x.data(), n, blk);
    double ref = 0.0, absSum = 0.0;
    for (uint64_t b = 0; b < n / 32; ++b) {
        const std::vector<float> wb = DequantBlock(row, 8, b);
        for (uint64_t i = 0; i < 32; ++i) {
            const double a = static_cast<double>(blk[b].d * static_cast<float>(blk[b].q[i]));
            ref += static_cast<double>(wb[static_cast<size_t>(i)]) * a;
            absSum += std::fabs(static_cast<double>(wb[static_cast<size_t>(i)]) * a);
        }
    }
    const float twin = Llm_DotRowQ(8, row.data(), n, blk);
    EXPECT_LE(std::fabs(static_cast<double>(twin) - ref), 1e-4 * absSum + 1e-6);
}

TEST(LlmQuant, Q6_KDotTwin) {
    uint64_t lcg = 12345;
    const uint64_t n = 512;
    const std::vector<uint8_t> row = MakeWeightRow(14, n / 256, &lcg);
    const std::vector<float> x = MakeAct(n, &lcg);
    LlmQ8KBlock blk[2];
    Llm_QuantizeQ8_K(x.data(), n, blk);
    double ref = 0.0, absSum = 0.0;
    for (uint64_t b = 0; b < n / 256; ++b) {
        const std::vector<float> wb = DequantBlock(row, 14, b);
        for (uint64_t i = 0; i < 256; ++i) {
            const double a = static_cast<double>(blk[b].d * static_cast<float>(blk[b].q[i]));
            ref += static_cast<double>(wb[static_cast<size_t>(i)]) * a;
            absSum += std::fabs(static_cast<double>(wb[static_cast<size_t>(i)]) * a);
        }
    }
    const float twin = Llm_DotRowQ(14, row.data(), n, blk);
    EXPECT_LE(std::fabs(static_cast<double>(twin) - ref), 1e-4 * absSum + 1e-6);
}

TEST(LlmQuant, Q4_KDotTwin) {
    uint64_t lcg = 12345;
    const uint64_t n = 512;
    const std::vector<uint8_t> row = MakeWeightRow(12, n / 256, &lcg);
    const std::vector<float> x = MakeAct(n, &lcg);
    LlmQ8KBlock blk[2];
    Llm_QuantizeQ8_K(x.data(), n, blk);
    double ref = 0.0, absSum = 0.0;
    for (uint64_t b = 0; b < n / 256; ++b) {
        const std::vector<float> wb = DequantBlock(row, 12, b);
        for (uint64_t i = 0; i < 256; ++i) {
            const double a = static_cast<double>(blk[b].d * static_cast<float>(blk[b].q[i]));
            ref += static_cast<double>(wb[static_cast<size_t>(i)]) * a;
            absSum += std::fabs(static_cast<double>(wb[static_cast<size_t>(i)]) * a);
        }
    }
    const float twin = Llm_DotRowQ(12, row.data(), n, blk);
    EXPECT_LE(std::fabs(static_cast<double>(twin) - ref), 1e-4 * absSum + 1e-6);
}

TEST(LlmQuant, ZeroActivationsDotZero) {
    uint64_t lcg = 12345;
    const std::vector<uint8_t> row8 = MakeWeightRow(8, 8, &lcg);
    const std::vector<uint8_t> row14 = MakeWeightRow(14, 2, &lcg);
    const std::vector<uint8_t> row12 = MakeWeightRow(12, 2, &lcg);
    LlmQ8Block b8[8];
    LlmQ8KBlock b14[2], b12[2];
    const std::vector<float> z8(256, 0.0f), z14(512, 0.0f), z12(512, 0.0f);
    Llm_QuantizeQ8_0(z8.data(), 256, b8);
    Llm_QuantizeQ8_K(z14.data(), 512, b14);
    Llm_QuantizeQ8_K(z12.data(), 512, b12);
    EXPECT_FLOAT_EQ(Llm_DotRowQ(8, row8.data(), 256, b8), 0.0f);
    EXPECT_FLOAT_EQ(Llm_DotRowQ(14, row14.data(), 512, b14), 0.0f);
    EXPECT_FLOAT_EQ(Llm_DotRowQ(12, row12.data(), 512, b12), 0.0f);
    EXPECT_FLOAT_EQ(Llm_DotRowQ(99, row8.data(), 256, b8), 0.0f);   // unknown quant: 0
}

TEST(LlmQuant, DotRowsQ8_0ScalarTwin) {
    const uint32_t kGuard = 0x5A5A5A5A;
    for (uint64_t nblocks : {1, 2, 3, 5, 8, 17}) {
        for (uint64_t ntok : {1, 2, 3, 4, 5, 7, 8, 9, 16}) {
            const uint64_t n = 32 * nblocks;
            uint64_t lcg = 3598;
            const std::vector<uint8_t> row = MakeWeightRow(8, nblocks, &lcg);
            std::vector<LlmQ8Block> blocks(static_cast<size_t>(ntok * nblocks));
            for (uint64_t t = 0; t < ntok; ++t) {
                const std::vector<float> x = MakeAct(n, &lcg);
                Llm_QuantizeQ8_0(x.data(), n, blocks.data() + static_cast<size_t>(t * nblocks));
            }
            std::vector<float> y(static_cast<size_t>(ntok * 3), 0.0f);
            for (uint64_t t = 0; t < ntok; ++t) {   // guards: only y[t*3] may be written
                uint32_t g = kGuard;
                std::memcpy(&y[static_cast<size_t>(t * 3 + 1)], &g, sizeof(g));
                std::memcpy(&y[static_cast<size_t>(t * 3 + 2)], &g, sizeof(g));
            }
            Llm_DotRowsQ8_0_Scalar(row.data(), n, ntok, blocks.data(), y.data(), 3);
            for (uint64_t t = 0; t < ntok; ++t) {
                SCOPED_TRACE("nblocks=" + std::to_string(nblocks) + " ntok=" + std::to_string(ntok) +
                             " t=" + std::to_string(t));
                uint32_t got = 0;
                std::memcpy(&got, &y[static_cast<size_t>(t * 3)], sizeof(got));
                const float ref = Llm_DotRowQ(8, row.data(), n, blocks.data() + static_cast<size_t>(t * nblocks));
                uint32_t want = 0;
                std::memcpy(&want, &ref, sizeof(want));
                EXPECT_EQ(got, want);
                for (uint64_t g = 1; g <= 2; ++g) {   // the two guard floats are still untouched
                    uint32_t guard = 0;
                    std::memcpy(&guard, &y[static_cast<size_t>(t * 3 + g)], sizeof(guard));
                    EXPECT_EQ(guard, kGuard);
                }
            }
        }
    }
}
#endif // RAYLIBGAME_UNIT_TESTS
