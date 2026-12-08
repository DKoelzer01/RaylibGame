#pragma once
// Dequantising .rbm tensor rows (#3117). Plain C++17, no raylib and no game types: the byte layout is the format,
// so every read is little-endian, byte by byte (never a struct cast).
#include <cstdint>

// Exact IEEE binary16 -> float: zero, subnormals (m * 2^-24), normals, inf, nan.
float Llm_F16ToF32(uint16_t h);

// Dequantize `n` elements of one row of quant type `quant` (RbmQuant ids in llm/llm_format.h: 0 f32, 1 f16,
// 8 Q8_0, 12 Q4_K, 14 Q6_K) into `out`. False if the quant is unknown or `n` is not a multiple of the block size
// (f32/f16: 1, Q8_0: 32, Q4_K and Q6_K: 256); `out` is then untouched.
bool Llm_DequantRow(uint32_t quant, const uint8_t* row, uint64_t n, float* out);

// Quantised activations, ggml's reference layout: one block per 32 floats against Q8_0 weights, one per 256 floats
// against Q4_K/Q6_K weights.
struct LlmQ8Block { float d; int8_t q[32]; };
struct LlmQ8KBlock { float d; int8_t q[256]; int16_t bsums[16]; };

// Quantise `n` floats (a multiple of 32, resp. 256) into `out`, ggml's reference quantise.
void Llm_QuantizeQ8_0(const float* x, uint64_t n, LlmQ8Block* out);
void Llm_QuantizeQ8_K(const float* x, uint64_t n, LlmQ8KBlock* out);

// The scalar exact twin of the quant weight row `wrow` (layout as in Llm_DequantRow) against `act`: quant 8 with
// act = LlmQ8Block*, 12 or 14 with act = LlmQ8KBlock*; any other quant returns 0.
float Llm_DotRowQ(uint32_t quant, const uint8_t* wrow, uint64_t n, const void* act);
