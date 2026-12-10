#pragma once
// LoRA adapters (#3124): y += scale * B (A x) per weight matrix. Plain C++17, no raylib, no threads.
#include <array>
#include <cstdint>
#include <vector>
#include "llm/llm_model.h"
// a: rows = rank, rowLen = input dim; b: rows = output dim, rowLen = rank. Both are views like LlmMat.
struct LlmLoraMat { LlmMat a, b; bool present = false; };
// layers[l] slot order: 0 q, 1 k, 2 v, 3 o, 4 gate, 5 up, 6 down.
// id: identity of the adapter's weights (the .rba file hash); 0 = unset.
struct LlmAdapter { uint64_t baseHash = 0; uint32_t rank = 0; float scale = 1.0f; uint64_t id = 0; std::vector<std::array<LlmLoraMat, 7>> layers; };
// y[0..b.rows) += scale * (B (A x)). No-op when !m.present. x has a.rowLen floats.
void Llm_LoraAdd(const LlmLoraMat& m, LlmPath path, float scale, const float* x, float* y);
