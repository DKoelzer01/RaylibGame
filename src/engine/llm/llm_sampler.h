#pragma once
// Seeded sampler (#3121): greedy by default; temperature, top-k and top-p applied to the tokens the mask allows. Deterministic per seed.
#include <cstdint>
struct LlmSampler {
    float temperature = 0.0f;  // <= 0: greedy
    int topK = 0;              // 0 = no top-k
    float topP = 1.0f;         // >= 1 = no top-p
    uint64_t state = 0;        // splitmix64 state
};
void Samp_Seed(LlmSampler* s, uint64_t seed);
// Pick a token id from logits[0..n); allowed (may be null = all) is n bytes, non-zero = permitted. -1 when none permitted.
int32_t Samp_Pick(LlmSampler* s, const float* logits, int n, const uint8_t* allowed);
