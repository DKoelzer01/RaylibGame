#pragma once
// In-repo LoRA adapter trainer (#3205): f32 master weights for the adapter A and B only, cached forward, backward, Adam. Plain C++17, no raylib, no threads.
#include <array>
#include <cstdint>
#include <vector>
#include "llm/llm_model.h"

// One slot's master weights. a: rank x inDim row-major f32; b: outDim x rank row-major f32. ma/va/mb/vb: Adam moments, same sizes, zero until the first step.
struct LlmTrainMat { std::vector<float> a, b, ma, va, mb, vb; uint32_t rank = 0, inDim = 0, outDim = 0; };
// The trainable set. layers[l] slot order 0 q, 1 k, 2 v, 3 o, 4 gate, 5 up, 6 down (llm_lora.h line 9). t = Adam steps taken so far.
struct LlmTrainState { uint32_t rank = 0; float scale = 1.0f; std::vector<std::array<LlmTrainMat, 7>> layers; uint64_t t = 0; };
// Gradients of one slot, same sizes as a and b.
struct LlmTrainGrad { std::vector<float> ga, gb; };
// Everything backward needs of one layer, per position t of the sequence (T positions).
struct LlmTrainLayerCache {
    std::vector<float> xn, xf;    // [T*hidden] attn-norm output (q/k/v input) and ffn-norm output (gate/up input)
    std::vector<float> q, k, v;   // [T*nHeads*headDim], [T*kvDim], [T*kvDim]; q and k AFTER RoPE, v raw
    std::vector<float> qPre, kPre;  // [T*nHeads*headDim], [T*kvDim]: q/k after projection+bias, BEFORE the per-head QK norm; empty when the layer has no qNorm/kNorm
    std::vector<float> s;         // [T*nHeads*(T+1)] softmax probs; (t,hq) row at (t*nHeads+hq)*(T+1), entries 0..t used
    std::vector<float> attnOut;   // [T*nHeads*headDim]
    std::vector<float> hAttn;     // [T*hidden] residual h after the attn add
    std::vector<float> g, u, a;   // [T*ffn]
    std::vector<float> hOut;      // [T*hidden] residual h after the ffn add
};
struct LlmTrainCache {
    uint32_t T = 0;
    std::vector<float> emb;                 // [T*hidden] embedding rows * embScale
    std::vector<LlmTrainLayerCache> layers; // nLayers
    std::vector<float> xHead;               // [T*hidden] outNorm output per position (head input)
    std::vector<float> logits;              // [T*vocab]
    bool ok = false;
};
struct LlmTrainGrads { std::vector<std::array<LlmTrainGrad, 7>> layers; };

bool Llm_TrainInit(const LlmModel& m, uint32_t rank, uint64_t seed, LlmTrainState* st);
float Llm_TrainCrossEntropy(const float* logits, uint32_t vocab, int32_t target);
void Llm_TrainAdam(std::vector<float>& x, const std::vector<float>& g, std::vector<float>& m, std::vector<float>& v, uint64_t t, float lr);
bool Llm_TrainForward(const LlmModel& m, const LlmTrainState& st, LlmKv* kv, const std::vector<int32_t>& tokens, LlmTrainCache* cache);
bool Llm_TrainBackward(const LlmModel& m, const LlmTrainState& st, const std::vector<int32_t>& tokens, const LlmTrainCache& c, const std::vector<uint8_t>& mask, LlmTrainGrads* grads);
// One Adam step on one example: forward, masked mean CE (next-token), backward, Adam on every A and B.
// Loss is the mean over trained positions at the PRE-update weights; 0.0 and true when no position is masked.
bool Llm_TrainStep(const LlmModel& m, LlmTrainState& st, const std::vector<int32_t>& tokens,
                   const std::vector<uint8_t>& mask, float lr, double* lossOut);
