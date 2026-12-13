#include "llm/llm_train.h"

#include <cmath>
#include <vector>

// ---- helpers ----

// (in, out) of one adapter slot for this model: H = hidden, F = ffn, D = headDim, kvDim = nKvHeads*D. Slot order as
// llm_lora.h line 9: 0 q, 1 k, 2 v, 3 o, 4 gate, 5 up, 6 down.
static void TrainSlotDims(uint32_t slot, const LlmModel& m, uint32_t* inDim, uint32_t* outDim) {
    const uint32_t H = m.hidden;
    const uint32_t F = m.ffn;
    const uint32_t D = m.headDim;
    const uint32_t kvDim = m.nKvHeads * D;
    switch (slot) {
        case 0: *inDim = H;       *outDim = m.nHeads * D; break;   // q
        case 1: *inDim = H;       *outDim = kvDim;        break;   // k
        case 2: *inDim = H;       *outDim = kvDim;        break;   // v
        case 3: *inDim = m.nHeads * D; *outDim = H;       break;   // o
        case 4: *inDim = H;       *outDim = F;            break;   // gate
        case 5: *inDim = H;       *outDim = F;            break;   // up
        case 6: *inDim = F;       *outDim = H;            break;   // down
        default: *inDim = 0;      *outDim = 0;            break;
    }
}

// ---- Llm_TrainInit ----

bool Llm_TrainInit(const LlmModel& m, uint32_t rank, uint64_t seed, LlmTrainState* st) {
    if (rank == 0 || rank > 256 || m.nLayers == 0) return false;

    st->rank = rank;
    st->scale = 1.0f;
    st->t = 0;
    st->layers.assign(m.nLayers, std::array<LlmTrainMat, 7>());

    // PRNG: xorshift64 state = seed*2654435761+88172645463325252, float = ((x>>40)&0xFFFF)/65536.0f*0.1f-0.05f
    // (the Synth_Rba recipe, llm_adapter.cpp line 270). Drawn in order over every layer, slot and element of A, so
    // one seed always yields the same starting weights.
    uint64_t x = seed * 2654435761ull + 88172645463325252ull;
    auto nextFloat = [&x]() -> float {
        // xorshift64: x ^= x << 13; x ^= x >> 7; x ^= x << 17.
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        return static_cast<float>((x >> 40) & 0xFFFF) / 65536.0f * 0.1f - 0.05f;
    };

    for (uint32_t l = 0; l < m.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            LlmTrainMat& mat = st->layers[l][s];
            uint32_t inDim = 0, outDim = 0;
            TrainSlotDims(s, m, &inDim, &outDim);
            mat.rank = rank;
            mat.inDim = inDim;
            mat.outDim = outDim;

            // a: rank x inDim row-major f32, every element drawn in order.
            mat.a.assign(static_cast<size_t>(rank) * inDim, 0.0f);
            for (size_t i = 0; i < mat.a.size(); ++i) mat.a[i] = nextFloat();
            // b: outDim x rank row-major f32.
            mat.b.assign(static_cast<size_t>(outDim) * rank, 0.0f);

            // Adam moments: same sizes as their weights, zero until the first step.
            mat.ma.assign(mat.a.size(), 0.0f);
            mat.va.assign(mat.a.size(), 0.0f);
            mat.mb.assign(mat.b.size(), 0.0f);
            mat.vb.assign(mat.b.size(), 0.0f);
        }
    }
    return true;
}

// ---- Llm_TrainCrossEntropy ----

float Llm_TrainCrossEntropy(const float* logits, uint32_t vocab, int32_t target) {
    // log-sum-exp with the max shifted out, so expf never overflows.
    float mx = logits[0];
    for (uint32_t i = 1; i < vocab; ++i) {
        if (logits[i] > mx) mx = logits[i];
    }
    float sum = 0.0f;
    for (uint32_t i = 0; i < vocab; ++i) sum += expf(logits[i] - mx);
    return (mx + logf(sum)) - logits[target];
}

// ---- Llm_TrainAdam ----

void Llm_TrainAdam(std::vector<float>& x, const std::vector<float>& g, std::vector<float>& m, std::vector<float>& v, uint64_t t, float lr) {
    // Adam with bias correction: bc1/bc2 undo the moments' start at zero, so the first step has unit magnitude.
    const float b1 = 0.9f, b2 = 0.999f, eps = 1e-8f;
    const float bc1 = 1.0f - powf(b1, static_cast<float>(t));
    const float bc2 = 1.0f - powf(b2, static_cast<float>(t));
    for (size_t i = 0; i < x.size(); ++i) {
        m[i] = b1 * m[i] + (1.0f - b1) * g[i];
        v[i] = b2 * v[i] + (1.0f - b2) * g[i] * g[i];
        x[i] -= lr * (m[i] / bc1) / (sqrtf(v[i] / bc2) + eps);
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3205): the loss and the optimizer step against hand-computed values ----
#include <gtest/gtest.h>

TEST(LlmTrain, CrossEntropyMatchesHand) {
    const float lg[4] = {1.0f, 3.0f, 0.5f, 2.0f};
    // In double: shift by the max, sum the exponentials, then log-sum-exp minus the target logit.
    const double mx = 3.0;
    const double sum = exp(1.0 - mx) + exp(3.0 - mx) + exp(0.5 - mx) + exp(2.0 - mx);
    const double ce = mx + log(sum) - 3.0;   // target 1, logit 3.0
    EXPECT_NEAR(Llm_TrainCrossEntropy(lg, 4, 1), (float)ce, 1e-5f);

    const double ce0 = mx + log(sum) - 1.0;  // target 0, logit 1.0
    EXPECT_NEAR(Llm_TrainCrossEntropy(lg, 4, 0), (float)ce0, 1e-5f);
}

TEST(LlmTrain, AdamMovesDownhill) {
    std::vector<float> x = {1.0f, -2.0f}, g = {0.5f, -0.1f}, m = {0.0f, 0.0f}, v = {0.0f, 0.0f};
    Llm_TrainAdam(x, g, m, v, 1, 0.1f);
    // At t = 1 the bias correction cancels exactly: m/bc1 = g and v/bc2 = g*g.
    EXPECT_NEAR(x[0], 1.0f - 0.1f * 0.5f / (0.5f + 1e-8f), 1e-6f);
    EXPECT_NEAR(x[1], -2.0f + 0.1f * 0.1f / (0.1f + 1e-8f), 1e-6f);
    // Both entries move against their own gradient.
    EXPECT_LT(x[0], 1.0f);
    EXPECT_GT(x[1], -2.0f);
}
#endif // RAYLIBGAME_UNIT_TESTS
