#include "llm/llm_train.h"

#include "llm/llm_lora.h"

#include <cmath>
#include <cstddef>
#include <cstring>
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

// A trainer weight as an f32 LlmLoraMat view (as in the LlmLora.AddMatchesManual test).
static LlmLoraMat TrainLoraView(const LlmTrainMat& mat) {
    LlmLoraMat v;
    v.a.data = reinterpret_cast<const uint8_t*>(mat.a.data());
    v.a.quant = 0;
    v.a.rowLen = mat.inDim;
    v.a.rows = mat.rank;
    v.a.rowBytes = static_cast<uint64_t>(mat.inDim) * 4u;
    v.b.data = reinterpret_cast<const uint8_t*>(mat.b.data());
    v.b.quant = 0;
    v.b.rowLen = mat.rank;
    v.b.rows = mat.outDim;
    v.b.rowBytes = static_cast<uint64_t>(mat.rank) * 4u;
    v.present = true;
    return v;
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

bool Llm_TrainForward(const LlmModel& m, const LlmTrainState& st, LlmKv* kv, const std::vector<int32_t>& tokens, LlmTrainCache* cache) {
    const size_t T = tokens.size();
    const uint32_t H = m.hidden;
    const uint32_t F = m.ffn;
    const uint32_t D = m.headDim;
    const uint32_t N = m.nHeads;
    const uint32_t K = m.nKvHeads;
    const uint32_t kvDim = K * D;
    const uint32_t G = N / K;
    const size_t ND = static_cast<size_t>(N) * D;
    const size_t TP = T + 1;
    const float scale = m.attnScale > 0.0f ? m.attnScale : 1.0f / sqrtf(static_cast<float>(D));

    // Validate all preconditions before any allocation or computation.
    if (kv == nullptr || cache == nullptr) return false;
    if (T == 0) return false;
    if (m.nLayers == 0) return false;
    if (st.layers.size() != m.nLayers) return false;
    if (kv->cap == 0) return false;
    if (kv->len != 0) return false;
    if (kv->prefix != nullptr) return false;
    if (kv->q8) return false;
    for (size_t t = 0; t < T; ++t) {
        if (tokens[t] < 0) return false;
        if (static_cast<uint32_t>(tokens[t]) >= m.vocab) return false;
        if (t >= m.ctx) return false;
        if (t >= kv->cap) return false;
    }

    cache->T = static_cast<uint32_t>(T);
    cache->emb.assign(T * H, 0.0f);
    cache->xHead.assign(T * H, 0.0f);
    cache->logits.assign(T * m.vocab, 0.0f);
    cache->layers.assign(m.nLayers, LlmTrainLayerCache{});
    for (uint32_t l = 0; l < m.nLayers; ++l) {
        LlmTrainLayerCache& lc = cache->layers[l];
        lc.xn.assign(T * H, 0.0f);
        lc.xf.assign(T * H, 0.0f);
        lc.hAttn.assign(T * H, 0.0f);
        lc.hOut.assign(T * H, 0.0f);
        lc.q.assign(T * ND, 0.0f);
        lc.attnOut.assign(T * ND, 0.0f);
        lc.k.assign(T * kvDim, 0.0f);
        lc.v.assign(T * kvDim, 0.0f);
        lc.s.assign(T * N * TP, 0.0f);
        lc.g.assign(T * F, 0.0f);
        lc.u.assign(T * F, 0.0f);
        lc.a.assign(T * F, 0.0f);
    }

    // Scratch buffers hoisted out of the loops.
    std::vector<float> h(H), xn(H), q(ND), k(kvDim), v(kvDim);
    std::vector<float> attnOut(ND), o(H), g(F), u(F), a(F), dn(H);
    std::vector<float> s(TP), tmp(std::max(D, static_cast<uint32_t>(1)));

    // Pre-build the LoRA views for every layer and slot.
    std::vector<std::array<LlmLoraMat, 7>> views(m.nLayers);
    for (uint32_t l = 0; l < m.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            views[l][s] = TrainLoraView(st.layers[l][s]);
        }
    }

    for (size_t t = 0; t < T; ++t) {
        const uint32_t pos = static_cast<uint32_t>(t);
        const int32_t token = tokens[t];

        // Embedding.
        Llm_DequantRow(m.embd.quant, m.embd.data + static_cast<size_t>(token) * m.embd.rowBytes, m.embd.rowLen, h.data());
        for (uint32_t i = 0; i < H; ++i) h[i] *= m.embScale;
        std::memcpy(cache->emb.data() + t * H, h.data(), H * sizeof(float));

        for (uint32_t l = 0; l < m.nLayers; ++l) {
            const LlmLayer& layer = m.layers[l];
            LlmTrainLayerCache& lc = cache->layers[l];

            // Input: layer 0 reads embedding, layer l>0 reads previous layer's hOut.
            if (l > 0) {
                std::memcpy(h.data(), cache->layers[l - 1].hOut.data() + t * H, H * sizeof(float));
            }

            // Attention norm.
            Llm_RmsNorm(h.data(), layer.attnNorm.data(), H, m.eps, xn.data());
            std::memcpy(lc.xn.data() + t * H, xn.data(), H * sizeof(float));

            // Q/K/V projections with LoRA.
            Llm_MatVec(layer.q, kLlmPathRef, xn.data(), q.data());
            Llm_LoraAdd(views[l][0], kLlmPathRef, st.scale, xn.data(), q.data());
            Llm_MatVec(layer.k, kLlmPathRef, xn.data(), k.data());
            Llm_LoraAdd(views[l][1], kLlmPathRef, st.scale, xn.data(), k.data());
            Llm_MatVec(layer.v, kLlmPathRef, xn.data(), v.data());
            Llm_LoraAdd(views[l][2], kLlmPathRef, st.scale, xn.data(), v.data());

            // Optional biases.
            if (!layer.qBias.empty()) for (uint32_t i = 0; i < ND; ++i) q[i] += layer.qBias[i];
            if (!layer.kBias.empty()) for (uint32_t i = 0; i < kvDim; ++i) k[i] += layer.kBias[i];
            if (!layer.vBias.empty()) for (uint32_t i = 0; i < kvDim; ++i) v[i] += layer.vBias[i];

            // Per-head Q/K norm through temp buffer.
            if (!layer.qNorm.empty()) {
                for (uint32_t i = 0; i < N; ++i) {
                    Llm_RmsNorm(q.data() + i * D, layer.qNorm.data(), D, m.eps, tmp.data());
                    std::memcpy(q.data() + i * D, tmp.data(), D * sizeof(float));
                }
            }
            if (!layer.kNorm.empty()) {
                for (uint32_t i = 0; i < K; ++i) {
                    Llm_RmsNorm(k.data() + i * D, layer.kNorm.data(), D, m.eps, tmp.data());
                    std::memcpy(k.data() + i * D, tmp.data(), D * sizeof(float));
                }
            }

            // RoPE on q and k heads.
            for (uint32_t i = 0; i < N; ++i) Llm_Rope(q.data() + i * D, D, pos, m.ropeBase, m.ropeInterleaved);
            for (uint32_t i = 0; i < K; ++i) Llm_Rope(k.data() + i * D, D, pos, m.ropeBase, m.ropeInterleaved);

            // Store q (post-RoPE) and k/v; write k/v to cache.
            std::memcpy(lc.q.data() + t * ND, q.data(), ND * sizeof(float));
            const size_t off = (static_cast<size_t>(l) * kv->cap + t) * kvDim;
            std::memcpy(kv->k.data() + off, k.data(), kvDim * sizeof(float));
            std::memcpy(kv->v.data() + off, v.data(), kvDim * sizeof(float));
            std::memcpy(lc.k.data() + t * kvDim, k.data(), kvDim * sizeof(float));
            std::memcpy(lc.v.data() + t * kvDim, v.data(), kvDim * sizeof(float));

            // Grouped-query attention; read k/v from cache (same floats).
            for (uint32_t hq = 0; hq < N; ++hq) {
                const uint32_t kvh = hq / G;
                const float* qh = q.data() + hq * D;
                for (size_t p = 0; p <= t; ++p) {
                    const float* kh = kv->k.data() + (static_cast<size_t>(l) * kv->cap + p) * kvDim + kvh * D;
                    float acc = 0.0f;
                    for (uint32_t d = 0; d < D; ++d) acc += qh[d] * kh[d];
                    s[p] = acc * scale;
                }
                Llm_Softmax(s.data(), static_cast<uint32_t>(t + 1));
                // Store softmax row.
                std::memcpy(lc.s.data() + (static_cast<size_t>(t) * N + hq) * TP, s.data(), (t + 1) * sizeof(float));

                float* out = attnOut.data() + hq * D;
                for (uint32_t d = 0; d < D; ++d) out[d] = 0.0f;
                for (size_t p = 0; p <= t; ++p) {
                    const float* vh = kv->v.data() + (static_cast<size_t>(l) * kv->cap + p) * kvDim + kvh * D;
                    for (uint32_t d = 0; d < D; ++d) out[d] += s[p] * vh[d];
                }
            }

            // Store attnOut.
            std::memcpy(lc.attnOut.data() + t * ND, attnOut.data(), ND * sizeof(float));

            // O projection + LoRA slot 3.
            Llm_MatVec(layer.o, kLlmPathRef, attnOut.data(), o.data());
            Llm_LoraAdd(views[l][3], kLlmPathRef, st.scale, attnOut.data(), o.data());
            for (uint32_t i = 0; i < H; ++i) h[i] += o[i] * m.residScale;

            // Store hAttn (after attention add).
            std::memcpy(lc.hAttn.data() + t * H, h.data(), H * sizeof(float));

            // FFN norm.
            Llm_RmsNorm(h.data(), layer.ffnNorm.data(), H, m.eps, xn.data());
            std::memcpy(lc.xf.data() + t * H, xn.data(), H * sizeof(float));

            // Gate/up projections + LoRA slots 4/5.
            Llm_MatVec(layer.gate, kLlmPathRef, xn.data(), g.data());
            Llm_LoraAdd(views[l][4], kLlmPathRef, st.scale, xn.data(), g.data());
            Llm_MatVec(layer.up, kLlmPathRef, xn.data(), u.data());
            Llm_LoraAdd(views[l][5], kLlmPathRef, st.scale, xn.data(), u.data());

            // SiLU gating.
            for (uint32_t i = 0; i < F; ++i) a[i] = Llm_Silu(g[i]) * u[i];

            // Store g, u, a.
            std::memcpy(lc.g.data() + t * F, g.data(), F * sizeof(float));
            std::memcpy(lc.u.data() + t * F, u.data(), F * sizeof(float));
            std::memcpy(lc.a.data() + t * F, a.data(), F * sizeof(float));

            // Down projection + LoRA slot 6.
            Llm_MatVec(layer.down, kLlmPathRef, a.data(), dn.data());
            Llm_LoraAdd(views[l][6], kLlmPathRef, st.scale, a.data(), dn.data());
            for (uint32_t i = 0; i < H; ++i) h[i] += dn[i] * m.residScale;

            // Store hOut (after FFN add).
            std::memcpy(lc.hOut.data() + t * H, h.data(), H * sizeof(float));
        }

        // Head: outNorm + MatVec + optional logitScale.
        Llm_RmsNorm(h.data(), m.outNorm.data(), H, m.eps, xn.data());
        std::memcpy(cache->xHead.data() + t * H, xn.data(), H * sizeof(float));
        Llm_MatVec(m.head, kLlmPathRef, xn.data(), cache->logits.data() + t * m.vocab);
        if (m.logitScale != 0.0f) {
            for (uint32_t i = 0; i < m.vocab; ++i) cache->logits[t * m.vocab + i] /= m.logitScale;
        }
    }

    kv->len = static_cast<uint32_t>(T);
    cache->ok = true;
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3205): the loss and the optimizer step against hand-computed values ----
#include <gtest/gtest.h>
#include "llm/llm_convert.h"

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

TEST(LlmTrain, ForwardMatchesEngineBitwise) {
    // Build a synthetic model and verify dimensions.
    std::vector<uint8_t> buf;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(7, &buf, &err)) << err;
    RbmFile f;
    ASSERT_TRUE(Rbm_Parse(buf.data(), buf.size(), false, &f, &err)) << err;
    LlmModel m;
    ASSERT_TRUE(Llm_ModelLoad(f, &m, &err)) << err;
    ASSERT_EQ(m.nLayers, 2u);
    ASSERT_EQ(m.hidden, 64u);
    ASSERT_EQ(m.ffn, 256u);
    ASSERT_EQ(m.nHeads, 4u);
    ASSERT_EQ(m.nKvHeads, 2u);
    ASSERT_EQ(m.headDim, 16u);
    ASSERT_EQ(m.vocab, 512u);

    // Initialize trainer state (rank 4, seed 11) and make B non-zero.
    LlmTrainState st;
    ASSERT_TRUE(Llm_TrainInit(m, 4, 11, &st));
    for (uint32_t l = 0; l < 2; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            for (size_t i = 0; i < st.layers[l][s].b.size(); ++i) {
                st.layers[l][s].b[i] = 0.01f * static_cast<float>(static_cast<int>(i % 13) - 6);
            }
        }
    }

    // 12 tokens: tokens[i] = 10 + i.
    std::vector<int32_t> tokens(12);
    for (int i = 0; i < 12; ++i) tokens[i] = 10 + i;

    // Engine side: build adapter from trainer weights.
    LlmAdapter ad;
    ad.scale = st.scale;
    ad.layers.assign(2, std::array<LlmLoraMat, 7>());
    for (uint32_t l = 0; l < 2; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            ad.layers[l][s] = TrainLoraView(st.layers[l][s]);
        }
    }
    LlmKv kve;
    Llm_KvInit(m, &kve, false);
    std::vector<std::vector<float>> engRows(12);
    for (int t = 0; t < 12; ++t) {
        std::vector<float> eng;
        ASSERT_TRUE(Llm_ForwardToken(m, kLlmPathRef, &kve, tokens[t], &eng, nullptr, &ad, nullptr, nullptr));
        engRows[t] = eng;
    }

    // Trainer side.
    LlmKv kvt;
    Llm_KvInit(m, &kvt, false);
    LlmTrainCache c;
    ASSERT_TRUE(Llm_TrainForward(m, st, &kvt, tokens, &c));
    ASSERT_TRUE(c.ok);
    EXPECT_EQ(c.T, 12u);
    EXPECT_EQ(kvt.len, 12u);

    // Compare every logit bitwise.
    for (int t = 0; t < 12; ++t) {
        for (uint32_t i = 0; i < 512; ++i) {
            EXPECT_EQ(c.logits[static_cast<size_t>(t) * 512u + i], engRows[t][i]);
        }
    }

    // Bad token: out of vocab range.
    std::vector<int32_t> bad = {512};
    LlmKv kvb;
    Llm_KvInit(m, &kvb, false);
    LlmTrainCache cb;
    EXPECT_FALSE(Llm_TrainForward(m, st, &kvb, bad, &cb));
    EXPECT_FALSE(cb.ok);
    EXPECT_EQ(kvb.len, 0u);
}
#endif // RAYLIBGAME_UNIT_TESTS
