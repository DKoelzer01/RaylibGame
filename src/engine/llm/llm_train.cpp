#include "llm/llm_train.h"

#include "llm/llm_lora.h"

#include <cmath>
#include <algorithm>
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

// dx += W^T dy for one dense projection.
static void TrainMatVecT(const LlmMat& w, const float* dy, float* dx) {
    std::vector<float> buf(w.rowLen);
    for (uint64_t r = 0; r < w.rows; ++r) {
        Llm_DequantRow(w.quant, w.data + r * w.rowBytes, w.rowLen, buf.data());
        for (uint64_t c = 0; c < w.rowLen; ++c) dx[c] += buf[c] * dy[r];
    }
}

// Accumulate the backward pass of Llm_RmsNorm into dx.
static void TrainRmsNormGrad(const float* dy, const float* x, const float* w, uint32_t n, float eps, float* dx) {
    float ss = 0.0f;
    for (uint32_t i = 0; i < n; ++i) ss += x[i] * x[i];
    const float s = 1.0f / sqrtf(ss / (float)n + eps);
    float dot = 0.0f;
    for (uint32_t i = 0; i < n; ++i) dot += w[i] * dy[i] * x[i];
    const float coef = s * s * s * dot / (float)n;
    for (uint32_t i = 0; i < n; ++i) dx[i] += s * w[i] * dy[i] - coef * x[i];
}

// Accumulate gradients of the f32 LoRA matrices for y += scale * B (A x).
static void TrainLoraGrad(const LlmTrainMat& mat, const float* dy, const float* x, float sc, LlmTrainGrad* g) {
    const uint32_t r = mat.rank, in = mat.inDim, out = mat.outDim;
    std::vector<float> t(r), e(out, 0.0f);
    for (uint32_t i = 0; i < r; ++i) {
        float acc = 0.0f;
        for (uint32_t c = 0; c < in; ++c) acc += mat.a[i * in + c] * x[c];
        t[i] = acc;
    }
    for (uint32_t o = 0; o < out; ++o) {
        float acc = 0.0f;
        for (uint32_t i = 0; i < r; ++i) acc += mat.b[o * r + i] * dy[i];
        e[o] = acc;
    }
    for (uint32_t o = 0; o < out; ++o) {
        for (uint32_t i = 0; i < r; ++i) {
            g->gb[o * r + i] += sc * dy[o] * t[i];
        }
    }
    for (uint32_t i = 0; i < r; ++i) {
        for (uint32_t c = 0; c < in; ++c) {
            g->ga[i * in + c] += sc * e[i] * x[c];
        }
    }
}

// Apply the inverse of Llm_Rope to one head.
static void TrainRopeBack(float* v, uint32_t headDim, uint32_t pos, float base, bool interleaved) {
    const uint32_t half = headDim / 2;
    for (uint32_t i = 0; i < half; ++i) {
        const float freq = powf(base, -(2.0f * (float)i) / (float)headDim);
        const float theta = (float)pos * freq;
        const float c = cosf(theta);
        const float s = sinf(theta);
        const uint32_t p0 = interleaved ? 2 * i : i;
        const uint32_t p1 = interleaved ? 2 * i + 1 : i + half;
        const float x0 = v[p0];
        const float x1 = v[p1];
        v[p0] = x0 * c + x1 * s;
        v[p1] = -x0 * s + x1 * c;
    }
}

bool Llm_TrainBackward(const LlmModel& m, const LlmTrainState& st, const std::vector<int32_t>& tokens, const LlmTrainCache& c, LlmTrainGrads* grads) {
    if (grads == nullptr || c.T < 2 || tokens.size() != c.T || m.nLayers == 0 || st.layers.size() != m.nLayers) return false;
    for (uint32_t l = 0; l < m.nLayers; ++l) {
        if (!m.layers[l].qNorm.empty() || !m.layers[l].kNorm.empty()) return false;
    }

    const size_t T = c.T;
    const uint32_t H = m.hidden;
    const uint32_t F = m.ffn;
    const uint32_t D = m.headDim;
    const uint32_t N = m.nHeads;
    const uint32_t K = m.nKvHeads;
    const uint32_t kvDim = K * D;
    const uint32_t G = N / K;
    const size_t ND = static_cast<size_t>(N) * D;
    const size_t TP = T + 1;
    const float sc = st.scale;
    const float resid = m.residScale;
    const float attn = m.attnScale > 0.0f ? m.attnScale : 1.0f / sqrtf((float)D);

    grads->layers.assign(m.nLayers, std::array<LlmTrainGrad, 7>());
    for (uint32_t l = 0; l < m.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            grads->layers[l][s].ga.assign(st.layers[l][s].a.size(), 0.0f);
            grads->layers[l][s].gb.assign(st.layers[l][s].b.size(), 0.0f);
        }
    }

    std::vector<float> dh(T * H, 0.0f), dho(H), ddn(H), dxh(m.vocab), dxn(H), r(H), do_(H);
    std::vector<float> dg(F), du(F), da(F), dattn(ND);
    std::vector<float> dq(T * ND, 0.0f), dk(T * kvDim, 0.0f), dv(T * kvDim, 0.0f);
    std::vector<float> dpre(TP);

    for (size_t t = 0; t + 1 < T; ++t) {
        const float* row = &c.logits[t * m.vocab];
        float mx = row[0];
        for (uint32_t i = 1; i < m.vocab; ++i) mx = std::max(mx, row[i]);
        float sum = 0.0f;
        for (uint32_t i = 0; i < m.vocab; ++i) sum += expf(row[i] - mx);
        for (uint32_t i = 0; i < m.vocab; ++i) dxh[i] = expf(row[i] - mx) / sum;
        dxh[tokens[t + 1]] -= 1.0f;
        for (uint32_t i = 0; i < m.vocab; ++i) {
            dxh[i] /= (float)(T - 1);
            if (m.logitScale != 0.0f) dxh[i] /= m.logitScale;
        }
        std::fill(dho.begin(), dho.end(), 0.0f);
        TrainMatVecT(m.head, dxh.data(), dho.data());
        TrainRmsNormGrad(dho.data(), &c.layers[m.nLayers - 1].hOut[t * H], m.outNorm.data(), H, m.eps, &dh[t * H]);
    }

    for (uint32_t li = 0; li < m.nLayers; ++li) {
        const uint32_t l = m.nLayers - 1 - li;
        const LlmLayer& L = m.layers[l];
        const LlmTrainLayerCache& cl = c.layers[l];

        std::fill(dq.begin(), dq.end(), 0.0f);
        std::fill(dk.begin(), dk.end(), 0.0f);
        std::fill(dv.begin(), dv.end(), 0.0f);
        for (size_t t = 0; t < T; ++t) {
            for (uint32_t i = 0; i < H; ++i) dho[i] = dh[t * H + i];
            for (uint32_t i = 0; i < H; ++i) ddn[i] = resid * dho[i];
            std::fill(da.begin(), da.end(), 0.0f);
            TrainMatVecT(L.down, ddn.data(), da.data());
            TrainLoraGrad(st.layers[l][6], ddn.data(), &cl.a[t * F], sc, &grads->layers[l][6]);
            for (uint32_t i = 0; i < F; ++i) {
                const float sg = 1.0f / (1.0f + expf(-cl.g[t * F + i]));
                dg[i] = (sg + cl.g[t * F + i] * sg * (1.0f - sg)) * cl.u[t * F + i] * da[i];
                du[i] = cl.g[t * F + i] * sg * da[i];
            }
            TrainLoraGrad(st.layers[l][4], dg.data(), &cl.xf[t * H], sc, &grads->layers[l][4]);
            TrainLoraGrad(st.layers[l][5], du.data(), &cl.xf[t * H], sc, &grads->layers[l][5]);
            std::fill(dxn.begin(), dxn.end(), 0.0f);
            TrainMatVecT(L.gate, dg.data(), dxn.data());
            TrainMatVecT(L.up, du.data(), dxn.data());
            std::fill(r.begin(), r.end(), 0.0f);
            TrainRmsNormGrad(dxn.data(), &cl.hAttn[t * H], L.ffnNorm.data(), H, m.eps, r.data());
            for (uint32_t i = 0; i < H; ++i) dh[t * H + i] += r[i];

            for (uint32_t i = 0; i < H; ++i) do_[i] = resid * dh[t * H + i];
            std::fill(dattn.begin(), dattn.end(), 0.0f);
            TrainMatVecT(L.o, do_.data(), dattn.data());
            TrainLoraGrad(st.layers[l][3], do_.data(), &cl.attnOut[t * ND], sc, &grads->layers[l][3]);

            for (uint32_t hq = 0; hq < N; ++hq) {
                const uint32_t kvh = hq / G;
                const float* probs = &cl.s[(t * N + hq) * TP];
                for (size_t t2 = 0; t2 <= t; ++t2) {
                    float acc = 0.0f;
                    for (uint32_t d = 0; d < D; ++d) acc += dattn[hq * D + d] * cl.v[t2 * kvDim + kvh * D + d];
                    dpre[t2] = acc;
                }
                float msum = 0.0f;
                for (size_t t2 = 0; t2 <= t; ++t2) msum += probs[t2] * dpre[t2];
                for (size_t t2 = 0; t2 <= t; ++t2) dpre[t2] = probs[t2] * (dpre[t2] - msum);
                for (size_t t2 = 0; t2 <= t; ++t2) {
                    for (uint32_t d = 0; d < D; ++d) {
                        dv[t2 * kvDim + kvh * D + d] += probs[t2] * dattn[hq * D + d];
                        dq[t * ND + hq * D + d] += attn * dpre[t2] * cl.k[t2 * kvDim + kvh * D + d];
                        dk[t2 * kvDim + kvh * D + d] += attn * dpre[t2] * cl.q[t * ND + hq * D + d];
                    }
                }
            }
        }

        for (size_t t = 0; t < T; ++t) {
            for (uint32_t i = 0; i < N; ++i) TrainRopeBack(&dq[t * ND + i * D], D, static_cast<uint32_t>(t), m.ropeBase, m.ropeInterleaved);
            for (uint32_t i = 0; i < K; ++i) TrainRopeBack(&dk[t * kvDim + i * D], D, static_cast<uint32_t>(t), m.ropeBase, m.ropeInterleaved);
            std::fill(dxn.begin(), dxn.end(), 0.0f);
            TrainLoraGrad(st.layers[l][0], &dq[t * ND], &cl.xn[t * H], sc, &grads->layers[l][0]);
            TrainMatVecT(L.q, &dq[t * ND], dxn.data());
            TrainLoraGrad(st.layers[l][1], &dk[t * kvDim], &cl.xn[t * H], sc, &grads->layers[l][1]);
            TrainMatVecT(L.k, &dk[t * kvDim], dxn.data());
            TrainLoraGrad(st.layers[l][2], &dv[t * kvDim], &cl.xn[t * H], sc, &grads->layers[l][2]);
            TrainMatVecT(L.v, &dv[t * kvDim], dxn.data());
            const float* hIn = l == 0 ? &c.emb[t * H] : &c.layers[l - 1].hOut[t * H];
            std::fill(r.begin(), r.end(), 0.0f);
            TrainRmsNormGrad(dxn.data(), hIn, L.attnNorm.data(), H, m.eps, r.data());
            for (uint32_t i = 0; i < H; ++i) dh[t * H + i] += r[i];
        }
    }

    return true;
}

// ---- Llm_TrainStep ----

float Llm_TrainStep(const LlmModel& m, LlmTrainState& st, const std::vector<int32_t>& tokens, float lr) {
    // Validate first so a bad call leaves the state (weights, moments, t) untouched.
    if (lr <= 0.0f) return -1.0f;
    if (tokens.size() < 2) return -1.0f;
    if (m.nLayers == 0) return -1.0f;
    if (st.layers.size() != m.nLayers) return -1.0f;

    // Forward pass on a fresh cache (the KV state is discarded, it is only scratch for this batch).
    LlmKv kv;
    Llm_KvInit(m, &kv, false);
    LlmTrainCache c;
    if (!Llm_TrainForward(m, st, &kv, tokens, &c)) return -1.0f;

    // Mean cross-entropy over the T-1 predicted positions, measured on the weights BEFORE this step.
    float loss = 0.0f;
    for (size_t t = 0; t + 1 < c.T; ++t) {
        loss += Llm_TrainCrossEntropy(&c.logits[t * static_cast<size_t>(m.vocab)], m.vocab, tokens[t + 1]);
    }
    loss /= static_cast<float>(c.T - 1);

    // Backward on the same weights, then Adam. t is incremented first so bias correction is 1-based.
    LlmTrainGrads g;
    if (!Llm_TrainBackward(m, st, tokens, c, &g)) return -1.0f;

    ++st.t;
    for (uint32_t l = 0; l < m.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            LlmTrainMat& mat = st.layers[l][s];
            Llm_TrainAdam(mat.a, g.layers[l][s].ga, mat.ma, mat.va, st.t, lr);
            Llm_TrainAdam(mat.b, g.layers[l][s].gb, mat.mb, mat.vb, st.t, lr);
        }
    }
    return loss;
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

TEST(LlmTrain, BackwardMatchesFiniteDifference) {
    std::vector<uint8_t> buf;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(7, &buf, &err)) << err;
    RbmFile f;
    ASSERT_TRUE(Rbm_Parse(buf.data(), buf.size(), false, &f, &err)) << err;
    LlmModel m;
    ASSERT_TRUE(Llm_ModelLoad(f, &m, &err)) << err;

    LlmTrainState st;
    ASSERT_TRUE(Llm_TrainInit(m, 4, 11, &st));
    for (uint32_t l = 0; l < m.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            for (size_t i = 0; i < st.layers[l][s].b.size(); ++i) {
                st.layers[l][s].b[i] = 0.01f * static_cast<float>(static_cast<int>(i % 13) - 6);
            }
        }
    }

    std::vector<int32_t> tokens(12);
    for (int i = 0; i < 12; ++i) tokens[i] = 10 + i;
    auto lossOf = [&m, &tokens](const LlmTrainState& s2) {
        LlmKv kv;
        Llm_KvInit(m, &kv, false);
        LlmTrainCache cc;
        EXPECT_TRUE(Llm_TrainForward(m, s2, &kv, tokens, &cc));
        float loss = 0.0f;
        for (size_t t = 0; t + 1 < tokens.size(); ++t) {
            loss += Llm_TrainCrossEntropy(&cc.logits[t * m.vocab], m.vocab, tokens[t + 1]);
        }
        return loss / static_cast<float>(tokens.size() - 1);
    };

    LlmKv kv;
    Llm_KvInit(m, &kv, false);
    LlmTrainCache c;
    ASSERT_TRUE(Llm_TrainForward(m, st, &kv, tokens, &c));
    LlmTrainGrads g;
    ASSERT_TRUE(Llm_TrainBackward(m, st, tokens, c, &g));

    const struct { uint32_t l, s; bool isB; size_t i; } cases[] = {
        {1, 4, false, 100}, {0, 0, true, 200}, {1, 6, false, 500}
    };
    for (const auto& test : cases) {
        std::vector<float>& w = test.isB ? st.layers[test.l][test.s].b : st.layers[test.l][test.s].a;
        const float orig = w[test.i];
        w[test.i] = orig + 0.02f;
        const float lp = lossOf(st);
        w[test.i] = orig - 0.02f;
        const float lm = lossOf(st);
        w[test.i] = orig;
        const float fd = (lp - lm) / 0.04f;
        const float ana = test.isB ? g.layers[test.l][test.s].gb[test.i] : g.layers[test.l][test.s].ga[test.i];
        EXPECT_NEAR(fd, ana, 1e-2f * (1.0f + fabsf(fd)));
    }
}

TEST(LlmTrain, LossFallsWithAdamSteps) {
    std::vector<uint8_t> buf;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(7, &buf, &err)) << err;
    RbmFile f;
    ASSERT_TRUE(Rbm_Parse(buf.data(), buf.size(), false, &f, &err)) << err;
    LlmModel m;
    ASSERT_TRUE(Llm_ModelLoad(f, &m, &err)) << err;

    LlmTrainState st;
    ASSERT_TRUE(Llm_TrainInit(m, 4, 11, &st));
    for (uint32_t l = 0; l < m.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            for (size_t i = 0; i < st.layers[l][s].b.size(); ++i) {
                st.layers[l][s].b[i] = 0.01f * static_cast<float>(static_cast<int>(i % 13) - 6);
            }
        }
    }

    std::vector<int32_t> tokens(12);
    for (int i = 0; i < 12; ++i) tokens[i] = 10 + i;

    // Loss before any update, then 25 steps at lr 0.05: the same batch must get cheaper.
    float loss0 = Llm_TrainStep(m, st, tokens, 0.05f);
    ASSERT_GT(loss0, 0.0f);
    float loss = loss0;
    for (int i = 1; i <= 24; ++i) loss = Llm_TrainStep(m, st, tokens, 0.05f);
    EXPECT_LT(loss, loss0);
    EXPECT_EQ(st.t, 25u);
    EXPECT_GT(loss, 0.0f);

    // Bad arguments: nothing runs, so the step counter stays at 25.
    EXPECT_FLOAT_EQ(Llm_TrainStep(m, st, tokens, 0.0f), -1.0f);
    EXPECT_FLOAT_EQ(Llm_TrainStep(m, st, std::vector<int32_t>{10}, 0.05f), -1.0f);
    EXPECT_EQ(st.t, 25u);
}
#endif // RAYLIBGAME_UNIT_TESTS
