#include "llm/llm_train.h"

#include <algorithm>
#include <cmath>
#include <limits>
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

// One slot's adapter delta over the f32 master weights: y += scale * B (A x). The two dot products run over the raw
// vectors in the same order and the same accumulator as Llm_MatVec (llm_model.cpp) does over quantised views, which is
// what Llm_LoraAdd (llm_lora.cpp) runs over the f32 views the trainer fills, so the trained forward matches the served one.
static void TrainLoraFwd(const LlmTrainMat& m, float scale, const float* x, float* y) {
    std::vector<float> t(m.rank);
    for (uint32_t i = 0; i < m.rank; ++i) {
        // t[i] = row i of A (rank x inDim, a[i*inDim + c]) dotted with x, c ascending.
        float acc = 0.0f;
        for (uint32_t c = 0; c < m.inDim; ++c) acc += m.a[static_cast<size_t>(i) * m.inDim + c] * x[c];
        t[i] = acc;
    }
    std::vector<float> d(m.outDim);
    for (uint32_t o = 0; o < m.outDim; ++o) {
        // d[o] = row o of B (outDim x rank, b[o*rank + i]) dotted with t, i ascending.
        float acc = 0.0f;
        for (uint32_t i = 0; i < m.rank; ++i) acc += m.b[static_cast<size_t>(o) * m.rank + i] * t[i];
        d[o] = acc;
    }
    for (uint32_t o = 0; o < m.outDim; ++o) y[o] += scale * d[o];
}

// The sequence forward of Llm_ForwardToken (llm_forward.cpp) on the trainable adapter, one token at a time on a fresh
// empty cache with no prefix: position t is the token's own index, so RoPE angles are t. `kv` is NEITHER read NOR
// written -- it is only there to keep the signature beside Llm_ForwardToken's, the keys and values this pass attends
// over live in `cache` -- and every mat-vec takes the reference path (kLlmPathRef) with no pool. Bit-identical to the
// per-token reference loop under the same adapter, which is what the trainer is measured against.
bool Llm_TrainForward(const LlmModel& m, const LlmTrainState& st, LlmKv* kv, const std::vector<int32_t>& tokens, LlmTrainCache* cache) {
    (void)kv;  // by design: no cache state is read or written here
    const uint32_t hidden = m.hidden, ffn = m.ffn, headDim = m.headDim;
    const uint32_t nHeads = m.nHeads, nKvHeads = m.nKvHeads;
    const uint32_t headsPerKv = nHeads / nKvHeads;
    const uint32_t kvDim = nKvHeads * headDim;
    const uint32_t T = static_cast<uint32_t>(tokens.size());

    // The whole sequence is validated first: a rejected call leaves the cache untouched, so ok stays false.
    if (tokens.empty() || T > m.ctx) return false;
    for (uint32_t t = 0; t < T; ++t) {
        if (tokens[t] < 0 || static_cast<uint32_t>(tokens[t]) >= m.vocab) return false;
    }

    cache->T = T;
    cache->emb.assign(static_cast<size_t>(T) * hidden, 0.0f);
    cache->layers.assign(m.nLayers, LlmTrainLayerCache());
    for (uint32_t l = 0; l < m.nLayers; ++l) {
        LlmTrainLayerCache& lc = cache->layers[l];
        lc.xn.assign(static_cast<size_t>(T) * hidden, 0.0f);
        lc.xf.assign(static_cast<size_t>(T) * hidden, 0.0f);
        lc.q.assign(static_cast<size_t>(T) * nHeads * headDim, 0.0f);
        lc.k.assign(static_cast<size_t>(T) * kvDim, 0.0f);
        lc.v.assign(static_cast<size_t>(T) * kvDim, 0.0f);
        lc.s.assign(static_cast<size_t>(T) * nHeads * (T + 1), 0.0f);
        lc.attnOut.assign(static_cast<size_t>(T) * nHeads * headDim, 0.0f);
        lc.hAttn.assign(static_cast<size_t>(T) * hidden, 0.0f);
        lc.g.assign(static_cast<size_t>(T) * ffn, 0.0f);
        lc.u.assign(static_cast<size_t>(T) * ffn, 0.0f);
        lc.a.assign(static_cast<size_t>(T) * ffn, 0.0f);
        lc.hOut.assign(static_cast<size_t>(T) * hidden, 0.0f);
        if (!m.layers[l].qNorm.empty()) lc.qPre.assign(static_cast<size_t>(T) * nHeads * headDim, 0.0f);
        if (!m.layers[l].kNorm.empty()) lc.kPre.assign(static_cast<size_t>(T) * kvDim, 0.0f);
    }
    cache->xHead.assign(static_cast<size_t>(T) * hidden, 0.0f);
    cache->logits.assign(static_cast<size_t>(T) * m.vocab, 0.0f);

    // Scratch reused by every position: h the running residual, xn a norm output, q/k/v the three projections.
    std::vector<float> h(hidden), xn(hidden), q(nHeads * headDim), k(kvDim), v(kvDim);
    // 0.0f keeps the same 0/1 choice Llm_Softmax makes over equal scores, so the probabilities stay bit-identical.
    const float attnScale = m.attnScale > 0.0f ? m.attnScale : 1.0f / sqrtf(static_cast<float>(headDim));

    for (uint32_t t = 0; t < T; ++t) {
        // The token id becomes the first residual state: its dequantised embedding row, scaled once.
        Llm_DequantRow(m.embd.quant, m.embd.data + static_cast<size_t>(tokens[t]) * m.embd.rowBytes, m.embd.rowLen,
                       cache->emb.data() + static_cast<size_t>(t) * hidden);
        for (uint32_t i = 0; i < hidden; ++i) {
            cache->emb[static_cast<size_t>(t) * hidden + i] *= m.embScale;
            h[i] = cache->emb[static_cast<size_t>(t) * hidden + i];
        }

        for (uint32_t l = 0; l < m.nLayers; ++l) {
            const LlmLayer& layer = m.layers[l];
            LlmTrainLayerCache& lc = cache->layers[l];

            // Layer l reads what layer l-1 left behind; the first one reads the embedding.
            if (l > 0) {
                for (uint32_t i = 0; i < hidden; ++i) {
                    h[i] = cache->layers[l - 1].hOut[static_cast<size_t>(t) * hidden + i];
                }
            }

            // Attention: the base mat-vec, then this slot's adapter delta, slot order 0 q, 1 k, 2 v (llm_lora.h line 9).
            Llm_RmsNorm(h.data(), layer.attnNorm.data(), hidden, m.eps, xn.data());
            for (uint32_t i = 0; i < hidden; ++i) lc.xn[static_cast<size_t>(t) * hidden + i] = xn[i];
            Llm_MatVec(layer.q, kLlmPathRef, xn.data(), q.data());
            TrainLoraFwd(st.layers[l][0], st.scale, xn.data(), q.data());
            Llm_MatVec(layer.k, kLlmPathRef, xn.data(), k.data());
            TrainLoraFwd(st.layers[l][1], st.scale, xn.data(), k.data());
            Llm_MatVec(layer.v, kLlmPathRef, xn.data(), v.data());
            TrainLoraFwd(st.layers[l][2], st.scale, xn.data(), v.data());
            // The attention biases are optional in .rbm: an empty vector means the tensor was absent.
            if (!layer.qBias.empty()) for (uint32_t i = 0; i < nHeads * headDim; ++i) q[i] += layer.qBias[i];
            if (!layer.kBias.empty()) for (uint32_t i = 0; i < kvDim; ++i) k[i] += layer.kBias[i];
            if (!layer.vBias.empty()) for (uint32_t i = 0; i < kvDim; ++i) v[i] += layer.vBias[i];
            if (!layer.qNorm.empty()) for (uint32_t i = 0; i < nHeads * headDim; ++i) lc.qPre[static_cast<size_t>(t) * nHeads * headDim + i] = q[i];
            if (!layer.kNorm.empty()) for (uint32_t i = 0; i < kvDim; ++i) lc.kPre[static_cast<size_t>(t) * kvDim + i] = k[i];

            // Q/K norm is per head; RmsNorm must not alias its output, so each head goes through a temp buffer.
            if (!layer.qNorm.empty()) {
                std::vector<float> tmp(headDim);
                for (uint32_t i = 0; i < nHeads; ++i) {
                    Llm_RmsNorm(q.data() + i * headDim, layer.qNorm.data(), headDim, m.eps, tmp.data());
                    for (uint32_t j = 0; j < headDim; ++j) q[i * headDim + j] = tmp[j];
                }
            }
            if (!layer.kNorm.empty()) {
                std::vector<float> tmp(headDim);
                for (uint32_t i = 0; i < nKvHeads; ++i) {
                    Llm_RmsNorm(k.data() + i * headDim, layer.kNorm.data(), headDim, m.eps, tmp.data());
                    for (uint32_t j = 0; j < headDim; ++j) k[i * headDim + j] = tmp[j];
                }
            }

            // Rotate every head at this sequence position: this is where the cached q and k are stored.
            for (uint32_t i = 0; i < nHeads; ++i) Llm_Rope(q.data() + i * headDim, headDim, t, m.ropeBase, m.ropeInterleaved);
            for (uint32_t i = 0; i < nKvHeads; ++i) Llm_Rope(k.data() + i * headDim, headDim, t, m.ropeBase, m.ropeInterleaved);

            for (uint32_t i = 0; i < nHeads * headDim; ++i) lc.q[static_cast<size_t>(t) * nHeads * headDim + i] = q[i];
            for (uint32_t i = 0; i < kvDim; ++i) {
                lc.k[static_cast<size_t>(t) * kvDim + i] = k[i];   // after RoPE
                lc.v[static_cast<size_t>(t) * kvDim + i] = v[i];   // raw
            }

            // Grouped-query attention: two query heads share one cached key/value head. This position attends over
            // positions 0..t, whose rows the cache itself holds, so no kv cache is involved.
            for (uint32_t hq = 0; hq < nHeads; ++hq) {
                const uint32_t kvh = hq / headsPerKv;
                const float* qh = q.data() + hq * headDim;
                float* s = lc.s.data() + (static_cast<size_t>(t) * nHeads + hq) * (T + 1);
                for (uint32_t p = 0; p <= t; ++p) {
                    const float* kh = lc.k.data() + static_cast<size_t>(p) * kvDim + kvh * headDim;
                    float acc = 0.0f;
                    for (uint32_t d = 0; d < headDim; ++d) acc += qh[d] * kh[d];
                    s[p] = acc * attnScale;
                }
                Llm_Softmax(s, t + 1);
                // One head's weighted sum of the values; the row is written straight out of the accumulator.
                float* out = lc.attnOut.data() + static_cast<size_t>(t) * nHeads * headDim + hq * headDim;
                for (uint32_t d = 0; d < headDim; ++d) out[d] = 0.0f;
                for (uint32_t p = 0; p <= t; ++p) {
                    const float* vh = lc.v.data() + static_cast<size_t>(p) * kvDim + kvh * headDim;
                    for (uint32_t d = 0; d < headDim; ++d) out[d] += s[p] * vh[d];
                }
            }

            // Output projection plus the residual add, slot 3 (o).
            const float* attnOut = lc.attnOut.data() + static_cast<size_t>(t) * nHeads * headDim;
            std::vector<float> o(hidden);
            Llm_MatVec(layer.o, kLlmPathRef, attnOut, o.data());
            TrainLoraFwd(st.layers[l][3], st.scale, attnOut, o.data());
            for (uint32_t i = 0; i < hidden; ++i) h[i] += o[i] * m.residScale;
            for (uint32_t i = 0; i < hidden; ++i) lc.hAttn[static_cast<size_t>(t) * hidden + i] = h[i];

            // FFN: slot 4 gate, slot 5 up, the SiLU gate, then slot 6 down and the second residual add.
            Llm_RmsNorm(h.data(), layer.ffnNorm.data(), hidden, m.eps, xn.data());
            for (uint32_t i = 0; i < hidden; ++i) lc.xf[static_cast<size_t>(t) * hidden + i] = xn[i];
            std::vector<float> g(ffn), u(ffn), a(ffn);
            Llm_MatVec(layer.gate, kLlmPathRef, xn.data(), g.data());
            TrainLoraFwd(st.layers[l][4], st.scale, xn.data(), g.data());
            Llm_MatVec(layer.up, kLlmPathRef, xn.data(), u.data());
            TrainLoraFwd(st.layers[l][5], st.scale, xn.data(), u.data());
            for (uint32_t i = 0; i < ffn; ++i) a[i] = Llm_Silu(g[i]) * u[i];
            for (uint32_t i = 0; i < ffn; ++i) {
                lc.g[static_cast<size_t>(t) * ffn + i] = g[i];
                lc.u[static_cast<size_t>(t) * ffn + i] = u[i];
                lc.a[static_cast<size_t>(t) * ffn + i] = a[i];
            }
            std::vector<float> dn(hidden);
            Llm_MatVec(layer.down, kLlmPathRef, a.data(), dn.data());
            TrainLoraFwd(st.layers[l][6], st.scale, a.data(), dn.data());
            for (uint32_t i = 0; i < hidden; ++i) h[i] += dn[i] * m.residScale;
            for (uint32_t i = 0; i < hidden; ++i) lc.hOut[static_cast<size_t>(t) * hidden + i] = h[i];
        }

        // Head: the out-normed residual, then the head mat-vec, undone by logitScale when the model carries one.
        Llm_RmsNorm(h.data(), m.outNorm.data(), hidden, m.eps, xn.data());
        for (uint32_t i = 0; i < hidden; ++i) cache->xHead[static_cast<size_t>(t) * hidden + i] = xn[i];
        Llm_MatVec(m.head, kLlmPathRef, xn.data(), cache->logits.data() + static_cast<size_t>(t) * m.vocab);
        if (m.logitScale != 0.0f) {
            for (uint32_t vix = 0; vix < m.vocab; ++vix) {
                cache->logits[static_cast<size_t>(t) * m.vocab + vix] /= m.logitScale;
            }
        }
    }

    cache->ok = true;
    return true;
}

// Backward of y += scale*B(A x). dx (length inDim), ga (rank*inDim), gb (outDim*rank) are all accumulated with +=.
static void TrainLoraGrad(const LlmTrainMat& m, float scale, const float* x, const float* dy, float* dx, float* ga, float* gb) {
    // t[i] = row i of A dotted with x.
    std::vector<float> t(m.rank);
    for (uint32_t i = 0; i < m.rank; ++i) {
        float acc = 0.0f;
        for (uint32_t c = 0; c < m.inDim; ++c) acc += m.a[static_cast<size_t>(i) * m.inDim + c] * x[c];
        t[i] = acc;
    }
    // e[i] = column i of B dotted with dy. Length rank, not outDim.
    std::vector<float> e(m.rank);
    for (uint32_t i = 0; i < m.rank; ++i) {
        float acc = 0.0f;
        for (uint32_t o = 0; o < m.outDim; ++o) acc += m.b[static_cast<size_t>(o) * m.rank + i] * dy[o];
        e[i] = acc;
    }
    // gb[o*rank + i] += scale * dy[o] * t[i]
    for (uint32_t o = 0; o < m.outDim; ++o) {
        for (uint32_t i = 0; i < m.rank; ++i) {
            gb[static_cast<size_t>(o) * m.rank + i] += scale * dy[o] * t[i];
        }
    }
    // ga[i*inDim + c] += scale * e[i] * x[c]
    for (uint32_t i = 0; i < m.rank; ++i) {
        for (uint32_t c = 0; c < m.inDim; ++c) {
            ga[static_cast<size_t>(i) * m.inDim + c] += scale * e[i] * x[c];
        }
    }
    // dx[c] += scale * sum over i of m.a[i*inDim + c] * e[i], i ascending.
    for (uint32_t c = 0; c < m.inDim; ++c) {
        float acc = 0.0f;
        for (uint32_t i = 0; i < m.rank; ++i) {
            acc += m.a[static_cast<size_t>(i) * m.inDim + c] * e[i];
        }
        dx[c] += scale * acc;
    }
}

// Backward of Llm_RmsNorm (y = w * x * r, r = 1/sqrt(mean(x^2) + eps)): dx (length n) accumulates, dw (length n)
// accumulates too and may be nullptr.
static void TrainRmsNormGrad(const float* x, const float* w, uint32_t n, float eps, const float* dy, float* dx, float* dw) {
    float sumsq = 0.0f;
    for (uint32_t i = 0; i < n; ++i) sumsq += x[i] * x[i];
    const float r = 1.0f / sqrtf(sumsq / static_cast<float>(n) + eps);
    std::vector<float> g(n);
    for (uint32_t i = 0; i < n; ++i) g[i] = dy[i] * w[i];
    float s = 0.0f;
    for (uint32_t i = 0; i < n; ++i) s += g[i] * x[i];
    for (uint32_t i = 0; i < n; ++i) dx[i] += r * g[i] - x[i] * r * r * r * s / static_cast<float>(n);
    if (dw != nullptr) {
        for (uint32_t i = 0; i < n; ++i) dw[i] += dy[i] * x[i] * r;
    }
}

// In-place per-head RMSNorm backward: TrainRmsNormGrad ACCUMULATES into dx, so d (holding dy) is moved through a zeroed temp
// and overwritten with the true dx. Frozen norm weights, so no dw.
static void TrainHeadNormBack(const float* x, const float* w, uint32_t n, float eps, float* d) {
    std::vector<float> dx(n, 0.0f);
    TrainRmsNormGrad(x, w, n, eps, d, dx.data(), nullptr);
    for (uint32_t i = 0; i < n; ++i) d[i] = dx[i];
}

// Backward of y = W x w.r.t. x: dx (length w.rowLen) accumulates W^T dy. Rows are read with Llm_DequantRow exactly
// as the Llm_MatVec reference path (llm_model.cpp lines 48-56) reads them.
static void TrainMatVecGradT(const LlmMat& w, const float* dy, float* dx) {
    std::vector<float> row(w.rowLen);
    for (uint64_t r = 0; r < w.rows; ++r) {
        Llm_DequantRow(w.quant, w.data + r * w.rowBytes, w.rowLen, row.data());
        const float d = dy[r];
        for (uint64_t i = 0; i < w.rowLen; ++i) dx[i] += d * row[i];
    }
}

static void TrainFfnHalfBackward(const LlmModel& m, const LlmTrainState& st, uint32_t l, const LlmTrainLayerCache& lc, size_t t, const float* dhOut, float* dx, LlmTrainGrads* grads) {
    const uint32_t H = m.hidden;
    const uint32_t F = m.ffn;
    const LlmLayer& layer = m.layers[l];
    const float* ph = lc.hAttn.data() + t * H;
    const float* pxf = lc.xf.data() + t * H;
    const float* pg = lc.g.data() + t * F;
    const float* pu = lc.u.data() + t * F;
    const float* pa = lc.a.data() + t * F;
    std::vector<float> ddn(H);
    for (uint32_t i = 0; i < H; ++i) ddn[i] = m.residScale * dhOut[i];
    std::vector<float> dA(F, 0.0f);
    {
        const LlmTrainMat& m6 = st.layers[l][6];
        std::vector<float> ga6(m6.a.size(), 0.0f), gb6(m6.b.size(), 0.0f);
        TrainLoraGrad(m6, st.scale, pa, ddn.data(), dA.data(), ga6.data(), gb6.data());
        TrainMatVecGradT(layer.down, ddn.data(), dA.data());
        if (grads != nullptr) { for (size_t i = 0; i < ga6.size(); ++i) grads->layers[l][6].ga[i] += ga6[i]; for (size_t i = 0; i < gb6.size(); ++i) grads->layers[l][6].gb[i] += gb6[i]; }
    }
    std::vector<float> dg(F), du(F);
    for (uint32_t i = 0; i < F; ++i) {
        float sg = 1.0f / (1.0f + expf(-pg[i]));
        dg[i] = dA[i] * pu[i] * sg * (1.0f + pg[i] * (1.0f - sg));
        du[i] = dA[i] * pg[i] * sg;
    }
    std::vector<float> dxf(H, 0.0f);
    {
        const LlmTrainMat& m4 = st.layers[l][4];
        std::vector<float> ga4(m4.a.size(), 0.0f), gb4(m4.b.size(), 0.0f);
        TrainLoraGrad(m4, st.scale, pxf, dg.data(), dxf.data(), ga4.data(), gb4.data());
        TrainMatVecGradT(layer.gate, dg.data(), dxf.data());
        if (grads != nullptr) { for (size_t i = 0; i < ga4.size(); ++i) grads->layers[l][4].ga[i] += ga4[i]; for (size_t i = 0; i < gb4.size(); ++i) grads->layers[l][4].gb[i] += gb4[i]; }
    }
    {
        const LlmTrainMat& m5 = st.layers[l][5];
        std::vector<float> ga5(m5.a.size(), 0.0f), gb5(m5.b.size(), 0.0f);
        TrainLoraGrad(m5, st.scale, pxf, du.data(), dxf.data(), ga5.data(), gb5.data());
        TrainMatVecGradT(layer.up, du.data(), dxf.data());
        if (grads != nullptr) { for (size_t i = 0; i < ga5.size(); ++i) grads->layers[l][5].ga[i] += ga5[i]; for (size_t i = 0; i < gb5.size(); ++i) grads->layers[l][5].gb[i] += gb5[i]; }
    }
    for (uint32_t i = 0; i < H; ++i) dx[i] += dhOut[i];
    TrainRmsNormGrad(ph, layer.ffnNorm.data(), H, m.eps, dxf.data(), dx, nullptr);
}

// In-place transpose of Llm_Rope (llm_model.cpp:113-131): backward = forward rotation with s negated.
[[maybe_unused]] static void TrainRopeGrad(float* v, uint32_t headDim, uint32_t pos, float base, bool interleaved) {
    const uint32_t half = headDim / 2;
    for (uint32_t i = 0; i < half; ++i) {
        const float freq = powf(base, -(2.0f * (float)i) / (float)headDim);
        const float theta = (float)pos * freq;
        const float c = cosf(theta);
        const float s = sinf(theta);
        const uint32_t i0 = interleaved ? 2 * i : i;
        const uint32_t i1 = interleaved ? 2 * i + 1 : i + half;
        const float y0 = v[i0];
        const float y1 = v[i1];
        v[i0] = y0 * c + y1 * s;
        v[i1] = -y0 * s + y1 * c;
    }
}

// Backward of Llm_Softmax (llm_model.cpp:133-146) for one row; dS is written, not accumulated.
[[maybe_unused]] static void TrainSoftmaxGrad(const float* p, const float* dP, float* dS, uint32_t n) {
    float dot = 0.0f;
    for (uint32_t i = 0; i < n; ++i) dot += p[i] * dP[i];
    for (uint32_t i = 0; i < n; ++i) dS[i] = p[i] * (dP[i] - dot);
}

// Backward of one layer's attention half over all T positions; hIn the raw pre-norm residual rows [T*hidden], dhAttn the per-position upstream gradients, dx zeroed by the caller and accumulated into.
[[maybe_unused]] static bool TrainAttnSeqBackward(const LlmModel& m, const LlmTrainState& st, uint32_t l, const LlmTrainLayerCache& lc, const float* hIn, const float* dhAttn, float* dx, LlmTrainGrads* grads) {
    const uint32_t H = m.hidden;
    const uint32_t D = m.headDim;
    const uint32_t nHeads = m.nHeads;
    const uint32_t nKvHeads = m.nKvHeads;
    const uint32_t headsPerKv = nHeads / nKvHeads;
    const uint32_t kvDim = nKvHeads * D;
    const uint32_t T = static_cast<uint32_t>(lc.hAttn.size() / H);
    const float attnScale = m.attnScale > 0.0f ? m.attnScale : 1.0f / sqrtf(static_cast<float>(D));
    const LlmLayer& layer = m.layers[l];

    // Buffers allocated once for the sequence. dkAcc/dvAcc accumulate every query's gradient for each cached row.
    std::vector<float> dkAcc(static_cast<size_t>(T) * kvDim, 0.0f);
    std::vector<float> dvAcc(static_cast<size_t>(T) * kvDim, 0.0f);
    std::vector<float> dxn(static_cast<size_t>(T) * H, 0.0f);
    std::vector<float> dq(nHeads * D);
    std::vector<float> dAO(nHeads * D);
    std::vector<float> dO(H);
    std::vector<float> dP(T);
    std::vector<float> dS(T);

    // Pass 1: output projection and attention scores backward per query position.
    for (uint32_t t = 0; t < T; ++t) {
        std::fill(dq.begin(), dq.end(), 0.0f);
        std::fill(dAO.begin(), dAO.end(), 0.0f);
        for (uint32_t i = 0; i < H; ++i) dO[i] = m.residScale * dhAttn[static_cast<size_t>(t) * H + i];
        {
            const LlmTrainMat& m3 = st.layers[l][3];
            std::vector<float> ga3(m3.a.size(), 0.0f), gb3(m3.b.size(), 0.0f);
            TrainLoraGrad(m3, st.scale, lc.attnOut.data() + static_cast<size_t>(t) * nHeads * D, dO.data(), dAO.data(), ga3.data(), gb3.data());
            TrainMatVecGradT(layer.o, dO.data(), dAO.data());
            if (grads != nullptr) { for (size_t i = 0; i < ga3.size(); ++i) grads->layers[l][3].ga[i] += ga3[i]; for (size_t i = 0; i < gb3.size(); ++i) grads->layers[l][3].gb[i] += gb3[i]; }
        }

        for (uint32_t hq = 0; hq < nHeads; ++hq) {
            const uint32_t kvh = hq / headsPerKv;
            for (uint32_t p = 0; p <= t; ++p) {
                const float* vh = lc.v.data() + static_cast<size_t>(p) * kvDim + kvh * D;
                float acc = 0.0f;
                for (uint32_t d = 0; d < D; ++d) acc += dAO[hq * D + d] * vh[d];
                dP[p] = acc;
            }
            const float* ph = lc.s.data() + (static_cast<size_t>(t) * nHeads + hq) * (T + 1);
            const float* qh = lc.q.data() + (static_cast<size_t>(t) * nHeads + hq) * D;
            TrainSoftmaxGrad(ph, dP.data(), dS.data(), t + 1);
            for (uint32_t p = 0; p <= t; ++p) {
                const float ds = dS[p] * attnScale;
                float* dkd = dkAcc.data() + static_cast<size_t>(p) * kvDim + kvh * D;
                float* dvd = dvAcc.data() + static_cast<size_t>(p) * kvDim + kvh * D;
                for (uint32_t d = 0; d < D; ++d) {
                    dq[hq * D + d] += ds * lc.k[static_cast<size_t>(p) * kvDim + kvh * D + d];
                    dkd[d] += ds * qh[d];
                    dvd[d] += ph[p] * dAO[hq * D + d];
                }
            }
        }

        for (uint32_t i = 0; i < nHeads; ++i) TrainRopeGrad(dq.data() + i * D, D, t, m.ropeBase, m.ropeInterleaved);

        // Per-head QK-norm backward (mirrors the forward's per-head norm): dq/dk hold post-RoPE grads; undo the norm against the cached pre-norm rows in place (norm weights are frozen).
        if (!layer.qNorm.empty()) { for (uint32_t i = 0; i < nHeads; ++i) TrainHeadNormBack(lc.qPre.data() + static_cast<size_t>(t) * nHeads * D + i * D, layer.qNorm.data(), D, m.eps, dq.data() + i * D); }

        float* dxnt = dxn.data() + static_cast<size_t>(t) * H;
        {
            const LlmTrainMat& m0 = st.layers[l][0];
            std::vector<float> ga0(m0.a.size(), 0.0f), gb0(m0.b.size(), 0.0f);
            TrainLoraGrad(m0, st.scale, lc.xn.data() + static_cast<size_t>(t) * H, dq.data(), dxnt, ga0.data(), gb0.data());
            TrainMatVecGradT(layer.q, dq.data(), dxnt);
            if (grads != nullptr) { for (size_t i = 0; i < ga0.size(); ++i) grads->layers[l][0].ga[i] += ga0[i]; for (size_t i = 0; i < gb0.size(); ++i) grads->layers[l][0].gb[i] += gb0[i]; }
        }
    }

    // Pass 2: undo RoPE on every cached K row, then propagate both K and V adapter gradients into dxn.
    for (uint32_t p = 0; p < T; ++p) {
        for (uint32_t i = 0; i < nKvHeads; ++i) TrainRopeGrad(dkAcc.data() + static_cast<size_t>(p) * kvDim + i * D, D, p, m.ropeBase, m.ropeInterleaved);
        if (!layer.kNorm.empty()) { for (uint32_t i = 0; i < nKvHeads; ++i) TrainHeadNormBack(lc.kPre.data() + static_cast<size_t>(p) * kvDim + i * D, layer.kNorm.data(), D, m.eps, dkAcc.data() + static_cast<size_t>(p) * kvDim + i * D); }
        for (uint32_t s = 1; s <= 2; ++s) {
            float* row = (s == 1 ? dkAcc.data() : dvAcc.data()) + static_cast<size_t>(p) * kvDim;
            std::vector<float> dz(H, 0.0f);
            const LlmTrainMat& ms = st.layers[l][s];
            std::vector<float> gas(ms.a.size(), 0.0f), gbs(ms.b.size(), 0.0f);
            TrainLoraGrad(ms, st.scale, lc.xn.data() + static_cast<size_t>(p) * H, row, dz.data(), gas.data(), gbs.data());
            TrainMatVecGradT(s == 1 ? layer.k : layer.v, row, dz.data());
            if (grads != nullptr) { for (size_t i = 0; i < gas.size(); ++i) grads->layers[l][s].ga[i] += gas[i]; for (size_t i = 0; i < gbs.size(); ++i) grads->layers[l][s].gb[i] += gbs[i]; }
            for (uint32_t i = 0; i < H; ++i) dxn[static_cast<size_t>(p) * H + i] += dz[i];
        }
    }

    // Residual path: the direct dOut add, then the attn-norm backward. TrainRmsNormGrad takes the PRE-norm row, so
    // x is the raw residual row h, not the cached normed row (forward line 188).
    for (uint32_t t = 0; t < T; ++t) {
        TrainRmsNormGrad(hIn + static_cast<size_t>(t) * H, layer.attnNorm.data(), H, m.eps, dxn.data() + static_cast<size_t>(t) * H, dx + static_cast<size_t>(t) * H, nullptr);
        for (uint32_t i = 0; i < H; ++i) dx[static_cast<size_t>(t) * H + i] += dhAttn[static_cast<size_t>(t) * H + i];
    }
    return true;
}

// Full backward of Llm_TrainForward: the mean next-token cross-entropy over the positions where mask[t] != 0 and
// t + 1 < T (the last position has no next token). dlogits[t] = (softmax(logits[t]) - onehot(tokens[t+1])) / N
// times the forward's logitScale chain factor (the forward divides the raw logits by logitScale when it is
// nonzero), then the m.head backward, then the outNorm RMSNorm backward whose PRE-norm row is the last layer's
// hOut[t]. Then the layer loop down to l = 0: TrainFfnHalfBackward per position, then ONE TrainAttnSeqBackward
// per layer over all positions; the attn half's dx becomes layer l-1's dIn, and l = 0's dIn (w.r.t. the
// embeddings) is dropped. Only LoRA slot grads are accumulated; the caller pre-sizes
// grads->layers[l][s].ga/.gb. Returns false with grads untouched on bad input, or when
// the model has no layers, or a masked position's next token lies outside [0, vocab): a negative target wraps
// to a huge uint32_t, so negatives are rejected too. N == 0 returns true with grads untouched.
bool Llm_TrainBackward(const LlmModel& m, const LlmTrainState& st, const std::vector<int32_t>& tokens, const LlmTrainCache& c, const std::vector<uint8_t>& mask, LlmTrainGrads* grads) {
    if (grads == nullptr || !c.ok || m.nLayers == 0 || tokens.empty() || tokens.size() != c.T || mask.size() != tokens.size()) return false;
    const uint32_t T = static_cast<uint32_t>(tokens.size());
    const uint32_t H = m.hidden;
    const uint32_t V = m.vocab;
    uint32_t N = 0;
    for (uint32_t t = 0; t < T; ++t) {
        if (mask[t] != 0 && t + 1 < T) ++N;
    }
    if (N == 0) return true;

    for (uint32_t t = 0; t + 1 < T; ++t) {
        if (mask[t] != 0 && static_cast<uint32_t>(tokens[t + 1]) >= V) return false;
    }

    // Head backward, one position at a time: dxh zeroed then accumulated by TrainMatVecGradT, and the outNorm
    // backward accumulates into the dIn row (the gradient w.r.t. the last layer's output hOut[t]).
    const float scaleFac = (m.logitScale != 0.0f) ? (1.0f / m.logitScale) : 1.0f;
    std::vector<float> dIn(static_cast<size_t>(T) * H, 0.0f);
    std::vector<float> p(V), dl(V), dxh(H);
    for (uint32_t t = 0; t < T; ++t) {
        std::fill(dxh.begin(), dxh.end(), 0.0f);
        if (mask[t] != 0 && t + 1 < T) {
            const float* lg = c.logits.data() + static_cast<size_t>(t) * V;
            for (uint32_t v = 0; v < V; ++v) p[v] = lg[v];
            Llm_Softmax(p.data(), V);
            const uint32_t target = static_cast<uint32_t>(tokens[t + 1]);
            for (uint32_t v = 0; v < V; ++v) {
                const float ind = (v == target) ? 1.0f : 0.0f;
                dl[v] = ((p[v] - ind) / static_cast<float>(N)) * scaleFac;
            }
            TrainMatVecGradT(m.head, dl.data(), dxh.data());
        }
        TrainRmsNormGrad(c.layers[m.nLayers - 1].hOut.data() + static_cast<size_t>(t) * H, m.outNorm.data(), H, m.eps, dxh.data(), dIn.data() + static_cast<size_t>(t) * H, nullptr);
    }

    // Layer loop, last layer first. dhAttn (the FFN half's dx rows) and dNext (the attn half's dx, zeroed by the
    // caller because TrainAttnSeqBackward accumulates) are per-layer scratch; dNext becomes dIn for layer l-1.
    std::vector<float> dhAttn(static_cast<size_t>(T) * H, 0.0f);
    std::vector<float> dNext(static_cast<size_t>(T) * H, 0.0f);
    for (uint32_t l = m.nLayers; l-- > 0; ) {
        const LlmTrainLayerCache& lc = c.layers[l];
        std::fill(dhAttn.begin(), dhAttn.end(), 0.0f);
        for (uint32_t t = 0; t < T; ++t) {
            TrainFfnHalfBackward(m, st, l, lc, t, dIn.data() + static_cast<size_t>(t) * H, dhAttn.data() + static_cast<size_t>(t) * H, grads);
        }
        std::fill(dNext.begin(), dNext.end(), 0.0f);
        const float* hIn = (l == 0) ? c.emb.data() : c.layers[l - 1].hOut.data();
        if (!TrainAttnSeqBackward(m, st, l, lc, hIn, dhAttn.data(), dNext.data(), grads)) return false;
        dIn.swap(dNext);
    }
    return true;
}

// ---- Llm_TrainStep ----

bool Llm_TrainStep(const LlmModel& m, LlmTrainState& st, const std::vector<int32_t>& tokens,
                   const std::vector<uint8_t>& mask, float lr, double* lossOut) {
    // 1. Validate
    if (lossOut == nullptr) return false;
    if (m.nLayers == 0) return false;
    if (tokens.empty()) return false;
    if (mask.size() != tokens.size()) return false;
    for (int32_t tok : tokens) {
        if (tok < 0 || tok >= (int32_t)m.vocab) return false;
    }
    if (tokens.size() > m.ctx) return false;
    if (lr <= 0.0f || !std::isfinite(lr)) return false;

    // 2. Forward
    LlmKv kv{};
    LlmTrainCache cache;
    if (!Llm_TrainForward(m, st, &kv, tokens, &cache)) return false;

    // 3. Compute loss over masked positions
    const size_t T = tokens.size();
    size_t N = 0;
    for (size_t t = 0; t + 1 < T; ++t) {
        if (mask[t] != 0) ++N;
    }
    if (N == 0) {
        *lossOut = 0.0;
        return true;
    }
    double sum = 0;
    for (size_t t = 0; t + 1 < T; ++t) {
        if (mask[t] != 0) {
            sum += Llm_TrainCrossEntropy(&cache.logits[(size_t)t * m.vocab], m.vocab, tokens[t + 1]);
        }
    }
    // 4. Allocate gradients and backward
    LlmTrainGrads grads;
    grads.layers.resize(m.nLayers);
    for (uint32_t l = 0; l < m.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            uint32_t inDim = 0, outDim = 0;
            TrainSlotDims(s, m, &inDim, &outDim);
            grads.layers[l][s].ga.assign((size_t)st.rank * inDim, 0.0f);
            grads.layers[l][s].gb.assign((size_t)outDim * st.rank, 0.0f);
        }
    }
    if (!Llm_TrainBackward(m, st, tokens, cache, mask, &grads)) return false;

    // 5. Adam update
    st.t += 1;
    const uint64_t t = st.t;
    for (uint32_t l = 0; l < m.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            LlmTrainMat& mat = st.layers[l][s];
            Llm_TrainAdam(mat.a, grads.layers[l][s].ga, mat.ma, mat.va, t, lr);
            Llm_TrainAdam(mat.b, grads.layers[l][s].gb, mat.mb, mat.vb, t, lr);
        }
    }

    // 6. Output loss
    *lossOut = sum / (double)N;
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3205): the loss and the optimizer step against hand-computed values ----
#include <gtest/gtest.h>
#include "llm/llm_convert.h"
#include "llm/llm_lora.h"
#include "llm/llm_format.h"
#include <cstdio>

// Backward of one layer's attention half (forward lines 187-255); hRow is the raw residual row h at position t,
// the attn-norm input the cache does not store.
static bool TrainAttnHalfBackward(const LlmModel& m, const LlmTrainState& st, uint32_t l, const LlmTrainLayerCache& lc, size_t t, const float* hRow, const float* dhOut, float* dx, LlmTrainGrads* grads) {
    const uint32_t H = m.hidden;
    const uint32_t D = m.headDim;
    const uint32_t nHeads = m.nHeads;
    const uint32_t nKvHeads = m.nKvHeads;
    const uint32_t headsPerKv = nHeads / nKvHeads;
    const uint32_t kvDim = nKvHeads * D;
    const uint32_t T = static_cast<uint32_t>(lc.hAttn.size() / H);
    const float attnScale = m.attnScale > 0.0f ? m.attnScale : 1.0f / sqrtf(static_cast<float>(D));
    const LlmLayer& layer = m.layers[l];

    // Output projection plus the residual add: dO scales with residScale; the slot-3 adapter and layer.o share dAO.
    std::vector<float> dO(H);
    for (uint32_t i = 0; i < H; ++i) dO[i] = m.residScale * dhOut[i];
    std::vector<float> dAO(nHeads * D, 0.0f);
    {
        const LlmTrainMat& m3 = st.layers[l][3];
        std::vector<float> ga3(m3.a.size(), 0.0f), gb3(m3.b.size(), 0.0f);
        TrainLoraGrad(m3, st.scale, lc.attnOut.data() + t * nHeads * D, dO.data(), dAO.data(), ga3.data(), gb3.data());
        TrainMatVecGradT(layer.o, dO.data(), dAO.data());
        if (grads != nullptr) { for (size_t i = 0; i < ga3.size(); ++i) grads->layers[l][3].ga[i] += ga3[i]; for (size_t i = 0; i < gb3.size(); ++i) grads->layers[l][3].gb[i] += gb3[i]; }
    }

    // Attention scores over positions 0..t per query head: dP from the cached v rows, softmax backward into dS,
    // then dq/dk/dv. dv reads the cached probabilities; q rows are post-RoPE, so dq must undo RoPE after.
    std::vector<float> dq(nHeads * D, 0.0f);
    std::vector<float> dk((t + 1) * kvDim, 0.0f);
    std::vector<float> dv((t + 1) * kvDim, 0.0f);
    std::vector<float> dP(t + 1);
    std::vector<float> dS(t + 1);
    for (uint32_t hq = 0; hq < nHeads; ++hq) {
        const uint32_t kvh = hq / headsPerKv;
        const float* ph = lc.s.data() + (t * nHeads + hq) * (T + 1);
        const float* qh = lc.q.data() + (t * nHeads + hq) * D;
        for (uint32_t p = 0; p <= static_cast<uint32_t>(t); ++p) {
            const float* vh = lc.v.data() + static_cast<size_t>(p) * kvDim + kvh * D;
            float acc = 0.0f;
            for (uint32_t d = 0; d < D; ++d) acc += dAO[hq * D + d] * vh[d];
            dP[p] = acc;
        }
        TrainSoftmaxGrad(ph, dP.data(), dS.data(), t + 1);
        for (uint32_t p = 0; p <= static_cast<uint32_t>(t); ++p) {
            const float ds = dS[p] * attnScale;
            float* dkd = dk.data() + static_cast<size_t>(p) * kvDim + kvh * D;
            float* dvd = dv.data() + static_cast<size_t>(p) * kvDim + kvh * D;
            for (uint32_t d = 0; d < D; ++d) {
                dq[hq * D + d] += ds * lc.k[static_cast<size_t>(p) * kvDim + kvh * D + d];
                dkd[d] += ds * qh[d];
                dvd[d] += ph[p] * dAO[hq * D + d];
            }
        }
    }

    // RoPE undo: the cached k and q rows were rotated in the forward, so rotate their gradients back in place.
    for (uint32_t p = 0; p <= static_cast<uint32_t>(t); ++p) {
        for (uint32_t i = 0; i < nKvHeads; ++i) TrainRopeGrad(dk.data() + p * kvDim + i * D, D, p, m.ropeBase, m.ropeInterleaved);
    }
    for (uint32_t i = 0; i < nHeads; ++i) TrainRopeGrad(dq.data() + i * D, D, static_cast<uint32_t>(t), m.ropeBase, m.ropeInterleaved);

    // Per-head QK-norm backward (mirrors the forward's per-head norm): dq/dk hold post-RoPE grads; undo the norm against the cached pre-norm rows in place (norm weights are frozen).
    if (!layer.qNorm.empty()) { for (uint32_t i = 0; i < nHeads; ++i) TrainHeadNormBack(lc.qPre.data() + static_cast<size_t>(t) * nHeads * D + i * D, layer.qNorm.data(), D, m.eps, dq.data() + i * D); }
    if (!layer.kNorm.empty()) { for (uint32_t p = 0; p <= static_cast<uint32_t>(t); ++p) { for (uint32_t i = 0; i < nKvHeads; ++i) TrainHeadNormBack(lc.kPre.data() + static_cast<size_t>(p) * kvDim + i * D, layer.kNorm.data(), D, m.eps, dk.data() + static_cast<size_t>(p) * kvDim + i * D); } }

    // The three q/k/v slots all read the same position-t normed row; rows p<t feed position p's own backward call.
    const float* pXn = lc.xn.data() + t * H;
    std::vector<float> dXn(H, 0.0f);
    {
        const LlmTrainMat& m0 = st.layers[l][0];
        std::vector<float> ga0(m0.a.size(), 0.0f), gb0(m0.b.size(), 0.0f);
        TrainLoraGrad(m0, st.scale, pXn, dq.data(), dXn.data(), ga0.data(), gb0.data());
        TrainMatVecGradT(layer.q, dq.data(), dXn.data());
        if (grads != nullptr) { for (size_t i = 0; i < ga0.size(); ++i) grads->layers[l][0].ga[i] += ga0[i]; for (size_t i = 0; i < gb0.size(); ++i) grads->layers[l][0].gb[i] += gb0[i]; }
    }
    for (uint32_t p = 0; p <= static_cast<uint32_t>(t); ++p) {
        const float* xk = lc.xn.data() + p * H;
        for (uint32_t s = 1; s <= 2; ++s) {
            float* row = (s == 1 ? dk.data() : dv.data()) + p * kvDim;
            std::vector<float> dz(H, 0.0f);
            const LlmTrainMat& ms = st.layers[l][s];
            std::vector<float> gas(ms.a.size(), 0.0f), gbs(ms.b.size(), 0.0f);
            TrainLoraGrad(ms, st.scale, xk, row, dz.data(), gas.data(), gbs.data());
            TrainMatVecGradT(s == 1 ? layer.k : layer.v, row, dz.data());
            if (grads != nullptr) { for (size_t i = 0; i < gas.size(); ++i) grads->layers[l][s].ga[i] += gas[i]; for (size_t i = 0; i < gbs.size(); ++i) grads->layers[l][s].gb[i] += gbs[i]; }
            if (p == static_cast<uint32_t>(t)) {
                for (uint32_t i = 0; i < H; ++i) dXn[i] += dz[i];
            }
        }
    }

    // Residual path: the direct dOut add, then the attn-norm backward. TrainRmsNormGrad takes the PRE-norm row, so
    // x is the raw residual row h, not the cached normed row (forward line 188).
    for (uint32_t i = 0; i < H; ++i) dx[i] += dhOut[i];
    TrainRmsNormGrad(hRow, layer.attnNorm.data(), H, m.eps, dXn.data(), dx, nullptr);
    return true;
}

// Float replay of Llm_TrainForward's layer-0 attention half (lines 167-255), over T = tokens.size() positions and the
// same op order, so a finite-difference check has something to compare the analytic gradient against. Synth_Rbm carries
// no attention bias, but the QK norms may be set by a test, so qPre/kPre cache the pre-norm rows when layer qNorm/kNorm
// are non-empty. Layer 0 reads the embedding, hence the dequant of each token row here; hIn receives the RAW pre-norm
// residual row h, which the cache does not store.
[[maybe_unused]] static void AttnTestReplay(const LlmModel& m, const LlmTrainState& st, const std::vector<int32_t>& tokens, LlmTrainLayerCache* lc, std::vector<float>* hIn) {
    const uint32_t H = m.hidden;
    const uint32_t D = m.headDim;
    const uint32_t nHeads = m.nHeads;
    const uint32_t nKvHeads = m.nKvHeads;
    const uint32_t headsPerKv = nHeads / nKvHeads;
    const uint32_t kvDim = nKvHeads * D;
    const uint32_t T = static_cast<uint32_t>(tokens.size());
    const LlmLayer& layer = m.layers[0];
    // 0.0f keeps the same 0/1 choice Llm_Softmax makes over equal scores, so the probabilities stay bit-identical.
    const float attnScale = m.attnScale > 0.0f ? m.attnScale : 1.0f / sqrtf(static_cast<float>(D));

    lc->xn.assign(static_cast<size_t>(T) * H, 0.0f);
    lc->q.assign(static_cast<size_t>(T) * nHeads * D, 0.0f);
    lc->k.assign(static_cast<size_t>(T) * kvDim, 0.0f);
    lc->v.assign(static_cast<size_t>(T) * kvDim, 0.0f);
    lc->s.assign(static_cast<size_t>(T) * nHeads * (T + 1), 0.0f);
    lc->attnOut.assign(static_cast<size_t>(T) * nHeads * D, 0.0f);
    lc->hAttn.assign(static_cast<size_t>(T) * H, 0.0f);
    if (!layer.qNorm.empty()) lc->qPre.assign(static_cast<size_t>(T) * nHeads * D, 0.0f);
    if (!layer.kNorm.empty()) lc->kPre.assign(static_cast<size_t>(T) * kvDim, 0.0f);
    hIn->assign(static_cast<size_t>(T) * H, 0);

    // Scratch reused by every position: h the running residual, xn the normed row, q/k/v the three projections.
    std::vector<float> h(H), xn(H), q(nHeads * D), k(kvDim), v(kvDim);
    for (uint32_t t = 0; t < T; ++t) {
        // The token id becomes the first residual state: its dequantised embedding row, scaled once.
        Llm_DequantRow(m.embd.quant, m.embd.data + static_cast<size_t>(tokens[t]) * m.embd.rowBytes, m.embd.rowLen, h.data());
        for (uint32_t i = 0; i < H; ++i) {
            h[i] *= m.embScale;
            (*hIn)[static_cast<size_t>(t) * H + i] = h[i];
        }

        // Attention: the base mat-vec, then this slot's adapter delta, slot order 0 q, 1 k, 2 v (llm_lora.h line 9).
        Llm_RmsNorm(h.data(), layer.attnNorm.data(), H, m.eps, xn.data());
        for (uint32_t i = 0; i < H; ++i) lc->xn[static_cast<size_t>(t) * H + i] = xn[i];
        Llm_MatVec(layer.q, kLlmPathRef, xn.data(), q.data());
        TrainLoraFwd(st.layers[0][0], st.scale, xn.data(), q.data());
        Llm_MatVec(layer.k, kLlmPathRef, xn.data(), k.data());
        TrainLoraFwd(st.layers[0][1], st.scale, xn.data(), k.data());
        Llm_MatVec(layer.v, kLlmPathRef, xn.data(), v.data());
        TrainLoraFwd(st.layers[0][2], st.scale, xn.data(), v.data());

        // Cache the pre-norm q/k rows (same order as the forward: after the adapter, before the QK norm).
        if (!layer.qNorm.empty()) for (uint32_t i = 0; i < nHeads * D; ++i) lc->qPre[static_cast<size_t>(t) * nHeads * D + i] = q[i];
        if (!layer.kNorm.empty()) for (uint32_t i = 0; i < kvDim; ++i) lc->kPre[static_cast<size_t>(t) * kvDim + i] = k[i];

        // Q/K norm is per head; RmsNorm must not alias its output, so each head goes through a temp buffer.
        if (!layer.qNorm.empty()) {
            std::vector<float> tmp(D);
            for (uint32_t i = 0; i < nHeads; ++i) {
                Llm_RmsNorm(q.data() + i * D, layer.qNorm.data(), D, m.eps, tmp.data());
                for (uint32_t j = 0; j < D; ++j) q[i * D + j] = tmp[j];
            }
        }
        if (!layer.kNorm.empty()) {
            std::vector<float> tmp(D);
            for (uint32_t i = 0; i < nKvHeads; ++i) {
                Llm_RmsNorm(k.data() + i * D, layer.kNorm.data(), D, m.eps, tmp.data());
                for (uint32_t j = 0; j < D; ++j) k[i * D + j] = tmp[j];
            }
        }

        // Rotate every head at this sequence position: this is where the cached q and k are stored.
        for (uint32_t i = 0; i < nHeads; ++i) Llm_Rope(q.data() + i * D, D, t, m.ropeBase, m.ropeInterleaved);
        for (uint32_t i = 0; i < nKvHeads; ++i) Llm_Rope(k.data() + i * D, D, t, m.ropeBase, m.ropeInterleaved);

        for (uint32_t i = 0; i < nHeads * D; ++i) lc->q[static_cast<size_t>(t) * nHeads * D + i] = q[i];
        for (uint32_t i = 0; i < kvDim; ++i) {
            lc->k[static_cast<size_t>(t) * kvDim + i] = k[i];   // after RoPE
            lc->v[static_cast<size_t>(t) * kvDim + i] = v[i];   // raw
        }

        // Grouped-query attention: two query heads share one cached key/value head. This position attends over
        // positions 0..t, whose rows the cache itself holds.
        for (uint32_t hq = 0; hq < nHeads; ++hq) {
            const uint32_t kvh = hq / headsPerKv;
            const float* qh = q.data() + hq * D;
            float* s = lc->s.data() + (static_cast<size_t>(t) * nHeads + hq) * (T + 1);
            for (uint32_t p = 0; p <= t; ++p) {
                const float* kh = lc->k.data() + static_cast<size_t>(p) * kvDim + kvh * D;
                float acc = 0.0f;
                for (uint32_t d = 0; d < D; ++d) acc += qh[d] * kh[d];
                s[p] = acc * attnScale;
            }
            Llm_Softmax(s, t + 1);
            // One head's weighted sum of the values; the row is written straight out of the accumulator.
            float* out = lc->attnOut.data() + static_cast<size_t>(t) * nHeads * D + hq * D;
            for (uint32_t d = 0; d < D; ++d) out[d] = 0.0f;
            for (uint32_t p = 0; p <= t; ++p) {
                const float* vh = lc->v.data() + static_cast<size_t>(p) * kvDim + kvh * D;
                for (uint32_t d = 0; d < D; ++d) out[d] += s[p] * vh[d];
            }
        }

        // Output projection plus the residual add, slot 3 (o).
        const float* attnOut = lc->attnOut.data() + static_cast<size_t>(t) * nHeads * D;
        std::vector<float> o(H);
        Llm_MatVec(layer.o, kLlmPathRef, attnOut, o.data());
        TrainLoraFwd(st.layers[0][3], st.scale, attnOut, o.data());
        for (uint32_t i = 0; i < H; ++i) h[i] += o[i] * m.residScale;
        for (uint32_t i = 0; i < H; ++i) lc->hAttn[static_cast<size_t>(t) * H + i] = h[i];
    }
}

// Double replica of AttnTestReplay's attention half at position tt alone: same op order, but every accumulator is double
// and only the reads of the float weights and inputs are cast, so roundoff dies and the derivative stays clean. It also
// replays the per-head QK norm when layer qNorm/kNorm are non-empty. All positions p <= tt are recomputed from the hIn
// rows -- rows p < tt are unperturbed, row tt is the one the caller perturbs -- and only the loss of position tt is
// returned. dhOut is the upstream gradient of the attention output row.
[[maybe_unused]] static double AttnTestLossD(const LlmModel& m, const LlmTrainState& st, const std::vector<float>& hIn, size_t tt, const float* dhOut) {
    const uint32_t H = m.hidden;
    const uint32_t D = m.headDim;
    const uint32_t nHeads = m.nHeads;
    const uint32_t nKvHeads = m.nKvHeads;
    const uint32_t headsPerKv = nHeads / nKvHeads;
    const uint32_t kvDim = nKvHeads * D;
    const uint32_t T = static_cast<uint32_t>(hIn.size() / H);
    const size_t t = tt;
    const LlmLayer& layer = m.layers[0];
    // 1/sqrt(D) as in the forward, in double.
    const double attnScale = m.attnScale > 0.0f ? static_cast<double>(m.attnScale) : 1.0 / sqrt(static_cast<double>(D));

    // Rows of this pass: xn (T*H), q (T*nHeads*D), k/v (T*kvDim), s (T*nHeads*(T+1)) and attnOut (T*nHeads*D).
    std::vector<double> xn(static_cast<size_t>(T) * H, 0.0), q(static_cast<size_t>(T) * nHeads * D, 0.0);
    std::vector<double> k(static_cast<size_t>(T) * kvDim, 0.0), v(static_cast<size_t>(T) * kvDim, 0.0);
    std::vector<double> s(static_cast<size_t>(T) * nHeads * (T + 1), 0.0);
    std::vector<double> attnOut(static_cast<size_t>(T) * nHeads * D, 0.0);
    std::vector<double> o(H, 0.0);
    // The base mat-vec alone: writes y, i ascending. The layer's weights stay float and are cast on read; every
    // accumulator is double, so roundoff cannot pollute the derivative this pass measures.
    auto matVec = [&m](const LlmMat& w, const double* x, double* y) {
        std::vector<float> row(w.rowLen);
        for (uint64_t r = 0; r < w.rows; ++r) {
            Llm_DequantRow(w.quant, w.data + r * w.rowBytes, w.rowLen, row.data());
            double acc = 0.0;
            for (uint64_t i = 0; i < w.rowLen; ++i) acc += static_cast<double>(row[i]) * x[static_cast<size_t>(i)];
            y[static_cast<size_t>(r)] = acc;
        }
    };
    // y += scale * B (A x): TrainLoraFwd's slot order and its i/c ascending order, every accumulator double.
    auto lora = [&m](const LlmTrainMat& mm, float scale, const double* x, double* y) {
        const double sc = static_cast<double>(scale);
        std::vector<double> t(mm.rank);
        for (uint32_t i = 0; i < mm.rank; ++i) {
            double acc = 0.0;
            for (uint32_t c = 0; c < mm.inDim; ++c) acc += static_cast<double>(mm.a[static_cast<size_t>(i) * mm.inDim + c]) * x[static_cast<size_t>(c)];
            t[i] = acc;
        }
        for (uint32_t o = 0; o < mm.outDim; ++o) {
            double acc = 0.0;
            for (uint32_t i = 0; i < mm.rank; ++i) acc += static_cast<double>(mm.b[static_cast<size_t>(o) * mm.rank + i]) * t[i];
            y[static_cast<size_t>(o)] += sc * acc;
        }
    };
    // Llm_Rope (llm_model.cpp lines 113-131) over one head, in double: same formulas, same pairing. freq keeps the
    // forward's float 2.0f*i/D so theta lands on the same angle.
    auto rope = [&m, &D](double* vv, uint32_t pos) {
        const uint32_t half = D / 2;
        for (uint32_t i = 0; i < half; ++i) {
            const float freq = powf(m.ropeBase, -(2.0f * static_cast<float>(i)) / static_cast<float>(D));
            const double theta = static_cast<double>(pos) * static_cast<double>(freq);
            const double c = cos(theta);
            const double s = sin(theta);
            const uint32_t i0 = m.ropeInterleaved ? 2 * i : i;
            const uint32_t i1 = m.ropeInterleaved ? 2 * i + 1 : i + half;
            const double x0 = vv[i0];
            const double x1 = vv[i1];
            vv[i0] = x0 * c - x1 * s;
            vv[i1] = x0 * s + x1 * c;
        }
    };

    for (uint32_t p = 0; p <= t; ++p) {
        // Llm_RmsNorm in double: r = 1/sqrt(mean(x^2) + eps), then (x*r)*w.
        const float* hp = hIn.data() + static_cast<size_t>(p) * H;
        double* xnp = xn.data() + static_cast<size_t>(p) * H;
        double ss = 0.0;
        for (uint32_t i = 0; i < H; ++i) ss += static_cast<double>(hp[i]) * static_cast<double>(hp[i]);
        const double r = 1.0 / sqrt(ss / static_cast<double>(H) + static_cast<double>(m.eps));
        for (uint32_t i = 0; i < H; ++i) xnp[i] = static_cast<double>(hp[i]) * r * static_cast<double>(layer.attnNorm[i]);

        // The three projections in slot order 0 q, 1 k, 2 v; q and k are rotated at position p afterwards.
        double* qp = q.data() + static_cast<size_t>(p) * nHeads * D;
        double* kp = k.data() + static_cast<size_t>(p) * kvDim;
        double* vp = v.data() + static_cast<size_t>(p) * kvDim;
        matVec(layer.q, xnp, qp);
        lora(st.layers[0][0], st.scale, xnp, qp);
        matVec(layer.k, xnp, kp);
        lora(st.layers[0][1], st.scale, xnp, kp);
        matVec(layer.v, xnp, vp);
        lora(st.layers[0][2], st.scale, xnp, vp);
        // Per-head QK norm in double, same order as the float replay: r = 1/sqrt(mean(x^2) + eps), then (x*r)*w.
        if (!layer.qNorm.empty()) {
            for (uint32_t i = 0; i < nHeads; ++i) {
                double* qh = qp + i * D;
                double ss = 0.0;
                for (uint32_t d = 0; d < D; ++d) ss += qh[d] * qh[d];
                const double r = 1.0 / sqrt(ss / static_cast<double>(D) + static_cast<double>(m.eps));
                for (uint32_t d = 0; d < D; ++d) qh[d] = qh[d] * r * static_cast<double>(layer.qNorm[d]);
            }
        }
        if (!layer.kNorm.empty()) {
            for (uint32_t i = 0; i < nKvHeads; ++i) {
                double* kh = kp + i * D;
                double ss = 0.0;
                for (uint32_t d = 0; d < D; ++d) ss += kh[d] * kh[d];
                const double r = 1.0 / sqrt(ss / static_cast<double>(D) + static_cast<double>(m.eps));
                for (uint32_t d = 0; d < D; ++d) kh[d] = kh[d] * r * static_cast<double>(layer.kNorm[d]);
            }
        }
        for (uint32_t i = 0; i < nHeads; ++i) rope(qp + i * D, p);
        for (uint32_t i = 0; i < nKvHeads; ++i) rope(kp + i * D, p);
    }

    // Position t's attention: scores over 0..t per query head, softmax, then the weighted sum of the values.
    for (uint32_t hq = 0; hq < nHeads; ++hq) {
        const uint32_t kvh = hq / headsPerKv;
        const double* qh = q.data() + static_cast<size_t>(t) * nHeads * D + hq * D;
        double* srow = s.data() + (static_cast<size_t>(t) * nHeads + hq) * (T + 1);
        for (uint32_t p = 0; p <= t; ++p) {
            const double* kh = k.data() + static_cast<size_t>(p) * kvDim + kvh * D;
            double acc = 0.0;
            for (uint32_t d = 0; d < D; ++d) acc += qh[d] * kh[d];
            srow[p] = acc * attnScale;
        }
        // Llm_Softmax (llm_model.cpp lines 133-146) in double: shift by the max, exp, sum, divide. Only p = 0..t are
        // valid scores; srow[t + 1] is a never-written zero, and scanning it would let mx stay 0 when every score is
        // negative, underflowing every exp() to 0 and dividing by sum == 0.
        double mx = srow[0];
        for (uint32_t p = 1; p <= t; ++p) {
            if (srow[p] > mx) mx = srow[p];
        }
        double sum = 0.0;
        for (uint32_t p = 0; p <= t; ++p) {
            srow[p] = exp(srow[p] - mx);
            sum += srow[p];
        }
        for (uint32_t p = 0; p <= t; ++p) srow[p] /= sum;
        double* out = attnOut.data() + static_cast<size_t>(t) * nHeads * D + hq * D;
        for (uint32_t d = 0; d < D; ++d) out[d] = 0.0;
        for (uint32_t p = 0; p <= t; ++p) {
            const double* vh = v.data() + static_cast<size_t>(p) * kvDim + kvh * D;
            for (uint32_t d = 0; d < D; ++d) out[d] += srow[p] * vh[d];
        }
    }

    // Output projection plus the residual add (slot 3), in double; only the h_t row of the position is returned.
    const double* aoP = attnOut.data() + static_cast<size_t>(t) * nHeads * D;
    matVec(layer.o, aoP, o.data());
    lora(st.layers[0][3], st.scale, aoP, o.data());
    const float* hpT = hIn.data() + static_cast<size_t>(t) * H;
    double acc = 0.0;
    for (uint32_t i = 0; i < H; ++i) {
        acc += static_cast<double>(dhOut[i]) * (static_cast<double>(hpT[i]) + static_cast<double>(m.residScale) * o[i]);
    }
    return acc;
}

// Richardson central difference over the two step sizes: fd1 at h = 2e-3, fd2 at h = 1e-3, fdR = (4*fd2 - fd1)/3, which
// cancels the O(h^2) term. lossAt(delta) is the loss at perturbation +delta and -delta, both halves of one difference.
template <typename LossAt>
[[maybe_unused]] static double AttnTestFdR(LossAt lossAt) {
    const double fd1 = (lossAt(2e-3) - lossAt(-2e-3)) / (4e-3);
    const double fd2 = (lossAt(1e-3) - lossAt(-1e-3)) / (2e-3);
    return (4.0 * fd2 - fd1) / 3.0;
}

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

TEST(LlmTrain, ForwardMatchesTokenLoop) {
    // The synthetic model, then a trainer over it with a nonzero B in every slot.
    std::vector<uint8_t> rbm;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(7, &rbm, &err)) << err;
    RbmFile file;
    ASSERT_TRUE(Rbm_Parse(rbm.data(), rbm.size(), true, &file, &err)) << err;
    LlmModel model;
    ASSERT_TRUE(Llm_ModelLoad(file, &model, &err)) << err;

    LlmTrainState st;
    ASSERT_TRUE(Llm_TrainInit(model, 2, 123, &st));
    // Every B starts at zero, which would hide the adapter entirely: fill all of them from one PRNG stream.
    uint64_t x = 12345;
    for (uint32_t l = 0; l < model.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            LlmTrainMat& mat = st.layers[l][s];
            for (size_t i = 0; i < mat.b.size(); ++i) {
                x = x * 6364136223846793005ULL + 1442695040888963407ULL;
                mat.b[i] = 0.05f * static_cast<float>(static_cast<int32_t>(x >> 33)) / 2147483648.0f;
            }
        }
    }

    const std::vector<int32_t> tokens = {3, 17, 42, 99, 150, 200, 250, 300, 350, 400, 450, 500};

    // The reference: the same weights as a quantised-view adapter, replayed one token at a time on one cache.
    LlmAdapter ad;
    ad.scale = st.scale;
    ad.layers.assign(model.nLayers, std::array<LlmLoraMat, 7>());
    for (uint32_t l = 0; l < model.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            const LlmTrainMat& mat = st.layers[l][s];
            uint32_t inDim = 0, outDim = 0;
            TrainSlotDims(s, model, &inDim, &outDim);
            ASSERT_EQ(mat.inDim, inDim);
            ASSERT_EQ(mat.outDim, outDim);
            LlmLoraMat& lm = ad.layers[l][s];
            lm.present = true;
            lm.a.data = reinterpret_cast<const uint8_t*>(mat.a.data());
            lm.a.quant = 0;
            lm.a.rowLen = inDim;
            lm.a.rows = mat.rank;
            lm.a.rowBytes = static_cast<uint64_t>(inDim) * 4;
            lm.b.data = reinterpret_cast<const uint8_t*>(mat.b.data());
            lm.b.quant = 0;
            lm.b.rowLen = mat.rank;
            lm.b.rows = outDim;
            lm.b.rowBytes = static_cast<uint64_t>(mat.rank) * 4;
        }
    }

    const size_t T = tokens.size();
    std::vector<std::vector<float>> lg(T), hid(T);
    LlmKv kv;
    Llm_KvInit(model, &kv, false);
    for (size_t t = 0; t < T; ++t) {
        lg[t].assign(model.vocab, 0.0f);
        hid[t].assign(static_cast<size_t>(model.nLayers) * model.hidden, 0.0f);
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kv, tokens[t], &lg[t], &hid[t], &ad)) << "token " << t;
    }

    // The trainer's own forward over the whole sequence: same numbers, exact.
    LlmTrainCache cache;
    ASSERT_TRUE(Llm_TrainForward(model, st, &kv, tokens, &cache));
    ASSERT_TRUE(cache.ok);
    ASSERT_EQ(cache.T, static_cast<uint32_t>(T));

    for (size_t t = 0; t < T; ++t) {
        for (uint32_t v = 0; v < model.vocab; ++v) {
            EXPECT_EQ(cache.logits[t * model.vocab + v], lg[t][v]) << "logit t=" << t << " v=" << v;
        }
        for (uint32_t l = 0; l < model.nLayers; ++l) {
            for (uint32_t i = 0; i < model.hidden; ++i) {
                EXPECT_EQ(cache.layers[l].hOut[t * model.hidden + i], hid[t][static_cast<size_t>(l) * model.hidden + i])
                    << "hOut l=" << l << " t=" << t << " i=" << i;
            }
        }
    }
}

TEST(LlmTrain, QNormCachePopulated) {
    // Same fixture as BackwardRejectsBadMask: the synthetic model, trainer rank 2, every B left at zero.
    std::vector<uint8_t> rbm;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(7, &rbm, &err)) << err;
    RbmFile file;
    ASSERT_TRUE(Rbm_Parse(rbm.data(), rbm.size(), true, &file, &err)) << err;
    LlmModel model;
    ASSERT_TRUE(Llm_ModelLoad(file, &model, &err)) << err;
    LlmTrainState st;
    ASSERT_TRUE(Llm_TrainInit(model, 2, 123, &st));

    // Layer 0 gets q/k norms the .rbm does not carry, so the pre-norm cache has rows to fill.
    model.layers[0].qNorm.assign(model.headDim, 0.0f);
    model.layers[0].kNorm.assign(model.headDim, 0.0f);
    for (uint32_t d = 0; d < model.headDim; ++d) {
        model.layers[0].qNorm[d] = 1.0f + 0.1f * static_cast<float>(d);
        model.layers[0].kNorm[d] = 1.0f - 0.05f * static_cast<float>(d);
    }

    const std::vector<int32_t> tokens = {3, 17, 42};
    LlmTrainCache cache;
    ASSERT_TRUE(Llm_TrainForward(model, st, nullptr, tokens, &cache));

    // Layer 0 caches the pre-norm rows; layer 1 has no norms, so both stay empty.
    ASSERT_EQ(cache.layers[0].qPre.size(), 3u * model.nHeads * model.headDim);
    ASSERT_EQ(cache.layers[0].kPre.size(), 3u * model.nKvHeads * model.headDim);
    ASSERT_TRUE(cache.layers[1].qPre.empty() && cache.layers[1].kPre.empty());

    // The expected rows are the PRE-norm projections at t=0 (NOT the normed values): B is zero so the adapter adds
    // nothing, and the biases are empty, so the base mat-vec over the normed embedding is the whole projection.
    const LlmLayer& layer = model.layers[0];
    std::vector<float> xn(model.hidden), q(model.nHeads * model.headDim), kk(model.nKvHeads * model.headDim);
    Llm_RmsNorm(cache.emb.data(), layer.attnNorm.data(), model.hidden, model.eps, xn.data());
    Llm_MatVec(layer.q, kLlmPathRef, xn.data(), q.data());
    Llm_MatVec(layer.k, kLlmPathRef, xn.data(), kk.data());
    for (uint32_t i = 0; i < model.nHeads; ++i) {
        for (uint32_t d = 0; d < model.headDim; ++d) {
            EXPECT_FLOAT_EQ(q[i * model.headDim + d], cache.layers[0].qPre[static_cast<size_t>(i) * model.headDim + d]);
        }
    }
    for (uint32_t i = 0; i < model.nKvHeads; ++i) {
        for (uint32_t d = 0; d < model.headDim; ++d) {
            EXPECT_FLOAT_EQ(kk[i * model.headDim + d], cache.layers[0].kPre[static_cast<size_t>(i) * model.headDim + d]);
        }
    }
}

TEST(LlmTrain, LoraGradHelper) {
    const float scale = 0.5f;
    LlmTrainMat m;
    m.rank = 2;
    m.inDim = 3;
    m.outDim = 4;
    m.a = {1, 0, 2, 0, 1, 1};
    m.b = {1, 0, 0, 1, 1, 1, 0, 2};
    const float x[3] = {2, 1, 3};
    const float dy[4] = {1, -1, 2, 0.5f};

    std::vector<float> dx(3), ga(6), gb(8);
    TrainLoraGrad(m, scale, x, dy, dx.data(), ga.data(), gb.data());

    const float gaExp[6] = {3, 1.5f, 4.5f, 2, 1, 3};
    const float gbExp[8] = {4, 2, -4, -2, 8, 4, 2, 1};
    const float dxExp[3] = {1.5f, 1, 4};

    for (int i = 0; i < 6; ++i) EXPECT_FLOAT_EQ(ga[i], gaExp[i]) << "ga[" << i << "]";
    for (int i = 0; i < 8; ++i) EXPECT_FLOAT_EQ(gb[i], gbExp[i]) << "gb[" << i << "]";
    for (int i = 0; i < 3; ++i) EXPECT_FLOAT_EQ(dx[i], dxExp[i]) << "dx[" << i << "]";

    // Second call accumulates: every value should be exactly double.
    TrainLoraGrad(m, scale, x, dy, dx.data(), ga.data(), gb.data());
    for (int i = 0; i < 6; ++i) EXPECT_FLOAT_EQ(ga[i], gaExp[i] * 2.0f) << "ga2[" << i << "]";
    for (int i = 0; i < 8; ++i) EXPECT_FLOAT_EQ(gb[i], gbExp[i] * 2.0f) << "gb2[" << i << "]";
    for (int i = 0; i < 3; ++i) EXPECT_FLOAT_EQ(dx[i], dxExp[i] * 2.0f) << "dx2[" << i << "]";
}

TEST(LlmTrain, RmsNormGradFiniteDiff) {
    const uint32_t n = 3;
    const float eps = 1e-6f;
    const float x[3] = {0.5f, -1.0f, 0.25f};
    const float w[3] = {1.0f, 0.8f, 1.2f};
    const float dy[3] = {0.3f, -0.7f, 0.5f};

    // Loss = dot(dy, Llm_RmsNorm(xx, ww)) summed in double, so the central difference is clean. The weights come in
    // as a parameter: the dw loop passes a perturbed w, the dx loop the original.
    auto loss = [&n, eps, &dy](const float* xx, const float* ww) -> double {
        float y[3];
        Llm_RmsNorm(xx, ww, n, eps, y);
        double sum = 0.0;
        for (uint32_t i = 0; i < n; ++i) sum += static_cast<double>(dy[i]) * static_cast<double>(y[i]);
        return sum;
    };

    std::vector<float> dx(n, 0.0f), dw(n, 0.0f);
    TrainRmsNormGrad(x, w, n, eps, dy, dx.data(), dw.data());

    // Central difference with h = 1e-2; relative tolerance absorbs the O(h^2) truncation error.
    float xp[3], xm[3];
    for (uint32_t j = 0; j < n; ++j) {
        for (uint32_t i = 0; i < n; ++i) { xp[i] = x[i]; xm[i] = x[i]; }
        xp[j] += 1e-2f;
        xm[j] -= 1e-2f;
        const double fd = (loss(xp, w) - loss(xm, w)) / (2e-2);
        EXPECT_NEAR(dx[j], fd, 1e-3 * (1.0 + fabs(fd)))
            << "dx[" << j << "] analytic " << dx[j] << " finite diff " << fd;
    }
    float wp[3], wm[3];
    for (uint32_t j = 0; j < n; ++j) {
        for (uint32_t i = 0; i < n; ++i) { wp[i] = w[i]; wm[i] = w[i]; }
        wp[j] += 1e-2f;
        wm[j] -= 1e-2f;
        const double fd = (loss(x, wp) - loss(x, wm)) / (2e-2);
        EXPECT_NEAR(dw[j], fd, 1e-3 * (1.0 + fabs(fd)))
            << "dw[" << j << "] analytic " << dw[j] << " finite diff " << fd;
    }

    // Second call accumulates: every value should be exactly double.
    std::vector<float> dx1(n), dw1(n);
    for (uint32_t i = 0; i < n; ++i) { dx1[i] = dx[i]; dw1[i] = dw[i]; }
    TrainRmsNormGrad(x, w, n, eps, dy, dx.data(), dw.data());
    for (uint32_t i = 0; i < n; ++i) EXPECT_FLOAT_EQ(dx[i], 2.0f * dx1[i]) << "dx2[" << i << "]";
    for (uint32_t i = 0; i < n; ++i) EXPECT_FLOAT_EQ(dw[i], 2.0f * dw1[i]) << "dw2[" << i << "]";
}

TEST(LlmTrain, MatVecGradTHand) {
    // quant 0 = raw f32 rows: 2 rows of 3 floats, 12 bytes each.
    std::vector<float> wf = {1, 2, 3, 0.5f, -1, 2};
    LlmMat w;
    w.quant = 0;
    w.rowLen = 3;
    w.rows = 2;
    w.rowBytes = 12;
    w.data = reinterpret_cast<const uint8_t*>(wf.data());

    float dx[3] = {0.1f, 0.2f, 0.3f};
    const float dy[2] = {2, -0.5f};
    // dx += 2*row0 - 0.5*row1 on top of the starting value.
    TrainMatVecGradT(w, dy, dx);
    const float dxExp[3] = {1.85f, 4.7f, 5.3f};
    for (int i = 0; i < 3; ++i) EXPECT_FLOAT_EQ(dx[i], dxExp[i]) << "dx[" << i << "]";

    // Second call accumulates: the start plus twice the increment.
    TrainMatVecGradT(w, dy, dx);
    const float dxExp2[3] = {3.6f, 9.2f, 10.3f};
    for (int i = 0; i < 3; ++i) EXPECT_FLOAT_EQ(dx[i], dxExp2[i]) << "dx[" << i << "]";
}

TEST(LlmTrain, FfnHalfFiniteDiff) {
    std::vector<uint8_t> rbm;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(7, &rbm, &err)) << err;
    RbmFile file;
    ASSERT_TRUE(Rbm_Parse(rbm.data(), rbm.size(), true, &file, &err)) << err;
    LlmModel model;
    ASSERT_TRUE(Llm_ModelLoad(file, &model, &err)) << err;
    LlmTrainState st;
    ASSERT_TRUE(Llm_TrainInit(model, 2, 123, &st));

    // LCG over one stream: x = x*6364136223846793005 + 1442695040888963407, then AMP * int32(x>>33) / 2^31.
    uint64_t x = 12345;
    auto draw = [&x](float amp) -> float {
        x = x * 6364136223846793005ULL + 1442695040888963407ULL;
        return amp * static_cast<float>(static_cast<int32_t>(x >> 33)) / 2147483648.0f;
    };
    // Every B starts at zero, which would hide the adapter entirely: fill all of them, AMP 0.005.
    for (uint32_t l = 0; l < model.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            LlmTrainMat& mat = st.layers[l][s];
            for (size_t i = 0; i < mat.b.size(); ++i) mat.b[i] = draw(0.005f);
        }
    }
    const uint32_t H = model.hidden, F = model.ffn;
    const LlmLayer& layer = model.layers[0];
    std::vector<float> h(H), dhOut(H);
    for (uint32_t i = 0; i < H; ++i) h[i] = draw(0.2f);
    for (uint32_t i = 0; i < H; ++i) dhOut[i] = draw(0.2f);

    // Float cache, built once unperturbed exactly as the forward FFN block does: norm, gate, up, SiLU*a.
    LlmTrainLayerCache lc;
    lc.hAttn.assign(H, 0.0f);
    lc.xf.assign(H, 0.0f);
    lc.g.assign(F, 0.0f);
    lc.u.assign(F, 0.0f);
    lc.a.assign(F, 0.0f);
    for (uint32_t i = 0; i < H; ++i) lc.hAttn[i] = h[i];
    std::vector<float> xn(H);
    Llm_RmsNorm(lc.hAttn.data(), layer.ffnNorm.data(), H, model.eps, xn.data());
    for (uint32_t i = 0; i < H; ++i) lc.xf[i] = xn[i];
    Llm_MatVec(layer.gate, kLlmPathRef, xn.data(), lc.g.data());
    TrainLoraFwd(st.layers[0][4], st.scale, xn.data(), lc.g.data());
    Llm_MatVec(layer.up, kLlmPathRef, xn.data(), lc.u.data());
    TrainLoraFwd(st.layers[0][5], st.scale, xn.data(), lc.u.data());
    for (uint32_t i = 0; i < F; ++i) lc.a[i] = Llm_Silu(lc.g[i]) * lc.u[i];

    std::vector<float> dx(H, 0.0f);
    LlmTrainGrads grads;
    grads.layers.assign(model.nLayers, std::array<LlmTrainGrad, 7>());
    for (uint32_t l = 0; l < model.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            grads.layers[l][s].ga.assign(st.layers[l][s].a.size(), 0.0f);
            grads.layers[l][s].gb.assign(st.layers[l][s].b.size(), 0.0f);
        }
    }
    TrainFfnHalfBackward(model, st, 0, lc, 0, dhOut.data(), dx.data(), &grads);

    // Double replica of Llm_TrainForward's FFN block (same file order and slots): float dies to roundoff at these
    // sizes, so every accumulator is double and only the reads of the float weights/inputs are cast.
    auto lossD = [&](const float* hh, const LlmTrainState& su) -> double {
        std::vector<double> hd(H), xnd(H), gate(F), up(F), ad(F), dn(H), hOutD(H);
        for (uint32_t i = 0; i < H; ++i) hd[i] = static_cast<double>(hh[i]);
        double ss = 0.0;
        for (uint32_t i = 0; i < H; ++i) ss += hd[i] * hd[i];
        const double r0 = 1.0 / sqrt(ss / static_cast<double>(H) + static_cast<double>(model.eps));
        for (uint32_t i = 0; i < H; ++i) xnd[i] = hd[i] * r0 * static_cast<double>(layer.ffnNorm[i]);
        auto matVec = [](const LlmMat& w, const std::vector<double>& x, std::vector<double>& y) {
            std::vector<float> row(w.rowLen);
            for (uint64_t r = 0; r < w.rows; ++r) {
                Llm_DequantRow(w.quant, w.data + r * w.rowBytes, w.rowLen, row.data());
                double acc = 0.0;
                for (uint64_t i = 0; i < w.rowLen; ++i) acc += static_cast<double>(row[i]) * x[static_cast<size_t>(i)];
                y[static_cast<size_t>(r)] = acc;
            }
        };
        auto lora = [](const LlmTrainMat& mm, float scale, const std::vector<double>& x, std::vector<double>& y) {
            std::vector<double> t(mm.rank);
            for (uint32_t i = 0; i < mm.rank; ++i) {
                double acc = 0.0;
                for (uint32_t c = 0; c < mm.inDim; ++c) acc += static_cast<double>(mm.a[static_cast<size_t>(i) * mm.inDim + c]) * x[c];
                t[i] = acc;
            }
            for (uint32_t o = 0; o < mm.outDim; ++o) {
                double acc = 0.0;
                for (uint32_t i = 0; i < mm.rank; ++i) acc += static_cast<double>(mm.b[static_cast<size_t>(o) * mm.rank + i]) * t[i];
                y[o] += static_cast<double>(scale) * acc;
            }
        };
        matVec(layer.gate, xnd, gate);
        lora(su.layers[0][4], su.scale, xnd, gate);
        matVec(layer.up, xnd, up);
        lora(su.layers[0][5], su.scale, xnd, up);
        for (uint32_t i = 0; i < F; ++i) ad[i] = gate[i] / (1.0 + exp(-gate[i])) * up[i];
        matVec(layer.down, ad, dn);
        lora(su.layers[0][6], su.scale, ad, dn);
        for (uint32_t i = 0; i < H; ++i) hOutD[i] = hd[i] + static_cast<double>(model.residScale) * dn[i];
        double sum = 0.0;
        for (uint32_t i = 0; i < H; ++i) sum += static_cast<double>(dhOut[i]) * hOutD[i];
        return sum;
    };

    // Richardson over two central differences: fdR = (4*fd(1e-3) - fd(2e-3)) / 3 cancels the O(h^2) term.
    // 1. dx against lossD over perturbed copies of h.
    for (uint32_t j = 0; j < H; ++j) {
        std::vector<float> hp = h, hm = h;
        hp[j] += 2e-3f;
        hm[j] -= 2e-3f;
        const double fd1 = (lossD(hp.data(), st) - lossD(hm.data(), st)) / (2.0 * 2e-3);
        hp[j] = h[j] + 1e-3f;
        hm[j] = h[j] - 1e-3f;
        const double fd2 = (lossD(hp.data(), st) - lossD(hm.data(), st)) / (2.0 * 1e-3);
        const double fdR = (4.0 * fd2 - fd1) / 3.0;
        EXPECT_NEAR(dx[j], fdR, 5e-3 * (1.0 + fabs(fdR)))
            << "dx[" << j << "] analytic " << dx[j] << " fd1 " << fd1 << " fd2 " << fd2;
    }
    // 2. Slot 4/5/6 ga/gb: perturb one weight at a time, lossD over the unperturbed h, restore.
    for (uint32_t slot = 4; slot <= 6; ++slot) {
        LlmTrainMat& mm = st.layers[0][slot];
        for (size_t k : {size_t(0), mm.a.size() / 2, mm.a.size() - 1}) {
            const float sv = mm.a[k];
            mm.a[k] = sv + 2e-3f;
            const double lp = lossD(h.data(), st);
            mm.a[k] = sv - 2e-3f;
            const double lm = lossD(h.data(), st);
            mm.a[k] = sv;
            const double fd1 = (lp - lm) / (2.0 * 2e-3);
            mm.a[k] = sv + 1e-3f;
            const double hp2 = lossD(h.data(), st);
            mm.a[k] = sv - 1e-3f;
            const double hm2 = lossD(h.data(), st);
            mm.a[k] = sv;
            const double fd2 = (hp2 - hm2) / (2.0 * 1e-3);
            const double fdR = (4.0 * fd2 - fd1) / 3.0;
            EXPECT_NEAR(grads.layers[0][slot].ga[k], fdR, 5e-3 * (1.0 + fabs(fdR)))
                << "slot " << slot << " ga[" << k << "] analytic " << grads.layers[0][slot].ga[k]
                << " fd1 " << fd1 << " fd2 " << fd2;
        }
        for (size_t k : {size_t(0), mm.b.size() / 2, mm.b.size() - 1}) {
            const float sv = mm.b[k];
            mm.b[k] = sv + 2e-3f;
            const double lp = lossD(h.data(), st);
            mm.b[k] = sv - 2e-3f;
            const double lm = lossD(h.data(), st);
            mm.b[k] = sv;
            const double fd1 = (lp - lm) / (2.0 * 2e-3);
            mm.b[k] = sv + 1e-3f;
            const double hp2 = lossD(h.data(), st);
            mm.b[k] = sv - 1e-3f;
            const double hm2 = lossD(h.data(), st);
            mm.b[k] = sv;
            const double fd2 = (hp2 - hm2) / (2.0 * 1e-3);
            const double fdR = (4.0 * fd2 - fd1) / 3.0;
            EXPECT_NEAR(grads.layers[0][slot].gb[k], fdR, 5e-3 * (1.0 + fabs(fdR)))
                << "slot " << slot << " gb[" << k << "] analytic " << grads.layers[0][slot].gb[k]
                << " fd1 " << fd1 << " fd2 " << fd2;
        }
    }

    // 3. Closed-form gb6 (weights restored): gb[o*rank+i] = residScale * scale * dhOut[o] * dot(A row i, a).
    for (uint32_t o = 0; o < H; ++o) {
        for (uint32_t i = 0; i < st.rank; ++i) {
            double t6 = 0.0;
            for (uint32_t c = 0; c < F; ++c) t6 += static_cast<double>(st.layers[0][6].a[static_cast<size_t>(i) * F + c]) * static_cast<double>(lc.a[c]);
            const double closed = static_cast<double>(model.residScale) * static_cast<double>(st.scale) * static_cast<double>(dhOut[o]) * t6;
            EXPECT_NEAR(grads.layers[0][6].gb[static_cast<size_t>(o) * st.rank + i], closed, 1e-3 * (1.0 + fabs(closed)))
                << "gb6[" << o << "," << i << "]";
        }
    }
}

TEST(LlmTrain, RopeGradFiniteDiff) {
    const uint32_t D = 4;
    const uint32_t pos = 3;
    const float base = 10000.0f;
    const float x[4] = {0.5f, -1.0f, 0.25f, 2.0f};
    const float dy[4] = {0.3f, -0.7f, 0.5f, 1.0f};
    // loss(xx) = sum_i dy[i] * y[i], with y a float copy of xx rotated by Llm_Rope; in double.
    auto loss = [&](const float* xx, bool interleaved) {
        float y[4];
        for (uint32_t i = 0; i < D; ++i) y[i] = xx[i];
        Llm_Rope(y, D, pos, base, interleaved);
        double acc = 0.0;
        for (uint32_t i = 0; i < D; ++i) acc += static_cast<double>(dy[i]) * static_cast<double>(y[i]);
        return acc;
    };
    for (bool il : {false, true}) {
        // Analytic: rotate the gradient dy, NOT x (the transpose of the forward rotation).
        float g[4];
        for (uint32_t i = 0; i < D; ++i) g[i] = dy[i];
        TrainRopeGrad(g, D, pos, base, il);
        for (uint32_t j = 0; j < D; ++j) {
            // Richardson central difference, same scheme as the FfnHalfFiniteDiff gb loop.
            float xp[4], xm[4];
            for (uint32_t i = 0; i < D; ++i) { xp[i] = x[i]; xm[i] = x[i]; }
            xp[j] = x[j] + 2e-3f;
            xm[j] = x[j] - 2e-3f;
            const double fd1 = (loss(xp, il) - loss(xm, il)) / (2.0 * 2e-3);
            for (uint32_t i = 0; i < D; ++i) { xp[i] = x[i]; xm[i] = x[i]; }
            xp[j] = x[j] + 1e-3f;
            xm[j] = x[j] - 1e-3f;
            const double fd2 = (loss(xp, il) - loss(xm, il)) / (2.0 * 1e-3);
            const double fdR = (4.0 * fd2 - fd1) / 3.0;
            EXPECT_NEAR(g[j], fdR, 5e-3 * (1.0 + fabs(fdR)))
                << "il " << il << " j " << j << " analytic " << g[j] << " fd1 " << fd1 << " fd2 " << fd2;
        }
    }
}

TEST(LlmTrain, SoftmaxGradHand) {
    const float p[3] = {0.5f, 0.25f, 0.25f};
    const float dP[3] = {1.0f, -1.0f, 0.5f};
    float dS[3];
    TrainSoftmaxGrad(p, dP, dS, 3);
    // dot = 0.5*1.0 + 0.25*(-1.0) + 0.25*0.5 = 0.375, so dS[i] = p[i] * (dP[i] - dot).
    EXPECT_FLOAT_EQ(dS[0], 0.3125f);
    EXPECT_FLOAT_EQ(dS[1], -0.34375f);
    EXPECT_FLOAT_EQ(dS[2], 0.03125f);
    // Softmax gradients sum to zero.
    EXPECT_NEAR(dS[0] + dS[1] + dS[2], 0.0f, 1e-7f);
}
TEST(LlmTrain, AttnHalfFiniteDiff) {
    // Same synthetic model and trainer as the other half-backward checks: rank 2, seed 123.
    std::vector<uint8_t> rbm;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(7, &rbm, &err)) << err;
    RbmFile file;
    ASSERT_TRUE(Rbm_Parse(rbm.data(), rbm.size(), true, &file, &err)) << err;
    LlmModel model;
    ASSERT_TRUE(Llm_ModelLoad(file, &model, &err)) << err;
    LlmTrainState st;
    ASSERT_TRUE(Llm_TrainInit(model, 2, 123, &st));

    // LCG over one stream: x = x*6364136223846793005 + 1442695040888963407, then AMP * int32(x>>33) / 2^31.
    uint64_t x = 12345;
    auto draw = [&x](float amp) -> float {
        x = x * 6364136223846793005ULL + 1442695040888963407ULL;
        return amp * static_cast<float>(static_cast<int32_t>(x >> 33)) / 2147483648.0f;
    };
    // Every B starts at zero, which would hide the adapter entirely: fill all of them, AMP 0.005.
    for (uint32_t l = 0; l < model.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            LlmTrainMat& mat = st.layers[l][s];
            for (size_t i = 0; i < mat.b.size(); ++i) mat.b[i] = draw(0.005f);
        }
    }
    const std::vector<int32_t> tokens = {3, 17, 42};
    const size_t tt = 2;
    const uint32_t H = model.hidden;

    // The float cache over all three positions, plus the RAW pre-norm residual rows the cache does not keep: the
    // attn-norm backward takes the raw row, never the cached normed one.
    LlmTrainLayerCache lc;
    std::vector<float> hIn;
    AttnTestReplay(model, st, tokens, &lc, &hIn);
    const float* hRow = hIn.data() + tt * H;
    // The upstream gradient continues the same LCG stream, so the draws stay one reproducible sequence.
    std::vector<float> dhOut(H);
    for (uint32_t i = 0; i < H; ++i) dhOut[i] = draw(0.2f);

    std::vector<float> dx(H, 0.0f);
    LlmTrainGrads grads;
    grads.layers.assign(model.nLayers, std::array<LlmTrainGrad, 7>());
    for (uint32_t l = 0; l < model.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            grads.layers[l][s].ga.assign(st.layers[l][s].a.size(), 0.0f);
            grads.layers[l][s].gb.assign(st.layers[l][s].b.size(), 0.0f);
        }
    }
    ASSERT_TRUE(TrainAttnHalfBackward(model, st, 0, lc, tt, hRow, dhOut.data(), dx.data(), &grads));

    // 1. dx at three columns: perturb position tt's raw residual row and read the double replica's loss.
    for (size_t j : {size_t(0), static_cast<size_t>(H) / 2, static_cast<size_t>(H) - 1}) {
        auto lossAt = [&](double d) {
            std::vector<float> hv = hIn;
            hv[tt * H + j] += static_cast<float>(d);
            return AttnTestLossD(model, st, hv, tt, dhOut.data());
        };
        const double fdR = AttnTestFdR(lossAt);
        EXPECT_NEAR(dx[j], fdR, 5e-3 * (1.0 + fabs(fdR)))
            << "dx[" << j << "] analytic " << dx[j] << " fdR " << fdR;
    }
    // 2. The four q/k/v/o slots: perturb one weight at a time against the unperturbed hIn rows, then restore.
    for (uint32_t slot = 0; slot <= 3; ++slot) {
        LlmTrainMat& mm = st.layers[0][slot];
        for (size_t k : {size_t(0), mm.a.size() / 2, mm.a.size() - 1}) {
            const float sv = mm.a[k];
            auto lossAt = [&](double d) {
                mm.a[k] = sv + static_cast<float>(d);
                const double v = AttnTestLossD(model, st, hIn, tt, dhOut.data());
                mm.a[k] = sv;
                return v;
            };
            const double fdR = AttnTestFdR(lossAt);
            EXPECT_NEAR(grads.layers[0][slot].ga[k], fdR, 5e-3 * (1.0 + fabs(fdR)))
                << "slot " << slot << " ga[" << k << "] analytic " << grads.layers[0][slot].ga[k] << " fdR " << fdR;
        }
        for (size_t k : {size_t(0), mm.b.size() / 2, mm.b.size() - 1}) {
            const float sv = mm.b[k];
            auto lossAt = [&](double d) {
                mm.b[k] = sv + static_cast<float>(d);
                const double v = AttnTestLossD(model, st, hIn, tt, dhOut.data());
                mm.b[k] = sv;
                return v;
            };
            const double fdR = AttnTestFdR(lossAt);
            EXPECT_NEAR(grads.layers[0][slot].gb[k], fdR, 5e-3 * (1.0 + fabs(fdR)))
                << "slot " << slot << " gb[" << k << "] analytic " << grads.layers[0][slot].gb[k] << " fdR " << fdR;
        }
    }
}

TEST(LlmTrain, AttnSeqFiniteDiff) {
    // Same synthetic model and trainer as the half-backward check: rank 2, seed 123.
    std::vector<uint8_t> rbm;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(7, &rbm, &err)) << err;
    RbmFile file;
    ASSERT_TRUE(Rbm_Parse(rbm.data(), rbm.size(), true, &file, &err)) << err;
    LlmModel model;
    ASSERT_TRUE(Llm_ModelLoad(file, &model, &err)) << err;
    LlmTrainState st;
    ASSERT_TRUE(Llm_TrainInit(model, 2, 123, &st));

    // LCG over one stream: x = x*6364136223846793005 + 1442695040888963407, then AMP * int32(x>>33) / 2^31.
    uint64_t x = 12345;
    auto draw = [&x](float amp) -> float {
        x = x * 6364136223846793005ULL + 1442695040888963407ULL;
        return amp * static_cast<float>(static_cast<int32_t>(x >> 33)) / 2147483648.0f;
    };
    // Every B starts at zero, which would hide the adapter entirely: fill all of them, AMP 0.005.
    for (uint32_t l = 0; l < model.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            LlmTrainMat& mat = st.layers[l][s];
            for (size_t i = 0; i < mat.b.size(); ++i) mat.b[i] = draw(0.005f);
        }
    }
    const std::vector<int32_t> tokens = {3, 17, 42};
    const uint32_t H = model.hidden;

    // The float cache over all three positions, plus the RAW pre-norm residual rows the cache does not keep.
    LlmTrainLayerCache lc;
    std::vector<float> hIn;
    AttnTestReplay(model, st, tokens, &lc, &hIn);

    // The upstream gradient continues the same LCG stream, position-major [T*H].
    std::vector<float> w(static_cast<size_t>(tokens.size()) * H);
    for (size_t i = 0; i < w.size(); ++i) w[i] = draw(0.05f);

    // Loss summed over all positions, no clamp or saturation guard.
    const size_t T = tokens.size();
    auto totalLoss = [&](const std::vector<float>& hv) {
        double s = 0;
        for (uint32_t t = 0; t < 3; ++t) s += AttnTestLossD(model, st, hv, t, w.data() + static_cast<size_t>(t) * H);
        return s;
    };

    std::vector<float> dx(static_cast<size_t>(T) * H, 0.0f);
    LlmTrainGrads grads;
    grads.layers.assign(model.nLayers, std::array<LlmTrainGrad, 7>());
    for (uint32_t l = 0; l < model.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            grads.layers[l][s].ga.assign(st.layers[l][s].a.size(), 0.0f);
            grads.layers[l][s].gb.assign(st.layers[l][s].b.size(), 0.0f);
        }
    }
    ASSERT_TRUE(TrainAttnSeqBackward(model, st, 0, lc, hIn.data(), w.data(), dx.data(), &grads));

    // 1. dx at three columns per position: perturb one raw residual entry and read the summed loss.
    for (uint32_t p = 0; p < 3; ++p) {
        for (size_t j : {size_t(0), static_cast<size_t>(H) / 2, static_cast<size_t>(H) - 1}) {
            auto lossAt = [&](double d) {
                std::vector<float> hv = hIn;
                hv[static_cast<size_t>(p) * H + j] += static_cast<float>(d);
                return totalLoss(hv);
            };
            const double fdR = AttnTestFdR(lossAt);
            if (fabs(fdR) < 1e-6 && fabs(dx[static_cast<size_t>(p) * H + j]) < 1e-6) continue;  // both negligible: no fd direction to check
            EXPECT_NEAR(dx[static_cast<size_t>(p) * H + j], fdR, 5e-3 * (1.0 + fabs(fdR)))
                << "p " << p << " j " << j << " analytic " << dx[static_cast<size_t>(p) * H + j] << " fdR " << fdR;
        }
    }
    // 2. The four q/k/v/o slots: perturb one weight at a time against the unperturbed hIn rows, then restore.
    for (uint32_t slot = 0; slot <= 3; ++slot) {
        LlmTrainMat& mm = st.layers[0][slot];
        for (size_t k : {size_t(0), mm.a.size() / 2, mm.a.size() - 1}) {
            const float sv = mm.a[k];
            auto lossAt = [&](double d) {
                mm.a[k] = sv + static_cast<float>(d);
                const double v = totalLoss(hIn);
                mm.a[k] = sv;
                return v;
            };
            const double fdR = AttnTestFdR(lossAt);
            if (fabs(fdR) < 1e-6 && fabs(grads.layers[0][slot].ga[k]) < 1e-6) continue;  // both negligible: no fd direction to check
            EXPECT_NEAR(grads.layers[0][slot].ga[k], fdR, 5e-3 * (1.0 + fabs(fdR)))
                << "slot " << slot << " ga[" << k << "] analytic " << grads.layers[0][slot].ga[k] << " fdR " << fdR;
        }
        for (size_t k : {size_t(0), mm.b.size() / 2, mm.b.size() - 1}) {
            const float sv = mm.b[k];
            auto lossAt = [&](double d) {
                mm.b[k] = sv + static_cast<float>(d);
                const double v = totalLoss(hIn);
                mm.b[k] = sv;
                return v;
            };
            const double fdR = AttnTestFdR(lossAt);
            if (fabs(fdR) < 1e-6 && fabs(grads.layers[0][slot].gb[k]) < 1e-6) continue;  // both negligible: no fd direction to check
            EXPECT_NEAR(grads.layers[0][slot].gb[k], fdR, 5e-3 * (1.0 + fabs(fdR)))
                << "slot " << slot << " gb[" << k << "] analytic " << grads.layers[0][slot].gb[k] << " fdR " << fdR;
        }
    }
}

// Prints analytic vs central-difference gradients (dx, LoRA q/k a,b) through the QK-norm backward
// for graded and all-ones norm weights, and asserts no mismatch (5e-3 relative tolerance).
TEST(LlmTrain, QNormBackwardMatchesFiniteDiff) {
    auto run = [&](const char* tag, float q1, float k1) {
        std::vector<uint8_t> rbm;
        std::string err;
        ASSERT_TRUE(Synth_Rbm(7, &rbm, &err)) << err;
        RbmFile file;
        ASSERT_TRUE(Rbm_Parse(rbm.data(), rbm.size(), true, &file, &err)) << err;
        LlmModel model;
        ASSERT_TRUE(Llm_ModelLoad(file, &model, &err)) << err;

        // Override layer-0 q/k norms with graded values before training init.
        model.layers[0].qNorm.assign(model.headDim, 0.0f);
        model.layers[0].kNorm.assign(model.headDim, 0.0f);
        for (uint32_t d = 0; d < model.headDim; ++d) {
            model.layers[0].qNorm[d] = 1.0f + q1 * static_cast<float>(d);
            model.layers[0].kNorm[d] = 1.0f + k1 * static_cast<float>(d);
        }

        LlmTrainState st;
        ASSERT_TRUE(Llm_TrainInit(model, 2, 123, &st));

        uint64_t x = 12345;
        auto draw = [&x](float amp) -> float {
            x = x * 6364136223846793005ULL + 1442695040888963407ULL;
            return amp * static_cast<float>(static_cast<int32_t>(x >> 33)) / 2147483648.0f;
        };
        for (uint32_t l = 0; l < model.nLayers; ++l) {
            for (uint32_t s = 0; s < 7; ++s) {
                LlmTrainMat& mat = st.layers[l][s];
                for (size_t i = 0; i < mat.b.size(); ++i) mat.b[i] = draw(0.005f);
            }
        }
        const std::vector<int32_t> tokens = {3, 17, 42};
        const uint32_t H = model.hidden;

        LlmTrainLayerCache lc;
        std::vector<float> hIn;
        AttnTestReplay(model, st, tokens, &lc, &hIn);

        std::vector<float> w(static_cast<size_t>(tokens.size()) * H);
        for (size_t i = 0; i < w.size(); ++i) w[i] = draw(0.05f);

        const size_t T = tokens.size();
        auto totalLoss = [&](const std::vector<float>& hv) {
            double s = 0;
            for (uint32_t t = 0; t < 3; ++t) s += AttnTestLossD(model, st, hv, t, w.data() + static_cast<size_t>(t) * H);
            return s;
        };

        std::vector<float> dx(static_cast<size_t>(T) * H, 0.0f);
        LlmTrainGrads grads;
        grads.layers.assign(model.nLayers, std::array<LlmTrainGrad, 7>());
        for (uint32_t l = 0; l < model.nLayers; ++l) {
            for (uint32_t s = 0; s < 7; ++s) {
                grads.layers[l][s].ga.assign(st.layers[l][s].a.size(), 0.0f);
                grads.layers[l][s].gb.assign(st.layers[l][s].b.size(), 0.0f);
            }
        }
        ASSERT_TRUE(TrainAttnSeqBackward(model, st, 0, lc, hIn.data(), w.data(), dx.data(), &grads));

        // Track diagnostic metrics.
        int nbad_dx = 0, nbad_w = 0;
        double wrst_dx = 0, wrst_w = 0;

        // 1. dx: perturb one raw residual entry and read the summed loss.
        for (uint32_t p = 0; p < 3; ++p) {
            for (size_t j : {size_t(0), static_cast<size_t>(H) / 2, static_cast<size_t>(H) - 1}) {
                auto lossAt = [&](double d) {
                    std::vector<float> hv = hIn;
                    hv[static_cast<size_t>(p) * H + j] += static_cast<float>(d);
                    return totalLoss(hv);
                };
                const double fdR = AttnTestFdR(lossAt);
                std::printf("DIAG %s dx p=%u j=%zu a=%.8g f=%.8g\n", tag, p, j, dx[static_cast<size_t>(p) * H + j], fdR);
                double diff = fabs(dx[static_cast<size_t>(p) * H + j] - fdR);
                double rel = diff / (1.0 + fabs(fdR));
                if (diff > 5e-3 * (1.0 + fabs(fdR))) ++nbad_dx;
                if (rel > wrst_dx) wrst_dx = rel;
            }
        }

        // 2. Weights: slots 0 and 1 only.
        for (uint32_t slot = 0; slot <= 1; ++slot) {
            LlmTrainMat& mm = st.layers[0][slot];
            std::vector<size_t> ks = {0, mm.a.size() / 4, mm.a.size() / 2, 3 * (mm.a.size() / 4), mm.a.size() - 1};
            std::sort(ks.begin(), ks.end());
            ks.erase(std::unique(ks.begin(), ks.end()), ks.end());
            for (size_t k : ks) {
                const float sv = mm.a[k];
                auto lossAt = [&](double d) {
                    mm.a[k] = sv + static_cast<float>(d);
                    const double v = totalLoss(hIn);
                    mm.a[k] = sv;
                    return v;
                };
                const double fdR = AttnTestFdR(lossAt);
                std::printf("DIAG %s s%d ga k=%zu a=%.8g f=%.8g\n", tag, slot, k, grads.layers[0][slot].ga[k], fdR);
                double diff = fabs(grads.layers[0][slot].ga[k] - fdR);
                double rel = diff / (1.0 + fabs(fdR));
                if (diff > 5e-3 * (1.0 + fabs(fdR))) ++nbad_w;
                if (rel > wrst_w) wrst_w = rel;
            }
            std::vector<size_t> ks2 = {0, mm.b.size() / 4, mm.b.size() / 2, 3 * (mm.b.size() / 4), mm.b.size() - 1};
            std::sort(ks2.begin(), ks2.end());
            ks2.erase(std::unique(ks2.begin(), ks2.end()), ks2.end());
            for (size_t k : ks2) {
                const float sv = mm.b[k];
                auto lossAt = [&](double d) {
                    mm.b[k] = sv + static_cast<float>(d);
                    const double v = totalLoss(hIn);
                    mm.b[k] = sv;
                    return v;
                };
                const double fdR = AttnTestFdR(lossAt);
                std::printf("DIAG %s s%d gb k=%zu a=%.8g f=%.8g\n", tag, slot, k, grads.layers[0][slot].gb[k], fdR);
                double diff = fabs(grads.layers[0][slot].gb[k] - fdR);
                double rel = diff / (1.0 + fabs(fdR));
                if (diff > 5e-3 * (1.0 + fabs(fdR))) ++nbad_w;
                if (rel > wrst_w) wrst_w = rel;
            }
        }

        std::printf("DIAGSUMM %s nbad_dx=%d wrst_dx=%.4g nbad_w=%d wrst_w=%.4g\n", tag, nbad_dx, wrst_dx, nbad_w, wrst_w);
        std::printf("DIAGEND %s\n", tag);
        EXPECT_EQ(nbad_dx, 0) << tag << " dx mismatches (worst rel " << wrst_dx << ")";
        EXPECT_EQ(nbad_w, 0) << tag << " weight mismatches (worst rel " << wrst_w << ")";
    };
    run("graded", 0.1f, -0.05f);
    run("ones", 0.0f, 0.0f);
}

TEST(LlmTrain, BackwardRejectsBadMask) {
    std::vector<uint8_t> rbm;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(7, &rbm, &err)) << err;
    RbmFile file;
    ASSERT_TRUE(Rbm_Parse(rbm.data(), rbm.size(), true, &file, &err)) << err;
    LlmModel model;
    ASSERT_TRUE(Llm_ModelLoad(file, &model, &err)) << err;
    LlmTrainState st;
    ASSERT_TRUE(Llm_TrainInit(model, 2, 123, &st));

    const std::vector<int32_t> tokens = {3, 17, 42};
    LlmTrainCache cache;
    ASSERT_TRUE(Llm_TrainForward(model, st, nullptr, tokens, &cache));   // kv ignored: the function does (void)kv
    LlmTrainGrads grads;
    grads.layers.assign(model.nLayers, std::array<LlmTrainGrad, 7>());
    for (uint32_t l = 0; l < model.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            grads.layers[l][s].ga.assign(st.layers[l][s].a.size(), 0.0f);
            grads.layers[l][s].gb.assign(st.layers[l][s].b.size(), 0.0f);
        }
    }
    auto refill = [&]() {
        for (uint32_t l = 0; l < model.nLayers; ++l) {
            for (uint32_t s = 0; s < 7; ++s) {
                for (size_t i = 0; i < grads.layers[l][s].ga.size(); ++i) grads.layers[l][s].ga[i] = 7.0f;
                for (size_t i = 0; i < grads.layers[l][s].gb.size(); ++i) grads.layers[l][s].gb[i] = 7.0f;
            }
        }
    };
    auto untouched = [&]() {
        for (uint32_t l = 0; l < model.nLayers; ++l) {
            for (uint32_t s = 0; s < 7; ++s) {
                for (size_t i = 0; i < grads.layers[l][s].ga.size(); ++i) EXPECT_EQ(grads.layers[l][s].ga[i], 7.0f);
                for (size_t i = 0; i < grads.layers[l][s].gb.size(); ++i) EXPECT_EQ(grads.layers[l][s].gb[i], 7.0f);
            }
        }
    };

    // 1. A valid all-ones mask: every trained position counts (N = 2), the all-trained path succeeds.
    {
        const std::vector<uint8_t> mask = {1, 1, 1};
        ASSERT_TRUE(Llm_TrainBackward(model, st, tokens, cache, mask, &grads));
    }

    // 2. Wrong mask length: the first guard refuses before any grads write.
    {
        refill();
        const std::vector<uint8_t> mask = {1, 1};
        EXPECT_FALSE(Llm_TrainBackward(model, st, tokens, cache, mask, &grads));
        untouched();
    }

    // 3. Nothing masked: N == 0 returns true with grads untouched.
    {
        refill();
        const std::vector<uint8_t> mask = {0, 0, 0};
        EXPECT_TRUE(Llm_TrainBackward(model, st, tokens, cache, mask, &grads));
        untouched();
    }

    // 4. A masked position whose next token is one past vocab: the range guard refuses before any grads write.
    {
        refill();
        const std::vector<int32_t> tokens2 = {3, 17, static_cast<int32_t>(model.vocab)};
        const std::vector<uint8_t> mask = {1, 1, 1};
        EXPECT_FALSE(Llm_TrainBackward(model, st, tokens2, cache, mask, &grads));
        untouched();
    }

    // 5. A masked position whose next token is negative: it wraps to a huge uint32_t, so the range guard refuses before any grads write.
    {
        refill();
        const std::vector<int32_t> tokens3 = {3, -1, 42};
        const std::vector<uint8_t> mask = {1, 1, 1};
        EXPECT_FALSE(Llm_TrainBackward(model, st, tokens3, cache, mask, &grads));
        untouched();
    }
}

TEST(LlmTrain, QNormBackwardAccepted) {
    // Same fixture as BackwardRejectsBadMask: the synthetic model, trainer rank 2, every B left at zero.
    std::vector<uint8_t> rbm;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(7, &rbm, &err)) << err;
    RbmFile file;
    ASSERT_TRUE(Rbm_Parse(rbm.data(), rbm.size(), true, &file, &err)) << err;
    LlmModel model;
    ASSERT_TRUE(Llm_ModelLoad(file, &model, &err)) << err;
    LlmTrainState st;
    ASSERT_TRUE(Llm_TrainInit(model, 2, 123, &st));

    // Layer 0 carries q/k norms, so the backward must run the per-head norm path instead of refusing.
    model.layers[0].qNorm.assign(model.headDim, 0.0f);
    model.layers[0].kNorm.assign(model.headDim, 0.0f);
    for (uint32_t d = 0; d < model.headDim; ++d) {
        model.layers[0].qNorm[d] = 1.0f + 0.1f * static_cast<float>(d);
        model.layers[0].kNorm[d] = 1.0f - 0.05f * static_cast<float>(d);
    }

    const std::vector<int32_t> tokens = {3, 17, 42};
    LlmTrainCache cache;
    ASSERT_TRUE(Llm_TrainForward(model, st, nullptr, tokens, &cache));
    LlmTrainGrads grads;
    grads.layers.assign(model.nLayers, std::array<LlmTrainGrad, 7>());
    for (uint32_t l = 0; l < model.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            grads.layers[l][s].ga.assign(st.layers[l][s].a.size(), 0.0f);
            grads.layers[l][s].gb.assign(st.layers[l][s].b.size(), 0.0f);
        }
    }
    const std::vector<uint8_t> mask = {1, 1, 1};
    ASSERT_TRUE(Llm_TrainBackward(model, st, tokens, cache, mask, &grads));

    // The q path still reaches the slot-0 adapter gradient with every B at zero, so slot 0's gb is nonzero somewhere.
    bool any = false;
    for (size_t i = 0; i < grads.layers[0][0].gb.size(); ++i) {
        if (grads.layers[0][0].gb[i] != 0.0f) any = true;
    }
    EXPECT_TRUE(any);
}

TEST(LlmTrain, BackwardFiniteDiffEndToEnd) {
    // Same synthetic model and trainer as the other finite-diff tests: rank 2, seed 123.
    std::vector<uint8_t> rbm;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(7, &rbm, &err)) << err;
    RbmFile file;
    ASSERT_TRUE(Rbm_Parse(rbm.data(), rbm.size(), true, &file, &err)) << err;
    LlmModel model;
    ASSERT_TRUE(Llm_ModelLoad(file, &model, &err)) << err;
    LlmTrainState st;
    ASSERT_TRUE(Llm_TrainInit(model, 2, 123, &st)) << err;

    // LCG over one stream: x = x*6364136223846793005 + 1442695040888963407, then AMP * int32(x>>33) / 2^31.
    uint64_t x = 12345;
    auto draw = [&x](float amp) -> float {
        x = x * 6364136223846793005ULL + 1442695040888963407ULL;
        return amp * static_cast<float>(static_cast<int32_t>(x >> 33)) / 2147483648.0f;
    };
    // Every B starts at zero, which would hide the adapter entirely: fill all of them, AMP 0.005.
    for (uint32_t l = 0; l < model.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            for (size_t i = 0; i < st.layers[l][s].b.size(); ++i) st.layers[l][s].b[i] = draw(0.005f);
        }
    }

    const std::vector<int32_t> tokens = {3, 17, 42};
    const std::vector<uint8_t> mask = {1, 1, 1};

    LlmTrainCache cache;
    ASSERT_TRUE(Llm_TrainForward(model, st, nullptr, tokens, &cache));  // kv ignored

    // Loss in double, straight from the cache logits: mean cross-entropy at t=0 (target 17) and t=1 (target 42).
    auto lossFn = [&]() -> double {
        double s = 0;
        for (uint32_t t = 0; t < 2; ++t) {
            const float* lg = cache.logits.data() + static_cast<size_t>(t) * model.vocab;
            const int32_t target = (t == 0) ? 17 : 42;
            double mx = -std::numeric_limits<double>::infinity();
            for (uint32_t v = 0; v < model.vocab; ++v) mx = std::max(mx, static_cast<double>(lg[v]));
            double sum = 0;
            for (uint32_t v = 0; v < model.vocab; ++v) sum += std::exp(lg[v] - mx);
            s += (mx + std::log(sum)) - static_cast<double>(lg[target]);
        }
        return s / 2.0;
    };

    // Grads sized for every layer and slot.
    LlmTrainGrads grads;
    grads.layers.assign(model.nLayers, std::array<LlmTrainGrad, 7>());
    for (uint32_t l = 0; l < model.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            grads.layers[l][s].ga.assign(st.layers[l][s].a.size(), 0.0f);
            grads.layers[l][s].gb.assign(st.layers[l][s].b.size(), 0.0f);
        }
    }
    ASSERT_TRUE(Llm_TrainBackward(model, st, tokens, cache, mask, &grads));

    // Central finite difference, h = 2e-3, over every layer, slot, ga/gb, and k in {0, size/2, size-1}.
    const float h = 2e-3f;
    for (uint32_t l = 0; l < model.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            // ga
            {
                auto& ga = grads.layers[l][s].ga;
                for (size_t k : {size_t(0), ga.size() / 2, ga.size() - 1}) {
                    const float sv = st.layers[l][s].a[k];
                    st.layers[l][s].a[k] = sv + h;
                    ASSERT_TRUE(Llm_TrainForward(model, st, nullptr, tokens, &cache));
                    const double lp = lossFn();
                    st.layers[l][s].a[k] = sv - h;
                    ASSERT_TRUE(Llm_TrainForward(model, st, nullptr, tokens, &cache));
                    const double lm = lossFn();
                    st.layers[l][s].a[k] = sv;
                    ASSERT_TRUE(Llm_TrainForward(model, st, nullptr, tokens, &cache));
                    const double fd = (lp - lm) / (2.0 * 2e-3);
                    EXPECT_NEAR(ga[k], fd, 1e-2 * (1.0 + fabs(fd)))
                        << "l=" << l << " s=" << s << " ga[" << k << "] analytic " << ga[k] << " fd " << fd;
                }
            }
            // gb
            {
                auto& gb = grads.layers[l][s].gb;
                for (size_t k : {size_t(0), gb.size() / 2, gb.size() - 1}) {
                    const float sv = st.layers[l][s].b[k];
                    st.layers[l][s].b[k] = sv + h;
                    ASSERT_TRUE(Llm_TrainForward(model, st, nullptr, tokens, &cache));
                    const double lp = lossFn();
                    st.layers[l][s].b[k] = sv - h;
                    ASSERT_TRUE(Llm_TrainForward(model, st, nullptr, tokens, &cache));
                    const double lm = lossFn();
                    st.layers[l][s].b[k] = sv;
                    ASSERT_TRUE(Llm_TrainForward(model, st, nullptr, tokens, &cache));
                    const double fd = (lp - lm) / (2.0 * 2e-3);
                    EXPECT_NEAR(gb[k], fd, 1e-2 * (1.0 + fabs(fd)))
                        << "l=" << l << " s=" << s << " gb[" << k << "] analytic " << gb[k] << " fd " << fd;
                }
            }
        }
    }
}

// ---- Step tests ----

struct StepTestFixture {
    std::vector<uint8_t> rbm;
    RbmFile file;
    LlmModel model;
    LlmTrainState st;
    std::string err;
    bool ok = false;

    void Init() {
        if (!Synth_Rbm(7, &rbm, &err)) return;
        if (!Rbm_Parse(rbm.data(), rbm.size(), true, &file, &err)) return;
        if (!Llm_ModelLoad(file, &model, &err)) return;
        if (!Llm_TrainInit(model, 2, 123, &st)) { err = "train init failed"; return; }
        // B must be nonzero: with B = 0 the first step's gradient on A is exactly zero.
        uint64_t x = 12345;
        for (uint32_t l = 0; l < model.nLayers; ++l) {
            for (uint32_t s = 0; s < 7; ++s) {
                LlmTrainMat& mat = st.layers[l][s];
                for (size_t i = 0; i < mat.b.size(); ++i) {
                    x = x * 6364136223846793005ULL + 1442695040888963407ULL;
                    mat.b[i] = 0.05f * static_cast<float>(static_cast<int32_t>(x >> 33)) / 2147483648.0f;
                }
            }
        }
        ok = true;
    }
};

TEST(LlmTrain, StepLossMatchesMaskedCE) {
    StepTestFixture fx;
    fx.Init();
    ASSERT_TRUE(fx.ok) << fx.err;

    const std::vector<int32_t> tokens = {3, 17, 42};
    const std::vector<uint8_t> mask = {1, 1, 1};

    LlmTrainState st2 = fx.st;
    LlmKv kv2{};
    LlmTrainCache cache2;
    ASSERT_TRUE(Llm_TrainForward(fx.model, st2, &kv2, tokens, &cache2));

    double handSum = 0.0;
    for (size_t t = 0; t < tokens.size(); ++t) {
        if (mask[t] != 0 && t + 1 < tokens.size()) {
            const float* logits = cache2.logits.data() + t * fx.model.vocab;
            handSum += Llm_TrainCrossEntropy(logits, fx.model.vocab, tokens[t + 1]);
        }
    }

    double loss = 0.0;
    ASSERT_TRUE(Llm_TrainStep(fx.model, fx.st, tokens, mask, 0.02f, &loss));
    EXPECT_NEAR(loss, handSum / 2.0, 1e-6);
    EXPECT_EQ(fx.st.t, 1u);

    // Adam moved parameters: verify the training state changed overall.
    EXPECT_NE(fx.st.layers[0][4].b, st2.layers[0][4].b);
    EXPECT_NE(fx.st.layers[0][6].b, st2.layers[0][6].b);
}

TEST(LlmTrain, StepMaskedPositionExcluded) {
    StepTestFixture fx;
    fx.Init();
    ASSERT_TRUE(fx.ok) << fx.err;

    const std::vector<int32_t> tokens = {3, 17, 42, 9};   // T = 4

    // Case A: full mask, N = 3 (t = 0,1,2; t+1 < T).
    LlmTrainState stA = fx.st;
    double lossA = 0.0;
    ASSERT_TRUE(Llm_TrainStep(fx.model, stA, tokens, {1, 1, 1, 1}, 0.02f, &lossA));
    ASSERT_TRUE(std::isfinite(lossA));

    // Case B: mask {0,1,1,1} excludes interior position 0, so N = 2.
    // Expected loss from a fresh forward on an untouched copy of the state:
    // (CE(logits[1], tokens[2]) + CE(logits[2], tokens[3])) / 2.
    LlmTrainState stB = fx.st;
    LlmKv kvB{};
    LlmTrainCache cacheB;
    ASSERT_TRUE(Llm_TrainForward(fx.model, stB, &kvB, tokens, &cacheB));
    double expectedB = 0.0;
    expectedB += Llm_TrainCrossEntropy(cacheB.logits.data() + 1 * fx.model.vocab, fx.model.vocab, tokens[2]);
    expectedB += Llm_TrainCrossEntropy(cacheB.logits.data() + 2 * fx.model.vocab, fx.model.vocab, tokens[3]);
    expectedB /= 2.0;
    double lossB = 0.0;
    ASSERT_TRUE(Llm_TrainStep(fx.model, stB, tokens, {0, 1, 1, 1}, 0.02f, &lossB));
    EXPECT_NEAR(lossB, expectedB, 1e-6);
    EXPECT_GT(std::fabs(lossB - lossA), 1e-4);

    // Case C: mask {0,0,0,1} leaves no position with t+1 < T, so N = 0:
    // lossOut is 0.0 and st.t is unchanged.
    LlmTrainState stC = fx.st;
    const uint64_t tBefore = stC.t;
    double lossC = 0.0;
    ASSERT_TRUE(Llm_TrainStep(fx.model, stC, tokens, {0, 0, 0, 1}, 0.02f, &lossC));
    EXPECT_EQ(lossC, 0.0);
    EXPECT_EQ(stC.t, tBefore);
}

TEST(LlmTrain, StepRejectsBadInput) {
    StepTestFixture fx;
    fx.Init();
    ASSERT_TRUE(fx.ok) << fx.err;

    double loss = 0.0;
    EXPECT_FALSE(Llm_TrainStep(fx.model, fx.st, {}, {0, 1, 1}, 0.02f, &loss));
    EXPECT_FALSE(Llm_TrainStep(fx.model, fx.st, {3, 17, 42}, {1}, 0.02f, &loss));
    EXPECT_FALSE(Llm_TrainStep(fx.model, fx.st, {3, 17, 512}, {0, 1, 1}, 0.02f, &loss));
    ASSERT_TRUE(Llm_TrainStep(fx.model, fx.st, {3, 17, 42}, {0, 0, 0}, 0.02f, &loss));
    EXPECT_EQ(loss, 0.0);
    EXPECT_EQ(fx.st.t, 0u);
}

TEST(LlmTrain, StepLosesFalls) {
    StepTestFixture fx;
    fx.Init();
    ASSERT_TRUE(fx.ok) << fx.err;

    const std::vector<int32_t> tokens = {3, 17, 42};
    const std::vector<uint8_t> mask = {1, 1, 1};
    std::vector<double> losses;

    for (int k = 0; k < 40; ++k) {
        double loss = 0.0;
        ASSERT_TRUE(Llm_TrainStep(fx.model, fx.st, tokens, mask, 0.02f, &loss));
        ASSERT_TRUE(std::isfinite(loss));
        losses.push_back(loss);
    }

    EXPECT_EQ(fx.st.t, 40u);

    double firstMean = 0.0, lastMean = 0.0;
    for (int i = 0; i < 5; ++i) firstMean += losses[i];
    for (int i = 35; i < 40; ++i) lastMean += losses[i];
    firstMean /= 5.0;
    lastMean /= 5.0;
    EXPECT_LE(lastMean, 0.9 * firstMean);

    // determinism: forward on the final state twice produces identical masked CE.
    LlmKv kv1{};
    LlmTrainCache cache1;
    ASSERT_TRUE(Llm_TrainForward(fx.model, fx.st, &kv1, tokens, &cache1));
    double ce1 = 0.0;
    for (size_t t = 0; t < tokens.size(); ++t) {
        if (mask[t] != 0 && t + 1 < tokens.size())
            ce1 += Llm_TrainCrossEntropy(cache1.logits.data() + t * fx.model.vocab, fx.model.vocab, tokens[t + 1]);
    }
    ce1 /= 2.0;

    LlmKv kv2{};
    LlmTrainCache cache2;
    ASSERT_TRUE(Llm_TrainForward(fx.model, fx.st, &kv2, tokens, &cache2));
    double ce2 = 0.0;
    for (size_t t = 0; t < tokens.size(); ++t) {
        if (mask[t] != 0 && t + 1 < tokens.size())
            ce2 += Llm_TrainCrossEntropy(cache2.logits.data() + t * fx.model.vocab, fx.model.vocab, tokens[t + 1]);
    }
    ce2 /= 2.0;
    EXPECT_NEAR(ce1, ce2, 1e-6);
    // The loss output from step 39 is computed before the 40th Adam update, so it
    // reflects the state after 39 updates. A forward on the final (40-update) state
    // gives a different loss; verify determinism instead.
    EXPECT_TRUE(std::isfinite(ce1));
}
#endif // RAYLIBGAME_UNIT_TESTS
