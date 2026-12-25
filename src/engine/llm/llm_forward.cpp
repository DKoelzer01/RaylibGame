#include "llm/llm_model.h"
#include "llm/llm_lora.h"
#include "llm/llm_pool.h"
#include "llm/llm_quant.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <exception>
#include <vector>

// Positions of layer l, position p inside the cache: one contiguous block of kvDim floats per (layer, position), so
// the whole cache is nLayers*cap*kvDim floats (Q8_0 rows: one 32-float block per 32 floats of it) and cap is the
// capacity Llm_KvInit recorded, falling back to the slab size when that field is still zero.
static uint32_t KvCap(const LlmModel& m, const LlmKv& kv) {
    if (kv.cap != 0u) return kv.cap;
    const uint32_t kvDim = m.nKvHeads * m.headDim;
    const size_t floatsPerRow = kv.q8 ? static_cast<size_t>(kvDim / 32) * sizeof(LlmQ8Block) : kvDim;
    const size_t rows = kv.q8 ? kv.kq.size() : kv.k.size();
    return static_cast<uint32_t>(rows / (static_cast<size_t>(m.nLayers) * floatsPerRow));
}

static size_t KvOffset(const LlmModel& m, const LlmKv& kv, uint32_t l, uint32_t p) {
    const uint32_t kvDim = m.nKvHeads * m.headDim;
    const uint32_t cap = KvCap(m, kv);
    return (static_cast<size_t>(l) * cap + p) * kvDim;
}

// One cached head (headDim floats of a key or value row) of kv head `kvh`, layer l, at ABSOLUTE position t: the shared
// prefix owns t < its length, the cache's own slab owns the rest, so the caller never has to know which of the two
// segments a position fell in. A q8 segment holds no floats, so just that head's values are dequantised into `scratch`
// (headDim floats) and that buffer is returned instead.
static const float* KvRow(const LlmModel& m, const LlmKv& kv, uint32_t l, uint32_t t, bool key, uint32_t kvh,
                          float* scratch) {
    const uint32_t headDim = m.headDim;
    const uint32_t kvDim = m.nKvHeads * headDim;
    const uint32_t blocks = kvDim / 32u;  // one Q8_0 block per 32 floats of a row
    const uint32_t first = kvh * headDim;  // the head's first float within the row
    size_t base = 0;  // the row's first block, in the segment's block storage
    const std::vector<LlmQ8Block>* q = nullptr;
    if (kv.prefix && t < kv.prefix->len) {
        const size_t row = static_cast<size_t>(l) * kv.prefix->len + t;
        if (kv.prefix->q8) {
            q = key ? &kv.prefix->kq : &kv.prefix->vq;
            base = row * blocks;
        } else {
            return (key ? kv.prefix->k : kv.prefix->v).data() + row * kvDim + first;
        }
    } else {
        const uint32_t p = t - (kv.prefix ? kv.prefix->len : 0u);
        const size_t off = KvOffset(m, kv, l, p);
        if (!kv.q8) return (key ? kv.k : kv.v).data() + off + first;
        q = key ? &kv.kq : &kv.vq;
        base = off / 32u;  // off is a multiple of kvDim, hence of 32
    }
    // A head need not start or end on a block boundary, so each block contributes the part that overlaps the head.
    for (uint32_t d = 0; d < headDim;) {
        const LlmQ8Block& blk = (*q)[base + (first + d) / 32u];
        const uint32_t in = (first + d) % 32u;
        const uint32_t n = std::min(32u - in, headDim - d);
        for (uint32_t j = 0; j < n; ++j) scratch[d + j] = blk.d * static_cast<float>(blk.q[in + j]);
        d += n;
    }
    return scratch;
}

// Cache capacity for a run on a fresh cache that writes at most `positions` rows: never past what Llm_KvInit holds, so
// an over-length run is rejected or stopped exactly where the full-size cache would do it.
static uint32_t KvScratchCap(const LlmModel& m, size_t positions) {
    return static_cast<uint32_t>(std::min(positions, static_cast<size_t>(std::min(m.ctx, 4096u))));
}

void Llm_KvInitSized(const LlmModel& m, LlmKv* kv, uint32_t cap, bool q8) {
    const uint32_t kvDim = m.nKvHeads * m.headDim;
    const size_t n = static_cast<size_t>(m.nLayers) * cap * kvDim;
    kv->cap = cap;
    kv->len = 0;
    // Q8_0 rows: a row is kvDim/32 blocks, which only works when kvDim is a multiple of the block size.
    if (q8 && kvDim % 32u == 0u) {
        kv->q8 = true;
        kv->kq.assign(static_cast<size_t>(m.nLayers) * cap * (kvDim / 32u), LlmQ8Block{0.0f, {0}});
        kv->vq = kv->kq;  // the same layout, so the two can be filled in place
        kv->k.clear();
        kv->v.clear();
        return;
    }
    kv->q8 = false;
    kv->kq.clear();
    kv->vq.clear();
    kv->k.assign(n, 0.0f);
    kv->v.assign(n, 0.0f);
}

void Llm_KvInit(const LlmModel& m, LlmKv* kv, bool q8) {
    // beyond the model context a cache is never read: flat 4096 positions per layer
    Llm_KvInitSized(m, kv, m.ctx < 4096u ? m.ctx : 4096u, q8);
}

void Llm_KvTruncate(LlmKv* kv, uint32_t len) {
    const uint32_t plen = kv->prefix ? kv->prefix->len : 0u;
    if (len < plen) len = plen;
    if (len > kv->len) len = kv->len;
    kv->len = len;
}

// The LoRA delta for one slot of one layer, on the same buffers as that slot's Llm_MatVec. Null adapter or a layer the
// adapter does not cover is a no-op (Llm_LoraAdd itself also no-ops on !present).
static inline void LoraAt(const LlmAdapter* ad, uint32_t l, uint32_t slot, LlmPath path, const float* x, float* y) {
    if (ad && l < ad->layers.size()) Llm_LoraAdd(ad->layers[l][slot], path, ad->scale, x, y);
}

// Llm_MatVecPool's own fallback is the twin path, so pooling is only bit-safe under kLlmPathTwin.
static inline void MatVecP(LlmPool* pool, const LlmMat& w, LlmPath path, const float* x, float* y) {
    if (pool != nullptr && path == kLlmPathTwin) Llm_MatVecPool(pool, w, x, y);
    else Llm_MatVec(w, path, x, y);
}

bool Llm_ForwardToken(const LlmModel& m, LlmPath path, LlmKv* kv, int32_t token,
                      std::vector<float>* logits, std::vector<float>* hiddenOut, const LlmAdapter* ad,
                      const std::atomic<bool>* cancel, LlmPool* pool) {
    const uint32_t hidden = m.hidden, ffn = m.ffn, headDim = m.headDim;
    const uint32_t nHeads = m.nHeads, nKvHeads = m.nKvHeads;
    const uint32_t headsPerKv = nHeads / nKvHeads;
    const uint32_t kvDim = nKvHeads * headDim;
    const uint32_t cap = KvCap(m, *kv);
    const uint32_t pos = kv->len;  // absolute position: prefix positions plus own positions, RoPE angles included
    const uint32_t plen = kv->prefix ? kv->prefix->len : 0u;
    const uint32_t ownPos = pos - plen;  // where this row lands in the own slab

    if (pos >= m.ctx || ownPos >= cap || token < 0 || static_cast<uint32_t>(token) >= m.vocab) return false;  // logits untouched

    if (hiddenOut) hiddenOut->assign(static_cast<size_t>(m.nLayers) * hidden, 0.0f);

    // The token id becomes the first residual state: the dequantised embedding row `token`.
    std::vector<float> h(hidden), xn(hidden), q(nHeads * headDim), k(kvDim), v(kvDim);
    std::vector<float> rowBuf(headDim);  // one cached head dequantised on the fly, reused by every attention read
    Llm_DequantRow(m.embd.quant, m.embd.data + static_cast<size_t>(token) * m.embd.rowBytes, m.embd.rowLen, h.data());
    for (uint32_t i = 0; i < hidden; ++i) h[i] *= m.embScale;

    for (uint32_t l = 0; l < m.nLayers; ++l) {
        if (cancel && cancel->load(std::memory_order_relaxed)) return false;  // logits untouched, kv->len not advanced
        const LlmLayer& layer = m.layers[l];

        Llm_RmsNorm(h.data(), layer.attnNorm.data(), hidden, m.eps, xn.data());
        MatVecP(pool, layer.q, path, xn.data(), q.data());
        LoraAt(ad, l, 0, path, xn.data(), q.data());
        MatVecP(pool, layer.k, path, xn.data(), k.data());
        LoraAt(ad, l, 1, path, xn.data(), k.data());
        MatVecP(pool, layer.v, path, xn.data(), v.data());
        LoraAt(ad, l, 2, path, xn.data(), v.data());
        // The attention biases are optional in .rbm: an empty vector means the tensor was absent.
        if (!layer.qBias.empty()) for (uint32_t i = 0; i < q.size(); ++i) q[i] += layer.qBias[i];
        if (!layer.kBias.empty()) for (uint32_t i = 0; i < k.size(); ++i) k[i] += layer.kBias[i];
        if (!layer.vBias.empty()) for (uint32_t i = 0; i < v.size(); ++i) v[i] += layer.vBias[i];

        // Q/K norm is per head; RmsNorm must not alias its output, so each head goes through a temp buffer.
        if (!layer.qNorm.empty()) {
            std::vector<float> tmp(headDim);
            for (uint32_t i = 0; i < nHeads; ++i) {
                Llm_RmsNorm(q.data() + i * headDim, layer.qNorm.data(), headDim, m.eps, tmp.data());
                std::memcpy(q.data() + i * headDim, tmp.data(), headDim * sizeof(float));
            }
        }
        if (!layer.kNorm.empty()) {
            std::vector<float> tmp(headDim);
            for (uint32_t i = 0; i < nKvHeads; ++i) {
                Llm_RmsNorm(k.data() + i * headDim, layer.kNorm.data(), headDim, m.eps, tmp.data());
                std::memcpy(k.data() + i * headDim, tmp.data(), headDim * sizeof(float));
            }
        }

        for (uint32_t i = 0; i < nHeads; ++i) Llm_Rope(q.data() + i * headDim, headDim, pos, m.ropeBase, m.ropeInterleaved);
        for (uint32_t i = 0; i < nKvHeads; ++i) Llm_Rope(k.data() + i * headDim, headDim, pos, m.ropeBase, m.ropeInterleaved);

        // Cache this position before attending: the query attends over positions 0..pos inclusive.
        const size_t off = KvOffset(m, *kv, l, ownPos);
        if (kv->q8) {
            // off is a multiple of kvDim, hence of 32, so the row starts on a block boundary.
            Llm_QuantizeQ8_0(k.data(), kvDim, &kv->kq[off / 32u]);
            Llm_QuantizeQ8_0(v.data(), kvDim, &kv->vq[off / 32u]);
        } else {
            std::memcpy(kv->k.data() + off, k.data(), kvDim * sizeof(float));
            std::memcpy(kv->v.data() + off, v.data(), kvDim * sizeof(float));
        }

        // Grouped-query attention: two query heads share one cached key/value head.
        std::vector<float> attnOut(nHeads * headDim), s(pos + 1);
        const float scale = m.attnScale > 0.0f ? m.attnScale : 1.0f / sqrtf(static_cast<float>(headDim));
        for (uint32_t hq = 0; hq < nHeads; ++hq) {
            const uint32_t kvh = hq / headsPerKv;
            const float* qh = q.data() + hq * headDim;
            for (uint32_t t = 0; t <= pos; ++t) {
                const float* kh = KvRow(m, *kv, l, t, true, kvh, rowBuf.data());
                float acc = 0.0f;
                for (uint32_t d = 0; d < headDim; ++d) acc += qh[d] * kh[d];
                s[t] = acc * scale;
            }
            Llm_Softmax(s.data(), pos + 1);
            float* out = attnOut.data() + hq * headDim;
            for (uint32_t d = 0; d < headDim; ++d) out[d] = 0.0f;
            for (uint32_t t = 0; t <= pos; ++t) {
                const float* vh = KvRow(m, *kv, l, t, false, kvh, rowBuf.data());
                for (uint32_t d = 0; d < headDim; ++d) out[d] += s[t] * vh[d];
            }
        }

        std::vector<float> o(hidden);
        MatVecP(pool, layer.o, path, attnOut.data(), o.data());
        LoraAt(ad, l, 3, path, attnOut.data(), o.data());
        for (uint32_t i = 0; i < hidden; ++i) h[i] += o[i] * m.residScale;

        Llm_RmsNorm(h.data(), layer.ffnNorm.data(), hidden, m.eps, xn.data());
        std::vector<float> g(ffn), u(ffn), a(ffn);
        MatVecP(pool, layer.gate, path, xn.data(), g.data());
        LoraAt(ad, l, 4, path, xn.data(), g.data());
        MatVecP(pool, layer.up, path, xn.data(), u.data());
        LoraAt(ad, l, 5, path, xn.data(), u.data());
        for (uint32_t i = 0; i < ffn; ++i) a[i] = Llm_Silu(g[i]) * u[i];
        std::vector<float> dn(hidden);
        MatVecP(pool, layer.down, path, a.data(), dn.data());
        LoraAt(ad, l, 6, path, a.data(), dn.data());
        for (uint32_t i = 0; i < hidden; ++i) h[i] += dn[i] * m.residScale;

        if (hiddenOut) {
            std::memcpy(hiddenOut->data() + static_cast<size_t>(l) * hidden, h.data(), hidden * sizeof(float));
        }
    }

    kv->len++;
    Llm_RmsNorm(h.data(), m.outNorm.data(), hidden, m.eps, xn.data());
    logits->resize(m.vocab);
    MatVecP(pool, m.head, path, xn.data(), logits->data());
    if (m.logitScale != 0.0f) for (float& x : *logits) x /= m.logitScale;
    return true;
}

// The shared prefix is the cache of the persona tokens, replayed once on a throwaway cache and then copied out: the
// caller shares it by const reference instead of re-running those positions on every session.
bool Llm_KvPrefixBuild(const LlmModel& m, LlmPath path, const LlmAdapter* ad, const std::vector<int32_t>& tokens,
                       LlmKvPrefix* out, bool q8) {
    if (tokens.empty()) return false;
    LlmKv tmp;
    Llm_KvInitSized(m, &tmp, KvScratchCap(m, tokens.size()), q8);  // the prompt is all this cache ever holds
    std::vector<float> logits;
    // Batched prefill of the persona tokens: the same cache rows the per-token loop wrote, in one pass.
    // The logits are discarded here (the prefix keeps only the cache rows); prefill computes them
    // once for the last token instead of once per token.
    if (!Llm_ForwardPrefill(m, path, &tmp, tokens, &logits, ad)) return false;
    const uint32_t n = tmp.len;
    const uint32_t kvDim = m.nKvHeads * m.headDim;
    if (tmp.q8) {
        const size_t nB = static_cast<size_t>(m.nLayers) * n * (kvDim / 32u);
        out->kq.assign(nB, LlmQ8Block{0.0f, {0}});
        out->vq.assign(nB, LlmQ8Block{0.0f, {0}});
    } else {
        out->k.assign(static_cast<size_t>(m.nLayers) * n * kvDim, 0.0f);
        out->v.assign(static_cast<size_t>(m.nLayers) * n * kvDim, 0.0f);
    }
    for (uint32_t l = 0; l < m.nLayers; ++l) {
        // The throwaway cache has no prefix, so its layer stride is its own capacity and its first n positions are the
        // whole prefix; the copy re-packs them with a layer stride of n.
        const size_t src = KvOffset(m, tmp, l, 0);
        if (tmp.q8) {
            const size_t srcB = src / 32u;  // one Q8_0 block per 32 floats of a row
            const size_t dstB = static_cast<size_t>(l) * n * (kvDim / 32u);
            const size_t nB = static_cast<size_t>(n) * (kvDim / 32u);
            std::memcpy(out->kq.data() + dstB, tmp.kq.data() + srcB, nB * sizeof(LlmQ8Block));
            std::memcpy(out->vq.data() + dstB, tmp.vq.data() + srcB, nB * sizeof(LlmQ8Block));
            continue;
        }
        const size_t dst = static_cast<size_t>(l) * n * kvDim;
        std::memcpy(out->k.data() + dst, tmp.k.data() + src, static_cast<size_t>(n) * kvDim * sizeof(float));
        std::memcpy(out->v.data() + dst, tmp.v.data() + src, static_cast<size_t>(n) * kvDim * sizeof(float));
    }
    out->q8 = tmp.q8;
    out->len = n;

    // FNV-1a over the model identity, the adapter identity and the tokens, so a cache is only reused for the same
    // weights, persona and adapter.
    uint64_t h = 1469598103934665603ull;
    auto mix = [&h](const void* p, size_t nBytes) {
        const uint8_t* b = static_cast<const uint8_t*>(p);
        for (size_t i = 0; i < nBytes; ++i) { h ^= b[i]; h *= 1099511628211ull; }
    };
    const uint64_t modelId = m.id;
    const uint64_t baseHash = ad ? ad->baseHash : 0ull;
    const uint32_t rank = ad ? ad->rank : 0u;
    const uint8_t quant = tmp.q8 ? 1u : 0u;  // a q8 prefix must never be reused as an f32 one
    const uint64_t adId = ad ? ad->id : 0ull;
    // The scale changes every row of the delta, so it is part of the identity too; its bit pattern keeps the mix exact.
    const float adScale = ad ? ad->scale : 0.0f;
    uint32_t scaleBits = 0u;
    std::memcpy(&scaleBits, &adScale, sizeof(scaleBits));
    mix(&modelId, sizeof(modelId));
    mix(&baseHash, sizeof(baseHash));
    mix(&rank, sizeof(rank));
    mix(&adId, sizeof(adId));
    mix(&scaleBits, sizeof(scaleBits));
    mix(&quant, sizeof(quant));
    for (int32_t tok : tokens) {
        const uint32_t t = static_cast<uint32_t>(tok);
        mix(&t, sizeof(t));
    }
    out->key = h;
    return true;
}

bool Llm_ForwardSeqNoCache(const LlmModel& m, LlmPath path, const std::vector<int32_t>& tokens,
                           std::vector<float>* logitsLast, std::vector<float>* hiddenLast, const LlmAdapter* ad) {
    const size_t T = tokens.size();
    if (T == 0 || T > static_cast<size_t>(std::min(m.ctx, 4096u))) return false;
    for (size_t i = 0; i < T; ++i) {
        if (tokens[i] < 0 || static_cast<uint32_t>(tokens[i]) >= m.vocab) return false;
    }

    const uint32_t hidden = m.hidden, ffn = m.ffn, headDim = m.headDim;
    const uint32_t nHeads = m.nHeads, nKvHeads = m.nKvHeads;
    const uint32_t headsPerKv = nHeads / nKvHeads;
    const uint32_t kvDim = nKvHeads * headDim;

    if (hiddenLast) hiddenLast->assign(static_cast<size_t>(m.nLayers) * hidden, 0.0f);

    // Embed all T tokens: H[t] is the dequantised embedding row for tokens[t].
    std::vector<std::vector<float>> H(T, std::vector<float>(hidden));
    for (size_t t = 0; t < T; ++t) {
        Llm_DequantRow(m.embd.quant, m.embd.data + static_cast<size_t>(tokens[t]) * m.embd.rowBytes,
                       m.embd.rowLen, H[t].data());
        for (uint32_t i = 0; i < hidden; ++i) H[t][i] *= m.embScale;
    }

    for (uint32_t l = 0; l < m.nLayers; ++l) {
        const LlmLayer& layer = m.layers[l];

        // Compute Q, K, V for all positions in this layer.
        std::vector<std::vector<float>> Q(T, std::vector<float>(nHeads * headDim));
        std::vector<std::vector<float>> K(T, std::vector<float>(kvDim));
        std::vector<std::vector<float>> V(T, std::vector<float>(kvDim));

        std::vector<float> xn(hidden);
        for (size_t t = 0; t < T; ++t) {
            Llm_RmsNorm(H[t].data(), layer.attnNorm.data(), hidden, m.eps, xn.data());
            Llm_MatVec(layer.q, path, xn.data(), Q[t].data());
            LoraAt(ad, l, 0, path, xn.data(), Q[t].data());
            Llm_MatVec(layer.k, path, xn.data(), K[t].data());
            LoraAt(ad, l, 1, path, xn.data(), K[t].data());
            Llm_MatVec(layer.v, path, xn.data(), V[t].data());
            LoraAt(ad, l, 2, path, xn.data(), V[t].data());
            // The attention biases are optional in .rbm: an empty vector means the tensor was absent.
            if (!layer.qBias.empty()) for (uint32_t i = 0; i < nHeads * headDim; ++i) Q[t][i] += layer.qBias[i];
            if (!layer.kBias.empty()) for (uint32_t i = 0; i < kvDim; ++i) K[t][i] += layer.kBias[i];
            if (!layer.vBias.empty()) for (uint32_t i = 0; i < kvDim; ++i) V[t][i] += layer.vBias[i];

            // Q/K norm is per head; RmsNorm must not alias its output, so each head goes through a temp buffer.
            if (!layer.qNorm.empty()) {
                std::vector<float> tmp(headDim);
                for (uint32_t i = 0; i < nHeads; ++i) {
                    Llm_RmsNorm(Q[t].data() + i * headDim, layer.qNorm.data(), headDim, m.eps, tmp.data());
                    std::memcpy(Q[t].data() + i * headDim, tmp.data(), headDim * sizeof(float));
                }
            }
            if (!layer.kNorm.empty()) {
                std::vector<float> tmp(headDim);
                for (uint32_t i = 0; i < nKvHeads; ++i) {
                    Llm_RmsNorm(K[t].data() + i * headDim, layer.kNorm.data(), headDim, m.eps, tmp.data());
                    std::memcpy(K[t].data() + i * headDim, tmp.data(), headDim * sizeof(float));
                }
            }

            for (uint32_t i = 0; i < nHeads; ++i) Llm_Rope(Q[t].data() + i * headDim, headDim, static_cast<uint32_t>(t), m.ropeBase, m.ropeInterleaved);
            for (uint32_t i = 0; i < nKvHeads; ++i) Llm_Rope(K[t].data() + i * headDim, headDim, static_cast<uint32_t>(t), m.ropeBase, m.ropeInterleaved);
        }

        // Attention for each position t: query at position t attends over positions 0..t.
        for (size_t t = 0; t < T; ++t) {
            std::vector<float> attnOut(nHeads * headDim);
            std::vector<float> s(t + 1);
            const float scale = m.attnScale > 0.0f ? m.attnScale : 1.0f / sqrtf(static_cast<float>(headDim));
            for (uint32_t hq = 0; hq < nHeads; ++hq) {
                const uint32_t kvh = hq / headsPerKv;
                const float* qh = Q[t].data() + hq * headDim;
                for (size_t j = 0; j <= t; ++j) {
                    const float* kh = K[j].data() + kvh * headDim;
                    float acc = 0.0f;
                    for (uint32_t d = 0; d < headDim; ++d) acc += qh[d] * kh[d];
                    s[j] = acc * scale;
                }
                Llm_Softmax(s.data(), static_cast<uint32_t>(t + 1));
                float* out = attnOut.data() + hq * headDim;
                for (uint32_t d = 0; d < headDim; ++d) out[d] = 0.0f;
                for (size_t j = 0; j <= t; ++j) {
                    const float* vh = V[j].data() + kvh * headDim;
                    for (uint32_t d = 0; d < headDim; ++d) out[d] += s[j] * vh[d];
                }
            }

            std::vector<float> o(hidden);
            Llm_MatVec(layer.o, path, attnOut.data(), o.data());
            LoraAt(ad, l, 3, path, attnOut.data(), o.data());
            for (uint32_t i = 0; i < hidden; ++i) H[t][i] += o[i] * m.residScale;
        }

        // FFN for each position.
        for (size_t t = 0; t < T; ++t) {
            Llm_RmsNorm(H[t].data(), layer.ffnNorm.data(), hidden, m.eps, xn.data());
            std::vector<float> g(ffn), u(ffn), a(ffn);
            Llm_MatVec(layer.gate, path, xn.data(), g.data());
            LoraAt(ad, l, 4, path, xn.data(), g.data());
            Llm_MatVec(layer.up, path, xn.data(), u.data());
            LoraAt(ad, l, 5, path, xn.data(), u.data());
            for (uint32_t i = 0; i < ffn; ++i) a[i] = Llm_Silu(g[i]) * u[i];
            std::vector<float> dn(hidden);
            Llm_MatVec(layer.down, path, a.data(), dn.data());
            LoraAt(ad, l, 6, path, a.data(), dn.data());
            for (uint32_t i = 0; i < hidden; ++i) H[t][i] += dn[i] * m.residScale;
        }

        if (hiddenLast) {
            std::memcpy(hiddenLast->data() + static_cast<size_t>(l) * hidden, H[T - 1].data(), hidden * sizeof(float));
        }
    }

    if (logitsLast) {
        std::vector<float> xn(hidden);
        Llm_RmsNorm(H[T - 1].data(), m.outNorm.data(), hidden, m.eps, xn.data());
        logitsLast->resize(m.vocab);
        Llm_MatVec(m.head, path, xn.data(), logitsLast->data());
        if (m.logitScale != 0.0f) for (float& x : *logitsLast) x /= m.logitScale;
    }
    return true;
}

// Batched prefill of `tokens` into the cache, rows of ONE sequence: row t reads the cache at the ABSOLUTE positions
// start..pos(t) (start = kv->len before the call), so the K/V it writes are exactly the ones the token-by-token
// Llm_ForwardToken loop writes for the same positions. Row t's attention therefore runs after that row's own cache
// write, and every row's K/V of the layer is cached before the last row attends: per row the calls, in order, are
// those Llm_ForwardToken makes for that position, which is what keeps the result bit-identical to the loop.
bool Llm_ForwardPrefill(const LlmModel& m, LlmPath path, LlmKv* kv, const std::vector<int32_t>& tokens,
                        std::vector<float>* logitsLast, const LlmAdapter* ad, const std::atomic<bool>* cancel, LlmPool* pool) {
    const size_t T = tokens.size();
    // Validation first: a rejected call leaves the cache untouched (kv->len unchanged) and the logits alone.
    if (!kv || !logitsLast || T == 0) return false;
    for (size_t i = 0; i < T; ++i) {
        if (tokens[i] < 0 || static_cast<uint32_t>(tokens[i]) >= m.vocab) return false;
    }

    const uint32_t hidden = m.hidden, ffn = m.ffn, headDim = m.headDim;
    const uint32_t nHeads = m.nHeads, nKvHeads = m.nKvHeads;
    const uint32_t headsPerKv = nHeads / nKvHeads;
    const uint32_t kvDim = nKvHeads * headDim;
    const uint32_t start = kv->len;  // absolute position of row 0: prefix positions plus own positions, RoPE angles included
    const uint32_t plen = kv->prefix ? kv->prefix->len : 0u;
    const uint32_t cap = KvCap(m, *kv);
    // The position row t takes in the cache and in the RoPE angles; its slot in the own slab is the difference.
    auto pos = [start](size_t t) { return static_cast<uint64_t>(start) + static_cast<uint64_t>(t); };
    for (size_t t = 0; t < T; ++t) {
        if (pos(t) >= static_cast<uint64_t>(m.ctx)) return false;
        if (pos(t) - plen >= static_cast<uint64_t>(cap)) return false;
    }

    // The token ids become the first residual states: H[t] is the dequantised embedding row `tokens[t]`.
    std::vector<std::vector<float>> H(T, std::vector<float>(hidden));
    std::vector<float> rowBuf(headDim);  // one cached head dequantised on the fly, reused by every attention read
    for (size_t t = 0; t < T; ++t) {
        Llm_DequantRow(m.embd.quant, m.embd.data + static_cast<size_t>(tokens[t]) * m.embd.rowBytes,
                       m.embd.rowLen, H[t].data());
        for (uint32_t i = 0; i < hidden; ++i) H[t][i] *= m.embScale;
    }

    for (uint32_t l = 0; l < m.nLayers; ++l) {
        if (cancel && cancel->load(std::memory_order_relaxed)) return false;  // logits untouched, kv->len not advanced
        const LlmLayer& layer = m.layers[l];

        // Q, K and V of every row: one rmsnorm per row, then one batched Llm_MatMat per projection.
        const uint32_t qDim = nHeads * headDim;
        std::vector<float> XN(T * hidden);
        std::vector<float> Q(T * qDim), K(T * kvDim), V(T * kvDim);
        std::vector<float> A(T * qDim);  // attention output of every row
        for (size_t t = 0; t < T; ++t)
            Llm_RmsNorm(H[t].data(), layer.attnNorm.data(), hidden, m.eps, XN.data() + t * hidden);
        Llm_MatMat(layer.q, path, 0, qDim, T, XN.data(), Q.data(), pool);
        Llm_MatMat(layer.k, path, 0, kvDim, T, XN.data(), K.data(), pool);
        Llm_MatMat(layer.v, path, 0, kvDim, T, XN.data(), V.data(), pool);

        for (size_t t = 0; t < T; ++t) {
            float* q = Q.data() + t * qDim;
            float* k = K.data() + t * kvDim;
            float* v = V.data() + t * kvDim;
            const float* xrow = XN.data() + t * hidden;
            LoraAt(ad, l, 0, path, xrow, q);
            LoraAt(ad, l, 1, path, xrow, k);
            LoraAt(ad, l, 2, path, xrow, v);
            // The attention biases are optional in .rbm: an empty vector means the tensor was absent.
            if (!layer.qBias.empty()) for (uint32_t i = 0; i < nHeads * headDim; ++i) q[i] += layer.qBias[i];
            if (!layer.kBias.empty()) for (uint32_t i = 0; i < kvDim; ++i) k[i] += layer.kBias[i];
            if (!layer.vBias.empty()) for (uint32_t i = 0; i < kvDim; ++i) v[i] += layer.vBias[i];

            // Q/K norm is per head; RmsNorm must not alias its output, so each head goes through a temp buffer.
            if (!layer.qNorm.empty()) {
                std::vector<float> tmp(headDim);
                for (uint32_t i = 0; i < nHeads; ++i) {
                    Llm_RmsNorm(q + i * headDim, layer.qNorm.data(), headDim, m.eps, tmp.data());
                    std::memcpy(q + i * headDim, tmp.data(), headDim * sizeof(float));
                }
            }
            if (!layer.kNorm.empty()) {
                std::vector<float> tmp(headDim);
                for (uint32_t i = 0; i < nKvHeads; ++i) {
                    Llm_RmsNorm(k + i * headDim, layer.kNorm.data(), headDim, m.eps, tmp.data());
                    std::memcpy(k + i * headDim, tmp.data(), headDim * sizeof(float));
                }
            }

            const uint64_t p = pos(t);
            for (uint32_t i = 0; i < nHeads; ++i) Llm_Rope(q + i * headDim, headDim, static_cast<uint32_t>(p), m.ropeBase, m.ropeInterleaved);
            for (uint32_t i = 0; i < nKvHeads; ++i) Llm_Rope(k + i * headDim, headDim, static_cast<uint32_t>(p), m.ropeBase, m.ropeInterleaved);

            // Cache this row before attending: the query attends over the ABSOLUTE positions 0..pos(t) inclusive.
            const uint32_t ownPos = static_cast<uint32_t>(p - plen);  // where this row lands in the own slab
            const size_t off = KvOffset(m, *kv, l, ownPos);
            if (kv->q8) {
                // off is a multiple of kvDim, hence of 32, so the row starts on a block boundary.
                Llm_QuantizeQ8_0(k, kvDim, &kv->kq[off / 32u]);
                Llm_QuantizeQ8_0(v, kvDim, &kv->vq[off / 32u]);
            } else {
                std::memcpy(kv->k.data() + off, k, kvDim * sizeof(float));
                std::memcpy(kv->v.data() + off, v, kvDim * sizeof(float));
            }

            // Grouped-query attention: two query heads share one cached key/value head.
            float* attnOut = A.data() + t * qDim;
            std::vector<float> s(static_cast<size_t>(p) + 1);
            const float scale = m.attnScale > 0.0f ? m.attnScale : 1.0f / sqrtf(static_cast<float>(headDim));
            for (uint32_t hq = 0; hq < nHeads; ++hq) {
                const uint32_t kvh = hq / headsPerKv;
                const float* qh = q + hq * headDim;
                for (uint32_t u = 0; u <= static_cast<uint32_t>(p); ++u) {
                    const float* kh = KvRow(m, *kv, l, u, true, kvh, rowBuf.data());
                    float acc = 0.0f;
                    for (uint32_t d = 0; d < headDim; ++d) acc += qh[d] * kh[d];
                    s[u] = acc * scale;
                }
                Llm_Softmax(s.data(), static_cast<uint32_t>(p) + 1);
                float* out = attnOut + hq * headDim;
                for (uint32_t d = 0; d < headDim; ++d) out[d] = 0.0f;
                for (uint32_t u = 0; u <= static_cast<uint32_t>(p); ++u) {
                    const float* vh = KvRow(m, *kv, l, u, false, kvh, rowBuf.data());
                    for (uint32_t d = 0; d < headDim; ++d) out[d] += s[u] * vh[d];
                }
            }
        }

        // Batched o projection: row t's attention ran before any H update, and no attention reads H.
        std::vector<float> O(T * hidden);
        Llm_MatMat(layer.o, path, 0, hidden, T, A.data(), O.data(), pool);
        for (size_t t = 0; t < T; ++t) {
            LoraAt(ad, l, 3, path, A.data() + t * qDim, O.data() + t * hidden);
            for (uint32_t i = 0; i < hidden; ++i) H[t][i] += O[t * hidden + i] * m.residScale;
        }

        // FFN for every row: one batched Llm_MatMat per projection, bit-identical to the per-row matmuls it replaces.
        for (size_t t = 0; t < T; ++t)
            Llm_RmsNorm(H[t].data(), layer.ffnNorm.data(), hidden, m.eps, XN.data() + t * hidden);
        std::vector<float> G(T * ffn), U(T * ffn), A2(T * ffn);
        Llm_MatMat(layer.gate, path, 0, ffn, T, XN.data(), G.data(), pool);
        Llm_MatMat(layer.up, path, 0, ffn, T, XN.data(), U.data(), pool);
        for (size_t t = 0; t < T; ++t) {
            const float* xrow = XN.data() + t * hidden;
            LoraAt(ad, l, 4, path, xrow, G.data() + t * ffn);
            LoraAt(ad, l, 5, path, xrow, U.data() + t * ffn);
            for (uint32_t i = 0; i < ffn; ++i)
                A2[t * ffn + i] = Llm_Silu(G[t * ffn + i]) * U[t * ffn + i];
        }
        std::vector<float> DN(T * hidden);
        Llm_MatMat(layer.down, path, 0, hidden, T, A2.data(), DN.data(), pool);
        for (size_t t = 0; t < T; ++t) {
            LoraAt(ad, l, 6, path, A2.data() + t * ffn, DN.data() + t * hidden);
            for (uint32_t i = 0; i < hidden; ++i) H[t][i] += DN[t * hidden + i] * m.residScale;
        }
    }

    // Only once every row ran: the cache then holds start..start+T-1 absolute positions.
    kv->len = start + static_cast<uint32_t>(T);
    std::vector<float> xn(hidden);
    Llm_RmsNorm(H[T - 1].data(), m.outNorm.data(), hidden, m.eps, xn.data());
    logitsLast->resize(m.vocab);
    MatVecP(pool, m.head, path, xn.data(), logitsLast->data());
    if (m.logitScale != 0.0f) for (float& x : *logitsLast) x /= m.logitScale;
    return true;
}

bool Llm_ForwardRows(const LlmModel& m, LlmPath path, std::vector<LlmKv>* kvs, const std::vector<int32_t>& tokens,
                     const std::vector<uint32_t>& adapterIds, const std::vector<const LlmAdapter*>& adapters,
                     std::vector<std::vector<float>>* logitsOut) {
    if (!kvs || !logitsOut) return false;
    const size_t R = kvs->size();
    if (R == 0 || tokens.size() != R || adapterIds.size() != R) return false;
    logitsOut->assign(R, std::vector<float>());
    for (size_t r = 0; r < R; ++r) {
        const uint32_t id = adapterIds[r];
        const LlmAdapter* ad = nullptr;
        if (id != 0) {
            if (id > adapters.size() || adapters[id - 1] == nullptr) return false;
            ad = adapters[id - 1];
        }
        if (!Llm_ForwardToken(m, path, &(*kvs)[r], tokens[r], &(*logitsOut)[r], nullptr, ad)) return false;
    }
    return true;
}

bool Llm_ForwardRowsRef(const LlmModel& m, LlmPath path, const std::vector<LlmKv*>& kvs, const std::vector<int32_t>& tokens,
                        const std::vector<uint32_t>& adapterIds, const std::vector<const LlmAdapter*>& adapters,
                        std::vector<std::vector<float>>* logitsOut, LlmPool* pool) {
    if (!logitsOut) return false;
    const size_t R = kvs.size();
    if (R == 0 || tokens.size() != R || adapterIds.size() != R) return false;
    // All ids validated before the first row runs: a bad id must not leave a half-advanced cache set.
    for (size_t r = 0; r < R; ++r) {
        const uint32_t id = adapterIds[r];
        if (id != 0 && (id > adapters.size() || adapters[id - 1] == nullptr)) return false;
    }
    logitsOut->assign(R, std::vector<float>());
    bool allOk = true;
    for (size_t r = 0; r < R; ++r) {
        const uint32_t id = adapterIds[r];
        const LlmAdapter* ad = nullptr;
        if (id != 0) ad = adapters[id - 1];
        // A failed row leaves its logits empty (never resized); later rows still run.
        if (!Llm_ForwardToken(m, path, kvs[r], tokens[r], &(*logitsOut)[r], nullptr, ad, nullptr, pool)) allOk = false;
    }
    return allOk;
}

int32_t Llm_Argmax(const float* v, size_t n) {
    // Lowest index wins ties; a NaN can never satisfy `>`, so it never wins.
    int32_t best = -1;
    float bestVal = 0.0f;
    for (size_t i = 0; i < n; ++i) {
        if (best < 0 || v[i] > bestVal) {
            bestVal = v[i];
            best = static_cast<int32_t>(i);
        }
    }
    return best;
}

bool Llm_Generate(const LlmModel& m, LlmPath path, const std::vector<int32_t>& prompt, uint32_t maxNew,
                  int32_t stopId, std::vector<int32_t>* out, LlmPool* pool) {
    out->clear();
    if (prompt.empty() || prompt.size() > static_cast<size_t>(std::min(m.ctx, 4096u))) return false;

    LlmKv kv;
    Llm_KvInit(m, &kv);

    std::vector<float> logits;
    for (size_t i = 0; i < prompt.size(); ++i) {
        if (!Llm_ForwardToken(m, path, &kv, prompt[i], &logits, nullptr, nullptr, nullptr, pool)) return false;
    }

    for (uint32_t i = 0; i < maxNew; ++i) {
        const int32_t next = Llm_Argmax(logits.data(), logits.size());
        if (next == stopId) break;
        out->push_back(next);
        if (kv.len >= static_cast<uint32_t>(std::min(m.ctx, 4096u))) break;  // no room left for another position
        if (!Llm_ForwardToken(m, path, &kv, next, &logits, nullptr, nullptr, nullptr, pool)) return false;
    }
    return true;
}

int32_t Llm_MaskedPick(const LlmTokenizer& tok, const GTrie& trie, const LlmGrammar& g, LlmSampler* sampler,
                       const std::vector<float>& logits, std::vector<int>* set, std::vector<uint8_t>* allowed,
                       std::vector<double>* maskMs) {
    const auto maskBegin = std::chrono::steady_clock::now();
    GMask_Compute(g, trie, *set, allowed);
    const auto maskEnd = std::chrono::steady_clock::now();
    if (maskMs != nullptr) maskMs->push_back(std::chrono::duration<double, std::milli>(maskEnd - maskBegin).count());
    allowed->resize(logits.size(), 0);
    const int32_t next = Samp_Pick(sampler, logits.data(), static_cast<int>(logits.size()), allowed->data());
    if (next < 0 || next == tok.eos) return next;
    std::vector<int> nxt;
    if (!GMask_Advance(g, tok, *set, next, &nxt)) return -1;
    set->swap(nxt);
    return next;
}

// The decode loop of both Llm_GenerateMasked overloads. logits are those of the last prompt token; fed (may be null)
// gains every token whose rows entered kv, so it grows exactly as kv->len does.
static bool DecodeMasked(const LlmModel& m, LlmPath path, LlmKv* kv, std::vector<float>* logits, uint32_t maxNew,
                         const LlmTokenizer& tok, const GTrie& trie, const LlmGrammar& g, LlmSampler* sampler,
                         std::vector<int32_t>* out, bool* finished, std::vector<double>* maskMs, LlmPool* pool,
                         const LlmAdapter* ad, const std::function<void(uint32_t)>* onToken,
                         const std::atomic<bool>* cancel, std::vector<int32_t>* fed) {
    std::vector<int> set;
    Gram_Start(g, &set);
    std::vector<uint8_t> allowed;
    for (uint32_t i = 0; i < maxNew; ++i) {
        if (cancel != nullptr && cancel->load()) return false;  // cancelled: *finished stays false; out keeps any tokens appended so far (empty only if none yet)
        const int32_t next = Llm_MaskedPick(tok, trie, g, sampler, *logits, &set, &allowed, maskMs);
        if (next < 0) return false;
        if (next == tok.eos) {
            if (finished != nullptr) *finished = true;
            break;
        }
        out->push_back(next);
        if (onToken != nullptr) (*onToken)(static_cast<uint32_t>(next));
        if (kv->len >= static_cast<uint32_t>(std::min(m.ctx, 4096u))) break;  // no room left for another position
        if (!Llm_ForwardToken(m, path, kv, next, logits, nullptr, ad, cancel, pool)) return false;
        if (fed != nullptr) fed->push_back(next);
    }
    return true;
}

bool Llm_GenerateMasked(const LlmModel& m, LlmPath path, const std::vector<int32_t>& prompt, uint32_t maxNew,
                        const LlmTokenizer& tok, const GTrie& trie, const LlmGrammar& g, LlmSampler* sampler,
                        std::vector<int32_t>* out, bool* finished, std::vector<double>* maskMs, LlmPool* pool,
                        const LlmAdapter* ad, std::shared_ptr<const LlmKvPrefix> prefix,
                        const std::function<void(uint32_t)>* onToken, const std::atomic<bool>* cancel) {
    out->clear();
    if (finished != nullptr) *finished = false;
    const uint32_t cap = static_cast<uint32_t>(std::min(m.ctx, 4096u));
    if (prompt.empty()) return false;
    // with a prefix the run needs prefix->len + the remaining prompt + the generated tokens of absolute positions
    if (prefix != nullptr) {
        if (static_cast<size_t>(prefix->len) + prompt.size() + maxNew > static_cast<size_t>(cap)) return false;
    } else if (prompt.size() > static_cast<size_t>(cap)) return false;
    if (trie.vocab > static_cast<int>(m.vocab)) return false;

    LlmKv kv;
    if (prefix != nullptr) {
        // own slab sized to the positions this run writes (remaining prompt + generated), as the scheduler does (llm_sched.cpp:252-255)
        Llm_KvInitSized(m, &kv, static_cast<uint32_t>(prompt.size()) + maxNew);
        kv.prefix = prefix;
        kv.len = prefix->len;  // len is the ABSOLUTE position count; the prefix already owns its positions
    } else {
        Llm_KvInitSized(m, &kv, KvScratchCap(m, prompt.size() + static_cast<size_t>(maxNew)));
    }

    std::vector<float> logits;
    // Batched prefill of the whole prompt: bit-identical to the token-by-token loop it replaces
    // (LlmForward.PrefillEqualsTokenByToken), starts at kv->len so a prefix's positions are kept, and
    // runs the head matmul once for the last token's logits instead of once per prompt token.
    if (!Llm_ForwardPrefill(m, path, &kv, prompt, &logits, ad, cancel, pool)) return false;

    return DecodeMasked(m, path, &kv, &logits, maxNew, tok, trie, g, sampler, out, finished, maskMs, pool, ad, onToken,
                        cancel, nullptr);
}

bool Llm_ConvKvFits(const LlmModel& m, size_t promptSize, uint32_t prefixLen, uint32_t maxNew) {
    if (promptSize <= prefixLen) return false;  // at least one token must be fed
    const uint64_t end = static_cast<uint64_t>(promptSize) + maxNew;
    return end <= std::min(m.ctx, 4096u) && end - prefixLen <= kLlmConvKvLimit.ownPositions;
}

// Everything besides the tokens that decides the cached rows: the fields of the game's EnginePrefixKey, plus the path.
static uint64_t ConvKvKey(const LlmModel& m, uint64_t weightsHash, const LlmAdapter* ad, LlmPath path, bool q8Prefix) {
    uint32_t scaleBits = 0u;
    if (ad != nullptr) std::memcpy(&scaleBits, &ad->scale, sizeof(scaleBits));
    const uint64_t f[] = {m.id, weightsHash, ad ? ad->baseHash : 0ull, ad ? ad->rank : 0u, ad ? ad->id : 0ull,
                          ad ? 1u : 0u, scaleBits, static_cast<uint64_t>(path), q8Prefix ? 1u : 0u};
    return Rbm_Fnv1a64(reinterpret_cast<const uint8_t*>(f), sizeof(f));
}

// A forward pass advances kv.len before its last allocations: if one throws, drop the positions ids never got.
struct ConvKvLenGuard {
    ConvKv* c;
    int thrown = std::uncaught_exceptions();
    ~ConvKvLenGuard() { if (std::uncaught_exceptions() > thrown) c->kv.len = static_cast<uint32_t>(c->ids.size()); }
};

// Leaves conv holding the first `keep` tokens of prompt (the prefix at least), ready for the rest. keep must not pass
// the common start of conv->ids and prompt. The cache is rebuilt for another key or prefix length, or a shorter start.
static void ConvKvRewind(const LlmModel& m, LlmPath path, ConvKv* conv, uint64_t weightsHash,
                         const std::vector<int32_t>& prompt, size_t keep, const LlmAdapter* ad,
                         const std::shared_ptr<const LlmKvPrefix>& prefix) {
    const uint32_t plen = prefix ? prefix->len : 0u;
    const uint64_t key = ConvKvKey(m, weightsHash, ad, path, prefix && prefix->q8);
    const uint32_t slab = KvScratchCap(m, kLlmConvKvLimit.ownPositions);
    const uint32_t oldPlen = conv->kv.prefix ? conv->kv.prefix->len : 0u;
    if (conv->key != key || conv->kv.cap != slab || oldPlen != plen || keep < plen) {
        conv->key = 0;  // stays unusable if the allocation below throws
        conv->ids.clear();
        conv->kv.prefix.reset();
        Llm_KvInitSized(m, &conv->kv, slab);
        conv->kv.prefix = prefix;
        conv->kv.len = plen;
        conv->ids.assign(prompt.begin(), prompt.begin() + static_cast<std::ptrdiff_t>(plen));
        conv->key = key;
    } else {
        conv->kv.prefix = prefix;  // same rows (key and first plen tokens match): hold the caller's copy, not a second one
        Llm_KvTruncate(&conv->kv, static_cast<uint32_t>(keep));
        conv->ids.resize(conv->kv.len);
    }
}

bool Llm_GenerateMasked(const LlmModel& m, LlmPath path, ConvKv* conv, uint64_t weightsHash,
                        const std::vector<int32_t>& prompt, uint32_t maxNew, const LlmTokenizer& tok, const GTrie& trie,
                        const LlmGrammar& g, LlmSampler* sampler, std::vector<int32_t>* out, bool* finished,
                        std::vector<double>* maskMs, LlmPool* pool, const LlmAdapter* ad,
                        std::shared_ptr<const LlmKvPrefix> prefix, const std::function<void(uint32_t)>* onToken,
                        const std::atomic<bool>* cancel, size_t* prefilled) {
    out->clear();
    if (finished != nullptr) *finished = false;
    if (prefilled != nullptr) *prefilled = 0;
    const uint32_t plen = prefix ? prefix->len : 0u;
    if (!Llm_ConvKvFits(m, prompt.size(), plen, maxNew)) return false;
    if (trie.vocab > static_cast<int>(m.vocab)) return false;
    for (int32_t id : prompt) {
        if (id < 0 || static_cast<uint32_t>(id) >= m.vocab) return false;
    }

    // The common token start of the cache and the new prompt, one short of the prompt so there are logits to pick from.
    size_t keep = 0;
    while (keep < conv->ids.size() && keep + 1 < prompt.size() && conv->ids[keep] == prompt[keep]) ++keep;

    conv->ids.reserve(prompt.size() + static_cast<size_t>(maxNew));  // so no append to ids below can throw
    const ConvKvLenGuard lenGuard{conv};
    ConvKvRewind(m, path, conv, weightsHash, prompt, keep, ad, prefix);

    const std::vector<int32_t> rest(prompt.begin() + static_cast<std::ptrdiff_t>(conv->kv.len), prompt.end());
    if (prefilled != nullptr) *prefilled = rest.size();
    std::vector<float> logits;
    if (!Llm_ForwardPrefill(m, path, &conv->kv, rest, &logits, ad, cancel, pool)) return false;  // kv.len not advanced
    conv->ids.insert(conv->ids.end(), rest.begin(), rest.end());

    return DecodeMasked(m, path, &conv->kv, &logits, maxNew, tok, trie, g, sampler, out, finished, maskMs, pool, ad,
                        onToken, cancel, &conv->ids);
}

bool Llm_ConvKvPrefill(const LlmModel& m, LlmPath path, ConvKv* conv, uint64_t weightsHash,
                       const std::vector<int32_t>& known, LlmPool* pool, const LlmAdapter* ad,
                       std::shared_ptr<const LlmKvPrefix> prefix, const std::atomic<bool>* cancel, size_t* prefilled,
                       const std::function<void()>* onChunk) {
    if (prefilled != nullptr) *prefilled = 0;
    const uint32_t plen = prefix ? prefix->len : 0u;
    if (known.empty() || known.size() < plen) return false;
    if (known.size() > std::min(m.ctx, 4096u) || known.size() - plen > kLlmConvKvLimit.ownPositions) return false;
    for (int32_t id : known) {
        if (id < 0 || static_cast<uint32_t>(id) >= m.vocab) return false;
    }
    if (cancel != nullptr && cancel->load()) return false;

    size_t keep = 0;
    while (keep < conv->ids.size() && keep < known.size() && conv->ids[keep] == known[keep]) ++keep;
    const bool sameCache = conv->key == ConvKvKey(m, weightsHash, ad, path, prefix && prefix->q8) &&
                           (conv->kv.prefix ? conv->kv.prefix->len : 0u) == plen;
    if (sameCache && keep == known.size()) return true;  // all held: a longer tail may still match the coming prompt

    conv->ids.reserve(known.size());  // so no append to ids below can throw
    const ConvKvLenGuard lenGuard{conv};
    ConvKvRewind(m, path, conv, weightsHash, known, keep, ad, prefix);

    std::vector<float> logits;
    while (conv->kv.len < known.size()) {
        const auto from = known.begin() + static_cast<std::ptrdiff_t>(conv->kv.len);
        const std::vector<int32_t> chunk(from, from + static_cast<std::ptrdiff_t>(std::min(kLlmConvKvChunk, known.size() - conv->kv.len)));
        if (!Llm_ForwardPrefill(m, path, &conv->kv, chunk, &logits, ad, cancel, pool)) return false;  // kv.len not advanced
        conv->ids.insert(conv->ids.end(), chunk.begin(), chunk.end());
        if (prefilled != nullptr) *prefilled += chunk.size();
        if (onChunk != nullptr) (*onChunk)();
    }
    return true;
}

bool Llm_GenerateMaskedDfa(const LlmModel& m, LlmPath path, const std::vector<int32_t>& prompt, uint32_t maxNew,
                          const LlmTokenizer& tok, const GTrie& trie, const GFlatTrie& flat, const LlmGrammar& g,
                          GDfa* dfa, LlmSampler* sampler, std::vector<int32_t>* out, bool* finished,
                          std::vector<double>* maskMs, bool* fellBack) {
    out->clear();
    if (finished != nullptr) *finished = false;
    if (fellBack != nullptr) *fellBack = false;
    if (prompt.empty() || prompt.size() > static_cast<size_t>(std::min(m.ctx, 4096u))) return false;
    if (trie.vocab > static_cast<int>(m.vocab)) return false;

    if (dfa->g != &g || dfa->sets.empty()) GDfa_Init(g, dfa);
    LlmKv kv;
    Llm_KvInit(m, &kv);

    std::vector<float> logits;
    for (size_t i = 0; i < prompt.size(); ++i) {
        if (!Llm_ForwardToken(m, path, &kv, prompt[i], &logits, nullptr)) return false;
    }

    int32_t st = dfa->start;
    bool nfa = false;
    std::vector<int> set;
    std::vector<uint8_t> allowed;
    for (uint32_t i = 0; i < maxNew; ++i) {
        const auto maskBegin = std::chrono::steady_clock::now();
        const uint8_t* mask = nullptr;
        if (!nfa) {
            mask = GDfa_Mask(dfa, flat, st, logits.size());
            if (mask == nullptr) {
                nfa = true;
                set = dfa->sets[st];
                if (fellBack != nullptr) *fellBack = true;
            }
        }
        if (nfa) {
            GMask_Compute(g, trie, set, &allowed);
            allowed.resize(logits.size(), 0);
            mask = allowed.data();
        }
        const auto maskEnd = std::chrono::steady_clock::now();
        if (maskMs != nullptr) {
            maskMs->push_back(std::chrono::duration<double, std::milli>(maskEnd - maskBegin).count());
        }
        const int32_t next = Samp_Pick(sampler, logits.data(), static_cast<int>(logits.size()), mask);
        if (next < 0) return false;
        if (next == tok.eos) {
            if (finished != nullptr) *finished = true;
            break;
        }
        if (!nfa) {
            int32_t nxt = -1;
            const int32_t adv = GDfa_Advance(dfa, tok, st, next, &nxt);
            if (adv == 1) {
                st = nxt;
            } else if (adv == 0) {
                return false;
            } else {
                nfa = true;
                set = dfa->sets[st];
                if (fellBack != nullptr) *fellBack = true;
                std::vector<int> nxtSet;
                if (!GMask_Advance(g, tok, set, next, &nxtSet)) return false;
                set.swap(nxtSet);
            }
        } else {
            std::vector<int> nxt;
            if (!GMask_Advance(g, tok, set, next, &nxt)) return false;
            set.swap(nxt);
        }
        out->push_back(next);
        if (kv.len >= static_cast<uint32_t>(std::min(m.ctx, 4096u))) break;  // no room left for another position
        if (!Llm_ForwardToken(m, path, &kv, next, &logits, nullptr)) return false;
    }
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <cmath>
#include <cstdio>
#include <cstring>
#include "llm/llm_convert.h"
#include "llm/llm_format.h"
#include "llm/llm_grammar.h"
#include "llm/llm_tokenizer.h"
#include "llm/llm_adapter.h"
#include "llm/llm_pool.h"

namespace {

// The synthetic model: 2 layers, hidden 64, ffn 256, vocab 512, ctx 128, 4 query heads over 2 kv heads, headDim 16.
// `buf` and `f` must outlive the model: LlmMat is a view into the .rbm bytes.
class LlmForward : public ::testing::Test {
 protected:
    void SetUp() override {
        std::string err;
        ASSERT_TRUE(Synth_Rbm(1, &buf, &err)) << err;
        ASSERT_TRUE(Rbm_Parse(buf.data(), buf.size(), false, &file, &err)) << err;
        ASSERT_TRUE(Llm_ModelLoad(file, &model, &err)) << err;
    }

    std::vector<uint8_t> buf;
    RbmFile file;
    LlmModel model;
};

// The fixture sequence, run to the end on both paths: shapes, cache length and finite logits.
void RunSequence(const LlmModel& m, LlmPath path, const std::vector<int32_t>& tokens,
                 std::vector<float>* logits, LlmKv* kv, std::vector<float>* hidden) {
    Llm_KvInit(m, kv);
    for (int32_t t : tokens) {
        ASSERT_TRUE(Llm_ForwardToken(m, path, kv, t, logits, hidden)) << "token " << t;
    }
}

}  // namespace

TEST_F(LlmForward, ForwardShapesBothPaths) {
    const std::vector<int32_t> tokens{259, 264, 10, 300, 7};
    for (LlmPath path : {kLlmPathRef, kLlmPathTwin}) {
        LlmKv kv;
        std::vector<float> logits, hidden;
        RunSequence(model, path, tokens, &logits, &kv, &hidden);
        EXPECT_EQ(logits.size(), 512u) << "path " << path;
        EXPECT_EQ(hidden.size(), 128u) << "path " << path;
        EXPECT_EQ(kv.len, 5u) << "path " << path;
        for (float x : logits) EXPECT_TRUE(std::isfinite(x)) << "path " << path;
    }
}

TEST_F(LlmForward, ForwardIsDeterministic) {
    const std::vector<int32_t> tokens{259, 264, 10, 300, 7};
    for (LlmPath path : {kLlmPathRef, kLlmPathTwin}) {
        LlmKv kvA, kvB;
        std::vector<float> a, b;
        RunSequence(model, path, tokens, &a, &kvA, nullptr);
        RunSequence(model, path, tokens, &b, &kvB, nullptr);
        ASSERT_EQ(a.size(), b.size()) << "path " << path;
        EXPECT_EQ(std::memcmp(a.data(), b.data(), a.size() * sizeof(float)), 0) << "path " << path;
    }
}

TEST_F(LlmForward, TwinCloseToRef) {
    LlmKv refKv, twinKv;
    std::vector<float> ref, twin;
    RunSequence(model, kLlmPathRef, {259, 264, 10, 300, 7}, &ref, &refKv, nullptr);
    RunSequence(model, kLlmPathTwin, {259, 264, 10, 300, 7}, &twin, &twinKv, nullptr);

    float maxRef = 0.0f, maxDiff = 0.0f;
    for (size_t i = 0; i < ref.size(); ++i) {
        maxRef = std::max(maxRef, std::fabs(ref[i]));
        maxDiff = std::max(maxDiff, std::fabs(twin[i] - ref[i]));
    }
    EXPECT_LE(maxDiff, 0.1f * maxRef) << "observed ratio " << (maxDiff / maxRef);
    std::printf("LLM_TWIN_ERR max|twin-ref|/max|ref| = %.6g (max|ref| = %.6g)\n", (double)(maxDiff / maxRef), (double)maxRef);

    // Hidden-state twin-vs-ref error for the same sequence: rerun both paths with a hidden vector.
    LlmKv refKvH, twinKvH;
    std::vector<float> refH, twinH;
    RunSequence(model, kLlmPathRef, {259, 264, 10, 300, 7}, &ref, &refKvH, &refH);
    RunSequence(model, kLlmPathTwin, {259, 264, 10, 300, 7}, &twin, &twinKvH, &twinH);
    const size_t hidden = model.hidden;
    const size_t start = static_cast<size_t>(model.nLayers - 1) * hidden;
    float maxRefH = 0.0f, maxDiffH = 0.0f;
    for (size_t i = start; i < refH.size(); ++i) {
        maxRefH = std::max(maxRefH, std::fabs(refH[i]));
        maxDiffH = std::max(maxDiffH, std::fabs(twinH[i] - refH[i]));
    }
    // Hidden ratio observed at 0.0268395 on the current base; bound at 0.055f (~2x, 2 sig figs).
    constexpr float kTwinHiddenBound = 0.055f;
    EXPECT_LT(maxDiffH / maxRefH, kTwinHiddenBound) << "observed hidden ratio " << (double)(maxDiffH / maxRefH) << " (max|diff| = " << (double)maxDiffH << ", max|ref| = " << (double)maxRefH << ")";
}

TEST_F(LlmForward, GenerateDeterministic) {
    const std::vector<int32_t> prompt{259, 264};
    for (LlmPath path : {kLlmPathRef, kLlmPathTwin}) {
        std::vector<int32_t> a, b;
        ASSERT_TRUE(Llm_Generate(model, path, prompt, 8, -1, &a)) << "path " << path;
        ASSERT_TRUE(Llm_Generate(model, path, prompt, 8, -1, &b)) << "path " << path;
        EXPECT_EQ(a.size(), 8u) << "path " << path;
        for (int32_t id : a) EXPECT_GE(id, 0) << "path " << path;
        for (int32_t id : a) EXPECT_LT(id, 512) << "path " << path;
        EXPECT_EQ(a, b) << "path " << path;
    }
}

TEST_F(LlmForward, GenerateStopsAtStopId) {
    std::vector<int32_t> probe;
    ASSERT_TRUE(Llm_Generate(model, kLlmPathRef, {259, 264}, 1, -1, &probe));
    ASSERT_EQ(probe.size(), 1u);

    std::vector<int32_t> out;
    ASSERT_TRUE(Llm_Generate(model, kLlmPathRef, {259, 264}, 8, probe[0], &out));
    EXPECT_TRUE(out.empty());
}

TEST_F(LlmForward, ForwardRejectsBadToken) {
    LlmKv kv;
    Llm_KvInit(model, &kv);
    std::vector<float> logits;
    EXPECT_FALSE(Llm_ForwardToken(model, kLlmPathRef, &kv, 512, &logits, nullptr));
    EXPECT_FALSE(Llm_ForwardToken(model, kLlmPathRef, &kv, -1, &logits, nullptr));
    EXPECT_EQ(kv.len, 0u);
}

TEST_F(LlmForward, NoCacheEqualsCache) {
    const std::vector<int32_t> tokens{259, 264, 10, 300, 7, 42};
    EXPECT_FALSE(Llm_ForwardSeqNoCache(model, kLlmPathRef, {}, nullptr, nullptr));

    for (LlmPath path : {kLlmPathRef, kLlmPathTwin}) {
        LlmKv kv;
        Llm_KvInit(model, &kv);
        for (size_t i = 0; i < tokens.size(); ++i) {
            std::vector<float> cacheLogits, cacheHidden, noCacheLogits, noCacheHidden;
            ASSERT_TRUE(Llm_ForwardToken(model, path, &kv, tokens[i], &cacheLogits, &cacheHidden)) << "token " << tokens[i];
            std::vector<int32_t> prefix(tokens.begin(), tokens.begin() + static_cast<long>(i) + 1);
            ASSERT_TRUE(Llm_ForwardSeqNoCache(model, path, prefix, &noCacheLogits, &noCacheHidden)) << "prefix len " << prefix.size();
            ASSERT_EQ(cacheLogits.size(), noCacheLogits.size()) << "path " << path << " prefix " << prefix.size();
            EXPECT_EQ(std::memcmp(cacheLogits.data(), noCacheLogits.data(), cacheLogits.size() * sizeof(float)), 0)
                << "path " << path << " prefix " << prefix.size();
            ASSERT_EQ(cacheHidden.size(), noCacheHidden.size()) << "path " << path << " prefix " << prefix.size();
            EXPECT_EQ(std::memcmp(cacheHidden.data(), noCacheHidden.data(), cacheHidden.size() * sizeof(float)), 0)
                << "path " << path << " prefix " << prefix.size();
        }
    }
}
TEST_F(LlmForward, ScaleApplication) {
    const std::vector<int32_t> tokens{259, 264};
    LlmKv kvA;
    std::vector<float> a;
    RunSequence(model, kLlmPathRef, tokens, &a, &kvA, nullptr);

    // The default copy must be bit-identical: every scale defaults to its exact identity.
    LlmModel def = model;
    LlmKv kvD;
    std::vector<float> d;
    RunSequence(def, kLlmPathRef, tokens, &d, &kvD, nullptr);
    ASSERT_EQ(a.size(), d.size());
    EXPECT_EQ(std::memcmp(a.data(), d.data(), a.size() * sizeof(float)), 0);

    // An explicit attention scale changes the logits.
    {
        LlmModel m = model;
        m.attnScale = 0.015625f;
        LlmKv kv;
        std::vector<float> v;
        RunSequence(m, kLlmPathRef, tokens, &v, &kv, nullptr);
        ASSERT_EQ(a.size(), v.size());
        EXPECT_NE(std::memcmp(a.data(), v.data(), a.size() * sizeof(float)), 0);
    }

    // A power-of-two logit scale divides exactly.
    {
        LlmModel m = model;
        m.logitScale = 8.0f;
        LlmKv kv;
        std::vector<float> v;
        RunSequence(m, kLlmPathRef, tokens, &v, &kv, nullptr);
        ASSERT_EQ(a.size(), v.size());
        for (size_t i = 0; i < a.size(); ++i) EXPECT_EQ(v[i], a[i] / 8.0f) << "index " << i;
    }

    // Embedding and residual scales change the logits.
    {
        LlmModel m = model;
        m.embScale = 12.0f;
        m.residScale = 0.263f;
        LlmKv kv;
        std::vector<float> v;
        RunSequence(m, kLlmPathRef, tokens, &v, &kv, nullptr);
        ASSERT_EQ(a.size(), v.size());
        EXPECT_NE(std::memcmp(a.data(), v.data(), a.size() * sizeof(float)), 0);
    }

    // The batched prefill honours the attention scale on the same tokens.
    {
        LlmKv kv0, kv1;
        Llm_KvInit(model, &kv0);
        Llm_KvInit(model, &kv1);
        std::vector<float> base, scaled;
        ASSERT_TRUE(Llm_ForwardPrefill(model, kLlmPathRef, &kv0, tokens, &base));

        LlmModel m = model;
        m.attnScale = 0.015625f;
        ASSERT_TRUE(Llm_ForwardPrefill(m, kLlmPathRef, &kv1, tokens, &scaled));

        ASSERT_EQ(base.size(), scaled.size());
        EXPECT_NE(std::memcmp(base.data(), scaled.data(), base.size() * sizeof(float)), 0);
    }
}

TEST_F(LlmForward, MaskedGreedyStaysInGrammar) {
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    GTrie trie;
    GMask_BuildTrie(tok, &trie);

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText("root ::= \"he\" [a-z]{2,3} \"!\"", "root", &g, &err)) << err;

    const std::vector<int32_t> prompt{259, 264};
    LlmSampler sampler;
    std::vector<int32_t> out;
    std::vector<double> maskMs;
    bool finished = false;
    ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 16, tok, trie, g, &sampler, &out, &finished, &maskMs)) << err;
    EXPECT_TRUE(finished);
    ASSERT_GE(out.size(), 1u);
    EXPECT_TRUE(Gram_Matches(g, Tok_Decode(tok, out))) << Tok_Decode(tok, out);
    for (int32_t id : out) EXPECT_NE(id, tok.eos);
    EXPECT_EQ(maskMs.size(), out.size() + 1u);
}

TEST_F(LlmForward, MaskedSampledStaysInGrammar) {
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    GTrie trie;
    GMask_BuildTrie(tok, &trie);

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText("root ::= \"he\" [a-z]{2,3} \"!\"", "root", &g, &err)) << err;

    const std::vector<int32_t> prompt{259, 264};
    for (uint64_t seed = 1; seed <= 4; ++seed) {
        LlmSampler sampler;
        Samp_Seed(&sampler, seed);
        sampler.temperature = 0.8f;
        sampler.topK = 5;
        std::vector<int32_t> out;
        bool finished = false;
        ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 16, tok, trie, g, &sampler, &out, &finished, nullptr)) << "seed " << seed;
        EXPECT_TRUE(finished) << "seed " << seed;
        EXPECT_TRUE(Gram_Matches(g, Tok_Decode(tok, out))) << "seed " << seed << " " << Tok_Decode(tok, out);
    }
}

TEST_F(LlmForward, MaskedMaxNewStopsUnfinished) {
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    GTrie trie;
    GMask_BuildTrie(tok, &trie);

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText("root ::= \"ab\" [a-z]{20}", "root", &g, &err)) << err;

    const std::vector<int32_t> prompt{259, 264};
    LlmSampler sampler;
    std::vector<int32_t> out;
    bool finished = false;
    ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 3, tok, trie, g, &sampler, &out, &finished, nullptr)) << err;
    EXPECT_EQ(out.size(), 3u);
    EXPECT_FALSE(finished);
}

// A cancel flag stops generation at three points: before the call (prefill cancelled, out empty), after the prefill
// but before any decode (same as no-cancel when flag is cleared), and mid-decode via onToken hook (out has tokens
// emitted before cancel was set). The cancel parameter is checked at Llm_GenerateMasked entry and in the decode loop.
TEST_F(LlmForward, GenerateMaskedCancelStopsPrefill) {
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    GTrie trie;
    GMask_BuildTrie(tok, &trie);

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText("root ::= \"he\" [a-z]{2,3} \"!\"", "root", &g, &err)) << err;

    const std::vector<int32_t> prompt{259, 264};

    // Check 1: cancel set before the call stops the prefill
    {
        std::atomic<bool> c(true);
        std::vector<int32_t> out;
        bool finished = false;
        LlmSampler sampler;
        EXPECT_FALSE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 16, tok, trie, g, &sampler, &out, &finished, nullptr, nullptr, nullptr, nullptr, nullptr, &c));
        EXPECT_TRUE(out.empty());
        EXPECT_FALSE(finished);
    }

    // Check 2: cleared flag equals the no-cancel run
    {
        std::atomic<bool> c(false);
        std::vector<int32_t> out;
        bool finished = false;
        LlmSampler sampler;
        EXPECT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 16, tok, trie, g, &sampler, &out, &finished, nullptr, nullptr, nullptr, nullptr, nullptr, &c));
        
        // Reference run without cancel parameter
        std::vector<int32_t> outRef;
        bool finishedRef = false;
        LlmSampler samplerRef;
        ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 16, tok, trie, g, &samplerRef, &outRef, &finishedRef, nullptr)) << err;
        
        EXPECT_EQ(out, outRef);
        EXPECT_EQ(finished, finishedRef);
    }

    // Check 3: mid-decode cancel from onToken
    {
        LlmGrammar g2;
        ASSERT_TRUE(Gram_CompileText("root ::= \"ab\" [a-z]{20}", "root", &g2, &err)) << err;
        
        std::atomic<bool> c2(false);
        uint32_t seen = 0;
        const std::function<void(uint32_t)> onTok = [&](uint32_t) { 
            if (++seen == 2) c2.store(true); 
        };
        
        std::vector<int32_t> out;
        bool finished = false;
        LlmSampler sampler;
        EXPECT_FALSE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 16, tok, trie, g2, &sampler, &out, &finished, nullptr, nullptr, nullptr, nullptr, &onTok, &c2));
        EXPECT_FALSE(finished);
        EXPECT_EQ(out.size(), 2u);
        EXPECT_GE(seen, 2u);
    }
}

TEST_F(LlmForward, MaskedDfaSameAsNfa) {
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    GTrie trie;
    GMask_BuildTrie(tok, &trie);
    GFlatTrie flat;
    GMask_Flatten(trie, &flat);

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText("root ::= \"he\" [a-z]{2,3} \"!\"", "root", &g, &err)) << err;

    const std::vector<int32_t> prompt{259, 264};
    GDfa dfa;
    for (uint64_t seed = 0; seed <= 4; ++seed) {
        LlmSampler nfaSampler, dfaSampler;
        if (seed > 0) {
            Samp_Seed(&nfaSampler, seed);
            Samp_Seed(&dfaSampler, seed);
            nfaSampler.temperature = 0.8f;
            nfaSampler.topK = 5;
            dfaSampler.temperature = 0.8f;
            dfaSampler.topK = 5;
        }
        std::vector<int32_t> nfaOut, dfaOut;
        bool nfaFinished = false, dfaFinished = false, fellBack = false;
        ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 16, tok, trie, g, &nfaSampler, &nfaOut, &nfaFinished, nullptr)) << "seed " << seed;
        ASSERT_TRUE(Llm_GenerateMaskedDfa(model, kLlmPathRef, prompt, 16, tok, trie, flat, g, &dfa, &dfaSampler, &dfaOut, &dfaFinished, nullptr, &fellBack)) << "seed " << seed;
        EXPECT_EQ(dfaOut, nfaOut) << "seed " << seed;
        EXPECT_EQ(dfaFinished, nfaFinished) << "seed " << seed;
    }
}

TEST_F(LlmForward, MaskedDfaFallback) {
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    GTrie trie;
    GMask_BuildTrie(tok, &trie);
    GFlatTrie flat;
    GMask_Flatten(trie, &flat);

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText("root ::= \"he\" [a-z]{2,3} \"!\"", "root", &g, &err)) << err;

    const std::vector<int32_t> prompt{259, 264};
    LlmSampler nfaSampler, dfaSampler;
    Samp_Seed(&nfaSampler, 1);
    Samp_Seed(&dfaSampler, 1);
    nfaSampler.temperature = 0.8f;
    nfaSampler.topK = 5;
    dfaSampler.temperature = 0.8f;
    dfaSampler.topK = 5;

    std::vector<int32_t> nfaOut, dfaOut;
    bool nfaFinished = false, dfaFinished = false, fellBack = false;
    ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 16, tok, trie, g, &nfaSampler, &nfaOut, &nfaFinished, nullptr)) << err;

    GDfa dfa;
    dfa.maxStates = 3;
    ASSERT_TRUE(Llm_GenerateMaskedDfa(model, kLlmPathRef, prompt, 16, tok, trie, flat, g, &dfa, &dfaSampler, &dfaOut, &dfaFinished, nullptr, &fellBack)) << err;
    EXPECT_EQ(dfaOut, nfaOut);
    EXPECT_TRUE(fellBack);
}

TEST_F(LlmForward, MaskedDfaWarmReuse) {
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    GTrie trie;
    GMask_BuildTrie(tok, &trie);
    GFlatTrie flat;
    GMask_Flatten(trie, &flat);

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText("root ::= \"he\" [a-z]{2,3} \"!\"", "root", &g, &err)) << err;

    const std::vector<int32_t> prompt{259, 264};
    GDfa dfa;
    std::vector<int32_t> first, second;
    bool firstFinished = false, secondFinished = false, fellBack = false;

    LlmSampler firstSampler, secondSampler;
    Samp_Seed(&firstSampler, 1);
    Samp_Seed(&secondSampler, 1);
    firstSampler.temperature = 0.8f;
    firstSampler.topK = 5;
    secondSampler.temperature = 0.8f;
    secondSampler.topK = 5;

    ASSERT_TRUE(Llm_GenerateMaskedDfa(model, kLlmPathRef, prompt, 16, tok, trie, flat, g, &dfa, &firstSampler, &first, &firstFinished, nullptr, &fellBack)) << err;
    ASSERT_TRUE(Llm_GenerateMaskedDfa(model, kLlmPathRef, prompt, 16, tok, trie, flat, g, &dfa, &secondSampler, &second, &secondFinished, nullptr, &fellBack)) << err;
    EXPECT_EQ(second, first);
    EXPECT_FALSE(fellBack);
    EXPECT_GT(dfa.memoHits, 0u);
}

// An adapter whose B matrices are all zero adds scale * B (A x) = 0, so every logit must stay bit-identical to the
// un-adapted forward, on both paths and in both forward functions.
TEST_F(LlmForward, LoraZeroBIsIdentity) {
    const std::vector<int32_t> tokens{259, 264, 10, 300, 7};
    const uint32_t hidden = model.hidden, ffn = model.ffn;
    const uint32_t qDim = model.nHeads * model.headDim, kvDim = model.nKvHeads * model.headDim;

    // A is rank x in, B is out x rank, f32 rows (quant 0), rowBytes = rowLen*4. Buffers live until the test ends.
    std::vector<std::vector<float>> aBufs, bBufs;
    LlmAdapter adapter;
    adapter.rank = 2;
    adapter.scale = 1.0f;
    adapter.layers.resize(model.nLayers);
    for (uint32_t l = 0; l < model.nLayers; ++l) {
        const uint32_t dims[7][2] = {{hidden, qDim}, {hidden, kvDim}, {hidden, kvDim}, {qDim, hidden},
                                     {hidden, ffn}, {hidden, ffn}, {ffn, hidden}};
        for (uint32_t slot = 0; slot < 7; ++slot) {
            const uint32_t in = dims[slot][0], out = dims[slot][1];
            aBufs.emplace_back(static_cast<size_t>(adapter.rank) * in, 0.0f);
            bBufs.emplace_back(static_cast<size_t>(out) * adapter.rank, 0.0f);
            for (size_t i = 0; i < aBufs.back().size(); ++i) aBufs.back()[i] = 0.01f * static_cast<float>(i % 7 + 1);
            for (size_t i = 0; i < bBufs.back().size(); ++i) bBufs.back()[i] = 0.0f;

            LlmMat a;
            a.data = reinterpret_cast<const uint8_t*>(aBufs.back().data());
            a.quant = 0;
            a.rowLen = in;
            a.rows = adapter.rank;
            a.rowBytes = static_cast<uint64_t>(in) * 4;
            LlmMat b;
            b.data = reinterpret_cast<const uint8_t*>(bBufs.back().data());
            b.quant = 0;
            b.rowLen = adapter.rank;
            b.rows = out;
            b.rowBytes = static_cast<uint64_t>(adapter.rank) * 4;
            adapter.layers[l][slot].a = a;
            adapter.layers[l][slot].b = b;
            adapter.layers[l][slot].present = true;
        }
    }

    for (LlmPath path : {kLlmPathRef, kLlmPathTwin}) {
        // Llm_ForwardToken: the KV cache is per run, so the two runs start from fresh caches.
        LlmKv kvPlain, kvLora;
        std::vector<float> plain, lora;
        RunSequence(model, path, tokens, &plain, &kvPlain, nullptr);
        // RunSequence has no adapter parameter, so the adapted run is stepped by hand on a fresh cache.
        Llm_KvInit(model, &kvLora);
        for (int32_t t : tokens) {
            ASSERT_TRUE(Llm_ForwardToken(model, path, &kvLora, t, &lora, nullptr, &adapter)) << "token " << t;
        }
        ASSERT_EQ(plain.size(), lora.size()) << "path " << path;
        EXPECT_EQ(std::memcmp(plain.data(), lora.data(), plain.size() * sizeof(float)), 0) << "path " << path;

        std::vector<float> plainSeq, adSeq;
        ASSERT_TRUE(Llm_ForwardSeqNoCache(model, path, tokens, &plainSeq, nullptr)) << "path " << path;
        ASSERT_TRUE(Llm_ForwardSeqNoCache(model, path, tokens, &adSeq, nullptr, &adapter)) << "path " << path;
        ASSERT_EQ(plainSeq.size(), adSeq.size()) << "path " << path;
        EXPECT_EQ(std::memcmp(plainSeq.data(), adSeq.data(), plainSeq.size() * sizeof(float)), 0) << "path " << path;
    }
}

TEST_F(LlmForward, LoraMatchesMergedF32) {
    const std::vector<int32_t> tokens{259, 264, 10, 300, 7};
    const uint32_t hidden = model.hidden, ffn = model.ffn;
    const uint32_t qDim = model.nHeads * model.headDim, kvDim = model.nKvHeads * model.headDim;

    // A is rank x in, B is out x rank, f32 rows (quant 0), rowBytes = rowLen*4. Buffers live until the test ends.
    std::vector<std::vector<float>> aBufs, bBufs;
    LlmAdapter adapter;
    adapter.rank = 2;
    adapter.scale = 0.5f;
    adapter.layers.resize(model.nLayers);
    for (uint32_t l = 0; l < model.nLayers; ++l) {
        const uint32_t dims[7][2] = {{hidden, qDim}, {hidden, kvDim}, {hidden, kvDim}, {qDim, hidden},
                                     {hidden, ffn}, {hidden, ffn}, {ffn, hidden}};
        for (uint32_t slot = 0; slot < 7; ++slot) {
            const uint32_t in = dims[slot][0], out = dims[slot][1];
            aBufs.emplace_back(static_cast<size_t>(adapter.rank) * in, 0.0f);
            bBufs.emplace_back(static_cast<size_t>(out) * adapter.rank, 0.0f);
            for (size_t i = 0; i < aBufs.back().size(); ++i)
                aBufs.back()[i] = 0.02f * (static_cast<float>((i * 3) % 5) - 2.0f);
            for (size_t i = 0; i < bBufs.back().size(); ++i)
                bBufs.back()[i] = 0.03f * (static_cast<float>((i * 7) % 4) - 1.0f);

            LlmMat a;
            a.data = reinterpret_cast<const uint8_t*>(aBufs.back().data());
            a.quant = 0;
            a.rowLen = in;
            a.rows = adapter.rank;
            a.rowBytes = static_cast<uint64_t>(in) * 4;
            LlmMat b;
            b.data = reinterpret_cast<const uint8_t*>(bBufs.back().data());
            b.quant = 0;
            b.rowLen = adapter.rank;
            b.rows = out;
            b.rowBytes = static_cast<uint64_t>(adapter.rank) * 4;
            adapter.layers[l][slot].a = a;
            adapter.layers[l][slot].b = b;
            adapter.layers[l][slot].present = true;
        }
    }

    // Build merged model mm with W' = dequantised W + 0.5f * (B*A) for each layer and slot.
    LlmModel mm = model;
    std::vector<std::vector<float>> mergedBufs;
    for (uint32_t l = 0; l < model.nLayers; ++l) {
        const uint32_t dims[7][2] = {{hidden, qDim}, {hidden, kvDim}, {hidden, kvDim}, {qDim, hidden},
                                     {hidden, ffn}, {hidden, ffn}, {ffn, hidden}};
        const LlmMat* orig[7] = {&mm.layers[l].q, &mm.layers[l].k, &mm.layers[l].v, &mm.layers[l].o,
                                 &mm.layers[l].gate, &mm.layers[l].up, &mm.layers[l].down};
        for (uint32_t slot = 0; slot < 7; ++slot) {
            const uint32_t in = dims[slot][0], out = dims[slot][1];
            const LlmMat& w = *orig[slot];
            const LlmMat& a = adapter.layers[l][slot].a;
            const LlmMat& b = adapter.layers[l][slot].b;

            // Dequantise W row by row, then add 0.5f * (B*A).
            mergedBufs.emplace_back(static_cast<size_t>(out) * in, 0.0f);
            float* merged = mergedBufs.back().data();
            std::vector<float> wRow(in), aRow(in), baRow(in);
            for (uint64_t r = 0; r < w.rows; ++r) {
                // Dequantise row r of W.
                Llm_DequantRow(w.quant, w.data + r * w.rowBytes, w.rowLen, wRow.data());
                
                // Compute B*A: baRow[c] = sum over k<2 of B[r][k] * A[k][c].
                for (uint32_t c = 0; c < in; ++c) baRow[c] = 0.0f;
                for (uint32_t k = 0; k < adapter.rank; ++k) {
                    float bVal = reinterpret_cast<const float*>(b.data)[r * b.rowLen + k];
                    for (uint32_t c = 0; c < in; ++c) {
                        float aVal = reinterpret_cast<const float*>(a.data)[k * a.rowLen + c];
                        baRow[c] += bVal * aVal;
                    }
                }
                
                // merged[r][c] = wRow[c] + 0.5f * baRow[c].
                for (uint32_t c = 0; c < in; ++c) {
                    merged[r * in + c] = wRow[c] + adapter.scale * baRow[c];
                }
            }

            // Replace the LlmMat in mm with an f32 view of the merged buffer.
            LlmMat mergedMat;
            mergedMat.data = reinterpret_cast<const uint8_t*>(merged);
            mergedMat.quant = 0;
            mergedMat.rowLen = in;
            mergedMat.rows = out;
            mergedMat.rowBytes = static_cast<uint64_t>(in) * 4;
            
            // Assign to the correct slot in mm.layers[l].
            switch (slot) {
                case 0: mm.layers[l].q = mergedMat; break;
                case 1: mm.layers[l].k = mergedMat; break;
                case 2: mm.layers[l].v = mergedMat; break;
                case 3: mm.layers[l].o = mergedMat; break;
                case 4: mm.layers[l].gate = mergedMat; break;
                case 5: mm.layers[l].up = mergedMat; break;
                case 6: mm.layers[l].down = mergedMat; break;
            }
        }
    }

    // Run both (model, adapter) and (mm, nullptr) on the same tokens sequence and compare.
    // Each run uses a fresh KV cache.
    LlmKv kvAdapter, kvMerged, kvNoAdapter;
    std::vector<float> logitsAdapter, logitsMerged, logitsNoAdapter;
    
    Llm_KvInit(model, &kvAdapter);
    Llm_KvInit(mm, &kvMerged);
    Llm_KvInit(model, &kvNoAdapter);
    
    for (int32_t t : tokens) {
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kvAdapter, t, &logitsAdapter, nullptr, &adapter))
            << "token " << t << " with adapter";
        ASSERT_TRUE(Llm_ForwardToken(mm, kLlmPathRef, &kvMerged, t, &logitsMerged, nullptr, nullptr))
            << "token " << t << " with merged model";
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kvNoAdapter, t, &logitsNoAdapter, nullptr, nullptr))
            << "token " << t << " without adapter";
    }
    
    ASSERT_EQ(logitsAdapter.size(), logitsMerged.size());
    ASSERT_EQ(logitsAdapter.size(), logitsNoAdapter.size());
    
    // Check that adapter and merged model produce similar results.
    float maxDiffMerged = 0.0f;
    for (size_t i = 0; i < logitsAdapter.size(); ++i) {
        float diff = std::abs(logitsAdapter[i] - logitsMerged[i]);
        if (diff > maxDiffMerged) maxDiffMerged = diff;
    }
    EXPECT_LE(maxDiffMerged, 1e-3f) << "adapter vs merged";
    
    // Check that adapter produces different results from no adapter.
    float maxDiffNoAdapter = 0.0f;
    for (size_t i = 0; i < logitsAdapter.size(); ++i) {
        float diff = std::abs(logitsAdapter[i] - logitsNoAdapter[i]);
        if (diff > maxDiffNoAdapter) maxDiffNoAdapter = diff;
    }
    EXPECT_GT(maxDiffNoAdapter, 1e-4f) << "adapter vs no adapter";
}

// A cache started on a shared prefix must be bit-equal to a fresh run of the same sequence: the prefix rows are the
// rows the fresh run would have written, so the only difference is where they live.
TEST_F(LlmForward, KvPrefixSharedEqualsFresh) {
    const std::vector<int32_t> P{259, 264, 10}, S{300, 7, 12};
    for (LlmPath path : {kLlmPathRef, kLlmPathTwin}) {
        LlmKv freshKv;
        std::vector<float> fresh;
        RunSequence(model, path, {259, 264, 10, 300, 7, 12}, &fresh, &freshKv, nullptr);

        LlmKvPrefix pre;
        ASSERT_TRUE(Llm_KvPrefixBuild(model, path, nullptr, P, &pre)) << "path " << path;
        EXPECT_EQ(pre.len, 3u) << "path " << path;

        LlmKv kv;
        Llm_KvInit(model, &kv);
        kv.prefix = std::make_shared<const LlmKvPrefix>(pre);
        kv.len = pre.len;  // len is the ABSOLUTE position count: the prefix already owns its three positions
        std::vector<float> logits;
        for (int32_t t : S) {
            ASSERT_TRUE(Llm_ForwardToken(model, path, &kv, t, &logits, nullptr)) << "path " << path << " token " << t;
        }
        EXPECT_EQ(kv.len, 6u) << "path " << path;
        ASSERT_EQ(logits.size(), fresh.size()) << "path " << path;
        EXPECT_EQ(std::memcmp(logits.data(), fresh.data(), logits.size() * sizeof(float)), 0) << "path " << path;
    }
}

// One prefix object shared by two sessions: the rows are read-only, so the second session must not see the first's
// own-slab writes, and the key must identify the token list (and the adapter) it was built from.
TEST_F(LlmForward, KvPrefixTwoSequencesShareOne) {
    const std::vector<int32_t> P{259, 264, 10}, S1{300, 7}, S2{5, 400, 9};

    LlmKvPrefix pre;
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, nullptr, P, &pre));
    const std::shared_ptr<const LlmKvPrefix> shared = std::make_shared<const LlmKvPrefix>(pre);

    LlmKv kv1, kv2;
    std::vector<float> last1, last2;
    {
        Llm_KvInit(model, &kv1);
        kv1.prefix = shared;
        kv1.len = shared->len;
        for (int32_t t : S1) ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kv1, t, &last1, nullptr)) << "token " << t;

        Llm_KvInit(model, &kv2);
        kv2.prefix = shared;
        kv2.len = shared->len;
        for (int32_t t : S2) ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kv2, t, &last2, nullptr)) << "token " << t;

        EXPECT_GT(shared.use_count(), 1);  // both sessions hold the one prefix object

        std::vector<float> ref1, ref2;
        LlmKv refKv1, refKv2;
        RunSequence(model, kLlmPathRef, {259, 264, 10, 300, 7}, &ref1, &refKv1, nullptr);
        RunSequence(model, kLlmPathRef, {259, 264, 10, 5, 400, 9}, &ref2, &refKv2, nullptr);
        ASSERT_EQ(last1.size(), ref1.size());
        EXPECT_EQ(std::memcmp(last1.data(), ref1.data(), last1.size() * sizeof(float)), 0);
        ASSERT_EQ(last2.size(), ref2.size());
        EXPECT_EQ(std::memcmp(last2.data(), ref2.data(), last2.size() * sizeof(float)), 0);
    }

    EXPECT_NE(pre.key, 0u);
    LlmKvPrefix again, other;
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, nullptr, P, &again));
    EXPECT_EQ(again.key, pre.key);  // same tokens, same adapter: the same cache may be reused
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, nullptr, {259, 264, 11}, &other));
    EXPECT_NE(other.key, pre.key);
}

// Q8_0 KV rows round each row to 8-bit scales. The synthetic model's attention scores are in the thousands (softmax is
// effectively an argmax), so a rounding step can flip which position wins at some later steps: an absolute 2e-2 logit
// bound (the spec's GUESS) does not hold for it. What is checked instead: the first steps' logits stay within 2% of the
// largest logit, and the layer-0 rows (which depend only on the token and position) are within the Q8_0 rounding bound.
TEST_F(LlmForward, KvQ8CloseToF32) {
    LlmKv a, b;
    Llm_KvInit(model, &a);
    Llm_KvInit(model, &b, true);
    ASSERT_TRUE(b.q8);  // kvDim = 2 kv heads * 16 = 32, a whole Q8_0 block

    float maxDiff = 0.0f;
    for (uint32_t i = 0; i < 64u; ++i) {
        const int32_t token = static_cast<int32_t>((i * 37u + 11u) % 512u);
        std::vector<float> la, lb;
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &a, token, &la, nullptr)) << "step " << i << " token " << token;
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &b, token, &lb, nullptr)) << "step " << i << " token " << token;
        ASSERT_EQ(la.size(), lb.size()) << "step " << i;
        float stepDiff = 0.0f, stepAbs = 0.0f;
        for (size_t j = 0; j < la.size(); ++j) {
            stepDiff = std::max(stepDiff, std::fabs(la[j] - lb[j]));
            stepAbs = std::max(stepAbs, std::fabs(la[j]));
        }
        maxDiff = std::max(maxDiff, stepDiff);
        if (i < 8u) EXPECT_LE(stepDiff, 2e-2f * stepAbs) << "step " << i << " max |logit| " << stepAbs;
    }
    EXPECT_GT(maxDiff, 0.0f) << "the quantisation must really change the logits";

    // Layer 0, every position: |q8 row - f32 row| <= half a quantisation step (d/2, d = block amax/127) per element.
    const uint32_t kvDim = model.nKvHeads * model.headDim;
    for (uint32_t p = 0; p < 64u; ++p) {
        const size_t off = KvOffset(model, a, 0, p);
        for (int kind = 0; kind < 2; ++kind) {
            const float* ref = (kind == 0 ? a.k : a.v).data() + off;
            const LlmQ8Block& blk = (kind == 0 ? b.kq : b.vq)[off / 32u];
            float amax = 0.0f;
            for (uint32_t d = 0; d < kvDim; ++d) amax = std::max(amax, std::fabs(ref[d]));
            for (uint32_t d = 0; d < kvDim; ++d) {
                EXPECT_LE(std::fabs(blk.d * static_cast<float>(blk.q[d]) - ref[d]), amax / 254.0f * 1.01f + 1e-6f)
                    << "pos " << p << (kind == 0 ? " k " : " v ") << d;
            }
        }
    }
}

// A q8 cache started on a shared prefix must be bit-equal to a fresh q8 run of the same sequence: the prefix rows are
// the rows the fresh run would have written, so the only difference is where they live.
TEST_F(LlmForward, KvQ8PrefixSharedEqualsFresh) {
    const std::vector<int32_t> P{259, 264, 10}, S{300, 7, 12};

    // Fresh q8 run over P then S.
    LlmKv fresh;
    Llm_KvInit(model, &fresh, true);
    ASSERT_TRUE(fresh.q8);
    std::vector<float> freshLogits;
    for (const std::vector<int32_t>& seq : {P, S}) {
        for (int32_t t : seq) {
            ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &fresh, t, &freshLogits, nullptr)) << "token " << t;
        }
    }

    // Prefix run: build the prefix once, then share it from the session cache.
    LlmKvPrefix pre;
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, nullptr, P, &pre, true));
    ASSERT_TRUE(pre.q8);

    LlmKv kv;
    Llm_KvInit(model, &kv, true);
    kv.prefix = std::make_shared<const LlmKvPrefix>(pre);
    kv.len = pre.len;  // len is the ABSOLUTE position count: the prefix already owns its three positions
    std::vector<float> logits;
    for (int32_t t : S) {
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kv, t, &logits, nullptr)) << "token " << t;
    }
    ASSERT_EQ(logits.size(), freshLogits.size());
    EXPECT_EQ(std::memcmp(logits.data(), freshLogits.data(), logits.size() * sizeof(float)), 0);
}

// A rolled-back tail must not change the result: the rows the next tokens write overwrite the stale ones, so the
// truncated run is bit-equal to a fresh run of the same sequence. Truncation clamps to the prefix and never extends.
TEST_F(LlmForward, KvTruncateRollsBackTail) {
    const std::vector<int32_t> P{259, 264, 10}, S{300, 7, 12}, T{5, 400, 9};

    LlmKvPrefix pre;
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, nullptr, P, &pre));
    ASSERT_EQ(pre.len, 3u);

    // Build the three prefix positions, run a tail, roll it back, then run the tail that counts: the discarded
    // rows are overwritten by Llm_ForwardToken, so the cache ends up as if the stale tail had never run.
    LlmKv kv;
    Llm_KvInit(model, &kv);
    kv.prefix = std::make_shared<const LlmKvPrefix>(pre);
    kv.len = pre.len;
    std::vector<float> logits;
    for (int32_t t : S) {
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kv, t, &logits, nullptr)) << "token " << t;
    }
    Llm_KvTruncate(&kv, pre.len);
    ASSERT_EQ(kv.len, 3u);
    for (int32_t t : T) {
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kv, t, &logits, nullptr)) << "token " << t;
    }

    LlmKv fresh;
    std::vector<float> refLogits;
    RunSequence(model, kLlmPathRef, std::vector<int32_t>{259, 264, 10, 5, 400, 9}, &refLogits, &fresh, nullptr);
    ASSERT_EQ(logits.size(), refLogits.size());
    EXPECT_EQ(std::memcmp(logits.data(), refLogits.data(), logits.size() * sizeof(float)), 0);

    // Clamped to the prefix (a shared prefix is never truncated) and never extends past the current length.
    Llm_KvTruncate(&kv, 1u);
    ASSERT_EQ(kv.len, 3u);
    Llm_KvTruncate(&kv, 999u);
    ASSERT_EQ(kv.len, 3u);

    // With no prefix the floor is zero: the whole own tail is fair game.
    LlmKv plain;
    Llm_KvInit(model, &plain);
    for (int32_t t : P) {
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &plain, t, &logits, nullptr)) << "token " << t;
    }
    ASSERT_EQ(plain.len, 3u);
    Llm_KvTruncate(&plain, 2u);
    ASSERT_EQ(plain.len, 2u);
}

// The key is the identity of the whole run: same weights, same adapter (id, weights hash, rank, scale), same tokens.
TEST_F(LlmForward, KvPrefixKeyIdentity) {
    const std::vector<int32_t> P{259, 264, 10};
    EXPECT_NE(model.id, 0u);  // the .rbm bytes the model was loaded from

    LlmKvPrefix pre;
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, nullptr, P, &pre));
    const uint64_t k0 = pre.key;

    // Two adapters that differ only in id: the key must tell them apart.
    LlmAdapter a1, a2;
    a1.baseHash = 7;
    a1.rank = 2;
    a1.scale = 0.5f;
    a1.id = 100;
    a2 = a1;
    a2.id = 200;

    LlmKvPrefix p1, p1b, p2;
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, &a1, P, &p1));
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, &a2, P, &p2));
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, &a1, P, &p1b));
    const uint64_t k1 = p1.key, k2 = p2.key, k1b = p1b.key;
    EXPECT_EQ(k1, k1b);
    EXPECT_NE(k1, k2);
    EXPECT_NE(k1, k0);

    // The same adapter at another scale: the delta differs, so the cache differs.
    LlmAdapter a3 = a1;
    a3.scale = 0.75f;
    LlmKvPrefix p3;
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, &a3, P, &p3));
    EXPECT_NE(p3.key, k1);

    // Another model, same tokens: the weights differ, so the cache differs.
    LlmModel other = model;
    other.id = model.id + 1;
    LlmKvPrefix pOther;
    ASSERT_TRUE(Llm_KvPrefixBuild(other, kLlmPathRef, nullptr, P, &pOther));
    EXPECT_NE(pOther.key, k0);
}

// A cancel flag set before the call stops the pass at the first layer: no logits, no cache row.
TEST_F(LlmForward, CancelStopsBetweenLayers) {
    std::atomic<bool> c(true);
    LlmKv kv;
    Llm_KvInit(model, &kv);
    std::vector<float> logits;
    EXPECT_FALSE(Llm_ForwardToken(model, kLlmPathRef, &kv, 259, &logits, nullptr, nullptr, &c));
    EXPECT_EQ(kv.len, 0u);
    EXPECT_TRUE(logits.empty());

    c = false;
    EXPECT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kv, 259, &logits, nullptr, nullptr, &c));
    EXPECT_EQ(kv.len, 1u);
    ASSERT_EQ(logits.size(), 512u);

    // The same token with no cancel flag at all: the two results must be bit-equal.
    LlmKv fresh;
    Llm_KvInit(model, &fresh);
    std::vector<float> plain;
    ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &fresh, 259, &plain, nullptr, nullptr, nullptr));
    ASSERT_EQ(logits.size(), plain.size());
    EXPECT_EQ(std::memcmp(logits.data(), plain.data(), logits.size() * sizeof(float)), 0);
}

TEST_F(LlmForward, RowsIdZeroMatchesBase) {
    std::vector<LlmKv> kvs(1);
    Llm_KvInit(model, &kvs[0]);
    LlmKv kvBase;
    Llm_KvInit(model, &kvBase);
    std::vector<std::vector<float>> rowsOut;
    for (int32_t t : {259, 264, 10}) {
        ASSERT_TRUE(Llm_ForwardRows(model, kLlmPathRef, &kvs, {t}, {0}, {}, &rowsOut)) << "token " << t;
        std::vector<float> base;
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kvBase, t, &base, nullptr, nullptr)) << "token " << t;
        ASSERT_EQ(rowsOut[0].size(), 512u);
        EXPECT_EQ(std::memcmp(rowsOut[0].data(), base.data(), base.size() * sizeof(float)), 0) << "token " << t;
    }
    EXPECT_EQ(kvs[0].len, kvBase.len);
}

LlmAdapter MakeFixedAdapter(const LlmModel& m, uint64_t tag, std::vector<std::vector<float>>* bufs) {
    const uint32_t hidden = m.hidden, ffn = m.ffn;
    const uint32_t qDim = m.nHeads * m.headDim, kvDim = m.nKvHeads * m.headDim;
    const uint32_t dims[7][2] = {{hidden, qDim}, {hidden, kvDim}, {hidden, kvDim}, {qDim, hidden}, {hidden, ffn}, {hidden, ffn}, {ffn, hidden}};
    LlmAdapter ad; ad.rank = 2; ad.scale = 0.5f;
    ad.layers.resize(m.nLayers);
    for (uint32_t l = 0; l < m.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            const uint32_t in = dims[s][0], out = dims[s][1];
            bufs->emplace_back(2u * in);
            size_t i = 0;
            for (float& v : bufs->back()) v = 0.01f * static_cast<float>((i++ + tag) % 7 + 1);
            bufs->emplace_back(out * 2u);
            i = 0;
            for (float& v : bufs->back()) v = 0.02f * static_cast<float>((i++ + tag) % 5 + 1);
            LlmMat a, b;
            a.data = reinterpret_cast<const uint8_t*>(bufs->at(bufs->size() - 2).data());
            b.data = reinterpret_cast<const uint8_t*>(bufs->back().data());
            a.quant = b.quant = 0; a.rowLen = in; a.rows = 2; a.rowBytes = static_cast<uint64_t>(in) * 4;
            b.rowLen = 2; b.rows = out; b.rowBytes = 8;
            ad.layers[l][s].a = a; ad.layers[l][s].b = b; ad.layers[l][s].present = true;
        }
    }
    return ad;
}

TEST_F(LlmForward, RowsAdapterMatchesAloneRun) {
    std::vector<std::vector<float>> bufs;
    LlmAdapter ad = MakeFixedAdapter(model, 7, &bufs);
    std::vector<LlmKv> kvs(1);
    Llm_KvInit(model, &kvs[0]);
    LlmKv kvAlone;
    Llm_KvInit(model, &kvAlone);
    std::vector<const LlmAdapter*> table{&ad};
    std::vector<std::vector<float>> rowsOut;
    for (int32_t t : {259, 264, 10}) {
        ASSERT_TRUE(Llm_ForwardRows(model, kLlmPathRef, &kvs, {t}, {1}, table, &rowsOut)) << "token " << t;
        std::vector<float> alone;
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kvAlone, t, &alone, nullptr, &ad)) << "token " << t;
        EXPECT_EQ(std::memcmp(rowsOut[0].data(), alone.data(), alone.size() * sizeof(float)), 0) << "token " << t;
    }
}

// A .rba adapter loaded from file bytes must change the rows output: both runs feed the SAME
// tokens {259, 264, 10} on fresh KVs (same 3-token history) and differ only in the adapter.
TEST_F(LlmForward, RowsWithFileLoadedAdapter) {
    // Synth_Rba seed 1 = the fixture model's seed, so its base_hash equals Llm_ModelHash(file).
    std::string err;
    std::vector<uint8_t> rba;
    ASSERT_TRUE(Synth_Rba(1, 2, &rba, &err)) << err;
    RbmFile adapterFile;
    ASSERT_TRUE(Rbm_Parse(rba.data(), rba.size(), true, &adapterFile, &err)) << err;
    LlmAdapter adapter;
    ASSERT_TRUE(Llm_AdapterLoad(adapterFile, model, Llm_ModelHash(file), &adapter, &err)) << err;
    EXPECT_NE(adapter.id, 0u);

    // The loaded delta is not all zeros.
    bool anyNonzero = false;
    for (uint32_t l = 0; l < model.nLayers && !anyNonzero; ++l) {
        for (uint32_t s = 0; s < 7 && !anyNonzero; ++s) {
            const LlmLoraMat& m = adapter.layers[l][s];
            ASSERT_TRUE(m.present) << "layer " << l << " slot " << s;
            ASSERT_EQ(m.a.quant, static_cast<uint32_t>(kRbmF32));
            const float* pa = reinterpret_cast<const float*>(m.a.data);
            const float* pb = reinterpret_cast<const float*>(m.b.data);
            for (uint64_t i = 0; i < m.a.rowLen * m.a.rows; ++i) if (pa[i] != 0.0f) { anyNonzero = true; break; }
            for (uint64_t i = 0; i < m.b.rowLen * m.b.rows; ++i) if (pb[i] != 0.0f) { anyNonzero = true; break; }
        }
    }
    EXPECT_TRUE(anyNonzero) << "the loaded adapter's low-rank delta is all zeros";

    // Adapted run: rows with adapter id 1, KV accumulates 3 tokens; each row bit-equal to
    // Llm_ForwardToken with the same adapter on its own KV fed the same sequence.
    std::vector<LlmKv> kvs(1);
    Llm_KvInit(model, &kvs[0]);
    LlmKv kvTok;
    Llm_KvInit(model, &kvTok);
    const std::vector<const LlmAdapter*> table{&adapter};
    std::vector<std::vector<float>> rowsOut;
    std::vector<float> lastAdapted;
    for (int32_t t : {259, 264, 10}) {
        ASSERT_TRUE(Llm_ForwardRows(model, kLlmPathRef, &kvs, {t}, {1}, table, &rowsOut)) << "token " << t;
        ASSERT_EQ(rowsOut.size(), 1u);
        lastAdapted = rowsOut[0];
        std::vector<float> tok;
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kvTok, t, &tok, nullptr, &adapter)) << "token " << t;
        ASSERT_EQ(lastAdapted.size(), tok.size());
        EXPECT_EQ(std::memcmp(lastAdapted.data(), tok.data(), tok.size() * sizeof(float)), 0) << "token " << t;
    }
    ASSERT_EQ(kvs[0].len, 3u);

    // Base run: the SAME tokens with adapter id 0 on its own fresh KV.
    std::vector<LlmKv> kvsBase(1);
    Llm_KvInit(model, &kvsBase[0]);
    std::vector<std::vector<float>> baseOut;
    std::vector<float> lastBase;
    for (int32_t t : {259, 264, 10}) {
        ASSERT_TRUE(Llm_ForwardRows(model, kLlmPathRef, &kvsBase, {t}, {0}, {}, &baseOut)) << "token " << t;
        lastBase = baseOut[0];
    }
    ASSERT_EQ(kvsBase[0].len, 3u);

    // Mutation check: if Llm_AdapterLoad returned a zero adapter (all-zero lora_a/lora_b),
    // Llm_LoraAdd would add exactly 0.0, the two runs would be bit-identical (maxDiff == 0)
    // and this assertion would fail.
    ASSERT_EQ(lastAdapted.size(), lastBase.size());
    float maxDiff = 0.0f;
    for (size_t i = 0; i < lastAdapted.size(); ++i) maxDiff = std::max(maxDiff, std::fabs(lastAdapted[i] - lastBase[i]));
    EXPECT_GT(maxDiff, 1e-6f) << "the file-loaded adapter had no effect on the rows output";
}

// ---- Masked generation with an adapter (#3104) ----

// The fixture-base .rba adapter (Synth_Rba seed 1, rank 2), loaded via Llm_AdapterLoad.
// adapterFile must outlive the returned adapter: its LlmMat views point into adapterFile's bytes.
LlmAdapter LoadFixtureRba(const LlmModel& model, const RbmFile& file, std::vector<uint8_t>* rba, RbmFile* adapterFile, std::string* err) {
    LlmAdapter adapter;
    if (!Synth_Rba(1, 2, rba, err)) return adapter;
    if (!Rbm_Parse(rba->data(), rba->size(), true, adapterFile, err)) return adapter;
    if (!Llm_AdapterLoad(*adapterFile, model, Llm_ModelHash(file), &adapter, err)) return adapter;
    return adapter;
}

// A copy of adapter with every B matrix replaced by an f32 zero buffer (stored in *zbufs, which
// must outlive the copy): the LoRA delta y += scale * B (A x) is then exactly 0 everywhere.
LlmAdapter ZeroBCopy(const LlmAdapter& adapter, std::vector<std::vector<float>>* zbufs) {
    LlmAdapter zero = adapter;
    zbufs->assign(adapter.layers.size() * 7, std::vector<float>());
    size_t k = 0;
    for (size_t l = 0; l < adapter.layers.size(); ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            LlmLoraMat& m = zero.layers[l][s];
            if (!m.present) continue;
            (*zbufs)[k].assign(static_cast<size_t>(m.b.rowLen) * m.b.rows, 0.0f);
            m.b.data = reinterpret_cast<const uint8_t*>((*zbufs)[k].data());
            ++k;
        }
    }
    return zero;
}

TEST_F(LlmForward, MaskedZeroBAdapterMatchesBaseOutput) {
    std::string err;
    std::vector<uint8_t> rba;
    RbmFile adapterFile;
    LlmAdapter adapter = LoadFixtureRba(model, file, &rba, &adapterFile, &err);
    ASSERT_NE(adapter.id, 0u) << err;
    std::vector<std::vector<float>> zbufs;
    LlmAdapter zeroAd = ZeroBCopy(adapter, &zbufs);

    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    GTrie trie;
    GMask_BuildTrie(tok, &trie);
    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText("root ::= \"ab\" [a-z]{12} \"!\"", "root", &g, &err)) << err;
    const std::vector<int32_t> prompt{259, 264};

    LlmSampler sampler;  // greedy by default
    std::vector<int32_t> baseOut, zeroOut;
    bool baseFin = false, zeroFin = false;
    ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 16, tok, trie, g, &sampler, &baseOut, &baseFin, nullptr)) << err;
    ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 16, tok, trie, g, &sampler, &zeroOut, &zeroFin, nullptr, nullptr, &zeroAd)) << err;
    EXPECT_EQ(zeroOut, baseOut);
    EXPECT_EQ(zeroFin, baseFin);
}

// A non-zero adapter must move the greedy output: at scale 8 the LoRA delta shifts the logits far enough that at
// least one of three prompts picks a different token than the base run, and the same adapter twice is repeatable.
TEST_F(LlmForward, MaskedNonZeroAdapterChangesGreedyOutput) {
    std::vector<std::vector<float>> bufs;
    LlmAdapter ad = MakeFixedAdapter(model, 3104, &bufs);
    ad.scale = 8.0f;

    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    GTrie trie;
    GMask_BuildTrie(tok, &trie);
    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText("root ::= [a-z]+", "root", &g, &err)) << err;

    const std::vector<std::vector<int32_t>> prompts{{259, 264}, {10, 300}, {259, 10, 300}};
    bool anyDiffers = false;
    for (const std::vector<int32_t>& prompt : prompts) {
        LlmSampler baseSampler, adSampler, adRepeat;
        std::vector<int32_t> baseOut, adOut, repeatOut;
        bool baseFin = false, adFin = false, repeatFin = false;
        ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 16, tok, trie, g, &baseSampler, &baseOut, &baseFin, nullptr)) << err;
        ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 16, tok, trie, g, &adSampler, &adOut, &adFin, nullptr, nullptr, &ad)) << "prompt " << prompt[0];
        ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 16, tok, trie, g, &adRepeat, &repeatOut, &repeatFin, nullptr, nullptr, &ad)) << "prompt " << prompt[0];
        EXPECT_EQ(adOut, repeatOut) << "prompt " << prompt[0];
        EXPECT_EQ(adFin, repeatFin);
        if (adOut != baseOut) anyDiffers = true;
    }
    EXPECT_TRUE(anyDiffers) << "the scale-8 adapter left every greedy output unchanged";
}

TEST_F(LlmForward, MaskedOnTokenHookMatchesOutput) {
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    GTrie trie;
    GMask_BuildTrie(tok, &trie);
    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText("root ::= [a-z]+", "root", &g, &err)) << err;
    const std::vector<int32_t> prompt{259, 264};
    std::vector<uint32_t> seen;
    const std::function<void(uint32_t)> hook = [&seen](uint32_t t) { seen.push_back(t); };
    LlmSampler samplerA;
    std::vector<int32_t> outA;
    bool finA = false;
    ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 16, tok, trie, g, &samplerA, &outA, &finA, nullptr, nullptr, nullptr, nullptr, &hook)) << err;
    ASSERT_FALSE(seen.empty());
    ASSERT_EQ(seen.size(), outA.size());
    for (size_t i = 0; i < seen.size(); ++i) EXPECT_EQ(static_cast<uint32_t>(outA[i]), seen[i]);
    std::vector<int32_t> outB;
    bool finB = false;
    LlmSampler samplerB;
    ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 16, tok, trie, g, &samplerB, &outB, &finB, nullptr)) << err;
    EXPECT_EQ(outB, outA);
    EXPECT_EQ(finB, finA);
}

// ---- Masked generation resuming from a shared prefix (#3104) ----

// A run that resumes from a shared prefix must produce exactly what an unprefixed run of the whole sequence produces:
// the prefix rows are the rows the unprefixed run would have written, so nothing downstream may notice.
TEST_F(LlmForward, MaskedPrefixEqualsUnprefixed) {
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    GTrie trie;
    GMask_BuildTrie(tok, &trie);

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText("root ::= \"he\" [a-z]{2,3} \"!\"", "root", &g, &err)) << err;

    // the prefix owns P, so the prefixed run only feeds the rest S; full is the same sequence unprefixed
    const std::vector<int32_t> P{259, 264}, S{10, 300}, full{259, 264, 10, 300};
    LlmKvPrefix pre;
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, nullptr, P, &pre)) << err;
    const std::shared_ptr<const LlmKvPrefix> shared = std::make_shared<const LlmKvPrefix>(pre);
    // same seed on both samplers: identical draws, so any difference is the prefix's, not the sampling's
    LlmSampler samplerA, samplerB;
    Samp_Seed(&samplerA, 3); samplerA.temperature = 0.8f; samplerA.topK = 5;
    Samp_Seed(&samplerB, 3); samplerB.temperature = 0.8f; samplerB.topK = 5;
    std::vector<int32_t> outA, outB;
    bool finA = false, finB = false;
    ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, full, 16, tok, trie, g, &samplerA, &outA, &finA, nullptr)) << err;
    ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, S, 16, tok, trie, g, &samplerB, &outB, &finB, nullptr, nullptr, nullptr, shared)) << err;
    EXPECT_EQ(outA, outB);
    EXPECT_EQ(finA, finB);
    EXPECT_TRUE(Gram_Matches(g, Tok_Decode(tok, outB))) << Tok_Decode(tok, outB);
}

// The prefix cache carries the adapter's LoRA deltas, so a prefixed run with an adapter must equal the unprefixed run
// with the same adapter (and with nothing else changed).
TEST_F(LlmForward, MaskedPrefixWithAdapterEqualsUnprefixed) {
    std::string err;
    std::vector<uint8_t> rba;
    RbmFile adapterFile;
    LlmAdapter adapter = LoadFixtureRba(model, file, &rba, &adapterFile, &err);
    ASSERT_NE(adapter.id, 0u) << err;

    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    GTrie trie;
    GMask_BuildTrie(tok, &trie);

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText("root ::= \"he\" [a-z]{2,3} \"!\"", "root", &g, &err)) << err;

    const std::vector<int32_t> P{259, 264}, S{10, 300}, full{259, 264, 10, 300};
    LlmKvPrefix pre;
    // built with the same adapter: the shared rows already hold the LoRA deltas
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, &adapter, P, &pre)) << err;
    const std::shared_ptr<const LlmKvPrefix> shared = std::make_shared<const LlmKvPrefix>(pre);
    LlmSampler samplerA, samplerB;
    Samp_Seed(&samplerA, 3); samplerA.temperature = 0.8f; samplerA.topK = 5;
    Samp_Seed(&samplerB, 3); samplerB.temperature = 0.8f; samplerB.topK = 5;
    std::vector<int32_t> outA, outB;
    bool finA = false, finB = false;
    ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, full, 16, tok, trie, g, &samplerA, &outA, &finA, nullptr, nullptr, &adapter)) << err;
    ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, S, 16, tok, trie, g, &samplerB, &outB, &finB, nullptr, nullptr, &adapter, shared)) << err;
    EXPECT_EQ(outA, outB);
    EXPECT_EQ(finA, finB);
}

// A prefix costs positions the run's own context must fit: prefix->len + prompt + maxNew > ctx is rejected up front.
TEST_F(LlmForward, MaskedPrefixOverCapReturnsFalse) {
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    GTrie trie;
    GMask_BuildTrie(tok, &trie);

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText("root ::= \"ab\" [a-z]{20}", "root", &g, &err)) << err;

    const std::vector<int32_t> P(100, 7);
    LlmKvPrefix pre;
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, nullptr, P, &pre)) << err;
    ASSERT_EQ(pre.len, 100u);
    const std::shared_ptr<const LlmKvPrefix> shared = std::make_shared<const LlmKvPrefix>(pre);
    const std::vector<int32_t> prompt{259};
    LlmSampler sampler;
    std::vector<int32_t> out;
    bool finished = false;
    // fixture ctx is 128: 100 + 1 + 30 exceeds it (must fail); 100 + 1 + 20 fits (must succeed)
    EXPECT_FALSE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 30, tok, trie, g, &sampler, &out, &finished, nullptr, nullptr, nullptr, shared));
    EXPECT_TRUE(out.empty());
    EXPECT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, prompt, 20, tok, trie, g, &sampler, &out, &finished, nullptr, nullptr, nullptr, shared));
}

// The batched prompt prefill must give the same tokens, finished flag and decoded text as a token-by-token reference.
TEST_F(LlmForward, MaskedPromptPrefillMatchesTokenLoop) {
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    GTrie trie;
    GMask_BuildTrie(tok, &trie);
    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText("root ::= \"ab\" [a-z]{20}", "root", &g, &err)) << err;
    const std::vector<int32_t> prompt{259, 264, 10, 300};
    const uint32_t maxNew = 4;  // the grammar needs 22 tokens: the run stops at maxNew, unfinished
    LlmSampler samplerA; Samp_Seed(&samplerA, 3); samplerA.temperature = 0.8f; samplerA.topK = 5;
    std::vector<int32_t> outA;
    bool finA = false;
    ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, prompt, maxNew, tok, trie, g, &samplerA, &outA, &finA, nullptr)) << err;
    EXPECT_EQ(outA.size(), 4u);
    EXPECT_FALSE(finA);
    // Reference: the old prompt loop, then the same sampling loop.
    LlmSampler samplerB; Samp_Seed(&samplerB, 3); samplerB.temperature = 0.8f; samplerB.topK = 5;
    LlmKv kv;
    Llm_KvInit(model, &kv);
    std::vector<float> logits;
    for (int32_t t : prompt) ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kv, t, &logits, nullptr)) << "token " << t;
    std::vector<int32_t> outB;
    bool finB = false;
    std::vector<int> set;
    Gram_Start(g, &set);
    std::vector<uint8_t> allowed;
    for (uint32_t i = 0; i < maxNew; ++i) {
        GMask_Compute(g, trie, set, &allowed);
        allowed.resize(logits.size(), 0);
        const int32_t next = Samp_Pick(&samplerB, logits.data(), static_cast<int>(logits.size()), allowed.data());
        ASSERT_GE(next, 0);
        if (next == tok.eos) { finB = true; break; }
        std::vector<int> nxt;
        ASSERT_TRUE(GMask_Advance(g, tok, set, next, &nxt));
        set.swap(nxt);
        outB.push_back(next);
        if (kv.len >= static_cast<uint32_t>(std::min(model.ctx, 4096u))) break;
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kv, next, &logits, nullptr));
    }
    EXPECT_EQ(outA, outB);
    EXPECT_EQ(finA, finB);
    EXPECT_EQ(Tok_Decode(tok, outA), Tok_Decode(tok, outB));
}

TEST_F(LlmForward, RowsMixedAdaptersIndependent) {
    std::vector<std::vector<float>> bufsA, bufsB;
    LlmAdapter adA = MakeFixedAdapter(model, 11, &bufsA);
    LlmAdapter adB = MakeFixedAdapter(model, 22, &bufsB);
    std::vector<LlmKv> kvs(2);
    Llm_KvInit(model, &kvs[0]);
    Llm_KvInit(model, &kvs[1]);
    LlmKv kvA, kvB;
    Llm_KvInit(model, &kvA);
    Llm_KvInit(model, &kvB);
    std::vector<const LlmAdapter*> table{&adA, &adB};
    for (int32_t t : {259, 264, 10}) {
        std::vector<std::vector<float>> rowsOut;
        ASSERT_TRUE(Llm_ForwardRows(model, kLlmPathRef, &kvs, {t, t}, {1, 2}, table, &rowsOut)) << "token " << t;
        ASSERT_EQ(rowsOut.size(), 2u);
        std::vector<float> aloneA, aloneB;
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kvA, t, &aloneA, nullptr, &adA)) << "token " << t;
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kvB, t, &aloneB, nullptr, &adB)) << "token " << t;
        EXPECT_EQ(std::memcmp(rowsOut[0].data(), aloneA.data(), aloneA.size() * sizeof(float)), 0) << "row 0 token " << t;
        EXPECT_EQ(std::memcmp(rowsOut[1].data(), aloneB.data(), aloneB.size() * sizeof(float)), 0) << "row 1 token " << t;
    }
    EXPECT_EQ(kvs[0].len, kvA.len);
    EXPECT_EQ(kvs[1].len, kvB.len);
}

TEST_F(LlmForward, RowsBadArgsFail) {
    // Validation fails before any row runs: no cache is advanced.
    std::vector<LlmKv> kvs(1);
    Llm_KvInit(model, &kvs[0]);
    const std::vector<uint32_t> ids0{0};
    const std::vector<const LlmAdapter*> none;
    std::vector<std::vector<float>> out;
    EXPECT_FALSE(Llm_ForwardRows(model, kLlmPathRef, nullptr, {259}, ids0, none, &out));
    EXPECT_FALSE(Llm_ForwardRows(model, kLlmPathRef, &kvs, {}, ids0, none, &out));
    EXPECT_FALSE(Llm_ForwardRows(model, kLlmPathRef, &kvs, {259, 264}, ids0, none, &out));
    EXPECT_FALSE(Llm_ForwardRows(model, kLlmPathRef, &kvs, {259}, {1}, none, &out));
    EXPECT_EQ(kvs[0].len, 0u);
}

TEST_F(LlmForward, RowsRefMatchesSoloRuns) {
    // Mixed adapter ids 1, 2, 0: each row bit-equal to the token run alone.
    std::vector<std::vector<float>> bufsA, bufsB;
    LlmAdapter adA = MakeFixedAdapter(model, 11, &bufsA);
    LlmAdapter adB = MakeFixedAdapter(model, 22, &bufsB);
    LlmKv kv[3];
    for (int i = 0; i < 3; ++i) Llm_KvInit(model, &kv[i]);
    std::vector<LlmKv*> kvs{&kv[0], &kv[1], &kv[2]};
    std::vector<const LlmAdapter*> table{&adA, &adB};
    const int32_t toks[3] = {259, 264, 10};
    std::vector<std::vector<float>> rowsOut;
    const std::vector<int32_t> tokVec(toks, toks + 3);
    ASSERT_TRUE(Llm_ForwardRowsRef(model, kLlmPathRef, kvs, tokVec, {1, 2, 0}, table, &rowsOut));
    LlmAdapter* aloneAd[] = {&adA, &adB, nullptr};
    for (int i = 0; i < 3; ++i) {
        LlmKv alone;
        Llm_KvInit(model, &alone);
        std::vector<float> want;
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &alone, toks[i], &want, nullptr, aloneAd[i])) << "row " << i;
        ASSERT_EQ(rowsOut[i].size(), want.size()) << "row " << i;
        EXPECT_EQ(std::memcmp(rowsOut[i].data(), want.data(), want.size() * sizeof(float)), 0);
    }
}

TEST_F(LlmForward, PrefillEqualsTokenByToken) {
    // One batched prefill pass is bit-equal to feeding the same six tokens one by one: same logits, same cache rows.
    const std::vector<int32_t> T{259, 264, 10, 300, 7, 42};
    for (LlmPath path : {kLlmPathRef, kLlmPathTwin}) {
        LlmKv kvA;
        Llm_KvInit(model, &kvA);
        std::vector<float> logitsA;
        ASSERT_TRUE(Llm_ForwardPrefill(model, path, &kvA, T, &logitsA)) << "path " << path;
        ASSERT_EQ(kvA.len, 6u) << "path " << path;

        LlmKv kvB;
        Llm_KvInit(model, &kvB);
        std::vector<float> logitsB;
        for (int32_t t : T) {
            ASSERT_TRUE(Llm_ForwardToken(model, path, &kvB, t, &logitsB, nullptr)) << "path " << path << " token " << t;
        }

        ASSERT_EQ(logitsA.size(), 512u) << "path " << path;
        EXPECT_EQ(std::memcmp(logitsA.data(), logitsB.data(), logitsB.size() * sizeof(float)), 0) << "path " << path;
        ASSERT_EQ(kvA.k.size(), kvB.k.size()) << "path " << path;
        ASSERT_EQ(kvA.v.size(), kvB.v.size()) << "path " << path;
        EXPECT_EQ(std::memcmp(kvA.k.data(), kvB.k.data(), kvA.k.size() * sizeof(float)), 0) << "path " << path;
        EXPECT_EQ(std::memcmp(kvA.v.data(), kvB.v.data(), kvA.v.size() * sizeof(float)), 0) << "path " << path;
    }
}

TEST_F(LlmForward, PrefillBatchedEqualsTokenByToken) {
    // 16 tokens: the batched prefill equals the token-by-token loop bit for bit, both paths, pooled and not.
    const std::vector<int32_t> T{259, 264, 10, 300, 7, 42, 100, 101, 5, 9, 333, 77, 1, 2, 3, 4};
    for (LlmPath path : {kLlmPathRef, kLlmPathTwin}) {
        LlmKv kvA;
        Llm_KvInit(model, &kvA);
        std::vector<float> logitsA;
        ASSERT_TRUE(Llm_ForwardPrefill(model, path, &kvA, T, &logitsA)) << "path " << path;
        ASSERT_EQ(kvA.len, 16u);
        LlmKv kvB;
        Llm_KvInit(model, &kvB);
        std::vector<float> logitsB;
        for (int32_t t : T)
            ASSERT_TRUE(Llm_ForwardToken(model, path, &kvB, t, &logitsB, nullptr)) << "path " << path << " token " << t;
        ASSERT_EQ(logitsA.size(), 512u);
        EXPECT_EQ(std::memcmp(logitsA.data(), logitsB.data(), logitsB.size() * sizeof(float)), 0) << "path " << path;
        ASSERT_EQ(kvA.k.size(), kvB.k.size());
        ASSERT_EQ(kvA.v.size(), kvB.v.size());
        EXPECT_EQ(std::memcmp(kvA.k.data(), kvB.k.data(), kvA.k.size() * sizeof(float)), 0) << "path " << path;
        EXPECT_EQ(std::memcmp(kvA.v.data(), kvB.v.data(), kvA.v.size() * sizeof(float)), 0) << "path " << path;
    }
    LlmPool pool;
    ASSERT_TRUE(pool.Start(4));
    LlmKv kvC;
    Llm_KvInit(model, &kvC);
    std::vector<float> logitsC;
    ASSERT_TRUE(Llm_ForwardPrefill(model, kLlmPathTwin, &kvC, T, &logitsC, nullptr, nullptr, &pool));
    pool.Stop();
    LlmKv kvD;
    Llm_KvInit(model, &kvD);
    std::vector<float> logitsD;
    ASSERT_TRUE(Llm_ForwardPrefill(model, kLlmPathTwin, &kvD, T, &logitsD));
    EXPECT_EQ(std::memcmp(logitsC.data(), logitsD.data(), logitsD.size() * sizeof(float)), 0);
}

TEST_F(LlmForward, ForwardTokenPooledEqualsSerial) {
    const std::vector<int32_t> tokens{259, 264, 10, 300, 7};
    for (int threads : {1, 2, 4}) {
        LlmPool pool;
        ASSERT_TRUE(pool.Start(threads));

        // Serial run on kLlmPathTwin
        LlmKv kvA;
        Llm_KvInit(model, &kvA);
        std::vector<float> logitsA;
        for (int32_t t : tokens) {
            ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathTwin, &kvA, t, &logitsA, nullptr, nullptr, nullptr));
        }

        // Pooled run on kLlmPathTwin
        LlmKv kvB;
        Llm_KvInit(model, &kvB);
        std::vector<float> logitsB;
        for (int32_t t : tokens) {
            ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathTwin, &kvB, t, &logitsB, nullptr, nullptr, nullptr, &pool));
        }

        ASSERT_EQ(logitsA.size(), 512u);
        EXPECT_EQ(std::memcmp(logitsA.data(), logitsB.data(), 512u * sizeof(float)), 0) << "threads " << threads;

        // Pooled run on kLlmPathRef must equal serial kLlmPathRef (guard keeps ref serial)
        LlmKv kvC;
        Llm_KvInit(model, &kvC);
        std::vector<float> logitsC;
        for (int32_t t : tokens) {
            ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kvC, t, &logitsC, nullptr, nullptr, nullptr));
        }

        LlmKv kvD;
        Llm_KvInit(model, &kvD);
        std::vector<float> logitsD;
        for (int32_t t : tokens) {
            ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kvD, t, &logitsD, nullptr, nullptr, nullptr, &pool));
        }

        ASSERT_EQ(logitsC.size(), 512u);
        EXPECT_EQ(std::memcmp(logitsC.data(), logitsD.data(), 512u * sizeof(float)), 0) << "ref threads " << threads;

        pool.Stop();
    }
}

TEST_F(LlmForward, ForwardPrefillPooledEqualsSerial) {
    const std::vector<int32_t> T{259, 264, 10, 300, 7};
    for (int threads : {1, 2, 4}) {
        LlmPool pool;
        ASSERT_TRUE(pool.Start(threads));

        // Serial run
        LlmKv kvA;
        Llm_KvInit(model, &kvA);
        std::vector<float> logitsA;
        ASSERT_TRUE(Llm_ForwardPrefill(model, kLlmPathTwin, &kvA, T, &logitsA, nullptr, nullptr, nullptr));

        // Pooled run
        LlmKv kvB;
        Llm_KvInit(model, &kvB);
        std::vector<float> logitsB;
        ASSERT_TRUE(Llm_ForwardPrefill(model, kLlmPathTwin, &kvB, T, &logitsB, nullptr, nullptr, &pool));

        ASSERT_EQ(logitsA.size(), 512u);
        EXPECT_EQ(std::memcmp(logitsA.data(), logitsB.data(), 512u * sizeof(float)), 0) << "threads " << threads;
        ASSERT_EQ(kvA.k.size(), kvB.k.size());
        ASSERT_EQ(kvA.v.size(), kvB.v.size());
        EXPECT_EQ(std::memcmp(kvA.k.data(), kvB.k.data(), kvA.k.size() * sizeof(float)), 0) << "threads " << threads;
        EXPECT_EQ(std::memcmp(kvA.v.data(), kvB.v.data(), kvA.v.size() * sizeof(float)), 0) << "threads " << threads;

        pool.Stop();
    }
}

TEST_F(LlmForward, GeneratePoolEqualsSerial) {
    const std::vector<int32_t> prompt{259, 264, 10};
    std::vector<int32_t> a, b;
    ASSERT_TRUE(Llm_Generate(model, kLlmPathTwin, prompt, 8, -1, &a));
    LlmPool pool;
    ASSERT_TRUE(pool.Start(4));
    ASSERT_TRUE(Llm_Generate(model, kLlmPathTwin, prompt, 8, -1, &b, &pool));
    pool.Stop();
    EXPECT_FALSE(a.empty());
    EXPECT_EQ(a, b);
}

// A rejected prefill (no tokens, a token outside the vocab, a position that does not fit the cache, a cache never
// sized) leaves the cache length at zero and produces no logits.
TEST_F(LlmForward, PrefillRejectsBadInput) {
    LlmKv kv;
    Llm_KvInit(model, &kv);
    std::vector<float> logits;
    std::vector<int32_t> tooLong;  // 129 positions: row 128 sits at absolute position 128, past the ctx of 128
    for (size_t i = 0; i < 129; ++i) tooLong.push_back(static_cast<int32_t>((i * 37u + 11u) % 512u));
    const std::vector<std::vector<int32_t>> bad{std::vector<int32_t>(), std::vector<int32_t>{512},
                                                std::vector<int32_t>{-1}, tooLong};
    for (const std::vector<int32_t>& x : bad) {
        EXPECT_FALSE(Llm_ForwardPrefill(model, kLlmPathRef, &kv, x, &logits)) << "tokens " << x.size();
    }

    // An uninitialized cache holds no positions at all, so even a single token does not fit.
    LlmKv fresh;
    EXPECT_FALSE(Llm_ForwardPrefill(model, kLlmPathRef, &fresh, std::vector<int32_t>{259}, &logits));
    EXPECT_EQ(kv.len, 0u);
    EXPECT_TRUE(logits.empty());
}

// Resuming a prefill mid-sequence gives the same logits and cache rows as feeding the whole sequence one token at a
// time: row t reads the cache at its absolute position, so the split is invisible.
TEST_F(LlmForward, PrefillResumeEqualsTokenByToken) {
    const std::vector<int32_t> T{259, 264, 10, 300, 7, 42};
    LlmKv kvA;
    Llm_KvInit(model, &kvA);
    std::vector<float> logitsA1, logitsA2;
    ASSERT_TRUE(Llm_ForwardPrefill(model, kLlmPathRef, &kvA, std::vector<int32_t>{259, 264, 10}, &logitsA1));
    ASSERT_TRUE(Llm_ForwardPrefill(model, kLlmPathRef, &kvA, std::vector<int32_t>{300, 7, 42}, &logitsA2));
    EXPECT_EQ(kvA.len, 6u);

    LlmKv kvB;
    Llm_KvInit(model, &kvB);
    std::vector<float> logitsB;
    for (int32_t t : T) {
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kvB, t, &logitsB, nullptr)) << "token " << t;
    }

    ASSERT_EQ(logitsA2.size(), logitsB.size());
    EXPECT_EQ(std::memcmp(logitsA2.data(), logitsB.data(), logitsB.size() * sizeof(float)), 0);
    ASSERT_EQ(kvA.k.size(), kvB.k.size());
    ASSERT_EQ(kvA.v.size(), kvB.v.size());
    EXPECT_EQ(std::memcmp(kvA.k.data(), kvB.k.data(), kvB.k.size() * sizeof(float)), 0);
    EXPECT_EQ(std::memcmp(kvA.v.data(), kvB.v.data(), kvB.v.size() * sizeof(float)), 0);
}

// A cancel flag set before the call stops the prefill: no logits, kv->len stays at zero. Once the flag is cleared the
// same call succeeds and advances the cache by all six positions.
TEST_F(LlmForward, PrefillCancelLeavesLen) {
    const std::vector<int32_t> T{259, 264, 10, 300, 7, 42};
    std::atomic<bool> c(true);
    LlmKv kv;
    Llm_KvInit(model, &kv);
    std::vector<float> logits;
    EXPECT_FALSE(Llm_ForwardPrefill(model, kLlmPathRef, &kv, T, &logits, nullptr, &c));
    EXPECT_EQ(kv.len, 0u);
    EXPECT_TRUE(logits.empty());

    c.store(false);
    EXPECT_TRUE(Llm_ForwardPrefill(model, kLlmPathRef, &kv, T, &logits, nullptr, &c));
    EXPECT_EQ(kv.len, 6u);
}

// A prefill that starts on a shared prefix is bit-equal to feeding the same tokens one by one: the batched pass reads
// the prefix rows at their absolute position and writes only its own rows, so the split is invisible.
TEST_F(LlmForward, PrefillWithPrefixEqualsTokenByToken) {
    const std::vector<int32_t> P{259, 264, 10}, S{300, 7, 12};
    const uint32_t kvDim = model.nKvHeads * model.headDim;  // 32 floats per cached row
    for (LlmPath path : {kLlmPathRef, kLlmPathTwin}) {
        LlmKvPrefix pre;
        ASSERT_TRUE(Llm_KvPrefixBuild(model, path, nullptr, P, &pre)) << "path " << path;
        ASSERT_EQ(pre.len, 3u) << "path " << path;

        LlmKv kvA;
        Llm_KvInit(model, &kvA);
        kvA.prefix = std::make_shared<const LlmKvPrefix>(pre);
        kvA.len = pre.len;  // len is the ABSOLUTE position count: the prefix already owns its three positions
        std::vector<float> logitsA;
        ASSERT_TRUE(Llm_ForwardPrefill(model, path, &kvA, S, &logitsA)) << "path " << path;

        LlmKv kvB;
        Llm_KvInit(model, &kvB);
        kvB.prefix = kvA.prefix;
        kvB.len = pre.len;
        std::vector<float> logitsB;
        for (int32_t t : S) {
            ASSERT_TRUE(Llm_ForwardToken(model, path, &kvB, t, &logitsB, nullptr)) << "path " << path << " token " << t;
        }
        EXPECT_EQ(kvA.len, 6u) << "path " << path;
        ASSERT_EQ(logitsA.size(), 512u) << "path " << path;
        EXPECT_EQ(std::memcmp(logitsA.data(), logitsB.data(), logitsB.size() * sizeof(float)), 0) << "path " << path;

        // A fresh run of all six tokens must agree too, and its own slab holds the three prefix rows the shared one
        // read from the prefix: the same bytes, at absolute position p instead of p + 3.
        LlmKv freshKv;
        std::vector<float> fresh;
        RunSequence(model, path, {259, 264, 10, 300, 7, 12}, &fresh, &freshKv, nullptr);
        ASSERT_EQ(logitsA.size(), fresh.size()) << "path " << path;
        EXPECT_EQ(std::memcmp(logitsA.data(), fresh.data(), logitsA.size() * sizeof(float)), 0) << "path " << path;
        for (uint32_t l = 0; l < model.nLayers; ++l) {
            for (uint32_t p = 0; p < pre.len; ++p) {
                const size_t off = KvOffset(model, kvA, l, p);
                const size_t want = KvOffset(model, freshKv, l, p + pre.len);
                EXPECT_EQ(std::memcmp(kvA.k.data() + off, freshKv.k.data() + want, kvDim * sizeof(float)), 0)
                    << "path " << path << " layer " << l << " key pos " << p;
                EXPECT_EQ(std::memcmp(kvA.v.data() + off, freshKv.v.data() + want, kvDim * sizeof(float)), 0)
                    << "path " << path << " layer " << l << " value pos " << p;
            }
        }
    }
}

// A q8 prefill writes Q8_0 rows exactly like the token-by-token loop: the quantised cache bytes are identical, so the
// logits are too.
TEST_F(LlmForward, PrefillQ8EqualsTokenByQ8) {
    const std::vector<int32_t> T{259, 264, 10, 300, 7, 42};

    LlmKv kvA;
    Llm_KvInit(model, &kvA, true);
    ASSERT_TRUE(kvA.q8);
    std::vector<float> logitsA;
    ASSERT_TRUE(Llm_ForwardPrefill(model, kLlmPathRef, &kvA, T, &logitsA));

    LlmKv kvB;
    Llm_KvInit(model, &kvB, true);
    std::vector<float> logitsB;
    for (int32_t t : T) {
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kvB, t, &logitsB, nullptr)) << "token " << t;
    }

    EXPECT_EQ(kvA.len, 6u);
    ASSERT_EQ(logitsA.size(), 512u);
    EXPECT_EQ(std::memcmp(logitsA.data(), logitsB.data(), logitsB.size() * sizeof(float)), 0);
    ASSERT_EQ(kvA.kq.size(), kvB.kq.size());
    ASSERT_EQ(kvA.vq.size(), kvB.vq.size());
    EXPECT_EQ(std::memcmp(kvA.kq.data(), kvB.kq.data(), kvA.kq.size() * sizeof(LlmQ8Block)), 0);
    EXPECT_EQ(std::memcmp(kvA.vq.data(), kvB.vq.data(), kvA.vq.size() * sizeof(LlmQ8Block)), 0);
}

// The batched pass must apply the adapter exactly once per position, like the token-by-token loop does: with the
// weights of MakeFixedAdapter the two runs agree bit for bit.
TEST_F(LlmForward, PrefillAdapterMatchesTokenByToken) {
    std::vector<std::vector<float>> bufs;
    LlmAdapter ad = MakeFixedAdapter(model, 7, &bufs);
    const std::vector<int32_t> T{259, 264, 10, 300, 7, 42};

    LlmKv kvA;
    Llm_KvInit(model, &kvA);
    std::vector<float> logitsA;
    ASSERT_TRUE(Llm_ForwardPrefill(model, kLlmPathRef, &kvA, T, &logitsA, &ad));

    LlmKv kvB;
    Llm_KvInit(model, &kvB);
    std::vector<float> logitsB;
    for (int32_t t : T) {
        ASSERT_TRUE(Llm_ForwardToken(model, kLlmPathRef, &kvB, t, &logitsB, nullptr, &ad)) << "token " << t;
    }

    EXPECT_EQ(kvA.len, 6u);
    ASSERT_EQ(logitsA.size(), 512u);
    EXPECT_EQ(std::memcmp(logitsA.data(), logitsB.data(), logitsB.size() * sizeof(float)), 0);
}
// A q8 head read returns bit for bit the floats a whole-row dequantisation gives at that head's offset, in the prefix
// segment and in the own slab, for heads that share a block, cover several blocks or straddle a block boundary.
TEST(LlmKvRow, Q8HeadEqualsWholeRowDequant) {
    for (uint32_t headDim : {16u, 48u, 128u}) {
        LlmModel m;
        m.nLayers = 2;
        m.nKvHeads = 2;
        m.headDim = headDim;
        const uint32_t kvDim = m.nKvHeads * headDim, blocks = kvDim / 32u;

        auto pre = std::make_shared<LlmKvPrefix>();
        pre->q8 = true;
        pre->len = 3;
        pre->kq.resize(static_cast<size_t>(m.nLayers) * pre->len * blocks);
        pre->vq.resize(pre->kq.size());
        LlmKv kv;
        Llm_KvInitSized(m, &kv, 4, true);
        ASSERT_TRUE(kv.q8);
        kv.prefix = pre;

        int seed = 0;
        for (std::vector<LlmQ8Block>* q : {&pre->kq, &pre->vq, &kv.kq, &kv.vq}) {
            for (LlmQ8Block& blk : *q) {
                blk.d = 0.01f * static_cast<float>(++seed);
                for (int j = 0; j < 32; ++j) blk.q[j] = static_cast<int8_t>((seed * 31 + j * 7) % 255 - 127);
            }
        }

        std::vector<float> scratch(headDim);
        for (uint32_t l = 0; l < m.nLayers; ++l) {
            for (uint32_t t = 0; t < 7; ++t) {
                for (bool key : {true, false}) {
                    const bool inPrefix = t < pre->len;
                    const std::vector<LlmQ8Block>& q = inPrefix ? (key ? pre->kq : pre->vq) : (key ? kv.kq : kv.vq);
                    const size_t base = inPrefix ? (static_cast<size_t>(l) * pre->len + t) * blocks
                                                 : (static_cast<size_t>(l) * kv.cap + t - pre->len) * blocks;
                    std::vector<float> row(kvDim);
                    for (uint32_t i = 0; i < blocks; ++i)
                        for (uint32_t j = 0; j < 32; ++j)
                            row[i * 32u + j] = q[base + i].d * static_cast<float>(q[base + i].q[j]);
                    for (uint32_t kvh = 0; kvh < m.nKvHeads; ++kvh) {
                        const float* got = KvRow(m, kv, l, t, key, kvh, scratch.data());
                        EXPECT_EQ(std::memcmp(got, row.data() + kvh * headDim, headDim * sizeof(float)), 0)
                            << "headDim " << headDim << " layer " << l << " pos " << t << " key " << key << " head " << kvh;
                    }
                }
            }
        }
    }
}

// The prefix built on a cache sized to its tokens holds the rows a full-size cache holds, f32 and q8, up to and at the
// context limit (128); one token past it is still rejected.
TEST_F(LlmForward, KvPrefixBuildSizedEqualsFullCache) {
    const uint32_t kvDim = model.nKvHeads * model.headDim;
    std::vector<int32_t> all;
    for (size_t i = 0; i < 129; ++i) all.push_back(static_cast<int32_t>((i * 37u + 11u) % 512u));
    for (size_t n : {size_t(1), size_t(5), size_t(127), size_t(128)}) {
        const std::vector<int32_t> tokens(all.begin(), all.begin() + static_cast<std::ptrdiff_t>(n));
        for (bool q8 : {false, true}) {
            LlmKvPrefix pre;
            ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, nullptr, tokens, &pre, q8)) << "n " << n;
            ASSERT_EQ(pre.len, n);
            ASSERT_EQ(pre.q8, q8);
            LlmKv full;
            Llm_KvInit(model, &full, q8);
            std::vector<float> logits;
            ASSERT_TRUE(Llm_ForwardPrefill(model, kLlmPathRef, &full, tokens, &logits)) << "n " << n;
            for (uint32_t l = 0; l < model.nLayers; ++l) {
                const size_t src = KvOffset(model, full, l, 0);
                if (q8) {
                    const size_t blocks = n * (kvDim / 32u);
                    EXPECT_EQ(std::memcmp(pre.kq.data() + l * blocks, full.kq.data() + src / 32u, blocks * sizeof(LlmQ8Block)), 0);
                    EXPECT_EQ(std::memcmp(pre.vq.data() + l * blocks, full.vq.data() + src / 32u, blocks * sizeof(LlmQ8Block)), 0);
                } else {
                    const size_t floats = n * kvDim;
                    EXPECT_EQ(std::memcmp(pre.k.data() + l * floats, full.k.data() + src, floats * sizeof(float)), 0);
                    EXPECT_EQ(std::memcmp(pre.v.data() + l * floats, full.v.data() + src, floats * sizeof(float)), 0);
                }
            }
        }
    }
    LlmKvPrefix pre;
    EXPECT_FALSE(Llm_KvPrefixBuild(model, kLlmPathRef, nullptr, all, &pre));
    EXPECT_FALSE(Llm_KvPrefixBuild(model, kLlmPathRef, nullptr, all, &pre, true));
}

// Unprefixed masked generation sizes its cache to prompt + maxNew, capped at the context. Llm_GenerateMaskedDfa keeps
// the full-size cache, so it is the reference: same tokens below, at and past the cap, and the same rejection.
TEST_F(LlmForward, MaskedSizedCacheEqualsFullCacheAtCap) {
    std::string err;
    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
    GTrie trie;
    GMask_BuildTrie(tok, &trie);
    GFlatTrie flat;
    GMask_Flatten(trie, &flat);
    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText("root ::= [a-z]{200}", "root", &g, &err)) << err;

    std::vector<int32_t> all;
    for (size_t i = 0; i < 129; ++i) all.push_back(static_cast<int32_t>((i * 37u + 11u) % 512u));
    // {prompt length, maxNew}: sums of 3, 127, 128, 129, 140, the prompt filling the context, and a maxNew that would
    // wrap a 32-bit sum
    const std::vector<std::pair<size_t, uint32_t>> cases{{3, 0},   {120, 7}, {120, 8},  {120, 9},          {120, 20},
                                                         {127, 1}, {128, 0}, {128, 4}, {3, 0xFFFFFFFFu}, {129, 1}};
    for (const std::pair<size_t, uint32_t>& c : cases) {
        const std::vector<int32_t> prompt(all.begin(), all.begin() + static_cast<std::ptrdiff_t>(c.first));
        GDfa dfa;
        LlmSampler sampler, refSampler;
        std::vector<int32_t> out, ref;
        bool finished = false, refFinished = false, fellBack = false;
        const bool ok = Llm_GenerateMasked(model, kLlmPathRef, prompt, c.second, tok, trie, g, &sampler, &out, &finished, nullptr);
        const bool refOk = Llm_GenerateMaskedDfa(model, kLlmPathRef, prompt, c.second, tok, trie, flat, g, &dfa, &refSampler, &ref, &refFinished, nullptr, &fellBack);
        EXPECT_EQ(ok, c.first <= 128u) << "prompt " << c.first << " maxNew " << c.second;
        EXPECT_EQ(ok, refOk) << "prompt " << c.first << " maxNew " << c.second;
        EXPECT_EQ(out, ref) << "prompt " << c.first << " maxNew " << c.second;
        EXPECT_EQ(finished, refFinished) << "prompt " << c.first << " maxNew " << c.second;
    }
}

// ---- KV kept between the turns of one conversation (#3123) ----

namespace {

struct ConvRun {
    bool ok = false, finished = false;
    std::vector<int32_t> out;
    size_t prefilled = 0;
};

class LlmConvKv : public LlmForward {
 protected:
    void SetUp() override {
        LlmForward::SetUp();
        std::string err;
        ASSERT_TRUE(Tok_Load(file, &tok, &err)) << err;
        GMask_BuildTrie(tok, &trie);
        ASSERT_TRUE(Gram_CompileText("root ::= [a-z]+", "root", &g, &err)) << err;
    }

    static LlmSampler Sampler() {
        LlmSampler s;
        Samp_Seed(&s, 3);
        s.temperature = 0.8f;
        s.topK = 5;
        return s;
    }

    ConvRun Reused(const std::vector<int32_t>& prompt, const LlmAdapter* ad = nullptr,
                   std::shared_ptr<const LlmKvPrefix> prefix = nullptr, uint64_t weightsHash = 1,
                   LlmPath path = kLlmPathRef, const std::function<void(uint32_t)>* onToken = nullptr,
                   const std::atomic<bool>* cancel = nullptr) {
        ConvRun r;
        LlmSampler s = Sampler();
        r.ok = Llm_GenerateMasked(model, path, &conv, weightsHash, prompt, 8, tok, trie, g, &s, &r.out, &r.finished,
                                  nullptr, nullptr, ad, prefix, onToken, cancel, &r.prefilled);
        EXPECT_EQ(conv.ids.size(), static_cast<size_t>(conv.kv.len));
        return r;
    }

    // The one-shot run of the whole prompt on a new cache, with the same sampler seed.
    void ExpectFresh(const ConvRun& r, const std::vector<int32_t>& prompt, const LlmAdapter* ad = nullptr,
                     LlmPath path = kLlmPathRef) {
        ConvRun f;
        LlmSampler s = Sampler();
        ASSERT_TRUE(Llm_GenerateMasked(model, path, prompt, 8, tok, trie, g, &s, &f.out, &f.finished, nullptr, nullptr, ad));
        EXPECT_TRUE(r.ok);
        EXPECT_FALSE(r.out.empty());
        EXPECT_EQ(r.out, f.out);
        EXPECT_EQ(r.finished, f.finished);
    }

    static std::vector<int32_t> Cat(std::vector<int32_t> a, const std::vector<int32_t>& b) {
        a.insert(a.end(), b.begin(), b.end());
        return a;
    }

    LlmTokenizer tok;
    GTrie trie;
    LlmGrammar g;
    ConvKv conv;
    const std::vector<int32_t> first{259, 264, 11, 12, 13, 10, 300};  // system part and first user turn
    const std::vector<int32_t> next{7, 42, 300};                      // the next user turn
};

}  // namespace

TEST_F(LlmConvKv, ThreeTurnsEqualFresh) {
    const ConvRun r1 = Reused(first);
    ExpectFresh(r1, first);
    EXPECT_EQ(r1.prefilled, first.size());
    EXPECT_EQ(conv.ids, Cat(first, r1.out));

    const std::vector<int32_t> p2 = Cat(Cat(first, r1.out), next);
    const ConvRun r2 = Reused(p2);
    ExpectFresh(r2, p2);
    EXPECT_EQ(r2.prefilled, next.size());

    const std::vector<int32_t> p3 = Cat(Cat(p2, r2.out), next);
    const ConvRun r3 = Reused(p3);
    ExpectFresh(r3, p3);
    EXPECT_EQ(r3.prefilled, next.size());
    EXPECT_EQ(conv.ids, Cat(p3, r3.out));
}

TEST_F(LlmConvKv, SamePromptAgainFeedsOneToken) {
    const ConvRun r1 = Reused(first);
    const ConvRun r2 = Reused(first);
    ExpectFresh(r2, first);
    EXPECT_EQ(r2.prefilled, 1u);
    EXPECT_EQ(r2.out, r1.out);
}

TEST_F(LlmConvKv, EditedReplyFeedsFromTheEdit) {
    const ConvRun r1 = Reused(first);
    ASSERT_FALSE(r1.out.empty());
    std::vector<int32_t> edited = r1.out;
    edited[0] = (edited[0] + 1) % 512;
    const std::vector<int32_t> p2 = Cat(Cat(first, edited), next);
    const ConvRun r2 = Reused(p2);
    ExpectFresh(r2, p2);
    EXPECT_EQ(r2.prefilled, p2.size() - first.size());
}

TEST_F(LlmConvKv, ChangedSystemPartStartsOver) {
    ASSERT_TRUE(Reused(first).ok);
    std::vector<int32_t> changed = Cat(first, next);
    changed[0] = 260;
    const ConvRun r = Reused(changed);
    ExpectFresh(r, changed);
    EXPECT_EQ(r.prefilled, changed.size());
}

TEST_F(LlmConvKv, SharedPrefixIsKeptAndAChangedOneRebuilds) {
    const std::vector<int32_t> head(first.begin(), first.begin() + 4);
    auto pre = std::make_shared<LlmKvPrefix>();
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, nullptr, head, pre.get()));
    const ConvRun r1 = Reused(first, nullptr, pre);
    ExpectFresh(r1, first);
    EXPECT_EQ(r1.prefilled, first.size() - head.size());

    const std::vector<int32_t> p2 = Cat(Cat(first, r1.out), next);
    const auto rebuilt = std::make_shared<LlmKvPrefix>(*pre);  // the same prefix, rebuilt after a cache eviction
    const ConvRun r2 = Reused(p2, nullptr, rebuilt);
    ExpectFresh(r2, p2);
    EXPECT_EQ(r2.prefilled, next.size());
    EXPECT_EQ(conv.kv.prefix.get(), rebuilt.get());

    std::vector<int32_t> changed = p2;
    changed[1] = 265;
    const std::vector<int32_t> head2(changed.begin(), changed.begin() + 4);
    auto pre2 = std::make_shared<LlmKvPrefix>();
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, nullptr, head2, pre2.get()));
    const ConvRun r3 = Reused(changed, nullptr, pre2);
    ExpectFresh(r3, changed);
    EXPECT_EQ(r3.prefilled, changed.size() - head2.size());
}

// Own rows computed over an f32 prefix are not the rows a q8 prefix of the same length gives.
TEST_F(LlmConvKv, PrefixQuantisationChangeRebuilds) {
    const std::vector<int32_t> head(first.begin(), first.begin() + 4);
    auto pre = std::make_shared<LlmKvPrefix>();
    auto preQ8 = std::make_shared<LlmKvPrefix>();
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, nullptr, head, pre.get()));
    ASSERT_TRUE(Llm_KvPrefixBuild(model, kLlmPathRef, nullptr, head, preQ8.get(), true));
    ASSERT_TRUE(preQ8->q8);
    const ConvRun r1 = Reused(first, nullptr, pre);
    ASSERT_TRUE(r1.ok);

    const std::vector<int32_t> p2 = Cat(Cat(first, r1.out), next);
    const ConvRun r2 = Reused(p2, nullptr, preQ8);
    EXPECT_TRUE(r2.ok);
    EXPECT_EQ(r2.prefilled, p2.size() - head.size());
    const std::vector<int32_t> suffix(p2.begin() + 4, p2.end());
    LlmSampler s = Sampler();
    std::vector<int32_t> fresh;
    bool finished = false;
    ASSERT_TRUE(Llm_GenerateMasked(model, kLlmPathRef, suffix, 8, tok, trie, g, &s, &fresh, &finished, nullptr, nullptr, nullptr, preQ8));
    EXPECT_EQ(r2.out, fresh);
}

TEST_F(LlmConvKv, CancelInPrefillKeepsTheInvariant) {
    const ConvRun r1 = Reused(first);
    const std::vector<int32_t> p2 = Cat(Cat(first, r1.out), next);
    const std::atomic<bool> cancel(true);
    const ConvRun stopped = Reused(p2, nullptr, nullptr, 1, kLlmPathRef, nullptr, &cancel);
    EXPECT_FALSE(stopped.ok);
    EXPECT_TRUE(stopped.out.empty());
    EXPECT_EQ(conv.ids, Cat(first, r1.out));

    const ConvRun r2 = Reused(p2);
    ExpectFresh(r2, p2);
    EXPECT_EQ(r2.prefilled, next.size());
}

TEST_F(LlmConvKv, CancelInDecodeKeepsTheInvariant) {
    std::atomic<bool> cancel(false);
    uint32_t seen = 0;
    std::string err;
    ASSERT_TRUE(Gram_CompileText("root ::= \"ab\" [a-z]{20}", "root", &g, &err)) << err;
    const std::function<void(uint32_t)> onToken = [&](uint32_t) { if (++seen == 2) cancel.store(true); };
    const ConvRun stopped = Reused(first, nullptr, nullptr, 1, kLlmPathRef, &onToken, &cancel);
    EXPECT_FALSE(stopped.ok);
    ASSERT_EQ(stopped.out.size(), 2u);
    // the second token was picked but its forward pass was cancelled, so it is not in the cache
    EXPECT_EQ(conv.ids, Cat(first, {stopped.out[0]}));

    const std::vector<int32_t> p2 = Cat(Cat(first, stopped.out), next);
    const ConvRun r2 = Reused(p2);
    ExpectFresh(r2, p2);
    EXPECT_EQ(r2.prefilled, p2.size() - first.size() - 1);
}

TEST_F(LlmConvKv, OtherKeyStartsOver) {
    std::vector<std::vector<float>> bufs;
    LlmAdapter ad = MakeFixedAdapter(model, 3104, &bufs);
    ad.scale = 8.0f;
    ASSERT_TRUE(Reused(first).ok);

    const ConvRun adapted = Reused(first, &ad);
    ExpectFresh(adapted, first, &ad);
    EXPECT_EQ(adapted.prefilled, first.size());

    ad.scale = 4.0f;
    const ConvRun scaled = Reused(first, &ad);
    ExpectFresh(scaled, first, &ad);
    EXPECT_EQ(scaled.prefilled, first.size());

    const ConvRun base = Reused(first);
    ExpectFresh(base, first);
    EXPECT_EQ(base.prefilled, first.size());

    const ConvRun otherWeights = Reused(first, nullptr, nullptr, 2);
    ExpectFresh(otherWeights, first);
    EXPECT_EQ(otherWeights.prefilled, first.size());

    const ConvRun twin = Reused(first, nullptr, nullptr, 2, kLlmPathTwin);
    ExpectFresh(twin, first, nullptr, kLlmPathTwin);
    EXPECT_EQ(twin.prefilled, first.size());
}

// A known start fed ahead, in chunks, leaves only the rest to the turn, which replies as a fresh run does (#3123).
TEST_F(LlmConvKv, PrefillAheadLeavesOnlyTheNewTurn) {
    std::vector<int32_t> known;
    for (int32_t i = 0; i < 40; ++i) known.push_back(11 + i);
    size_t fed = 0, chunks = 0;
    const std::function<void()> onChunk = [&] { ++chunks; };
    ASSERT_TRUE(Llm_ConvKvPrefill(model, kLlmPathRef, &conv, 1, known, nullptr, nullptr, nullptr, nullptr, &fed, &onChunk));
    EXPECT_EQ(fed, known.size());
    EXPECT_EQ(chunks, 3u);  // 16, 16, 8
    EXPECT_EQ(conv.ids, known);
    EXPECT_EQ(conv.ids.size(), static_cast<size_t>(conv.kv.len));

    const std::vector<int32_t> full = Cat(known, next);
    const ConvRun r = Reused(full);
    ExpectFresh(r, full);
    EXPECT_EQ(r.prefilled, next.size());

    // all of it held already: nothing is fed and the longer tail stays
    const std::vector<int32_t> held = conv.ids;
    ASSERT_TRUE(Llm_ConvKvPrefill(model, kLlmPathRef, &conv, 1, known, nullptr, nullptr, nullptr, nullptr, &fed));
    EXPECT_EQ(fed, 0u);
    EXPECT_EQ(conv.ids, held);
}

TEST_F(LlmConvKv, PrefillAheadCancelKeepsWholeChunks) {
    std::vector<int32_t> known;
    for (int32_t i = 0; i < 40; ++i) known.push_back(11 + i);
    std::atomic<bool> cancel(false);
    const std::function<void()> onChunk = [&] { cancel.store(true); };
    size_t fed = 0;
    EXPECT_FALSE(Llm_ConvKvPrefill(model, kLlmPathRef, &conv, 1, known, nullptr, nullptr, nullptr, &cancel, &fed, &onChunk));
    EXPECT_EQ(fed, kLlmConvKvChunk);
    EXPECT_EQ(conv.ids, std::vector<int32_t>(known.begin(), known.begin() + kLlmConvKvChunk));
    EXPECT_EQ(conv.ids.size(), static_cast<size_t>(conv.kv.len));

    const std::vector<int32_t> full = Cat(known, next);
    const ConvRun r = Reused(full);
    ExpectFresh(r, full);
    EXPECT_EQ(r.prefilled, full.size() - kLlmConvKvChunk);
}

TEST_F(LlmConvKv, OverTheLimitIsRefusedAndKeepsTheCache) {
    EXPECT_TRUE(Llm_ConvKvFits(model, 120, 0, 8));
    EXPECT_FALSE(Llm_ConvKvFits(model, 121, 0, 8));  // past the synthetic model's ctx of 128
    EXPECT_FALSE(Llm_ConvKvFits(model, 4, 4, 8));    // nothing to feed after the prefix
    LlmModel wide = model;
    wide.ctx = 4096;
    EXPECT_TRUE(Llm_ConvKvFits(wide, 192, 0, 8));
    EXPECT_FALSE(Llm_ConvKvFits(wide, 193, 0, 8));
    EXPECT_TRUE(Llm_ConvKvFits(wide, 292, 100, 8));  // the shared prefix does not count

    ASSERT_TRUE(Reused(first).ok);
    const std::vector<int32_t> before = conv.ids;
    const ConvRun r = Reused(std::vector<int32_t>(121, 7));
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(conv.ids, before);
}

TEST_F(LlmConvKv, FullSlabRewindsAndEqualsFresh) {
    model.ctx = 4096;  // the synthetic ctx is 128, and Llm_ConvKvFits caps at min(ctx, 4096)
    const ConvRun r1 = Reused(std::vector<int32_t>(192, 7));
    ASSERT_TRUE(r1.ok);
    EXPECT_EQ(conv.ids.size(), 200u);  // 192 prompt + 8 generated, the whole slab
    EXPECT_EQ(conv.kv.cap, 200u);  // the slab is capped at kLlmConvKvLimit.ownPositions, not 512
    const std::vector<int32_t> before = conv.ids;
    const ConvRun refused = Reused(std::vector<int32_t>(193, 7));  // 193 + 8 > 200: refused, cache untouched
    EXPECT_FALSE(refused.ok);
    EXPECT_EQ(conv.ids, before);
    const std::vector<int32_t> prompt = Cat(std::vector<int32_t>(190, 7), std::vector<int32_t>{42, 300});
    const ConvRun r = Reused(prompt);
    EXPECT_TRUE(r.ok);
    ExpectFresh(r, prompt);
    EXPECT_EQ(r.prefilled, 2u);  // rewind truncated to the 190 common tokens, only the last two fed
}
#endif // RAYLIBGAME_UNIT_TESTS
