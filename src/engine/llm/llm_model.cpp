#include "llm/llm_kernels.h"
#include "llm/llm_model.h"
#include "llm/llm_quant.h"
#include "llm/llm_pool.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

namespace {
struct MatMatPoolCtx { const LlmMat* w; const void* blocks; float* y; uint64_t rowBegin; uint64_t rowCount; uint64_t n; };
void MatMatPoolRowFn(void* ctx, uint64_t begin, uint64_t end) {
    MatMatPoolCtx& c = *static_cast<MatMatPoolCtx*>(ctx);
    std::vector<float> tmp(c.n);
    for (uint64_t r = begin; r < end; ++r) {
        Llm_DotRowsQ8_0(c.w->data + (c.rowBegin + r) * c.w->rowBytes, c.w->rowLen, c.n, c.blocks, tmp.data(), 1);
        for (uint64_t t = 0; t < c.n; ++t) c.y[t * c.rowCount + r] = tmp[t];
    }
}
}  // namespace

void Llm_MatVec(const LlmMat& w, LlmPath path, const float* x, float* y) {
    if (path == kLlmPathTwin && (w.quant == 8 || w.quant == 12 || w.quant == 14)) {
        // Twin path: quantise activation once, then use exact integer dot
        if (w.quant == 8) {
            uint64_t nblocks = w.rowLen / 32;
            std::vector<LlmQ8Block> blocks(nblocks);
            Llm_QuantizeQ8_0(x, w.rowLen, blocks.data());
            for (uint64_t r = 0; r < w.rows; ++r) {
                y[r] = Llm_DotRowQFast(8, w.data + r * w.rowBytes, w.rowLen, blocks.data());
            }
        } else {
            // quant 12 or 14
            uint64_t nblocks = w.rowLen / 256;
            std::vector<LlmQ8KBlock> blocks(nblocks);
            Llm_QuantizeQ8_K(x, w.rowLen, blocks.data());
            for (uint64_t r = 0; r < w.rows; ++r) {
                y[r] = Llm_DotRowQFast(w.quant, w.data + r * w.rowBytes, w.rowLen, blocks.data());
            }
        }
    } else {
        // Ref path (or quant 0/1 under Twin): dequant row, scalar dot
        std::vector<float> row(w.rowLen);
        for (uint64_t r = 0; r < w.rows; ++r) {
            Llm_DequantRow(w.quant, w.data + r * w.rowBytes, w.rowLen, row.data());
            float acc = 0.0f;
            for (uint64_t i = 0; i < w.rowLen; ++i) {
                acc += row[i] * x[i];
            }
            y[r] = acc;
        }
    }
}

void Llm_MatMat(const LlmMat& w, LlmPath path, uint64_t rowBegin, uint64_t rowCount, uint64_t n, const float* x, float* y, LlmPool* pool) {
    if (rowCount == 0 || n == 0) return;
    // A range at or past w.rows would read past w.data: reject the whole call.
    if (rowBegin > w.rows || rowCount > w.rows - rowBegin) return;
    if (path == kLlmPathTwin && (w.quant == 8 || w.quant == 12 || w.quant == 14)) {
        // Twin: quantise each token once, then the exact integer dot per (row, token) pair
        if (w.quant == 8) {
            uint64_t nblocks = w.rowLen / 32;
            std::vector<LlmQ8Block> blocks(n * nblocks);
            for (uint64_t t = 0; t < n; ++t) Llm_QuantizeQ8_0(x + t * w.rowLen, w.rowLen, blocks.data() + t * nblocks);
            if (pool != nullptr && pool->Threads() > 0 && rowCount >= 32) {
                MatMatPoolCtx ctx{ &w, blocks.data(), y, rowBegin, rowCount, n };
                pool->ParallelRows(rowCount, 32, MatMatPoolRowFn, &ctx);
            } else {
                std::vector<float> tmp(n);
                for (uint64_t r = rowBegin; r < rowBegin + rowCount; ++r) {
                    Llm_DotRowsQ8_0(w.data + r * w.rowBytes, w.rowLen, n, blocks.data(), tmp.data(), 1);
                    for (uint64_t t = 0; t < n; ++t) y[t * rowCount + (r - rowBegin)] = tmp[t];
                }
            }
        } else {
            // quant 12 or 14
            uint64_t nblocks = w.rowLen / 256;
            std::vector<LlmQ8KBlock> blocks(n * nblocks);
            for (uint64_t t = 0; t < n; ++t) Llm_QuantizeQ8_K(x + t * w.rowLen, w.rowLen, blocks.data() + t * nblocks);
            for (uint64_t r = rowBegin; r < rowBegin + rowCount; ++r)
                for (uint64_t t = 0; t < n; ++t)
                    y[t * rowCount + (r - rowBegin)] = Llm_DotRowQFast(w.quant, w.data + r * w.rowBytes, w.rowLen, blocks.data() + t * nblocks);
        }
    } else {
        // Ref: dequant one row, scalar dot per token exactly as Llm_MatVec does it (acc starts 0.0f, i ascending)
        std::vector<float> row(w.rowLen);
        for (uint64_t r = rowBegin; r < rowBegin + rowCount; ++r) {
            Llm_DequantRow(w.quant, w.data + r * w.rowBytes, w.rowLen, row.data());
            for (uint64_t t = 0; t < n; ++t) {
                const float* xt = x + t * w.rowLen;
                float acc = 0.0f;
                for (uint64_t i = 0; i < w.rowLen; ++i) acc += row[i] * xt[i];
                y[t * rowCount + (r - rowBegin)] = acc;
            }
        }
    }
}

void Llm_RmsNorm(const float* x, const float* w, uint32_t n, float eps, float* y) {
    float ss = 0.0f;
    for (uint32_t i = 0; i < n; ++i) ss += x[i] * x[i];
    float scale = 1.0f / sqrtf(ss / (float)n + eps);
    for (uint32_t i = 0; i < n; ++i) {
        y[i] = (x[i] * scale) * w[i];
    }
}

void Llm_Rope(float* v, uint32_t headDim, uint32_t pos, float base, bool interleaved) {
    uint32_t half = headDim / 2;
    for (uint32_t i = 0; i < half; ++i) {
        float freq = powf(base, -(2.0f * (float)i) / (float)headDim);
        float theta = (float)pos * freq;
        float c = cosf(theta);
        float s = sinf(theta);
        // neox splits the head in halves; llama/granite interleave adjacent components.
        float x0 = interleaved ? v[2 * i] : v[i];
        float x1 = interleaved ? v[2 * i + 1] : v[i + half];
        if (interleaved) {
            v[2 * i] = x0 * c - x1 * s;
            v[2 * i + 1] = x0 * s + x1 * c;
        } else {
            v[i] = x0 * c - x1 * s;
            v[i + half] = x0 * s + x1 * c;
        }
    }
}

void Llm_Softmax(float* v, uint32_t n) {
    float m = v[0];
    for (uint32_t i = 1; i < n; ++i) {
        if (v[i] > m) m = v[i];
    }
    float sum = 0.0f;
    for (uint32_t i = 0; i < n; ++i) {
        v[i] = expf(v[i] - m);
        sum += v[i];
    }
    for (uint32_t i = 0; i < n; ++i) {
        v[i] /= sum;
    }
}

float Llm_Silu(float x) {
    return x / (1.0f + expf(-x));
}

namespace {

const RbmMeta* FindMeta(const RbmFile& f, const std::string& key) {
    auto it = std::find_if(f.meta.begin(), f.meta.end(), [&](const RbmMeta& m) { return m.key == key; });
    return it != f.meta.end() ? &(*it) : nullptr;
}

bool GetU64(const RbmFile& f, const std::string& key, uint64_t* out, bool required, uint64_t defaultValue, std::string* err) {
    const RbmMeta* m = FindMeta(f, key);
    if (m) {
        if (m->kind != kRbmMetaU64) {
            if (err) *err = "meta " + key + " is not u64";
            return false;
        }
        *out = m->u;
    } else {
        if (required) {
            if (err) *err = "missing meta " + key;
            return false;
        }
        *out = defaultValue;
    }
    return true;
}

bool GetF64(const RbmFile& f, const std::string& key, float* out, float defaultValue, std::string* err) {
    const RbmMeta* m = FindMeta(f, key);
    if (m) {
        if (m->kind != kRbmMetaF64) {
            if (err) *err = "meta " + key + " is not f64";
            return false;
        }
        double d = 0;
        std::memcpy(&d, &m->u, sizeof(d));
        *out = static_cast<float>(d);
    } else {
        *out = defaultValue;
    }
    return true;
}

bool LoadMat(const RbmFile& f, const std::string& name, bool optional, LlmMat* out, std::string* err) {
    const RbmTensor* t = Rbm_Find(f, name);
    if (!t) {
        if (optional) return true;
        if (err) *err = "missing tensor " + name;
        return false;
    }
    if (t->nDims < 2) {
        if (err) *err = "tensor " + name + " must have at least 2 dimensions";
        return false;
    }
    const uint64_t rowLen = t->dims[0];
    const uint64_t rows = t->dims[1];
    const uint64_t dims[2] = {rowLen, 1};
    uint64_t rowBytes = 0;
    if (!Rbm_TensorBytes(t->quant, dims, 1, &rowBytes)) {
        if (err) *err = "tensor " + name + " has invalid row bytes";
        return false;
    }
    if (t->bytes != rowBytes * rows) {
        if (err) *err = "tensor " + name + " has unexpected byte count";
        return false;
    }
    out->data = Rbm_TensorData(f, *t);
    out->quant = t->quant;
    out->rowLen = static_cast<uint32_t>(rowLen);
    out->rows = static_cast<uint32_t>(rows);
    out->rowBytes = static_cast<uint32_t>(rowBytes);
    return true;
}

bool LoadVec(const RbmFile& f, const std::string& name, bool optional, uint64_t n, std::vector<float>* out, std::string* err) {
    const RbmTensor* t = Rbm_Find(f, name);
    if (!t) {
        if (optional) return true;
        if (err) *err = "missing tensor " + name;
        return false;
    }
    if (t->nDims < 1 || t->dims[0] != n) {
        if (err) *err = "tensor " + name + " has unexpected length";
        return false;
    }
    uint64_t totalElems = 1;
    for (uint32_t i = 0; i < t->nDims; ++i) totalElems *= t->dims[i];
    if (totalElems != n) {
        if (err) *err = "tensor " + name + " has unexpected element count";
        return false;
    }
    out->resize(static_cast<size_t>(n));
    const uint8_t* data = Rbm_TensorData(f, *t);
    if (!Llm_DequantRow(t->quant, data, n, out->data())) {
        if (err) *err = "tensor " + name + " dequantization failed";
        return false;
    }
    return true;
}

}  // namespace

bool Llm_KvBytesOk(uint64_t nLayers, uint64_t ctx, uint64_t kvDim, uint64_t* bytes) {
    const uint64_t cap = ctx < 4096 ? ctx : 4096;  // cache only ever holds min(ctx, 4096) tokens
    uint64_t total = 1;
    if (nLayers != 0 && nLayers > std::numeric_limits<uint64_t>::max() / total) return false;
    total *= nLayers;
    if (cap != 0 && cap > std::numeric_limits<uint64_t>::max() / total) return false;
    total *= cap;
    if (kvDim != 0 && kvDim > std::numeric_limits<uint64_t>::max() / total) return false;
    total *= kvDim;
    if (sizeof(float) > std::numeric_limits<uint64_t>::max() / total) return false;
    total *= sizeof(float);
    if (2 > std::numeric_limits<uint64_t>::max() / total) return false;
    total *= 2;  // k and v
    if (bytes) *bytes = total;
    return total <= (8ull << 30);  // 8 GiB cap
}

bool Llm_ModelLoad(const RbmFile& f, LlmModel* out, std::string* err) {
    LlmModel m;

    std::string arch = "qwen3";
    const RbmMeta* archMeta = FindMeta(f, "general.architecture");
    if (archMeta) {
        if (archMeta->kind != kRbmMetaString) {
            if (err) *err = "meta general.architecture is not a string";
            return false;
        }
        arch = archMeta->s;
    }
    const std::string p = arch + ".";
    // llama and granite interleave the rope pairs; qwen3 and qwen2 use the neox halves.
    m.ropeInterleaved = (arch == "llama" || arch == "granite");

    uint64_t nLayers = 0, hidden = 0, ffn = 0, nHeads = 0, nKvHeads = 0, ctx = 0;
    if (!GetU64(f, p + "block_count", &nLayers, true, 0, err)) return false;
    if (!GetU64(f, p + "embedding_length", &hidden, true, 0, err)) return false;
    // feed_forward_length is optional: granite files carry no such key, so derive it from block 0's gate rows.
    if (!GetU64(f, p + "feed_forward_length", &ffn, false, 0, err)) return false;
    if (ffn == 0) {
        const RbmTensor* gate = Rbm_Find(f, "blk.0.ffn_gate.weight");
        if (!gate || gate->nDims < 2 || gate->dims[1] == 0) {
            if (err) *err = "missing feed_forward_length and blk.0.ffn_gate.weight";
            return false;
        }
        ffn = gate->dims[1];
    }
    if (!GetU64(f, p + "attention.head_count", &nHeads, true, 0, err)) return false;
    if (!GetU64(f, p + "attention.head_count_kv", &nKvHeads, false, nHeads, err)) return false;
    if (!GetU64(f, p + "context_length", &ctx, false, 2048, err)) return false;

    // Hard caps on the meta values before any allocation or cast to uint32.
    if (ctx > 131072) {
        if (err) *err = "context_length too large";
        return false;
    }
    if (hidden > 16384) {
        if (err) *err = "embedding_length too large";
        return false;
    }
    if (ffn > 65536) {
        if (err) *err = "feed_forward_length too large";
        return false;
    }
    if (nHeads > 256) {
        if (err) *err = "head_count too large";
        return false;
    }
    if (nKvHeads > 256) {
        if (err) *err = "head_count_kv too large";
        return false;
    }

    float eps = 0.0f, ropeBase = 0.0f;
    if (!GetF64(f, p + "attention.layer_norm_rms_epsilon", &eps, 1e-6f, err)) return false;
    if (!GetF64(f, p + "rope.freq_base", &ropeBase, 10000.0f, err)) return false;

    // Optional scaling knobs; the defaults below are exact identities in the forward pass.
    float attnScale = 0.0f, embScale = 1.0f, residScale = 1.0f, logitScale = 1.0f;
    if (!GetF64(f, p + "attention.scale", &attnScale, 0.0f, err)) return false;
    if (!GetF64(f, p + "embedding_scale", &embScale, 1.0f, err)) return false;
    if (!GetF64(f, p + "residual_scale", &residScale, 1.0f, err)) return false;
    if (!GetF64(f, p + "logit_scale", &logitScale, 1.0f, err)) return false;

    if (nLayers == 0 || nLayers > 256) {
        if (err) *err = "invalid block count";
        return false;
    }
    if (hidden == 0 || ffn == 0) {
        if (err) *err = "invalid embedding or feed-forward length";
        return false;
    }
    if (nHeads == 0 || nKvHeads == 0 || nHeads % nKvHeads != 0) {
        if (err) *err = "invalid head counts";
        return false;
    }

    if (!LoadMat(f, "token_embd.weight", false, &m.embd, err)) return false;
    if (m.embd.rows > 4194304) {
        if (err) *err = "vocab too large";
        return false;
    }
    if (m.embd.rowLen != hidden) {
        if (err) *err = "token_embd.weight row length does not match embedding_length";
        return false;
    }
    m.vocab = static_cast<uint32_t>(m.embd.rows);

    const RbmTensor* headTensor = Rbm_Find(f, "output.weight");
    if (headTensor) {
        if (!LoadMat(f, "output.weight", false, &m.head, err)) return false;
        if (m.head.rowLen != hidden || m.head.rows != m.vocab) {
            if (err) *err = "output.weight dimensions do not match embedding";
            return false;
        }
    } else {
        m.head = m.embd;
    }

    if (!LoadVec(f, "output_norm.weight", false, hidden, &m.outNorm, err)) return false;

    m.nLayers = static_cast<uint32_t>(nLayers);
    m.hidden = static_cast<uint32_t>(hidden);
    m.ffn = static_cast<uint32_t>(ffn);
    m.nHeads = static_cast<uint32_t>(nHeads);
    m.nKvHeads = static_cast<uint32_t>(nKvHeads);
    m.ctx = static_cast<uint32_t>(ctx);
    m.eps = eps;
    m.ropeBase = ropeBase;
    m.attnScale = attnScale;
    m.embScale = embScale;
    m.residScale = residScale;
    m.logitScale = logitScale;

    // Qwen3 models have headDim != hidden/nHeads, so derive it from layer 0's q rows / nHeads.
    LlmMat q0;
    if (!LoadMat(f, "blk.0.attn_q.weight", false, &q0, err)) return false;
    if (q0.rows % nHeads != 0) {
        if (err) *err = "attn_q rows not divisible by head_count";
        return false;
    }
    const uint32_t headDim = static_cast<uint32_t>(q0.rows / nHeads);
    if (headDim == 0 || headDim % 2 != 0) {
        if (err) *err = "invalid head dimension";
        return false;
    }
    m.headDim = headDim;

    const uint64_t kvDim = static_cast<uint64_t>(nKvHeads) * headDim;
    if (!Llm_KvBytesOk(nLayers, ctx, kvDim, nullptr)) {
        if (err) *err = "KV cache too large";
        return false;
    }

    m.layers.resize(m.nLayers);
    for (uint32_t l = 0; l < m.nLayers; ++l) {
        const std::string prefix = "blk." + std::to_string(l) + ".";
        LlmLayer& layer = m.layers[l];

        if (!LoadMat(f, prefix + "attn_q.weight", false, &layer.q, err)) return false;
        if (!LoadMat(f, prefix + "attn_k.weight", false, &layer.k, err)) return false;
        if (!LoadMat(f, prefix + "attn_v.weight", false, &layer.v, err)) return false;
        if (!LoadMat(f, prefix + "attn_output.weight", false, &layer.o, err)) return false;
        if (!LoadMat(f, prefix + "ffn_gate.weight", false, &layer.gate, err)) return false;
        if (!LoadMat(f, prefix + "ffn_up.weight", false, &layer.up, err)) return false;
        if (!LoadMat(f, prefix + "ffn_down.weight", false, &layer.down, err)) return false;

        if (layer.q.rowLen != hidden || layer.q.rows != static_cast<uint32_t>(nHeads) * headDim) {
            if (err) *err = prefix + "attn_q.weight dimensions do not match model";
            return false;
        }
        if (layer.k.rowLen != hidden || layer.k.rows != static_cast<uint32_t>(nKvHeads) * headDim) {
            if (err) *err = prefix + "attn_k.weight dimensions do not match model";
            return false;
        }
        if (layer.v.rowLen != hidden || layer.v.rows != static_cast<uint32_t>(nKvHeads) * headDim) {
            if (err) *err = prefix + "attn_v.weight dimensions do not match model";
            return false;
        }
        if (layer.o.rowLen != static_cast<uint32_t>(nHeads) * headDim || layer.o.rows != hidden) {
            if (err) *err = prefix + "attn_output.weight dimensions do not match model";
            return false;
        }
        if (layer.gate.rowLen != hidden || layer.gate.rows != static_cast<uint32_t>(ffn)) {
            if (err) *err = prefix + "ffn_gate.weight dimensions do not match model";
            return false;
        }
        if (layer.up.rowLen != hidden || layer.up.rows != static_cast<uint32_t>(ffn)) {
            if (err) *err = prefix + "ffn_up.weight dimensions do not match model";
            return false;
        }
        if (layer.down.rowLen != static_cast<uint32_t>(ffn) || layer.down.rows != hidden) {
            if (err) *err = prefix + "ffn_down.weight dimensions do not match model";
            return false;
        }

        if (!LoadVec(f, prefix + "attn_norm.weight", false, hidden, &layer.attnNorm, err)) return false;
        if (!LoadVec(f, prefix + "ffn_norm.weight", false, hidden, &layer.ffnNorm, err)) return false;
        if (!LoadVec(f, prefix + "attn_q_norm.weight", true, headDim, &layer.qNorm, err)) return false;
        if (!LoadVec(f, prefix + "attn_k_norm.weight", true, headDim, &layer.kNorm, err)) return false;
        if (!LoadVec(f, prefix + "attn_q.bias", true, static_cast<uint32_t>(nHeads) * headDim, &layer.qBias, err)) return false;
        if (!LoadVec(f, prefix + "attn_k.bias", true, static_cast<uint32_t>(nKvHeads) * headDim, &layer.kBias, err)) return false;
        if (!LoadVec(f, prefix + "attn_v.bias", true, static_cast<uint32_t>(nKvHeads) * headDim, &layer.vBias, err)) return false;
    }

    m.id = Rbm_Fnv1a64(f.buf, static_cast<size_t>(f.dataOffset));

    *out = m;
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "llm/llm_convert.h"
#include "llm/llm_format.h"

TEST(LlmModel, LoadSynth) {
    std::vector<uint8_t> buf;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(1, &buf, &err)) << err;

    RbmFile f;
    ASSERT_TRUE(Rbm_Parse(buf.data(), buf.size(), false, &f, &err)) << err;

    LlmModel model;
    ASSERT_TRUE(Llm_ModelLoad(f, &model, &err)) << err;

    EXPECT_EQ(model.nLayers, 2u);
    EXPECT_EQ(model.hidden, 64u);
    EXPECT_EQ(model.ffn, 256u);
    EXPECT_EQ(model.nHeads, 4u);
    EXPECT_EQ(model.nKvHeads, 2u);
    EXPECT_EQ(model.headDim, 16u);
    EXPECT_EQ(model.vocab, 512u);
    EXPECT_EQ(model.ctx, 128u);
    EXPECT_EQ(model.head.data, model.embd.data);
    EXPECT_EQ(model.layers[0].down.quant, 14u);
    EXPECT_EQ(model.layers[1].down.quant, 12u);
    EXPECT_EQ(model.outNorm.size(), 64u);
    EXPECT_TRUE(model.layers[0].qNorm.empty());
}

TEST(LlmModel, ScaleKeysLoadAndFfnDerive) {
    std::vector<uint8_t> buf;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(7, &buf, &err)) << err;

    // No scale meta in the fixture: every knob keeps its exact-identity default.
    {
        RbmFile f;
        ASSERT_TRUE(Rbm_Parse(buf.data(), buf.size(), false, &f, &err)) << err;
        LlmModel model;
        ASSERT_TRUE(Llm_ModelLoad(f, &model, &err)) << err;
        EXPECT_FLOAT_EQ(model.attnScale, 0.0f);
        EXPECT_FLOAT_EQ(model.embScale, 1.0f);
        EXPECT_FLOAT_EQ(model.residScale, 1.0f);
        EXPECT_FLOAT_EQ(model.logitScale, 1.0f);
    }

    // Push the four scale keys as f64 meta (the double bits ride in m.u) and reload.
    RbmFile f;
    ASSERT_TRUE(Rbm_Parse(buf.data(), buf.size(), false, &f, &err)) << err;
    auto pushF64 = [&f](const std::string& key, double value) {
        RbmMeta m;
        m.key = key;
        m.kind = kRbmMetaF64;
        std::memcpy(&m.u, &value, sizeof(m.u));
        f.meta.push_back(std::move(m));
    };
    pushF64("qwen3.attention.scale", 0.015625);
    pushF64("qwen3.embedding_scale", 12.0);
    pushF64("qwen3.residual_scale", 0.263);
    pushF64("qwen3.logit_scale", 8.0);

    LlmModel model;
    ASSERT_TRUE(Llm_ModelLoad(f, &model, &err)) << err;
    EXPECT_NEAR(model.attnScale, 0.015625f, 1e-7f);
    EXPECT_NEAR(model.embScale, 12.0f, 1e-6f);
    EXPECT_NEAR(model.residScale, 0.263f, 1e-6f);
    EXPECT_NEAR(model.logitScale, 8.0f, 1e-6f);

    // With feed_forward_length erased, the gate tensor's column count stands in for it.
    auto it = std::find_if(f.meta.begin(), f.meta.end(),
                           [](const RbmMeta& m) { return m.key == "qwen3.feed_forward_length"; });
    ASSERT_TRUE(it != f.meta.end());
    f.meta.erase(it);

    LlmModel derived;
    ASSERT_TRUE(Llm_ModelLoad(f, &derived, &err)) << err;
    EXPECT_EQ(derived.ffn, 256u);
}

TEST(LlmModel, LoadRejectsBadMeta) {
    std::vector<uint8_t> buf;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(1, &buf, &err)) << err;

    RbmFile f;
    ASSERT_TRUE(Rbm_Parse(buf.data(), buf.size(), false, &f, &err)) << err;

    for (RbmMeta& m : f.meta) {
        if (m.key == "qwen3.block_count") {
            m.u = 3;
            break;
        }
    }
    LlmModel model;
    std::string err2;
    EXPECT_FALSE(Llm_ModelLoad(f, &model, &err2));
    EXPECT_FALSE(err2.empty());

    RbmFile f2;
    ASSERT_TRUE(Rbm_Parse(buf.data(), buf.size(), false, &f2, &err)) << err;
    for (RbmMeta& m : f2.meta) {
        if (m.key == "qwen3.attention.head_count") {
            m.u = 3;
            break;
        }
    }
    LlmModel model2;
    std::string err3;
    EXPECT_FALSE(Llm_ModelLoad(f2, &model2, &err3));
    EXPECT_FALSE(err3.empty());
}

TEST(LlmModel, LoadRejectsOversizeMeta) {
    std::vector<uint8_t> buf;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(1, &buf, &err)) << err;

    // Fresh parse, override one u64 meta, load; the helper returns the err string.
    auto loadWithMeta = [&](const std::string& key, uint64_t value) -> std::string {
        RbmFile f;
        EXPECT_TRUE(Rbm_Parse(buf.data(), buf.size(), false, &f, &err)) << err;
        bool found = false;
        for (RbmMeta& m : f.meta) {
            if (m.key == key) {
                m.u = value;
                found = true;
                break;
            }
        }
        EXPECT_TRUE(found) << "missing meta " << key;
        LlmModel model;
        std::string loadErr;
        EXPECT_FALSE(Llm_ModelLoad(f, &model, &loadErr));
        return loadErr;
    };

    EXPECT_NE(loadWithMeta("qwen3.context_length", 131073).find("context_length"), std::string::npos);
    EXPECT_NE(loadWithMeta("qwen3.embedding_length", 16385).find("embedding_length"), std::string::npos);
    EXPECT_NE(loadWithMeta("qwen3.feed_forward_length", 65537).find("feed_forward_length"), std::string::npos);
    EXPECT_NE(loadWithMeta("qwen3.attention.head_count", 257).find("head_count"), std::string::npos);
    EXPECT_NE(loadWithMeta("qwen3.attention.head_count_kv", 257).find("head_count_kv"), std::string::npos);
    // The vocab cap (4194304 rows) has no unit test: the synthetic model's vocab is fixed.
    // head_count=3 is within the caps, so it must fail later, on q rows not divisible by 3.
    // head_count_kv defaults to head_count, so 3 heads would otherwise trip "invalid head
    // counts" before q0 is loaded; the divisibility check runs after q0 loads.
    {   // head_count 3 with head_count_kv 3 passes the head-count checks and fails on 64 q rows % 3
        RbmFile f3;
        ASSERT_TRUE(Rbm_Parse(buf.data(), buf.size(), false, &f3, &err)) << err;
        for (RbmMeta& m : f3.meta) {
            if (m.key == "qwen3.attention.head_count" || m.key == "qwen3.attention.head_count_kv") m.u = 3;
        }
        LlmModel model3;
        std::string err3b;
        EXPECT_FALSE(Llm_ModelLoad(f3, &model3, &err3b));
        EXPECT_NE(err3b.find("divisible"), std::string::npos) << err3b;
    }

    // context_length == 131072 is at the cap, not over it (success is not asserted).
    RbmFile f;
    ASSERT_TRUE(Rbm_Parse(buf.data(), buf.size(), false, &f, &err)) << err;
    for (RbmMeta& m : f.meta) {
        if (m.key == "qwen3.context_length") {
            m.u = 131072;
            break;
        }
    }
    LlmModel model;
    std::string capErr;
    Llm_ModelLoad(f, &model, &capErr);
    EXPECT_EQ(capErr.find("context_length too large"), std::string::npos);
}

TEST(LlmModel, KvBytesOk) {
    uint64_t b = 0;
    EXPECT_TRUE(Llm_KvBytesOk(2, 128, 32, &b));
    EXPECT_EQ(b, 2ull * 128 * 32 * sizeof(float) * 2);
    EXPECT_FALSE(Llm_KvBytesOk(256, 4096, 1ull << 20, &b));
    EXPECT_FALSE(Llm_KvBytesOk(1ull << 40, 1ull << 40, 1ull << 40, &b));
    EXPECT_TRUE(Llm_KvBytesOk(1, 10000, 8, &b));
    EXPECT_EQ(b, 1ull * 4096 * 8 * sizeof(float) * 2);  // ctx capped at 4096
}

TEST(LlmModel, RmsNormBasic) {
    float x[2] = {3.0f, 4.0f};
    float w[2] = {1.0f, 1.0f};
    float y[2] = {0};
    Llm_RmsNorm(x, w, 2, 0.0f, y);
    EXPECT_NEAR(y[0], 0.8485281f, 1e-6f);
    EXPECT_NEAR(y[1], 1.1313708f, 1e-6f);
}

TEST(LlmModel, RopePos0Unchanged) {
    float v[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    Llm_Rope(v, 4, 0, 10000.0f);
    EXPECT_FLOAT_EQ(v[0], 1.0f);
    EXPECT_FLOAT_EQ(v[1], 2.0f);
    EXPECT_FLOAT_EQ(v[2], 3.0f);
    EXPECT_FLOAT_EQ(v[3], 4.0f);
}

TEST(LlmModel, RopePos1HeadDim2) {
    float v[2] = {1.0f, 0.0f};
    Llm_Rope(v, 2, 1, 10000.0f);
    EXPECT_NEAR(v[0], cosf(1.0f), 1e-6f);
    EXPECT_NEAR(v[1], sinf(1.0f), 1e-6f);
}

TEST(LlmModel, RopeInterleavedPairs) {
    const float c1 = cosf(1.0f), s1 = sinf(1.0f);               // i = 0: freq 10000^0 = 1
    const float c2 = cosf(0.01f), s2 = sinf(0.01f);             // i = 1: freq 10000^(-2/4) = 0.01
    const float src[4] = {1.0f, 2.0f, 3.0f, 4.0f};

    float iv[4] = {src[0], src[1], src[2], src[3]};
    Llm_Rope(iv, 4, 1, 10000.0f, true);
    EXPECT_NEAR(iv[0], 1.0f * c1 - 2.0f * s1, 1e-6f);
    EXPECT_NEAR(iv[1], 1.0f * s1 + 2.0f * c1, 1e-6f);
    EXPECT_NEAR(iv[2], 3.0f * c2 - 4.0f * s2, 1e-6f);
    EXPECT_NEAR(iv[3], 3.0f * s2 + 4.0f * c2, 1e-6f);

    float nv[4] = {src[0], src[1], src[2], src[3]};
    Llm_Rope(nv, 4, 1, 10000.0f);  // default: neox halves
    EXPECT_NEAR(nv[0], 1.0f * c1 - 3.0f * s1, 1e-6f);
    EXPECT_NEAR(nv[1], 2.0f * c2 - 4.0f * s2, 1e-6f);
    EXPECT_NEAR(nv[2], 1.0f * s1 + 3.0f * c1, 1e-6f);
    EXPECT_NEAR(nv[3], 2.0f * s2 + 4.0f * c2, 1e-6f);
}

// The fixture is qwen3; re-key its qwen3.* meta under another prefix to exercise the arch-dependent pairing.
TEST(LlmModel, RopeStyleFromArch) {
    std::vector<uint8_t> buf;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(7, &buf, &err)) << err;

    // Re-key every qwen3.* meta under `arch` (same kind and payload) and declare that architecture.
    auto restyle = [&](const std::string& arch) {
        RbmFile f;
        EXPECT_TRUE(Rbm_Parse(buf.data(), buf.size(), false, &f, &err)) << err;
        const std::string from = "qwen3.";
        for (size_t i = 0; i < f.meta.size(); ++i) {
            if (f.meta[i].key.compare(0, from.size(), from) != 0) continue;
            const RbmMeta& src = f.meta[i];
            RbmMeta c;
            c.key = arch + "." + src.key.substr(from.size());
            c.kind = src.kind;
            c.u = src.u;
            c.s = src.s;
            f.meta.push_back(std::move(c));
        }
        for (RbmMeta& m : f.meta) {
            if (m.key == "general.architecture") {
                m.s = arch;
                break;
            }
        }
        return f;
    };

    LlmModel model;
    RbmFile llama = restyle("llama");
    EXPECT_TRUE(Llm_ModelLoad(llama, &model, &err)) << err;
    EXPECT_TRUE(model.ropeInterleaved);

    RbmFile granite = restyle("granite");
    EXPECT_TRUE(Llm_ModelLoad(granite, &model, &err)) << err;
    EXPECT_TRUE(model.ropeInterleaved);

    RbmFile qwen3;
    ASSERT_TRUE(Rbm_Parse(buf.data(), buf.size(), false, &qwen3, &err)) << err;
    EXPECT_TRUE(Llm_ModelLoad(qwen3, &model, &err)) << err;
    EXPECT_FALSE(model.ropeInterleaved);
}

TEST(LlmModel, SoftmaxUniform) {
    float v[2] = {0.0f, 0.0f};
    Llm_Softmax(v, 2);
    EXPECT_NEAR(v[0], 0.5f, 1e-6f);
    EXPECT_NEAR(v[1], 0.5f, 1e-6f);
}

TEST(LlmModel, SoftmaxExtreme) {
    float v[2] = {1000.0f, 0.0f};
    Llm_Softmax(v, 2);
    EXPECT_NEAR(v[0], 1.0f, 1e-6f);
    EXPECT_NEAR(v[1], 0.0f, 1e-6f);
}

TEST(LlmModel, SiluBasic) {
    EXPECT_FLOAT_EQ(Llm_Silu(0.0f), 0.0f);
    EXPECT_NEAR(Llm_Silu(1.0f), 0.7310586f, 1e-5f);
}

TEST(LlmModel, MatVecRefF32) {
    // 2-row f32 matrix, rowLen 4, rowBytes 16
    // row 0: {1,2,3,4}, row 1: {0,1,0,-1}
    float data[8] = {1,2,3,4, 0,1,0,-1};
    uint8_t bytes[32];
    std::memcpy(bytes, data, 32);
    LlmMat w;
    w.data = bytes;
    w.quant = 0;
    w.rowLen = 4;
    w.rows = 2;
    w.rowBytes = 16;
    float x[4] = {1,1,1,1};
    float y[2] = {0};
    Llm_MatVec(w, kLlmPathRef, x, y);
    EXPECT_FLOAT_EQ(y[0], 10.0f);
    EXPECT_FLOAT_EQ(y[1], 0.0f);

    float y2[2] = {0};
    Llm_MatVec(w, kLlmPathTwin, x, y2);
    EXPECT_FLOAT_EQ(y2[0], 10.0f);
    EXPECT_FLOAT_EQ(y2[1], 0.0f);
}

TEST(LlmModel, MatVecTwinVsRefQ8_0) {
    // 4 rows of rowLen 64, Q8_0 (2 blocks per row, 34 bytes per block = 68 bytes per row)
    uint64_t state = 42;
    auto lcgByte = [&]() -> uint8_t {
        state = state * 6364136223846793005ull + 1442695040888963407ull;
        return static_cast<uint8_t>(state >> 56);
    };
    const uint64_t rowLen = 64;
    const uint64_t nblocks = rowLen / 32;  // 2
    const uint64_t blockBytes = 34;
    const uint64_t rowBytes = nblocks * blockBytes;  // 68
    const uint64_t rows = 4;
    std::vector<uint8_t> mat(static_cast<size_t>(rowBytes * rows));
    for (size_t i = 0; i < mat.size(); ++i) mat[i] = lcgByte();
    // Set each block's scale bytes (bytes 0-1) to f16 0x2000 (little-endian: 0x00, 0x20)
    for (uint64_t r = 0; r < rows; ++r) {
        for (uint64_t b = 0; b < nblocks; ++b) {
            uint8_t* blk = mat.data() + static_cast<size_t>(r * rowBytes + b * blockBytes);
            blk[0] = 0x00;
            blk[1] = 0x20;
        }
    }
    float x[64];
    for (uint64_t i = 0; i < 64; ++i) x[i] = sinf((float)i);

    LlmMat w;
    w.data = mat.data();
    w.quant = 8;
    w.rowLen = rowLen;
    w.rows = rows;
    w.rowBytes = rowBytes;

    float yRef[4] = {0};
    Llm_MatVec(w, kLlmPathRef, x, yRef);
    float yTwin[4] = {0};
    Llm_MatVec(w, kLlmPathTwin, x, yTwin);

    float maxRef = 0.0f;
    for (uint64_t r = 0; r < rows; ++r) {
        float a = std::fabs(yRef[r]);
        if (a > maxRef) maxRef = a;
    }
    for (uint64_t r = 0; r < rows; ++r) {
        EXPECT_LE(std::fabs(yTwin[r] - yRef[r]), 0.02f * maxRef + 1e-3f);
    }
}

// Synthetic Q8_0 matrix, rows x rowLen: one 34-byte block per 32 elements (f16 scale 0x2000 little-endian, then 32 int8), filled by an LCG seeded 42.
static void MatMat_SynthQ8(uint64_t rows, uint64_t rowLen, std::vector<uint8_t>* wbuf) {
    uint64_t s = 42;
    auto next = [&s]() -> uint64_t { s = s * 6364136223846793005ULL + 1442695040888963407ULL; return s; };
    uint64_t nblocks = rows * (rowLen / 32);
    wbuf->resize(nblocks * 34);  // 34 bytes per Q8_0 block
    for (uint64_t b = 0; b < nblocks; ++b) {
        uint8_t* blk = wbuf->data() + b * 34;
        blk[0] = 0x00; blk[1] = 0x20;  // f16 scale 0x2000, little-endian
        for (uint64_t q = 0; q < 32; ++q) blk[2 + q] = (uint8_t)(int8_t)(next() >> 24);
    }
}
// n rowLen floats in [-1, 1), same LCG seeded 42.
static void MatMat_SynthX(uint64_t rowLen, uint64_t n, std::vector<float>* xbuf) {
    uint64_t s = 42;
    auto next = [&s]() -> uint64_t { s = s * 6364136223846793005ULL + 1442695040888963407ULL; return s; };
    xbuf->resize(n * rowLen);
    for (uint64_t i = 0; i < n * rowLen; ++i) (*xbuf)[i] = (float)((int64_t)(next() >> 33)) / 1073741824.0f - 1.0f;
}

TEST(LlmModel, MatMatBitIdenticalQ8) {
    const uint64_t rows = 64, rowLen = 128, rowBytes = 136;  // 4 blocks of 34
    std::vector<uint8_t> wbuf;
    MatMat_SynthQ8(rows, rowLen, &wbuf);
    LlmMat w = { wbuf.data(), 8, 128, 64, 136 };  // data, quant, rowLen, rows, rowBytes

    for (uint64_t n : {uint64_t(1), uint64_t(3), uint64_t(8)}) {
        std::vector<float> x;
        MatMat_SynthX(rowLen, n, &x);

        for (LlmPath path : { kLlmPathRef, kLlmPathTwin }) {
            std::vector<float> yA(n * 64);
            Llm_MatMat(w, path, 0, 64, n, x.data(), yA.data());

            std::vector<float> yB(n * 64);
            for (uint64_t t = 0; t < n; ++t)
                Llm_MatVec(w, path, x.data() + t * 128, yB.data() + t * 64);

            ASSERT_EQ(std::memcmp(yA.data(), yB.data(), n * 64 * sizeof(float)), 0)
                << "n=" << n << " path=" << (path == kLlmPathRef ? "Ref" : "Twin");
        }
    }
}

TEST(LlmModel, MatMatRowRange) {
    const uint64_t rows = 64, rowLen = 128, rowBytes = 136;  // 4 blocks of 34
    std::vector<uint8_t> wbuf;
    MatMat_SynthQ8(rows, rowLen, &wbuf);
    LlmMat w = { wbuf.data(), 8, 128, 64, 136 };  // data, quant, rowLen, rows, rowBytes

    const uint64_t n = 8, rowBegin = 16, rowCount = 32;
    std::vector<float> x;
    MatMat_SynthX(rowLen, n, &x);

    for (LlmPath path : { kLlmPathRef, kLlmPathTwin }) {
        // Reference: per-token MatVec over all 64 rows
        std::vector<float> yRef(n * 64);
        for (uint64_t t = 0; t < n; ++t)
            Llm_MatVec(w, path, x.data() + t * 128, yRef.data() + t * 64);

        std::vector<float> y(n * 64, 0.0f);
        Llm_MatMat(w, path, rowBegin, rowCount, n, x.data(), y.data());

        for (uint64_t t = 0; t < n; ++t)
            for (uint64_t j = 0; j < rowCount; ++j)
                EXPECT_EQ(y[t * 32 + j], yRef[t * 64 + 16 + j]);

        // Rows outside [rowBegin, rowBegin+rowCount) remain zero
        for (uint64_t i = 256; i < 512; ++i)
            EXPECT_EQ(y[i], 0.0f);
    }
}

TEST(LlmModel, MatMatRowRangeGuard) {
    // Ranges past w.rows are rejected with y untouched; the buffer holds 80 rows (w claims 64), so an unchecked read stays in the allocation.
    const uint64_t rowLen = 128, rowBytes = 136;  // 4 Q8_0 blocks of 34 bytes
    std::vector<uint8_t> wbuf;
    MatMat_SynthQ8(80, rowLen, &wbuf);
    LlmMat w = { wbuf.data(), 8, 128, 64, 136 };  // data, quant, rowLen, rows, rowBytes
    std::vector<float> x;
    MatMat_SynthX(rowLen, 1, &x);
    const float nan = std::numeric_limits<float>::quiet_NaN();
    for (LlmPath path : { kLlmPathRef, kLlmPathTwin }) {
        std::vector<float> y(32, nan);  // rowBegin 48 + rowCount 32 = 80 > 64 rows
        Llm_MatMat(w, path, 48, 32, 1, x.data(), y.data());
        for (float v : y) EXPECT_TRUE(std::isnan(v));
        std::vector<float> y2(4, nan);  // rowBegin 64 is already past the last row
        Llm_MatMat(w, path, 64, 4, 1, x.data(), y2.data());
        for (float v : y2) EXPECT_TRUE(std::isnan(v));
    }
}

TEST(LlmModel, MatMatPooledEqualsSerial) {
    const uint64_t rows = 64, rowLen = 128, rowBytes = 136;  // 4 blocks of 34
    std::vector<uint8_t> wbuf;
    MatMat_SynthQ8(rows, rowLen, &wbuf);
    LlmMat w = { wbuf.data(), 8, 128, 64, 136 };  // data, quant, rowLen, rows, rowBytes
    LlmPool pool;
    ASSERT_TRUE(pool.Start(4));
    for (uint64_t n : {uint64_t(1), uint64_t(3), uint64_t(8)}) {
        std::vector<float> x;
        MatMat_SynthX(rowLen, n, &x);
        for (const auto rc : { std::pair<uint64_t, uint64_t>{ 0, 64 }, { 16, 32 }, { 16, 16 } }) {
            const uint64_t rowBegin = rc.first, rowCount = rc.second;
            std::vector<float> ySerial(n * rowCount, 0.0f), yPooled(n * rowCount, 0.0f);
            Llm_MatMat(w, kLlmPathTwin, rowBegin, rowCount, n, x.data(), ySerial.data());
            Llm_MatMat(w, kLlmPathTwin, rowBegin, rowCount, n, x.data(), yPooled.data(), &pool);
            ASSERT_EQ(std::memcmp(ySerial.data(), yPooled.data(), n * rowCount * sizeof(float)), 0)
                << "rowBegin=" << rowBegin << " rowCount=" << rowCount << " n=" << n;
        }
    }
    pool.Stop();
}

TEST(LlmModel, MatMatEqualsMatVecKFamily) {
    // K-family weights (12 Q4_K 144-byte block, 14 Q6_K 210): raw LCG bytes, f16 scales
    // overwritten finite, as LlmPool.MatVecEqualsSerial does.
    struct Case { uint32_t quant; uint64_t rowBytes; uint64_t dOff; };
    const Case cases[] = { { 12, 144, 0 }, { 14, 210, 208 } };
    const uint64_t rows = 8, rowLen = 256;  // one 256-element block per row
    for (const Case& c : cases) {
        uint64_t s = 42;
        auto nextByte = [&s]() -> uint8_t { s = s * 6364136223846793005ULL + 1442695040888963407ULL; return static_cast<uint8_t>(s >> 56); };
        std::vector<uint8_t> wbuf(static_cast<size_t>(rows * c.rowBytes));
        for (uint8_t& b : wbuf) b = nextByte();
        for (uint64_t r = 0; r < rows; ++r) {
            uint8_t* blk = wbuf.data() + static_cast<size_t>(r * c.rowBytes);
            blk[c.dOff] = 0x00; blk[c.dOff + 1] = 0x24;  // f16 scale 0x2400 LE
            if (c.quant == 12) { blk[2] = 0x00; blk[3] = 0x24; }  // Q4_K dmin
        }
        LlmMat w = { wbuf.data(), c.quant, rowLen, rows, c.rowBytes };
        for (uint64_t n : { uint64_t(1), uint64_t(3) }) {
            std::vector<float> x;
            MatMat_SynthX(rowLen, n, &x);
            for (LlmPath path : { kLlmPathRef, kLlmPathTwin }) {
                std::vector<float> yMatMat(n * rows), yMatVec(n * rows);
                Llm_MatMat(w, path, 0, rows, n, x.data(), yMatMat.data());
                for (uint64_t t = 0; t < n; ++t)
                    Llm_MatVec(w, path, x.data() + t * rowLen, yMatVec.data() + t * rows);
                float maxAbs = 0.0f;
                for (float v : yMatVec) maxAbs = std::max(maxAbs, std::fabs(v));
                for (uint64_t i = 0; i < n * rows; ++i)
                    EXPECT_LE(std::fabs(yMatMat[i] - yMatVec[i]), 1e-4f * maxAbs + 1e-6f)
                        << "quant=" << c.quant << " n=" << n << " path=" << (int)path << " i=" << i;
            }
        }
    }
}
#endif // RAYLIBGAME_UNIT_TESTS
