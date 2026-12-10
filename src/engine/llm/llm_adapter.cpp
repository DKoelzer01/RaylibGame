#include "llm/llm_adapter.h"
#include "llm/llm_convert.h"
#include "llm/llm_gguf.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <string>
#include <cmath>
#include <cstring>
#include <limits>

// ---- helpers ----

static const RbmMeta* FindMeta(const RbmFile& f, const std::string& key) {
    for (const RbmMeta& m : f.meta)
        if (m.key == key) return &m;
    return nullptr;
}

static const char* kSlotNames[7] = {"q", "k", "v", "o", "gate", "up", "down"};

// ---- Llm_ModelHash ----

uint64_t Llm_ModelHash(const RbmFile& base) {
    return Rbm_Fnv1a64(base.buf, base.dataOffset);
}

// ---- Rba_Write ----

bool Rba_Write(uint64_t baseHash, uint32_t rank, float scale, const std::vector<RbmBuildTensor>& tensors, std::vector<uint8_t>* out, std::string* err) {
    RbmBuild build;
    build.arch = kRbmArchPlainGqa;

    // Meta in spec order
    RbmMeta mKind; mKind.key = "rba.kind"; mKind.kind = kRbmMetaString; mKind.s = "adapter";
    RbmMeta mVer; mVer.key = "rba.version"; mVer.kind = kRbmMetaU64; mVer.u = kRbaVersion;
    RbmMeta mHash; mHash.key = "rba.base_hash"; mHash.kind = kRbmMetaU64; mHash.u = baseHash;
    RbmMeta mRank; mRank.key = "rba.rank"; mRank.kind = kRbmMetaU64; mRank.u = rank;
    RbmMeta mScale; mScale.key = "rba.scale"; mScale.kind = kRbmMetaF64;
    double dScale = static_cast<double>(scale);
    std::memcpy(&mScale.u, &dScale, sizeof(dScale));

    build.meta.push_back(mKind);
    build.meta.push_back(mVer);
    build.meta.push_back(mHash);
    build.meta.push_back(mRank);
    build.meta.push_back(mScale);

    build.tensors = tensors;

    return Rbm_Write(build, out, err);
}

// ---- Llm_AdapterLoad ----

bool Llm_AdapterLoad(const RbmFile& f, const LlmModel& m, uint64_t baseHash, LlmAdapter* out, std::string* err) {
    if (!out) { if (err) *err = "no output"; return false; }

    // Check meta: rba.kind
    const RbmMeta* mk = FindMeta(f, "rba.kind");
    if (!mk || mk->kind != kRbmMetaString || mk->s != "adapter") {
        if (err) { *err = "not an adapter (missing rba.kind)"; } return false;
    }
    // Check meta: rba.version
    const RbmMeta* mv = FindMeta(f, "rba.version");
    if (!mv || mv->kind != kRbmMetaU64 || mv->u != kRbaVersion) {
        if (err) { *err = "unsupported adapter version"; } return false;
    }
    // Check meta: rba.base_hash
    const RbmMeta* mh = FindMeta(f, "rba.base_hash");
    if (!mh || mh->kind != kRbmMetaU64) {
        if (err) { *err = "missing rba.base_hash"; } return false;
    }
    if (mh->u != baseHash) {
        if (err) { *err = "adapter is for a different base model"; } return false;
    }
    // Check meta: rba.rank
    const RbmMeta* mr = FindMeta(f, "rba.rank");
    if (!mr || mr->kind != kRbmMetaU64) {
        if (err) { *err = "missing rba.rank"; } return false;
    }
    uint32_t rank = static_cast<uint32_t>(mr->u);
    if (rank < 1 || rank > 256) {
        if (err) { *err = "rank out of range"; } return false;
    }
    // Check meta: rba.scale
    const RbmMeta* ms = FindMeta(f, "rba.scale");
    if (!ms || ms->kind != kRbmMetaF64) {
        if (err) { *err = "missing rba.scale"; } return false;
    }
    double dScale = 0;
    std::memcpy(&dScale, &ms->u, sizeof(dScale));
    if (!std::isfinite(dScale)) {
        if (err) { *err = "scale is not finite"; } return false;
    }
    float scale = static_cast<float>(dScale);
    // Consume tensors: track which have been matched
    std::vector<bool> consumed(f.tensors.size(), false);

    // Helper to get base matrix for layer l, slot s
    auto getBaseMat = [&](uint32_t l, uint32_t s) -> const LlmMat* {
        if (l >= m.nLayers) return nullptr;
        const LlmLayer& layer = m.layers[l];
        switch (s) {
            case 0: return &layer.q;
            case 1: return &layer.k;
            case 2: return &layer.v;
            case 3: return &layer.o;
            case 4: return &layer.gate;
            case 5: return &layer.up;
            case 6: return &layer.down;
            default: return nullptr;
        }
    };

    // Parse tensor name: "blk.<l>.<slot>.lora_a" or "blk.<l>.<slot>.lora_b"
    // Returns true and fills l, slot, isB on success.
    auto parseName = [](const std::string& name, uint32_t& l, uint32_t& slot, bool& isB) -> bool {
        // Must start with "blk."
        if (name.size() < 10 || name.compare(0, 4, "blk.") != 0) return false;
        // Find second dot
        size_t dot1 = 4;
        size_t dot2 = name.find('.', dot1);
        if (dot2 == std::string::npos) return false;
        // Parse layer number
        std::string layerStr = name.substr(dot1, dot2 - dot1);
        char* end = nullptr;
        long lv = std::strtol(layerStr.c_str(), &end, 10);
        if (*end != '\0' || lv < 0 || lv > 65535) return false;
        l = static_cast<uint32_t>(lv);
        // Find third dot
        size_t dot3 = name.find('.', dot2 + 1);
        if (dot3 == std::string::npos) return false;
        // Slot name
        std::string slotName = name.substr(dot2 + 1, dot3 - dot2 - 1);
        int found = -1;
        for (int i = 0; i < 7; ++i) {
            if (slotName == kSlotNames[i]) { found = i; break; }
        }
        if (found < 0) return false;
        slot = static_cast<uint32_t>(found);
        // Suffix after dot3
        std::string suffix = name.substr(dot3 + 1);
        if (suffix == "lora_a") { isB = false; return true; }
        if (suffix == "lora_b") { isB = true; return true; }
        return false;
    };

    // First pass: identify all tensors and validate names
    struct TensorRef { uint32_t layer, slot; bool isB; size_t idx; };
    std::vector<TensorRef> refs;
    for (size_t i = 0; i < f.tensors.size(); ++i) {
        uint32_t l, slot; bool isB;
        if (!parseName(f.tensors[i].name, l, slot, isB)) {
            if (err) { *err = "unknown tensor name: " + f.tensors[i].name; } return false;
        }
        if (l >= m.nLayers) {
            if (err) { *err = "layer out of range: " + f.tensors[i].name; } return false;
        }
        refs.push_back({l, slot, isB, i});
        consumed[i] = true;
    }

    // Check every tensor was consumed (all should be, since we parsed all)
    for (size_t i = 0; i < consumed.size(); ++i) {
        if (!consumed[i]) {
            if (err) { *err = "unconsumed tensor: " + f.tensors[i].name; } return false;
        }
    }

    // Build lookup: for each (layer, slot), find lora_a and lora_b
    struct PairRef { size_t aIdx = SIZE_MAX, bIdx = SIZE_MAX; };
    std::vector<std::array<PairRef, 7>> pairs(m.nLayers);
    for (const auto& r : refs) {
        if (r.isB) pairs[r.layer][r.slot].bIdx = r.idx;
        else pairs[r.layer][r.slot].aIdx = r.idx;
    }

    // Validate pairs and build adapter
    LlmAdapter adapter;
    adapter.baseHash = baseHash;
    adapter.id = Rbm_Fnv1a64(f.buf, f.size);
    adapter.rank = rank;
    adapter.scale = scale;
    adapter.layers.resize(m.nLayers);

    for (uint32_t l = 0; l < m.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            const PairRef& pr = pairs[l][s];
            if (pr.aIdx == SIZE_MAX && pr.bIdx == SIZE_MAX) continue;  // no adapter for this slot
            if (pr.aIdx == SIZE_MAX || pr.bIdx == SIZE_MAX) {
                if (err) *err = "incomplete lora pair for layer " + std::to_string(l) + " slot " + kSlotNames[s];
                return false;
            }

            const RbmTensor& ta = f.tensors[pr.aIdx];
            const RbmTensor& tb = f.tensors[pr.bIdx];

            // Quant check: f32/f16/Q8_0 only
            auto quantOk = [](uint32_t q) { return q == kRbmF32 || q == kRbmF16 || q == kRbmQ8_0; };
            if (!quantOk(ta.quant) || !quantOk(tb.quant)) {
                if (err) { *err = "unsupported quant for lora tensors"; } return false;
            }

            const LlmMat* base = getBaseMat(l, s);
            if (!base) { if (err) *err = "internal: no base mat"; return false; }

            // a: dims {inDim, rank} -> rowLen==base.rowLen, rows==rank
            if (ta.nDims < 2 || ta.dims[0] != base->rowLen || ta.dims[1] != rank) {
                if (err) *err = "lora_a shape mismatch for layer " + std::to_string(l) + " slot " + kSlotNames[s];
                return false;
            }
            uint64_t rowLenA = ta.dims[0], rowBytesA = 0;
            if (!Rbm_TensorBytes(ta.quant, &rowLenA, 1, &rowBytesA)) {
                if (err) { *err = "lora_a rowBytes error"; } return false;
            }
            if (ta.bytes != rank * rowBytesA) {
                if (err) { *err = "lora_a byte count mismatch"; } return false;
            }

            // b: dims {rank, outDim} -> rowLen==rank, rows==base.rows
            if (tb.nDims < 2 || tb.dims[0] != rank || tb.dims[1] != base->rows) {
                if (err) *err = "lora_b shape mismatch for layer " + std::to_string(l) + " slot " + kSlotNames[s];
                return false;
            }
            uint64_t rowLenB = tb.dims[0], rowBytesB = 0;
            if (!Rbm_TensorBytes(tb.quant, &rowLenB, 1, &rowBytesB)) {
                if (err) { *err = "lora_b rowBytes error"; } return false;
            }
            if (tb.bytes != base->rows * rowBytesB) {
                if (err) { *err = "lora_b byte count mismatch"; } return false;
            }

            // Set views
            LlmLoraMat& mat = adapter.layers[l][s];
            mat.a.data = Rbm_TensorData(f, ta);
            mat.a.quant = ta.quant;
            mat.a.rowLen = ta.dims[0];
            mat.a.rows = ta.dims[1];
            mat.a.rowBytes = rowBytesA;

            mat.b.data = Rbm_TensorData(f, tb);
            mat.b.quant = tb.quant;
            mat.b.rowLen = tb.dims[0];
            mat.b.rows = tb.dims[1];
            mat.b.rowBytes = rowBytesB;

            mat.present = true;
        }
    }

    *out = std::move(adapter);
    return true;
}

// ---- Synth_Rba ----

bool Synth_Rba(uint64_t seed, uint32_t rank, std::vector<uint8_t>* out, std::string* err) {
    // Build the synthetic base model.
    std::vector<uint8_t> rbm;
    if (!Synth_Rbm(seed, &rbm, err)) return false;

    RbmFile f;
    if (!Rbm_Parse(rbm.data(), rbm.size(), false, &f, err)) return false;

    LlmModel model;
    if (!Llm_ModelLoad(f, &model, err)) return false;

    // PRNG: xorshift64 state = seed*2654435761+88172645463325252, float = ((x>>40)&0xFFFF)/65536.0f*0.1f-0.05f.
    uint64_t x = seed * 2654435761ull + 88172645463325252ull;
    auto nextFloat = [&x]() -> float {
        // xorshift64: x ^= x << 13; x ^= x >> 7; x ^= x << 17.
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        const uint16_t v = static_cast<uint16_t>((x >> 40) & 0xFFFF);
        return static_cast<float>(v) / 65536.0f * 0.1f - 0.05f;
    };

    const float scale = 0.5f;
    const uint64_t baseHash = Llm_ModelHash(f);
    std::vector<RbmBuildTensor> tensors;

    for (uint32_t l = 0; l < model.nLayers; ++l) {
        const LlmLayer& layer = model.layers[l];
        const LlmMat* mats[7] = {&layer.q, &layer.k, &layer.v, &layer.o, &layer.gate, &layer.up, &layer.down};
        for (uint32_t s = 0; s < 7; ++s) {
            const LlmMat& M = *mats[s];

            // lora_a: dims {M.rowLen, rank}, f32.
            {
                RbmBuildTensor ta;
                ta.name = "blk." + std::to_string(l) + "." + kSlotNames[s] + ".lora_a";
                ta.quant = kRbmF32;
                ta.nDims = 2;
                ta.dims[0] = M.rowLen;
                ta.dims[1] = rank;
                const size_t n = static_cast<size_t>(M.rowLen) * rank;
                ta.data.resize(n * sizeof(float));
                float* p = reinterpret_cast<float*>(ta.data.data());
                for (size_t i = 0; i < n; ++i) p[i] = nextFloat();
                tensors.push_back(std::move(ta));
            }

            // lora_b: dims {rank, M.rows}, f32.
            {
                RbmBuildTensor tb;
                tb.name = "blk." + std::to_string(l) + "." + kSlotNames[s] + ".lora_b";
                tb.quant = kRbmF32;
                tb.nDims = 2;
                tb.dims[0] = rank;
                tb.dims[1] = M.rows;
                const size_t n = static_cast<size_t>(rank) * M.rows;
                tb.data.resize(n * sizeof(float));
                float* p = reinterpret_cast<float*>(tb.data.data());
                for (size_t i = 0; i < n; ++i) p[i] = nextFloat();
                tensors.push_back(std::move(tb));
            }
        }
    }

    return Rba_Write(baseHash, rank, scale, tensors, out, err);
}

// ---- Rba_ConvertGgufLora ----

bool Rba_ConvertGgufLora(const uint8_t* gguf, size_t size, uint64_t baseHash, std::vector<uint8_t>* out, std::string* err) {
    if (!out) { if (err) *err = "no output"; return false; }

    // Parse the GGUF header, kv and tensor table
    GgufFile g;
    if (!Gguf_Parse(gguf, size, &g, err)) return false;

    // Map llama.cpp tensor name suffixes to slot names
    struct NameMap { const char* gguf; const char* slot; };
    static const NameMap kNameMap[] = {
        {"attn_q", "q"}, {"attn_k", "k"}, {"attn_v", "v"},
        {"attn_output", "o"}, {"ffn_gate", "gate"}, {"ffn_up", "up"}, {"ffn_down", "down"}
    };

    // Only f32, f16, Q8_0 are kept as-is
    auto quantOk = [](uint32_t t) { return t == kRbmF32 || t == kRbmF16 || t == kRbmQ8_0; };

    // First pass: identify all tensors, validate names and types, determine rank
    std::vector<RbmBuildTensor> tensors;
    uint32_t rank = 0;
    bool rankSet = false;

    for (const GgufTensor& t : g.tensors) {
        // Check type
        if (!quantOk(t.type)) {
            if (err) *err = "unsupported type in tensor: " + t.name;
            return false;
        }

        // Parse name: must be "blk.<l>.<name>.weight.lora_a" or ".lora_b"
        // We need to extract layer, map name to slot, and determine if a or b
        if (t.name.size() < 10 || t.name.compare(0, 4, "blk.") != 0) {
            if (err) *err = "unknown tensor name: " + t.name;
            return false;
        }

        // Find second dot
        size_t dot1 = 4;
        size_t dot2 = t.name.find('.', dot1);
        if (dot2 == std::string::npos) {
            if (err) *err = "unknown tensor name: " + t.name;
            return false;
        }

        // Parse layer number
        std::string layerStr = t.name.substr(dot1, dot2 - dot1);
        char* end = nullptr;
        long lv = std::strtol(layerStr.c_str(), &end, 10);
        if (*end != '\0' || lv < 0 || lv > 65535) {
            if (err) *err = "unknown tensor name: " + t.name;
            return false;
        }
        uint32_t l = static_cast<uint32_t>(lv);

        // Find ".weight." after the name part
        // The format is "blk.<l>.<name>.weight.lora_a" or "blk.<l>.<name>.weight.lora_b"
        std::string rest = t.name.substr(dot2 + 1);
        size_t weightDot = rest.find(".weight.");
        if (weightDot == std::string::npos) {
            if (err) *err = "unknown tensor name: " + t.name;
            return false;
        }

        std::string ggufName = rest.substr(0, weightDot);
        std::string suffix = rest.substr(weightDot + 8); // skip ".weight."

        bool isB;
        if (suffix == "lora_a") isB = false;
        else if (suffix == "lora_b") isB = true;
        else {
            if (err) *err = "unknown tensor name: " + t.name;
            return false;
        }

        // Map ggufName to slot
        const char* slotName = nullptr;
        for (const auto& nm : kNameMap) {
            if (ggufName == nm.gguf) { slotName = nm.slot; break; }
        }
        if (!slotName) {
            if (err) *err = "unknown tensor name: " + t.name;
            return false;
        }

        // Validate dims
        if (t.nDims < 2) {
            if (err) *err = "unknown tensor name: " + t.name;
            return false;
        }

        // Determine rank from first lora_a
        if (!isB) {
            if (!rankSet) {
                rank = static_cast<uint32_t>(t.dims[1]);
                rankSet = true;
            } else {
                if (t.dims[1] != rank) {
                    if (err) *err = "rank mismatch in tensor: " + t.name;
                    return false;
                }
            }
        } else {
            if (t.dims[0] != rank) {
                if (err) *err = "rank mismatch in tensor: " + t.name;
                return false;
            }
        }

        // Build the RbmBuildTensor
        RbmBuildTensor bt;
        bt.name = "blk." + std::to_string(l) + "." + std::string(slotName) + (isB ? ".lora_b" : ".lora_a");
        bt.quant = t.type;
        bt.nDims = t.nDims;
        for (uint32_t d = 0; d < t.nDims && d < 4; ++d) bt.dims[d] = t.dims[d];

        // Copy tensor data from the GGUF buffer
        const uint8_t* dataPtr = gguf + g.dataStart + t.offset;
        bt.data.assign(dataPtr, dataPtr + t.bytes);
        tensors.push_back(std::move(bt));
    }

    if (tensors.empty() || rank == 0) {
        if (err) *err = "no tensors in GGUF";
        return false;
    }

    // Get alpha from kv "adapter.lora.alpha" (GgufKv type 6, value in .f; default = rank if absent)
    const GgufKv* alphaKv = Gguf_FindKv(g, "adapter.lora.alpha");
    double alpha;
    if (alphaKv && alphaKv->type == 6) {
        alpha = alphaKv->f;
    } else {
        alpha = static_cast<double>(rank);
    }

    float scale = static_cast<float>(alpha / static_cast<double>(rank));

    return Rba_Write(baseHash, rank, scale, tensors, out, err);
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3124): synthetic adapter round-trip and rejection of wrong base ----
#include <gtest/gtest.h>

TEST(LlmLora, RbaRoundTrip) {
    // Build a synthetic base model and adapter.
    std::vector<uint8_t> rbm;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(7, &rbm, &err)) << err;

    RbmFile baseFile;
    ASSERT_TRUE(Rbm_Parse(rbm.data(), rbm.size(), true, &baseFile, &err)) << err;

    LlmModel model;
    ASSERT_TRUE(Llm_ModelLoad(baseFile, &model, &err)) << err;

    std::vector<uint8_t> rba;
    ASSERT_TRUE(Synth_Rba(7, 2, &rba, &err)) << err;

    // Parse the adapter file.
    RbmFile adapterFile;
    ASSERT_TRUE(Rbm_Parse(rba.data(), rba.size(), true, &adapterFile, &err)) << err;

    // Load the adapter with the correct base hash.
    const uint64_t baseHash = Llm_ModelHash(baseFile);
    LlmAdapter adapter;
    ASSERT_TRUE(Llm_AdapterLoad(adapterFile, model, baseHash, &adapter, &err)) << err;

    // Check basic properties.
    EXPECT_EQ(adapter.rank, 2u);
    EXPECT_NE(adapter.id, 0u);
    EXPECT_FLOAT_EQ(adapter.scale, 0.5f);
    EXPECT_EQ(adapter.layers.size(), static_cast<size_t>(model.nLayers));

    // Every layer and slot must be present with the right shapes.
    for (uint32_t l = 0; l < model.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            const LlmLoraMat& m = adapter.layers[l][s];
            EXPECT_TRUE(m.present) << "layer " << l << " slot " << s;
            EXPECT_EQ(m.a.rows, 2u);
            EXPECT_EQ(m.b.rowLen, 2u);
        }
    }

    // Forward pass with the adapter must differ from the plain forward pass.
    const std::vector<int32_t> tokens{1, 2, 3};
    std::vector<float> logitsPlain, logitsAdapted;
    ASSERT_TRUE(Llm_ForwardSeqNoCache(model, kLlmPathRef, tokens, &logitsPlain, nullptr, nullptr)) << err;
    ASSERT_TRUE(Llm_ForwardSeqNoCache(model, kLlmPathRef, tokens, &logitsAdapted, nullptr, &adapter)) << err;

    ASSERT_EQ(logitsPlain.size(), logitsAdapted.size());
    bool differs = false;
    for (size_t i = 0; i < logitsPlain.size(); ++i) {
        if (std::abs(logitsPlain[i] - logitsAdapted[i]) > 1e-6f) {
            differs = true;
            break;
        }
    }
    EXPECT_TRUE(differs) << "adapter had no effect on logits";

    // Loading the same bytes again must produce bit-equal logits.
    LlmAdapter adapter2;
    ASSERT_TRUE(Llm_AdapterLoad(adapterFile, model, baseHash, &adapter2, &err)) << err;
    std::vector<float> logitsAdapted2;
    ASSERT_TRUE(Llm_ForwardSeqNoCache(model, kLlmPathRef, tokens, &logitsAdapted2, nullptr, &adapter2)) << err;

    ASSERT_EQ(logitsAdapted.size(), logitsAdapted2.size());
    EXPECT_EQ(std::memcmp(logitsAdapted.data(), logitsAdapted2.data(), logitsAdapted.size() * sizeof(float)), 0);
}

TEST(LlmLora, RejectsWrongBase) {
    // Build a synthetic base model and adapter.
    std::vector<uint8_t> rbm;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(7, &rbm, &err)) << err;

    RbmFile baseFile;
    ASSERT_TRUE(Rbm_Parse(rbm.data(), rbm.size(), true, &baseFile, &err)) << err;

    LlmModel model;
    ASSERT_TRUE(Llm_ModelLoad(baseFile, &model, &err)) << err;

    std::vector<uint8_t> rba;
    ASSERT_TRUE(Synth_Rba(7, 2, &rba, &err)) << err;

    RbmFile adapterFile;
    ASSERT_TRUE(Rbm_Parse(rba.data(), rba.size(), true, &adapterFile, &err)) << err;

    // Wrong base hash must be rejected.
    const uint64_t wrongHash = Llm_ModelHash(baseFile) + 1;
    LlmAdapter adapter;
    std::string loadErr;
    EXPECT_FALSE(Llm_AdapterLoad(adapterFile, model, wrongHash, &adapter, &loadErr));
    EXPECT_NE(loadErr.find("different base"), std::string::npos) << loadErr;

    // Truncated adapter bytes must fail Rbm_Parse without crashing.
    if (rba.size() > 100) {
        std::vector<uint8_t> truncated(rba.begin(), rba.end() - 100);
        RbmFile badFile;
        std::string parseErr;
        EXPECT_FALSE(Rbm_Parse(truncated.data(), truncated.size(), true, &badFile, &parseErr));
    }
}
#endif // RAYLIBGAME_UNIT_TESTS
