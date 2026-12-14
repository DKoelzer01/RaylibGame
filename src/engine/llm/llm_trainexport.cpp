#include "llm/llm_trainexport.h"

#include <cmath>
#include <cstring>
#include "llm/llm_adapter.h"
#include "llm/llm_format.h"

// Slot names in the order defined at llm_lora.h line 9.
static const char* kSlots[7] = {"q", "k", "v", "o", "gate", "up", "down"};

bool LlmTrainExport(const LlmTrainState& st, uint64_t baseHash, std::vector<uint8_t>* out, std::string* err) {
    out->clear();

    // Validate global state.
    if (st.layers.empty()) {
        *err = "no layers";
        return false;
    }
    if (st.rank == 0 || st.rank > 256) {
        *err = "bad rank";
        return false;
    }
    if (!std::isfinite(st.scale)) {
        *err = "bad scale";
        return false;
    }

    std::vector<RbmBuildTensor> tensors;
    tensors.reserve(st.layers.size() * 14);  // 7 slots * 2 (a and b) per layer

    for (size_t l = 0; l < st.layers.size(); ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            const LlmTrainMat& mat = st.layers[l][s];

            // Per-mat validation.
            if (mat.rank != st.rank) {
                *err = "rank mismatch at layer " + std::to_string(l) + " slot " + std::to_string(s);
                return false;
            }
            if (mat.inDim == 0 || mat.outDim == 0) {
                *err = "zero dim at layer " + std::to_string(l) + " slot " + std::to_string(s);
                return false;
            }
            if (mat.a.size() != (size_t)mat.rank * mat.inDim) {
                *err = "bad a size at layer " + std::to_string(l) + " slot " + std::to_string(s);
                return false;
            }
            if (mat.b.size() != (size_t)mat.rank * mat.outDim) {
                *err = "bad b size at layer " + std::to_string(l) + " slot " + std::to_string(s);
                return false;
            }

            // Tensor a: dims {inDim, rank}, data = mat.a floats byte-for-byte.
            // Trainer a is rank x inDim row-major; llm_lora.h file a is rows=rank, rowLen=inDim — same flat layout.
            {
                RbmBuildTensor t;
                t.name = "blk." + std::to_string(l) + "." + kSlots[s] + ".lora_a";
                t.quant = kRbmF32;
                t.nDims = 2;
                t.dims[0] = mat.inDim;
                t.dims[1] = mat.rank;
                t.data.resize(mat.a.size() * sizeof(float));
                std::memcpy(t.data.data(), mat.a.data(), t.data.size());
                tensors.push_back(std::move(t));
            }

            // Tensor b: dims {rank, outDim}, data = mat.b floats byte-for-byte.
            {
                RbmBuildTensor t;
                t.name = "blk." + std::to_string(l) + "." + kSlots[s] + ".lora_b";
                t.quant = kRbmF32;
                t.nDims = 2;
                t.dims[0] = mat.rank;
                t.dims[1] = mat.outDim;
                t.data.resize(mat.b.size() * sizeof(float));
                std::memcpy(t.data.data(), mat.b.data(), t.data.size());
                tensors.push_back(std::move(t));
            }
        }
    }

    return Rba_Write(baseHash, st.rank, st.scale, tensors, out, err);
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3205): round-trip export and rejection of bad state ----
#include <gtest/gtest.h>
#include "llm/llm_convert.h"

namespace {

// Shared setup: synthetic model, trained state with deterministic b values.
struct ExportSetup {
    std::vector<uint8_t> rbm;
    RbmFile file;
    LlmModel model;
    LlmTrainState st;
    uint64_t baseHash = 0;
    bool ok = false;

    void Init() {
        std::string err;
        if (!Synth_Rbm(7, &rbm, &err)) return;
        if (!Rbm_Parse(rbm.data(), rbm.size(), true, &file, &err)) return;
        if (!Llm_ModelLoad(file, &model, &err)) return;
        if (!Llm_TrainInit(model, 2, 123, &st)) return;
        st.scale = 1.0f;
        // Fill every mat.b: element i gets 0.01f * static_cast<float>((i*37)%11) - 0.05f.
        for (uint32_t l = 0; l < model.nLayers; ++l) {
            for (uint32_t s = 0; s < 7; ++s) {
                LlmTrainMat& mat = st.layers[l][s];
                for (size_t i = 0; i < mat.b.size(); ++i) {
                    mat.b[i] = 0.01f * static_cast<float>((i * 37) % 11) - 0.05f;
                }
            }
        }
        baseHash = Llm_ModelHash(file);
        ok = true;
    }
};

}  // namespace

TEST(LlmTrainExport, RoundTrip) {
    ExportSetup fx;
    fx.Init();
    ASSERT_TRUE(fx.ok);

    std::vector<uint8_t> rba;
    std::string err;
    ASSERT_TRUE(LlmTrainExport(fx.st, fx.baseHash, &rba, &err)) << err;

    RbmFile f2;
    ASSERT_TRUE(Rbm_Parse(rba.data(), rba.size(), true, &f2, &err)) << err;

    LlmAdapter ad;
    ASSERT_TRUE(Llm_AdapterLoad(f2, fx.model, fx.baseHash, &ad, &err)) << err;

    EXPECT_EQ(ad.rank, 2u);
    EXPECT_EQ(ad.baseHash, fx.baseHash);
    EXPECT_FLOAT_EQ(ad.scale, 1.0f);

    // Per layer and slot: exact equality of a and b data.
    for (uint32_t l = 0; l < fx.model.nLayers; ++l) {
        for (uint32_t s = 0; s < 7; ++s) {
            const LlmLoraMat& am = ad.layers[l][s];
            ASSERT_TRUE(am.present) << "layer " << l << " slot " << s;

            // Copy a.data (const uint8_t*) into std::vector<float> of a.rowLen*a.rows floats.
            const size_t aCount = am.a.rowLen * am.a.rows;
            std::vector<float> aFloats(aCount);
            std::memcpy(aFloats.data(), am.a.data, aCount * sizeof(float));
            EXPECT_EQ(aFloats, fx.st.layers[l][s].a) << "layer " << l << " slot " << s << " a";

            // Same for b.
            const size_t bCount = am.b.rowLen * am.b.rows;
            std::vector<float> bFloats(bCount);
            std::memcpy(bFloats.data(), am.b.data, bCount * sizeof(float));
            EXPECT_EQ(bFloats, fx.st.layers[l][s].b) << "layer " << l << " slot " << s << " b";
        }
    }
}

TEST(LlmTrainExport, RejectsBadState) {
    ExportSetup fx;
    fx.Init();
    ASSERT_TRUE(fx.ok);

    std::string err;

    // Empty layers -> "no layers".
    {
        LlmTrainState s = fx.st;
        s.layers.clear();
        std::vector<uint8_t> out;
        EXPECT_FALSE(LlmTrainExport(s, 7, &out, &err));
        EXPECT_EQ(err, "no layers");
    }

    // Reinit.
    LlmTrainState s;
    ASSERT_TRUE(Llm_TrainInit(fx.model, 2, 123, &s));
    s.scale = 1.0f;

    // Rank mismatch.
    {
        s.layers[0][0].rank = 3;
        std::vector<uint8_t> out;
        EXPECT_FALSE(LlmTrainExport(s, 7, &out, &err));
        EXPECT_NE(err.find("rank mismatch"), std::string::npos) << err;
        // Restore.
        s.layers[0][0].rank = 2;
    }

    // Bad b size.
    {
        s.layers[0][1].b.pop_back();
        std::vector<uint8_t> out;
        EXPECT_FALSE(LlmTrainExport(s, 7, &out, &err));
        EXPECT_NE(err.find("bad b size"), std::string::npos) << err;
    }
}
#endif
