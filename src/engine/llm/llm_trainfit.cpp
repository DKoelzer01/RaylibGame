#include "llm/llm_trainfit.h"
#include "llm/llm_traindata.h"
#include "llm/llm_trainexport.h"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

// ---- helpers ----

static void TrainFitSlotDims(uint32_t slot, const LlmModel& m, uint32_t* inDim, uint32_t* outDim) {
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
            TrainFitSlotDims(s, m, &inDim, &outDim);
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

// ---- LlmTrainFit ----

bool LlmTrainFit(const LlmModel& m, const LlmTokenizer& t, const std::string& jsonlPath,
                 const LlmTrainFitOptions& opt, LlmTrainFitReport* report,
                 std::vector<uint8_t>* rbaOut, std::string* err) {
    // 1. Validate options
    if (report == nullptr) {
        if (err) *err = "report is null";
        return false;
    }
    if (opt.rank < 1 || opt.rank > 256) {
        if (err) *err = "rank must be 1..256";
        return false;
    }
    if (opt.epochs < 1) {
        if (err) *err = "epochs must be >= 1";
        return false;
    }
    if (opt.lr <= 0.0f || !std::isfinite(opt.lr)) {
        if (err) *err = "lr must be > 0 and finite";
        return false;
    }
    if (m.nLayers == 0) {
        if (err) *err = "model has no layers";
        return false;
    }

    // 2. Load data
    size_t skipped = 0;
    std::vector<LlmTrainExample> examples;
    if (!LlmTrainDataLoad(jsonlPath, t, LlmTrainDataOptions{}, &examples, &skipped, err)) return false;
    report->loaded = examples.size();
    report->skippedBad = skipped;

    // 3. Filter to trainable examples
    std::vector<LlmTrainExample> kept;
    size_t skippedLong = 0;
    const uint32_t seqLen = (opt.maxSeq > 0) ? opt.maxSeq : m.ctx;
    for (const auto& ex : examples) {
        if (ex.ids.empty()) continue;
        if (ex.ids.size() > seqLen) {
            ++skippedLong;
            continue;
        }
        if (ex.mask.size() != ex.ids.size()) continue;
        kept.push_back(ex);
    }
    if (opt.maxExamples > 0 && kept.size() > opt.maxExamples) {
        kept.resize(opt.maxExamples);
    }
    report->skippedLong = skippedLong;
    if (kept.empty()) {
        if (err) *err = "no trainable examples";
        return false;
    }
    // 4. Init trainer state
    LlmTrainState st;
    if (!Llm_TrainInit(m, opt.rank, opt.seed, &st)) {
        if (err) *err = "Llm_TrainInit failed";
        return false;
    }
    if (opt.scale > 0.0f) st.scale = opt.scale;

    // 5. Training loop with Fisher-Yates shuffle
    uint64_t x = opt.seed * 6364136223846793005ULL + 1442695040888963407ULL;
    const size_t n = kept.size();
    for (uint32_t epoch = 0; epoch < opt.epochs; ++epoch) {
        // Fisher-Yates shuffle over indices 0..n-1
        std::vector<size_t> idx(n);
        for (size_t i = 0; i < n; ++i) idx[i] = i;
        for (size_t i = n - 1; i >= 1; --i) {
            x = x * 6364136223846793005ULL + 1442695040888963407ULL;
            size_t j = x % (i + 1);
            std::swap(idx[i], idx[j]);
        }
        // Train in shuffled order
        for (size_t ii = 0; ii < n; ++ii) {
            const LlmTrainExample& ex = kept[idx[ii]];
            double loss;
            if (!Llm_TrainStep(m, st, ex.ids, ex.mask, opt.lr, &loss)) {
                if (err) *err = "Llm_TrainStep failed at example " + std::to_string(report->trained);
                return false;
            }
            if (report->trained == 0) report->firstLoss = loss;
            report->lastLoss = loss;
            report->trained++;
        }
    }

    // 6. Export adapter
    if (rbaOut != nullptr && !LlmTrainExport(st, m.id, rbaOut, err)) return false;

    // 7. Done
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include "llm/llm_convert.h"
#include "llm/llm_format.h"
#include "llm/llm_model.h"

// ---- shared fixture helpers ----

struct FitTestFixture {
    std::vector<uint8_t> rbm;
    RbmFile file;
    LlmModel model;
    LlmTokenizer tok;
    std::string err;
    bool ok = false;

    void Init() {
        std::vector<std::string> tokens, merges;
        std::vector<uint8_t> types;
        Tok_FixtureParts(&tokens, &merges, &types);
        if (!Tok_FromParts(tokens, merges, types, "qwen2", -1, 510, 508, &tok, &err)) return;
        if (!Synth_Rbm(7, &rbm, &err)) return;
        if (!Rbm_Parse(rbm.data(), rbm.size(), true, &file, &err)) return;
        if (!Llm_ModelLoad(file, &model, &err)) return;
        ok = true;
    }
};

static uint64_t FitTest_BaseHash(const RbmFile& f) {
    for (const auto& m : f.meta)
        if (m.key == "rba.base_hash") return m.u;
    return 0;
}

TEST(LlmTrainFit, FitsTempJsonl) {
    FitTestFixture fx;
    fx.Init();
    ASSERT_TRUE(fx.ok) << fx.err;

    auto path = (std::filesystem::temp_directory_path() / "llm_trainfit_test_fits.jsonl").string();

    std::ofstream f(path, std::ios::binary | std::ios::trunc);
    f << R"({"id":"a1","split":"train","history":[],"system":"hi","d":"q","target":"r"})" << "\n";
    f << R"({"id":"a2","split":"train","history":[],"system":"hi","d":"q","target":"x"})" << "\n";
    f << R"({"id":"a3","split":"train","history":[],"system":"hi","d":"q","target":"z"})" << "\n";
    f.close();

    LlmTrainFitOptions opt;
    opt.rank = 2;
    opt.seed = 123;
    opt.epochs = 2;
    opt.lr = 0.01f;
    opt.maxSeq = 64;
    LlmTrainFitReport rep;
    std::vector<uint8_t> rba;
    std::string err;
    ASSERT_TRUE(LlmTrainFit(fx.model, fx.tok, path, opt, &rep, &rba, &err)) << err;
    std::remove(path.c_str());

    EXPECT_EQ(rep.loaded, 3u);
    EXPECT_EQ(rep.skippedBad, 0u);
    EXPECT_EQ(rep.skippedLong, 0u);
    EXPECT_EQ(rep.trained, 6u);
    EXPECT_TRUE(std::isfinite(rep.firstLoss));
    EXPECT_TRUE(std::isfinite(rep.lastLoss));
    EXPECT_FALSE(rba.empty());

    RbmFile out;
    ASSERT_TRUE(Rbm_Parse(rba.data(), rba.size(), true, &out, &err)) << err;
    EXPECT_EQ(FitTest_BaseHash(out), fx.model.id);
    EXPECT_EQ(out.tensors.size(), 28u);
}

TEST(LlmTrainFit, SkipsMalformed) {
    FitTestFixture fx;
    fx.Init();
    ASSERT_TRUE(fx.ok) << fx.err;

    auto path = (std::filesystem::temp_directory_path() / "llm_trainfit_test_malformed.jsonl").string();

    std::ofstream f(path, std::ios::binary | std::ios::trunc);
    f << "not json\n";
    f << R"({"id":"b1","split":"train","history":[],"system":"hi","d":"q","target":"r"})" << "\n";
    f << R"({"id":"b2","split":"train","history":[],"system":"hi","d":"q","target":"x"})" << "\n";
    f.close();

    LlmTrainFitOptions opt;
    opt.rank = 2;
    opt.seed = 123;
    opt.epochs = 2;
    opt.lr = 0.01f;
    opt.maxSeq = 64;
    LlmTrainFitReport rep;
    std::vector<uint8_t> rba;
    std::string err;
    ASSERT_TRUE(LlmTrainFit(fx.model, fx.tok, path, opt, &rep, &rba, &err)) << err;
    std::remove(path.c_str());

    EXPECT_EQ(rep.skippedBad, 1u);
    EXPECT_EQ(rep.loaded, 2u);
    EXPECT_EQ(rep.trained, 4u);
}

TEST(LlmTrainFit, RejectsMissingFile) {
    FitTestFixture fx;
    fx.Init();
    ASSERT_TRUE(fx.ok) << fx.err;

    auto path = (std::filesystem::temp_directory_path() / "llm_trainfit_test_nonexistent.jsonl").string();

    LlmTrainFitOptions opt;
    opt.rank = 2;
    opt.seed = 123;
    opt.epochs = 2;
    opt.lr = 0.01f;
    opt.maxSeq = 64;
    LlmTrainFitReport rep;
    std::vector<uint8_t> rba;
    std::string err;
    EXPECT_FALSE(LlmTrainFit(fx.model, fx.tok, path, opt, &rep, &rba, &err));
    EXPECT_FALSE(err.empty());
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

#endif  // RAYLIBGAME_UNIT_TESTS
