#include "llm/llm_trainfit.h"
#include "llm/llm_traindata.h"
#include "llm/llm_trainexport.h"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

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
