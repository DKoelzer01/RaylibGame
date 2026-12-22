// LoRA adapter golden test (#3124): the twin forward with a .rba applied against llama.cpp --lora on the same model.
// Files and how they were made: tests/golden/llamacpp_lora/PROVENANCE.txt. The adapter is SYNTHETIC (random values).
// Needs Qwen3-0.6B-Q8_0.gguf: RAYLIBGAME_QWEN3_GGUF (the test fails if that file is missing), else $HOME/models/ (skipped if absent).
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <string>
#include <system_error>
#include <vector>

#include "llm/llm_adapter.h"
#include "llm/llm_convert.h"
#include "llm/llm_format.h"
#include "llm/llm_model.h"

namespace {

float MaxAbsDiff(const std::vector<float>& a, const std::vector<float>& b) {
    float mx = 0.0f;
    for (size_t i = 0; i < a.size(); ++i) mx = std::max(mx, std::fabs(a[i] - b[i]));
    return mx;
}

// sum(a*b) / sum(b*b): 1 when a matches b, about 0.5 when a is half of b.
double Gain(const std::vector<float>& a, const std::vector<float>& b) {
    double ab = 0.0, bb = 0.0;
    for (size_t i = 0; i < a.size(); ++i) {
        ab += static_cast<double>(a[i]) * b[i];
        bb += static_cast<double>(b[i]) * b[i];
    }
    return ab / bb;
}

double Rms(const std::vector<float>& a, const std::vector<float>& b) {
    double sum = 0.0;
    for (size_t i = 0; i < a.size(); ++i) sum += static_cast<double>(a[i] - b[i]) * (a[i] - b[i]);
    return std::sqrt(sum / static_cast<double>(a.size()));
}

}  // namespace

TEST(LlmLoraGolden, Qwen3MatchesLlamaCpp) {
    std::string modelPath;
    std::error_code ec;
    if (const char* env = std::getenv("RAYLIBGAME_QWEN3_GGUF")) {
        modelPath = env;
        ASSERT_TRUE(std::filesystem::is_regular_file(modelPath, ec)) << "RAYLIBGAME_QWEN3_GGUF is not a file: " << modelPath;
    } else {
        if (const char* home = std::getenv("HOME")) modelPath = std::string(home) + "/models/Qwen3-0.6B-Q8_0.gguf";
        if (!std::filesystem::is_regular_file(modelPath, ec)) GTEST_SKIP() << "model absent: " << modelPath;
    }

    const std::string dir = "tests/golden/llamacpp_lora/";
    std::string err;
    std::vector<uint8_t> rba, tokenBytes, goldenBytes, baseBytes, rbm;
    ASSERT_TRUE(Rbm_ReadFile((dir + "synthetic-lora-qwen3-0.6b-r4.rba").c_str(), &rba, &err)) << err;
    ASSERT_TRUE(Rbm_ReadFile((dir + "llamacpp-Qwen3-0.6B-Q8_0-tokens.bin").c_str(), &tokenBytes, &err)) << err;
    ASSERT_TRUE(Rbm_ReadFile((dir + "llamacpp-Qwen3-0.6B-Q8_0.bin").c_str(), &goldenBytes, &err)) << err;
    // llama.cpp on the same model, tokens and commit, without the adapter.
    ASSERT_TRUE(Rbm_ReadFile("tests/golden/llamacpp/llamacpp-Qwen3-0.6B-Q8_0.bin", &baseBytes, &err)) << err;
    {
        std::vector<uint8_t> gguf;
        ASSERT_TRUE(Rbm_ReadFile(modelPath.c_str(), &gguf, &err)) << err;
        ASSERT_TRUE(Rbm_ConvertGguf(gguf.data(), gguf.size(), &rbm, &err)) << err;
    }

    RbmFile baseFile, adapterFile;
    LlmModel model;
    LlmAdapter adapter;
    ASSERT_TRUE(Rbm_Parse(rbm.data(), rbm.size(), false, &baseFile, &err)) << err;
    ASSERT_TRUE(Llm_ModelLoad(baseFile, &model, &err)) << err;
    ASSERT_TRUE(Rbm_Parse(rba.data(), rba.size(), true, &adapterFile, &err)) << err;
    ASSERT_TRUE(Llm_AdapterLoad(adapterFile, model, Llm_ModelHash(baseFile), &adapter, &err)) << err;

    std::vector<int32_t> tokens(tokenBytes.size() / sizeof(int32_t));
    std::vector<float> golden(goldenBytes.size() / sizeof(float));
    ASSERT_FALSE(tokens.empty());
    ASSERT_EQ(golden.size(), static_cast<size_t>(model.vocab));
    std::memcpy(tokens.data(), tokenBytes.data(), tokens.size() * sizeof(int32_t));
    std::memcpy(golden.data(), goldenBytes.data(), golden.size() * sizeof(float));
    std::vector<float> goldenBase(golden.size());
    ASSERT_EQ(baseBytes.size(), goldenBytes.size());
    std::memcpy(goldenBase.data(), baseBytes.data(), baseBytes.size());

    std::vector<float> plain, adapted;
    ASSERT_TRUE(Llm_ForwardSeqNoCache(model, kLlmPathTwin, tokens, &plain, nullptr, nullptr));
    ASSERT_TRUE(Llm_ForwardSeqNoCache(model, kLlmPathTwin, tokens, &adapted, nullptr, &adapter));
    ASSERT_EQ(plain.size(), golden.size());
    ASSERT_EQ(adapted.size(), golden.size());

    std::vector<float> delta(golden.size()), goldenDelta(golden.size());
    for (size_t i = 0; i < golden.size(); ++i) {
        delta[i] = adapted[i] - plain[i];
        goldenDelta[i] = golden[i] - goldenBase[i];
    }
    const float errAdapted = MaxAbsDiff(adapted, golden);
    const float errBase = MaxAbsDiff(plain, goldenBase);
    const float errDelta = MaxAbsDiff(delta, goldenDelta);
    const float errIgnored = MaxAbsDiff(plain, golden);
    const float effect = MaxAbsDiff(adapted, plain);
    std::printf("LlmLoraGolden max abs: adapted %.6f, base %.6f, delta %.6f, adapter ignored %.6f, effect %.6f\n",
                errAdapted, errBase, errDelta, errIgnored, effect);
    std::printf("LlmLoraGolden rms: adapted %.6f, base %.6f, delta %.6f, golden delta %.6f; delta gain %.4f\n",
                Rms(adapted, golden), Rms(plain, goldenBase), Rms(delta, goldenDelta), Rms(golden, goldenBase),
                Gain(delta, goldenDelta));

    // Measured 2026-12-21 (Q8_0 base here, f16 adapter in llama.cpp): adapted 0.2333, delta 0.3181, gain 1.008; without
    // the adapter the same build is 0.2865 off llama.cpp, so the error is that baseline's size. Ignoring the adapter
    // gives 0.7613.
    EXPECT_GT(effect, 0.5f) << "adapter had too little effect on the logits";
    EXPECT_LT(errAdapted, 0.3f);
    EXPECT_LT(errDelta, 0.4f);
    EXPECT_NEAR(Gain(delta, goldenDelta), 1.0, 0.1) << "adapter delta is scaled differently from llama.cpp";
    EXPECT_LT(Rms(delta, goldenDelta), 0.1) << "delta RMS vs llama.cpp: measured 0.0756, an ignored adapter gives about 0.144";
}
#endif  // RAYLIBGAME_UNIT_TESTS
